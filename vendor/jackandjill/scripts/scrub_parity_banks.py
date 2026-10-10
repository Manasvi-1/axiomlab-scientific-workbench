#!/usr/bin/env python3
"""The fleet-register scrub of the vendored exact banks under pins/parity/banks/
(the *.exact.json records): the producing host name ('box', a top-level
key), the host load figure at launch ('load_at_start', a top-level key) and
a host name inside the free text of meta.source (' on box<n>') are removed;
every other leaf is identical.  A bank is re-serialized exactly as vendored
(json indent 1, no trailing newline), so on an already-scrubbed bank the
scrub is a byte-for-byte no-op.

Two modes.  The default, CHECK, re-runs the scrub on every shipped bank in
memory and reports, per bank, whether it is a no-op (the bank is clean),
whether any host name survives in its text, and the bank's sha256 --
gate V36 imports check() and holds the shipped banks to it, and
scripts/make_parity_pins.py's recheck mode records the result in
pins/parity/PROVENANCE.json's scrub block.  --apply rewrites the banks in
place (printing the sha256 before and after per bank).  Nothing here reads
the removed keys: no code under phyloexact/ or scripts/ does (parity.py
reads box_path only).

    python3 scripts/scrub_parity_banks.py <package root>            # check (rc 1 when any bank is not clean)
    python3 scripts/scrub_parity_banks.py <package root> --apply    # scrub in place
"""
import glob
import hashlib
import json
import os
import re
import sys

SCRUB_KEYS = ("box", "load_at_start")           # top-level keys removed
HOST_IN_TEXT = re.compile(r"\s+on box[0-9]\b")   # the host phrase removed from meta.source
HOST_NAME = re.compile(r"\bbox[0-9]\b")          # a host name anywhere in a bank's text (must not survive)
BANK_GLOB = "pins/parity/banks/*.exact.json"


def sha_bytes(b):
    return hashlib.sha256(b).hexdigest()


def serialize(obj):
    """The vendored banks' own serialization (json indent 1, no trailing newline)."""
    return json.dumps(obj, indent=1, ensure_ascii=False).encode("utf-8")


def scrub(bank):
    """(scrubbed bank, fields_removed, fields_rewritten) for one bank object;
    the input is not modified."""
    out = json.loads(json.dumps(bank))
    removed = [k for k in SCRUB_KEYS if k in out]
    for k in removed:
        del out[k]
    rewritten = []
    meta = out.get("meta")
    if isinstance(meta, dict) and isinstance(meta.get("source"), str):
        new = HOST_IN_TEXT.sub("", meta["source"])
        if new != meta["source"]:
            meta["source"] = new
            rewritten.append("meta.source")
    return out, removed, rewritten


def check(pkg_root):
    """Re-run the scrub in memory on every shipped bank: {'ok', 'banks': [row...]}
    with per-bank relpath, sha256 (the shipped bytes), clean (the scrub is a
    byte-for-byte no-op), host_text (a host name survives in the text),
    would_remove / would_rewrite (what the scrub would still change)."""
    rows = []
    for fp in sorted(glob.glob(os.path.join(pkg_root, BANK_GLOB))):
        raw = open(fp, "rb").read()
        bank = json.loads(raw)
        new, removed, rewritten = scrub(bank)
        rows.append({"relpath": os.path.relpath(fp, pkg_root).replace(os.sep, "/"),
                     "sha256": sha_bytes(raw), "clean": serialize(new) == raw,
                     "host_text": bool(HOST_NAME.search(raw.decode("utf-8"))),
                     "would_remove": removed, "would_rewrite": rewritten})
    ok = bool(rows) and all(r["clean"] and not r["host_text"] for r in rows)
    return {"ok": ok, "n_banks": len(rows), "banks": rows}


def apply(pkg_root):
    rows = []
    for fp in sorted(glob.glob(os.path.join(pkg_root, BANK_GLOB))):
        raw = open(fp, "rb").read()
        new, removed, rewritten = scrub(json.loads(raw))
        out = serialize(new)
        if HOST_NAME.search(out.decode("utf-8")):
            sys.exit(f"{fp}: a host name survives the scrub; refusing to write")
        open(fp, "wb").write(out)
        rows.append({"relpath": os.path.relpath(fp, pkg_root).replace(os.sep, "/"),
                     "fields_removed": removed, "fields_rewritten": rewritten,
                     "sha256_before": sha_bytes(raw), "sha256_after": sha_bytes(out)})
        print(f"{os.path.basename(fp)}: {sha_bytes(raw)[:16]} -> {sha_bytes(out)[:16]} "
              f"removed {removed} rewritten {rewritten}")
    return rows


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    pkg_root = os.path.abspath(sys.argv[1])
    if "--apply" in sys.argv[2:]:
        apply(pkg_root)
        return
    rep = check(pkg_root)
    print(json.dumps(rep, indent=1))
    sys.exit(0 if rep["ok"] else 1)


if __name__ == "__main__":
    main()
