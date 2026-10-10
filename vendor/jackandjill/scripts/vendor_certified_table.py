#!/usr/bin/env python3
"""Vendor the certified benchmark table and its machine-readable records
into pins/certified_table/ byte-identical, with a PROVENANCE.json (record-
relative source name, sha256, size, source mtime per file) whose producer
block is THIS script (name and sha256; gate V36 binds it to the shipped
script's bytes).  The record bytes are never edited: a source file whose
bytes differ from the shipped copy refuses (the shipped table is the
record of a fixed benchmark run; a changed source is a different record
and needs a reviewed re-vendoring, not a silent overwrite).  No absolute
path enters the record: the source root is an argument, never a constant
of this file.

    python3 scripts/vendor_certified_table.py --source-root <dir holding CERTIFIED_TABLE_FULL.md
                                                            and BENCH_RESULTS_CERTIFIED.json>
    python3 scripts/vendor_certified_table.py --recheck

--recheck re-emits PROVENANCE.json from the SHIPPED files alone: every
row's sha256 and size are recomputed from the shipped bytes (a mismatch
with the previous record refuses by name), source_relpath and the source
mtime are carried from the previous record, and the producer block binds
this script.  Either mode prints the PIN_SHA256 line for the record
(phyloexact/lanes/_pins.py, key certified_table_provenance): regenerate the
pin from the printed line, never hand-typed.
"""
import argparse
import hashlib
import json
import os
import re
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.dirname(HERE)
OUT = os.path.join(PKG, "pins", "certified_table")
PROV = os.path.join(OUT, "PROVENANCE.json")
FILES = ("CERTIFIED_TABLE_FULL.md", "BENCH_RESULTS_CERTIFIED.json")
ABS_RX = re.compile(r"(/mnt/|/home/|/tmp/|/Users/)")
WHAT = ("pins/certified_table: the full certified benchmark table and its machine-readable records, "
        "vendored byte-identical (sha256 per file is the authority; gate V26 verifies them); "
        "source_relpath is each file's record-relative name")


def sha_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def mtime_utc(p):
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(os.stat(p).st_mtime))


def producer_block():
    return {"script": os.path.relpath(os.path.abspath(__file__), PKG).replace(os.sep, "/"),
            "sha256": sha_file(os.path.abspath(__file__))}


def write_record(files, note):
    prov = {"what": WHAT, "producer": producer_block(),
            "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "files": files}
    if note:
        prov["recheck"] = note
    with open(PROV, "w") as fh:
        json.dump(prov, fh, indent=1)
        fh.write("\n")
    txt = open(PROV).read()
    if ABS_RX.search(txt) or '"/' in txt:
        sys.exit("an absolute path entered PROVENANCE.json; refusing to leave it in place")
    for f in files:
        print(f["size"], f["sha256"], f["relpath"], "<-", f["source_relpath"])
    h = sha_file(PROV)
    print(f'    "certified_table_provenance": ("{h[:40]}"\n{" " * 35}"{h[40:]}"),')


def vendor(source_root):
    os.makedirs(OUT, exist_ok=True)
    files = []
    for name in FILES:
        src = os.path.join(source_root, name)
        if not os.path.exists(src):
            sys.exit(f"{name}: not found under the source root; refusing")
        dst = os.path.join(OUT, name)
        if os.path.exists(dst) and sha_file(dst) != sha_file(src):
            sys.exit(f"{name}: the source bytes ({sha_file(src)[:16]}) differ from the shipped record "
                     f"({sha_file(dst)[:16]}); the record bytes are never edited here -- refusing")
        if not os.path.exists(dst):
            with open(src, "rb") as fi, open(dst, "wb") as fo:
                fo.write(fi.read())
        if sha_file(src) != sha_file(dst):
            sys.exit(f"{name}: copy not byte-identical; refusing")
        files.append({"relpath": os.path.relpath(dst, PKG).replace(os.sep, "/"),
                      "source_relpath": name,
                      "sha256": sha_file(dst), "size": os.path.getsize(dst),
                      "source_mtime_utc": mtime_utc(src)})
    write_record(files, None)


def recheck():
    prev = json.load(open(PROV))
    prev_rows = {r["relpath"]: r for r in prev.get("files", [])}
    files = []
    for name in FILES:
        dst = os.path.join(OUT, name)
        rel = os.path.relpath(dst, PKG).replace(os.sep, "/")
        if not os.path.exists(dst):
            sys.exit(f"{rel}: not shipped; refusing to re-emit")
        row = prev_rows.get(rel)
        if row is None:
            sys.exit(f"{rel}: not in the previous record; refusing to re-emit")
        h = sha_file(dst)
        if h != row.get("sha256"):
            sys.exit(f"{rel}: shipped bytes {h[:16]} != the previous record's {str(row.get('sha256'))[:16]}; "
                     "this mode never re-pins an edited record")
        files.append({"relpath": rel, "source_relpath": row.get("source_relpath", name),
                      "sha256": h, "size": os.path.getsize(dst),
                      "source_mtime_utc": row.get("source_mtime_utc")})
    write_record(files, {"from_provenance_sha256": sha_file(PROV),
                         "note": "rows re-emitted from the shipped bytes (sha256 and size recomputed, equal to the "
                                 "previous record's); source_relpath and source_mtime_utc carried from it"})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--source-root", default=None)
    ap.add_argument("--recheck", action="store_true")
    a = ap.parse_args()
    if a.recheck:
        recheck()
    elif a.source_root:
        vendor(a.source_root)
    else:
        sys.exit("pass --source-root <dir> (vendor from the recorded source) or --recheck (re-emit from the shipped files)")


if __name__ == "__main__":
    main()
