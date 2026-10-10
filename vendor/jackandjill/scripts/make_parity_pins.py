#!/usr/bin/env python3
"""The producer of pins/parity/: the paper-parity inventory + every bank and
dataset it names, vendored with a PROVENANCE.json (this is the vendoring
script of record, sha 14dfbf6d..., banked with the JJ-PARITY receipt, with
two changes: the record roots -- absolute paths of the producing host --
are taken from the command line instead of being written in the script, so
no host path lives in the package tree, and a RECHECK mode re-emits
PROVENANCE.json from the SHIPPED bytes alone).

  vendor   make_parity_pins.py vendor SRC_INVENTORY PKG_ROOT --record-root R [--record-root R ...]
           [--keep-record-bytes]
           The vendoring of record (needs the source records): PROVENANCE.json
           carries, per file, a RECORD-RELATIVE source name (`source_relpath`:
           the path from the record's own root -- no /mnt, /home, runs/
           prefix), the sha256 of the vendored bytes (what gate V26 verifies),
           size and source mtime; and for every file whose bytes were changed
           when vendoring, `record_sha256` (the original record's sha256) plus
           the fields replaced.  The vendored inventory drops the three inert
           absolute-path fields (backlog_engine.paths, backlog_engine.also,
           banked.float_corroboration; the gate reads none of them -- asserted
           by reading the gate's source by AST) and PROVENANCE.json lists them
           under `scrubbed_fields`.  The 12 exact-value banks and the RevBayes
           manifest each carry one absolute source-path field per record
           ("fasta" / "source"); each occurrence is replaced IN THE BYTES by its
           record-relative name (no re-serialization; every other byte
           identical, asserted).  Register vocabulary is rewritten in PROSE
           fields only, never in values.  Every field the gate reads is
           asserted byte-identical (modulo the package-relative path map)
           between the original and the vendored inventory, row by row.  The
           fleet-register scrub of the banks (scripts/scrub_parity_banks.py) is
           a separate step recorded in PROVENANCE.json's scrub block.

  recheck  make_parity_pins.py recheck PKG_ROOT
           Re-emits pins/parity/PROVENANCE.json from the shipped bytes: every
           listed file's sha256 and size are RECOMPUTED from the package
           (a mismatch refuses by name -- this mode never re-pins an edited
           file), the scrub is re-run in check mode (scripts/scrub_parity_banks
           .check: every bank clean, every scrub row's sha256_after == the
           shipped bytes) and recorded with the scrub script's sha256, and the
           producer block binds THIS script by its sha256 (the vendoring run's
           own script sha is carried as producer.vendoring_run).  Every record
           field that cannot be recomputed from the shipped bytes
           (source_relpath, record_sha256, source mtimes, the fields replaced,
           the pre-scrub shas) is carried verbatim.  Gate V36 binds the
           producer sha to the shipped script, every file sha to the shipped
           bytes, the scrub script sha to the shipped scrub script, and
           PROVENANCE.json itself to the pin table (lanes/_pins.py
           parity_provenance): re-run this mode and re-pin after any change.
"""
import ast
import hashlib
import json
import os
import re
import shutil
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)
import phyloexact  # noqa: E402,F401  FIRST: the pin finder is installed before any scripts/ helper is imported (a stale helper .pyc is never honoured)
import scrub_parity_banks as _scrub   # noqa: E402  (the shipped scrub, imported by file)

ME = os.path.abspath(__file__)
MY_RELPATH = "scripts/make_parity_pins.py"
SCRUB_RELPATH = "scripts/scrub_parity_banks.py"
ABS_RX = re.compile(r"(/mnt/|/home/|/tmp/)")

# set by the vendor mode from the command line (never written in this file)
SRC_INV = PKG = OUT = BANKS = DSETS = GATE_SRC = None
KEEP_RECORD_BYTES = False
RECORD_ROOTS = []       # absolute, longest first: a source path is named relative to the first root containing it

# Inventory fields the vendored copy drops (absolute engine / record
# paths; inert to the gate).
SCRUB_INVENTORY = [("backlog_engine", "paths"), ("backlog_engine", "also"),
                   ("banked", "float_corroboration")]
# Bank-record keys whose (absolute-path) values are replaced in the bytes.
SCRUB_BANK_KEYS = {"fasta", "source"}


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sha_bytes(b):
    return hashlib.sha256(b).hexdigest()


def mtime_utc(p):
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(os.stat(p).st_mtime))


def record_relpath(abspath):
    if not RECORD_ROOTS:
        raise AssertionError("no --record-root given")
    for root in RECORD_ROOTS:
        if abspath.startswith(root):
            rel = abspath[len(root):]
            assert not ABS_RX.search(rel) and not rel.startswith("runs/"), rel
            return rel
    raise AssertionError(f"no record root covers {abspath}")


# ---- prose rewrites: register vocabulary -> package vocabulary --------
# (whole-word; applied ONLY to the prose fields named in PROSE_FIELDS)
PROSE_SUBS = [
    (re.compile(r"\bbanked exact/certified number\b"),
     "archived exact/certified number"),
    (re.compile(r"\bthe banked\b"), "the archived"),
    (re.compile(r"\bbanked exactly\b"), "archived exactly"),
    (re.compile(r"\bbanked\b"), "archived"),
    (re.compile(r"\bno exact n=5 lane\b"), "no exact n=5 engine"),
]
PROSE_FIELDS = {"title", "purpose", "note", "kind", "why", "interface",
                "quintets", "provenance"}
RECORD_KEYS = {"backlog_engine", "float_corroboration"}

rewritten = []          # JSON paths of prose fields that changed
kept_record_fields = [] # JSON paths of record fields kept verbatim


def rewrite_prose(obj, path="inv"):
    if isinstance(obj, dict):
        for k, v in obj.items():
            p = f"{path}.{k}"
            if k in RECORD_KEYS:
                continue
            if isinstance(v, str) and k in PROSE_FIELDS:
                new = v
                for rx, rep in PROSE_SUBS:
                    new = rx.sub(rep, new)
                if new != v:
                    obj[k] = new
                    rewritten.append(p)
            else:
                rewrite_prose(v, p)
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            rewrite_prose(v, f"{path}[{i}]")


# ---- what the gate reads (from its source, by AST) ------------------
def gate_reader_keys(src_path):
    """Every string key the gate subscripts or .get()s."""
    tree = ast.parse(open(src_path).read(), filename=src_path)
    keys = set()
    for n in ast.walk(tree):
        if (isinstance(n, ast.Subscript) and isinstance(n.slice, ast.Constant)
                and isinstance(n.slice.value, str)):
            keys.add(n.slice.value)
        if (isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute)
                and n.func.attr == "get" and n.args
                and isinstance(n.args[0], ast.Constant)
                and isinstance(n.args[0].value, str)):
            keys.add(n.args[0].value)
    return keys


# The inventory fields the gate reads per row (path fields are compared
# through the package-relative map).
GATE_ROW_FIELDS = [("row",), ("group",), ("bank",), ("dataset", "path"),
                   ("dataset", "format"), ("m",), ("tier",),
                   ("expected_route", "register"),
                   ("expected_route", "engine"),
                   ("expected_route", "refusal_fragments"),
                   ("banked", "underlying_exact_bank"), ("banked", "value"),
                   ("banked", "logZ_60d")]
PATH_FIELDS = {("bank",), ("dataset", "path"),
               ("banked", "underlying_exact_bank")}


def dig(obj, keys):
    for k in keys:
        if not isinstance(obj, dict) or k not in obj:
            return ("<absent>",)
        obj = obj[k]
    return obj


def leaves(obj, path=""):
    """{json path: leaf value} for a JSON object."""
    out = {}
    if isinstance(obj, dict):
        for k, v in obj.items():
            out.update(leaves(v, f"{path}.{k}" if path else k))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            out.update(leaves(v, f"{path}[{i}]"))
    else:
        out[path] = obj
    return out


def scrub_record_bytes(src, dst):
    """Replace every absolute-path value under SCRUB_BANK_KEYS in the file
    BYTES by its record-relative name; assert every other byte identical
    and every other JSON leaf identical.  Returns (fields, n_replaced)."""
    raw = open(src, "rb").read()
    text = raw.decode("utf-8")
    orig = json.loads(text)
    fields = []
    delta = 0
    for jp, val in leaves(orig).items():
        key = jp.rsplit(".", 1)[-1]
        if (isinstance(val, str) and key in SCRUB_BANK_KEYS
                and ABS_RX.search(val)):
            rel = record_relpath(val)
            needle, token = json.dumps(val), json.dumps(rel)
            assert text.count(needle) == 1, (src, jp, text.count(needle))
            text = text.replace(needle, token)   # the one token, in place
            delta += len(needle.encode()) - len(token.encode())
            fields.append({"field": jp, "replaced_by": rel})
    new = json.loads(text)
    lo, ln = leaves(orig), leaves(new)
    changed = sorted(k for k in set(lo) | set(ln) if lo.get(k) != ln.get(k))
    assert changed == sorted(f["field"] for f in fields), (src, changed)
    assert not ABS_RX.search(text), src
    out = text.encode("utf-8")
    assert len(raw) - len(out) == delta, src   # nothing else moved
    open(dst, "wb").write(out)
    return fields, len(fields)


def vendor():
    inv_src_sha = sha(SRC_INV)
    with open(SRC_INV) as fh:
        inv = json.load(fh)
    orig_rows = json.loads(json.dumps(inv["rows"]))     # frozen copy
    orig_counts = json.loads(json.dumps(inv.get("counts", {})))
    rows = inv["rows"]

    banks = sorted({r["bank"] for r in rows}
                   | {r["banked"]["underlying_exact_bank"] for r in rows
                      if r["banked"].get("underlying_exact_bank")})
    dsets = sorted({r["dataset"]["path"] for r in rows})
    for group in (banks, dsets):
        names = [os.path.basename(p) for p in group]
        assert len(names) == len(set(names)), "basename collision"

    for d in (BANKS, DSETS):
        if os.path.isdir(d):
            shutil.rmtree(d)
        os.makedirs(d)

    # ---- the gate's reader keys: the scrubbed fields must not be among --
    reader = gate_reader_keys(GATE_SRC)
    scrub_keys = {k for _, k in SCRUB_INVENTORY} | {"backlog_engine"} \
        | SCRUB_BANK_KEYS
    assert not (reader & scrub_keys), reader & scrub_keys

    files = []
    relmap = {}
    n_bank_fields = 0
    scrubbed_records = []
    for src_list, dst_dir, kind in ((banks, BANKS, "bank"),
                                    (dsets, DSETS, "dataset")):
        for src in src_list:
            dst = os.path.join(dst_dir, os.path.basename(src))
            s_src = sha(src)
            entry = {"relpath": os.path.relpath(dst, PKG), "kind": kind,
                     "source_relpath": record_relpath(src),
                     "size": os.path.getsize(src),
                     "source_mtime_utc": mtime_utc(src)}
            has_abs = bool(ABS_RX.search(open(src, "rb").read()
                                         .decode("utf-8", "replace")))
            if kind == "bank" and has_abs and not KEEP_RECORD_BYTES:
                fields, n = scrub_record_bytes(src, dst)
                entry["record_sha256"] = s_src
                entry["sha256"] = sha(dst)
                entry["scrubbed_fields"] = fields
                entry["n_scrubbed"] = n
                entry["size"] = os.path.getsize(dst)
                entry["record_size"] = os.path.getsize(src)
                n_bank_fields += n
                scrubbed_records.append(entry["relpath"])
            else:
                shutil.copyfile(src, dst)
                assert s_src == sha(dst), f"copy not byte-identical: {src}"
                entry["sha256"] = s_src
            rel = entry["relpath"]
            relmap[src] = rel
            files.append(entry)

    # ---- path rewrites (values: exact string replacement by map) ------
    n_path = 0
    for r in rows:
        r["bank"] = relmap[r["bank"]]
        n_path += 1
        r["dataset"]["path"] = relmap[r["dataset"]["path"]]
        n_path += 1
        u = r["banked"].get("underlying_exact_bank")
        if u:
            r["banked"]["underlying_exact_bank"] = relmap[u]
            n_path += 1

    # ---- scrub the inert absolute-path fields ---------------------------
    scrubbed = {}
    for parent, key in SCRUB_INVENTORY:
        n_rows = n_str = 0
        for r in rows:
            blk = r.get(parent)
            if isinstance(blk, dict) and key in blk:
                v = blk.pop(key)
                n_rows += 1
                n_str += len(v) if isinstance(v, list) else 1
        scrubbed[f"{parent}.{key}"] = {"rows": n_rows,
                                       "strings_removed": n_str}
    for r in rows:
        if "backlog_engine" in r:
            kept_record_fields.append(
                f"rows[{r['row']}].backlog_engine.engine/interface")

    # ---- prose rewrites --------------------------------------------------
    rewrite_prose(inv)
    inv["source"] = {
        "inventory_record_sha256": inv_src_sha,
        "inventory_generated": inv.get("generated"),
        "paths": "bank / dataset / underlying_exact_bank are package-relative "
                 "(pins/parity/...); PROVENANCE.json lists each file's "
                 "record-relative source name and sha256; the fields "
                 "backlog_engine.paths / backlog_engine.also / "
                 "banked.float_corroboration of the record are not vendored "
                 "(PROVENANCE.json inventory.scrubbed_fields)",
    }

    out_inv = os.path.join(OUT, "PAPER_PARITY_INVENTORY.json")
    with open(out_inv, "w") as fh:
        json.dump(inv, fh, indent=1)
        fh.write("\n")
    out_text = open(out_inv).read()
    assert not ABS_RX.search(out_text), "absolute path survives in inventory"

    # ---- assertion: every gate-read field identical, row by row -------
    inv_v = json.load(open(out_inv))
    assert [r["row"] for r in inv_v["rows"]] == [r["row"] for r in orig_rows]
    n_cmp = 0
    for ro, rv in zip(orig_rows, inv_v["rows"]):
        for f in GATE_ROW_FIELDS:
            a, b = dig(ro, f), dig(rv, f)
            if f in PATH_FIELDS and a != ("<absent>",):
                a = relmap[a]
            assert a == b, (ro["row"], f, a, b)
            n_cmp += 1
    for k in ("rows_total", "distinct_banked_values"):
        assert orig_counts[k] == inv_v["counts"][k], k
        n_cmp += 1

    # ---- assertion: every scrubbed bank identical on every other leaf --
    for f in files:
        if "record_sha256" in f:
            o = json.load(open(next(s for s in banks
                                    if relmap[s] == f["relpath"])))
            v = json.load(open(os.path.join(PKG, f["relpath"])))
            lo, lv = leaves(o), leaves(v)
            diff = sorted(k for k in set(lo) | set(lv)
                          if lo.get(k) != lv.get(k))
            assert diff == sorted(x["field"] for x in f["scrubbed_fields"])

    prov = {
        "what": "pins/parity: the paper-parity inventory and every bank and "
                "dataset it names, vendored with sha256 per file as the "
                "authority (gate V26 verifies before reading); "
                "source_relpath is each file's record-relative name; a file "
                "listed with record_sha256 had the named absolute-path "
                "fields replaced by record-relative names when vendored "
                "(record_sha256 is the original record's sha256; every "
                "other leaf identical)",
        "producer": {"script": MY_RELPATH, "sha256": sha(ME),
                     "keep_record_bytes": KEEP_RECORD_BYTES},
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "source_inventory": {"source_relpath": record_relpath(SRC_INV),
                             "record_sha256": inv_src_sha,
                             "size": os.path.getsize(SRC_INV),
                             "source_mtime_utc": mtime_utc(SRC_INV),
                             "generated_field": inv.get("generated")},
        "inventory": {"relpath": os.path.relpath(out_inv, PKG),
                      "sha256": sha(out_inv),
                      "record_sha256": inv_src_sha,
                      "size": os.path.getsize(out_inv),
                      "path_fields_rewritten": n_path,
                      "scrubbed_fields": scrubbed,
                      "n_scrubbed_strings": sum(v["strings_removed"]
                                                for v in scrubbed.values()),
                      "prose_fields_rewritten": rewritten,
                      "record_fields_kept_verbatim": kept_record_fields,
                      "gate_read_fields_verified": n_cmp},
        "files": files,
    }
    prov_path = os.path.join(OUT, "PROVENANCE.json")
    with open(prov_path, "w") as fh:
        json.dump(prov, fh, indent=1)
        fh.write("\n")
    assert not ABS_RX.search(open(prov_path).read()), "abs path in PROVENANCE"
    print(f"vendored {len(banks)} banks + {len(dsets)} datasets "
          f"({sum(f['size'] for f in files)} B); path fields rewritten "
          f"{n_path}; inventory fields scrubbed {scrubbed} "
          f"(strings removed {prov['inventory']['n_scrubbed_strings']}); "
          f"prose fields rewritten {len(rewritten)}; gate-read fields "
          f"verified identical {n_cmp}; gate reader keys {len(reader)} "
          f"(none scrubbed); records with path fields replaced "
          f"{len(scrubbed_records)} ({n_bank_fields} fields; "
          f"keep_record_bytes={KEEP_RECORD_BYTES}): "
          + ", ".join(scrubbed_records))
    print("inventory sha256", prov["inventory"]["sha256"],
          "record_sha256", inv_src_sha)


def recheck(pkg):
    """Re-emit PROVENANCE.json from the shipped bytes (see the module docstring)."""
    prov_path = os.path.join(pkg, "pins", "parity", "PROVENANCE.json")
    prov = json.load(open(prov_path))
    problems = []
    n = 0
    for f in list(prov.get("files", [])) + [prov["inventory"]]:
        p = os.path.join(pkg, f["relpath"])
        if not os.path.exists(p):
            problems.append(f"missing: {f['relpath']}")
            continue
        got, size = sha(p), os.path.getsize(p)
        n += 1
        if got != f["sha256"] or size != f["size"]:
            problems.append(f"{f['relpath']}: recorded sha256 {f['sha256'][:16]}... / size {f['size']}, "
                            f"shipped {got[:16]}... / {size}")
    if problems:
        sys.exit("refusing to re-emit PROVENANCE.json: a listed file does not match its record (this mode "
                 "recomputes, it never re-pins an edited file): " + "; ".join(problems[:4]))
    chk = _scrub.check(pkg)
    by_rel = {r["relpath"]: r for r in chk["banks"]}
    scrub = prov.get("scrub") if isinstance(prov.get("scrub"), dict) else {}
    rows = scrub.get("banks") if isinstance(scrub.get("banks"), list) else []
    bad = [r["relpath"] for r in rows if by_rel.get(r["relpath"], {}).get("sha256") != r.get("sha256_after")]
    if not chk["ok"] or bad or len(rows) != chk["n_banks"]:
        sys.exit(f"refusing to re-emit PROVENANCE.json: the scrub re-check failed (clean={chk['ok']}, "
                 f"rows {len(rows)} vs banks {chk['n_banks']}, sha256_after mismatches {bad[:3]})")
    scrub["script"] = SCRUB_RELPATH
    scrub["script_sha256"] = sha(os.path.join(pkg, SCRUB_RELPATH))
    scrub["recheck"] = {"generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                        "mode": "scrub_parity_banks.check: the scrub re-run in memory on every shipped bank is "
                                "a byte-for-byte no-op and no host name survives in any bank's text; every "
                                "row's sha256_after == the shipped bytes",
                        "n_banks": chk["n_banks"], "all_clean": chk["ok"]}
    prov["scrub"] = scrub
    old_pr = prov.get("producer") if isinstance(prov.get("producer"), dict) else {}
    vend = old_pr.get("vendoring_run") if isinstance(old_pr.get("vendoring_run"), dict) else {
        "script_sha256": old_pr.get("sha256"), "generated_utc": prov.get("generated_utc"),
        "note": "the sha256 of the revision of this script that vendored the files (record roots written in "
                "it; banked with the JJ-PARITY receipt, not shipped) and the vendoring stamp; every field it "
                "wrote that cannot be recomputed from the shipped bytes is carried verbatim"}
    prov["producer"] = {"script": MY_RELPATH, "sha256": sha(ME),
                        "keep_record_bytes": bool(old_pr.get("keep_record_bytes", False)),
                        "vendoring_run": vend,
                        "recheck": {"generated_utc": scrub["recheck"]["generated_utc"], "n_files_recomputed": n,
                                    "mode": "recheck: every listed file's sha256 and size recomputed from the "
                                            "shipped bytes and found equal to the record; the scrub re-checked"}}
    with open(prov_path, "w") as fh:
        json.dump(prov, fh, indent=1)
        fh.write("\n")
    assert not ABS_RX.search(open(prov_path).read()), "abs path in PROVENANCE"
    print(f"PROVENANCE.json re-emitted: {n} files recomputed, scrub re-checked on {chk['n_banks']} banks "
          f"(all clean {chk['ok']}); producer {MY_RELPATH} sha256 {sha(ME)}; "
          f"scrub script {SCRUB_RELPATH} sha256 {scrub['script_sha256']}")
    print("PROVENANCE.json sha256", sha(prov_path), "(re-pin parity_provenance in lanes/_pins.py from the bytes)")


def main():
    global SRC_INV, PKG, OUT, BANKS, DSETS, GATE_SRC, KEEP_RECORD_BYTES, RECORD_ROOTS
    args = sys.argv[1:]
    if not args or args[0] not in ("vendor", "recheck"):
        sys.exit(__doc__)
    if args[0] == "recheck":
        if len(args) != 2:
            sys.exit("usage: make_parity_pins.py recheck PKG_ROOT")
        recheck(os.path.abspath(args[1]))
        return
    rest = args[1:]
    roots = []
    while "--record-root" in rest:
        i = rest.index("--record-root")
        roots.append(rest[i + 1])
        del rest[i:i + 2]
    KEEP_RECORD_BYTES = "--keep-record-bytes" in rest
    rest = [a for a in rest if a != "--keep-record-bytes"]
    if len(rest) != 2 or not roots:
        sys.exit("usage: make_parity_pins.py vendor SRC_INVENTORY PKG_ROOT --record-root R [...] [--keep-record-bytes]")
    SRC_INV, PKG = os.path.abspath(rest[0]), os.path.abspath(rest[1])
    RECORD_ROOTS = sorted((r if r.endswith("/") else r + "/" for r in roots), key=len, reverse=True)
    OUT = os.path.join(PKG, "pins", "parity")
    BANKS = os.path.join(OUT, "banks")
    DSETS = os.path.join(OUT, "datasets")
    GATE_SRC = os.path.join(PKG, "phyloexact", "parity.py")
    vendor()


if __name__ == "__main__":
    main()
