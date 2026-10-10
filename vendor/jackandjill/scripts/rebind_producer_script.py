#!/usr/bin/env python3
"""Re-bind a shipped RECEIPT's producer script sha after a change to the
measurement script that stays INSIDE named top-level functions (the
git-identity helpers), the measurement code untouched.

Gate V36 binds every shipped receipt (validate.V36_RECEIPT_RECORDS) to the
CURRENT bytes of the script the verifier names for it: producer.script_sha256
must be the sha256 of scripts/<name> as shipped.  When such a script's git
helpers are re-routed (never its measurement code), the receipts it produced
would otherwise have to be re-measured.  This tool records the change instead,
by object and from the delivered history, in a `script_rebind` block beside
the producer block's script_sha256:

    producer.script_sha256      := sha256(current scripts/<name>)
    producer.script_rebind = {
        "from": sha256(the script's blob at producer.package_git_head),   # the PRODUCING bytes, read from git
        "to":   sha256(current scripts/<name>),
        "unchanged_outside": [<function names>],                      # the ONLY top-level functions that changed
        "why":  <text> }

and refuses to write it unless the historical blob and the current file are
the SAME module outside those functions (AST comparison: the identical law
gate V36 re-checks on every run, validate._script_rebind_excised_equal).
Every sha is computed here (git cat-file through validate._git_isolated;
hashlib) -- nothing is typed.  The receipts are single-file pins: their
PIN_SHA256 entries are regenerated from the re-bound bytes (printed), and the
family's PROVENANCE record is then re-emitted by scripts/ship_r2_receipts.py
--recheck (its rows copy each receipt's producer block).

    python3 scripts/rebind_producer_script.py --script scripts/r2_measure.py \\
        --functions _git git_info --why "<text>" --receipts r2_measure_5min r2_measure_1min
    python3 scripts/rebind_producer_script.py --check      # every shipped rebind block re-verified, nothing written
"""
import argparse, hashlib, json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.dirname(HERE)
sys.path.insert(0, PKG)
import importlib                                                     # noqa: E402
import phyloexact                                                    # noqa: E402,F401  (the pin finder governs scripts/)
V = importlib.import_module("phyloexact.validate")                   # the module (px.validate is the suite's entry function)
from phyloexact.lanes._pins import PIN_RELPATH                       # noqa: E402


def sha(b):
    return hashlib.sha256(b).hexdigest()


def blob_at(head, relpath):
    rc, prefix, _e = V._git_isolated(["rev-parse", "--show-prefix"], cwd=PKG)
    if rc != 0:
        sys.exit("not inside a git checkout: the producing head's blob cannot be read")
    rc, data, err = V._git_isolated(["cat-file", "blob", f"{head}:{prefix.strip()}{relpath}"], cwd=PKG, text=False)
    if rc != 0:
        sys.exit(f"git cannot serve {relpath} at {head[:12]}: {err.decode(errors='replace')[:200] if isinstance(err, bytes) else err}")
    return data


def rebind(key, script_rel, functions, why, write):
    path = os.path.join(PKG, PIN_RELPATH[key])
    raw = open(path, "rb").read()
    rec = json.loads(raw)
    pr = rec["producer"]
    if pr.get("script") != script_rel:
        sys.exit(f"{key}: producer.script is {pr.get('script')!r}, not {script_rel}")
    head = pr["package_git_head"]
    old_blob = blob_at(head, script_rel)
    cur = open(os.path.join(PKG, script_rel), "rb").read()
    eq = V._script_rebind_excised_equal(old_blob.decode("utf-8"), cur.decode("utf-8"), functions)
    if not eq:
        sys.exit(f"{key}: REFUSED -- {script_rel} at {head[:12]} and the current file differ OUTSIDE {functions} (or do not parse)")
    prev = pr.get("script_rebind")
    block = {"from": (prev or {}).get("from") or sha(old_blob), "to": sha(cur), "unchanged_outside": list(functions), "why": why}
    if block["from"] != sha(old_blob):
        sys.exit(f"{key}: an existing script_rebind.from does not match the producing head's blob")
    changed = pr.get("script_sha256") != block["to"] or prev != block
    pr["script_sha256"] = block["to"]
    pr["script_rebind"] = block
    out = (json.dumps(rec, indent=1) + "\n").encode("utf-8")
    if json.loads(out) != rec:
        sys.exit(f"{key}: round trip failed")
    if write and changed:
        open(path, "wb").write(out)
        # the family PROVENANCE row for this receipt carries the re-bound bytes'
        # sha and the re-bound producer block (gate V36 holds the row's shipped
        # sha to the bytes beside it and its producer block to the receipt's own);
        # the record itself is then re-emitted by scripts/ship_r2_receipts.py
        # --recheck from a committed clean tree
        prov_path = os.path.join(os.path.dirname(path), "PROVENANCE.json")
        prov = json.load(open(prov_path))
        rows = [r for r in prov.get("receipts", []) if r.get("name") == os.path.basename(path)]
        if len(rows) != 1:
            sys.exit(f"{key}: {len(rows)} PROVENANCE rows name {os.path.basename(path)} (expected exactly 1)")
        row = rows[0]
        row["script_rebind"] = {"sha256_shipped_before": row.get("sha256_shipped"), "why": why}
        row["sha256_shipped"] = sha(out)
        row["producer"] = rec["producer"]
        open(prov_path, "w").write(json.dumps(prov, indent=1))
        print(f"    PROVENANCE row {row['name']}: sha256_shipped -> {row['sha256_shipped'][:16]} (re-emit the record with ship_r2_receipts.py --recheck)")
    print(f"{key}: producing head {head[:12]}  from {block['from'][:16]}  to {block['to'][:16]}  "
          f"same-module-outside{functions}={eq}  {'WRITTEN' if (write and changed) else ('unchanged' if not changed else 'DRY-RUN')}")
    h = sha(out if (write and changed) else raw)
    print(f'    "{key}": ("{h[:40]}"\n{" " * (len(key) + 9)}"{h[40:]}"),')


FIXTURE_RECORDS = ("cert_0_1_0_provenance", "cert_0_2_0_provenance")


def update_successors(key, why, write):
    """A certificate-fixture record that names this receipt as a fixture's
    SHIPPED SUCCESSOR (source.shipped_successor.pin_key == key) carries the
    receipt's sha: re-bound bytes change it, so the block is updated (the
    previous sha recorded under successor_rebind) -- gate V36 holds
    shipped_successor.receipt_sha256 to the shipped receipt's bytes.  The
    fixture record is then re-pinned by scripts/scrub_cert_fixture_paths.py
    (idempotent) from a clean tree."""
    rb_bytes = open(os.path.join(PKG, PIN_RELPATH[key]), "rb").read()
    new_sha = sha(rb_bytes)
    # the reason quoted WHOLE from the receipt's own script_rebind block (never sliced: a [:160] slice once shipped a
    # sentence cut mid-word), the CLI's --why only when the receipt carries none
    rec_why = ((json.loads(rb_bytes).get("producer") or {}).get("script_rebind") or {}).get("why") or why
    for fr in FIXTURE_RECORDS:
        fpath = os.path.join(PKG, PIN_RELPATH[fr])
        d = json.load(open(fpath)); touched = False
        for row in (d.get("engine_bound_fixtures") or []):
            suc = (row.get("source") or {}).get("shipped_successor") if isinstance(row.get("source"), dict) else None
            if not (isinstance(suc, dict) and suc.get("pin_key") == key):
                continue
            want_block = {"from_receipt_sha256": (suc.get("successor_rebind") or {}).get("from_receipt_sha256") or suc.get("receipt_sha256"),
                          "why": "the shipped successor receipt's producer script sha was re-bound "
                                 "(scripts/rebind_producer_script.py: " + str(rec_why) + "); its bytes changed, "
                                 "its values and producer head did not; the previous sha recorded"}
            if suc.get("receipt_sha256") != new_sha or suc.get("successor_rebind") != want_block:
                suc["successor_rebind"] = want_block
                suc["receipt_sha256"] = new_sha
                touched = True
                print(f"    fixture record {fr}: {row.get('file')} shipped_successor.receipt_sha256 -> {new_sha[:16]}"
                      f"{'' if write else ' (DRY-RUN)'} (re-pin it with scripts/scrub_cert_fixture_paths.py)")
        if touched and write:
            open(fpath, "wb").write((json.dumps(d, indent=1) + "\n").encode("utf-8"))


def check():
    ok = True
    for key in V.V36_RECEIPT_RECORDS:
        rec = json.load(open(os.path.join(PKG, PIN_RELPATH[key])))
        okb, info = V._v36_script_rebind_binding(key, rec)
        if info is None:
            continue
        print(f"{key}: script_rebind {'OK' if okb else ('UNDECIDED' if okb is None else 'FAIL')} {json.dumps(info)[:300]}")
        ok = ok and okb is not False
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--script", help="bundle-relative path of the measurement script (e.g. scripts/r2_measure.py)")
    ap.add_argument("--functions", nargs="+", help="the top-level functions the change stayed inside")
    ap.add_argument("--why", help="one sentence naming the change")
    ap.add_argument("--receipts", nargs="+", help="pin keys of the receipts to re-bind")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--check", action="store_true", help="re-verify every shipped script_rebind block; write nothing")
    ap.add_argument("--resync-successors", nargs="+", metavar="RECEIPT",
                    help="rewrite the fixture records' shipped_successor blocks for these receipts from the receipts' own "
                         "script_rebind.why (quoted whole) and current shas; the receipts are not touched")
    a = ap.parse_args()
    if a.check:
        sys.exit(check())
    if a.resync_successors:
        for key in a.resync_successors:
            update_successors(key, "", write=not a.dry_run)
        sys.exit(0)
    if not (a.script and a.functions and a.why and a.receipts):
        ap.error("--script, --functions, --why and --receipts are required (or --check)")
    if set(a.functions) != set(V.SCRIPT_REBIND_EXEMPT):
        # the exempt set is the VERIFIER's constant (validate.SCRIPT_REBIND_EXEMPT: the two git-identity helpers);
        # gate V36 refuses by name a record naming anything else, so this script never writes one
        ap.error(f"--functions must be exactly the verifier's constant exempt set {sorted(V.SCRIPT_REBIND_EXEMPT)}; "
                 f"got {sorted(set(a.functions))} (a change outside those helpers is a re-measurement, not a rebind)")
    for key in a.receipts:
        rebind(key, a.script, a.functions, a.why, write=not a.dry_run)
        update_successors(key, a.why, write=not a.dry_run)


if __name__ == "__main__":
    main()
