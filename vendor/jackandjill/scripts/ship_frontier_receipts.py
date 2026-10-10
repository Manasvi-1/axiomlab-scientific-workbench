#!/usr/bin/env python3
"""Ship the frontier measurement receipts (scripts/k3st_measure.py,
scripts/jc_cpu_measure.py and scripts/frontier_pilots.py output) under
pins/frontier_measure/ so the package carries the records its documents
quote.

The same rewrite rule as scripts/ship_r2_receipts.py, whose functions this
script imports (reduce_launch, rooted_in_text): every absolute path under
the producing package root is rewritten to a bundle-relative path; the
producer block's repository toplevel and launch line are reduced to
record-relative content (EVERY absolute token of the launch line, the
'--key=/abs/path' form included); a producer host name, if a receipt
carries one, is removed; a receipt whose producer block says the tree was
dirty is REFUSED (a shipped receipt names a committed, clean package
state); nothing else in a receipt changes.  After the rewrite no string
may start with '/' and no rooted path fragment may appear anywhere in the
receipt's TEXT (both asserted).  A PROVENANCE.json beside them records the
producer block of each receipt, the rewrite rule, and the sha256 before and
after.  The shipped receipts are single-file pins: after shipping,
regenerate their entries in phyloexact/lanes/_pins.py PIN_SHA256 from the
shipped bytes (this script prints them; never hand-typed).

--recheck re-emits PROVENANCE.json from the SHIPPED receipts alone: every
row's sha256_shipped is recomputed from the shipped bytes (a mismatch
refuses by name), the whole text of every shipped receipt is re-scanned
with the text rule and the scan recorded per receipt, the rows are carried
verbatim and the producer block binds THIS script (gate V36 binds it to
the shipped bytes and re-runs the same text scan).  Both modes record the
package head the ship step ran from (package_git_head, 40 hex) and its
dirty flag (package_git_dirty), exactly as scripts/ship_r2_receipts.py
does, with the head's TREE sha beside it (package_git_tree): a shipped
record names a committed CLEAN package state, and gate V36 FAILS a record
whose producer block lacks the head, whose head does not resolve in the
delivered history to a commit of the recorded tree, or which names a dirty
tree (never a pass on absence or on form).

    python3 scripts/ship_frontier_receipts.py --receipts <dir with K3ST_MEASURE_*.json / JC_CPU_MEASURE*.json / FRONTIER_PILOTS*.json>
    python3 scripts/ship_frontier_receipts.py --recheck
"""
import argparse, hashlib, json, os, sys
from datetime import datetime, timezone

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.dirname(HERE)
sys.path.insert(0, PKG)
sys.path.insert(0, HERE)
import phyloexact  # noqa: E402,F401  FIRST: the pin finder is installed before any scripts/ helper is imported (a stale helper .pyc is never honoured)
from ship_r2_receipts import reduce_launch, rooted_in_text, producer_block   # noqa: E402  (the one rule, imported)
RULE = ("absolute paths under the producing package root rewritten to bundle-relative paths; the producer's "
        "repository toplevel and launch line reduced to record-relative content (every absolute token, the "
        "key=value form included); a producer host name removed; a dirty-tree receipt refused; every other "
        "byte of the receipt unchanged; no rooted path string and no rooted path fragment in the receipt text "
        "survives (scripts/ship_r2_receipts.py's reduce_launch and rooted_in_text)")
DEST = os.path.join(PKG, "pins", "frontier_measure")
PIN_KEYS = (("k3st_measure", "K3ST_MEASURE_n6.json"),
            ("jc_cpu_measure", "JC_CPU_MEASURE.json"),
            ("frontier_pilots", "FRONTIER_PILOTS.json"),
            ("frontier_measure_provenance", "PROVENANCE.json"))


def sha(b):
    return hashlib.sha256(b).hexdigest()


def relativize(obj, roots, log):
    if isinstance(obj, dict):
        return {k: relativize(v, roots, log) for k, v in obj.items()}
    if isinstance(obj, list):
        return [relativize(v, roots, log) for v in obj]
    if isinstance(obj, str) and " " not in obj:      # single path tokens only; the launch line has its own rule
        for root in roots:
            if obj.startswith(root + os.sep):
                rel = os.path.relpath(obj, root).replace(os.sep, "/")
                if rel.split("/")[0] in ("pins", "phyloexact", "examples", "scripts"):
                    log.add(rel)
                    return rel
    return obj


def _rooted_strings(obj, out=None):
    out = [] if out is None else out
    if isinstance(obj, dict):
        for v in obj.values():
            _rooted_strings(v, out)
    elif isinstance(obj, list):
        for v in obj:
            _rooted_strings(v, out)
    elif isinstance(obj, str) and obj.startswith("/"):
        out.append(obj)
    return out


def _producer_block():
    """The ship step's producer block: this script and its sha, the package
    head the ship step ran from with its tree sha and its dirty flag (the
    ONE form scripts/ship_r2_receipts.py.producer_block records; gate V36
    holds the head to resolve with that tree and requires a clean tree)."""
    return producer_block(__file__)


def _print_pins():
    for key, name in PIN_KEYS:
        fp = os.path.join(DEST, name)
        if os.path.exists(fp):
            h = sha(open(fp, "rb").read())
            print(f'    "{key}": ("{h[:40]}"\n{" " * (len(key) + 7)}"{h[40:]}"),')


def recheck():
    """Re-emit PROVENANCE.json from the shipped receipts (see the module docstring)."""
    prov_path = os.path.join(DEST, "PROVENANCE.json")
    prev_raw = open(prov_path, "rb").read()
    prev = json.loads(prev_raw)
    rows, scans = [], {}
    for r in prev.get("receipts", []):
        fp = os.path.join(DEST, str(r.get("name")))
        if not os.path.exists(fp):
            sys.exit(f"{r.get('name')}: named in PROVENANCE.json but not shipped; refusing to re-emit")
        raw = open(fp, "rb").read()
        if sha(raw) != r.get("sha256_shipped"):
            sys.exit(f"{r['name']}: shipped bytes {sha(raw)[:16]} != the row's sha256_shipped "
                     f"{str(r.get('sha256_shipped'))[:16]}; this mode never re-pins an edited receipt")
        frag = rooted_in_text(raw.decode("utf-8"))
        rooted = _rooted_strings(json.loads(raw))
        if frag or rooted:
            sys.exit(f"{r['name']}: {len(frag)} rooted fragment(s) / {len(rooted)} rooted string(s) in the shipped "
                     f"receipt, e.g. {(frag or rooted)[0][:80]!r}; refusing to re-emit")
        scans[r["name"]] = {"sha256_shipped": sha(raw), "rooted_fragments_in_text": 0, "rooted_strings": 0}
        rows.append(r)
    prov = {"producer": _producer_block(),
            "rewrite_rule": RULE,
            "receipts": rows,
            "recheck": {"from_provenance_sha256": sha(prev_raw), "text_scan": scans,
                        "note": "rows carried verbatim from the previous PROVENANCE.json (its sha256 recorded); "
                                "every shipped receipt's bytes re-hashed against its row and its whole text "
                                "re-scanned with the text rule (rooted_in_text) and the string rule -- the counts "
                                "recorded per receipt are the scan's, not typed"}}
    with open(prov_path, "w") as f:
        json.dump(prov, f, indent=1)
    print(f"PROVENANCE.json re-emitted: {len(rows)} rows carried, text scan clean on every shipped receipt")
    _print_pins()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--receipts", default=None)
    ap.add_argument("--recheck", action="store_true")
    a = ap.parse_args()
    if a.recheck:
        recheck()
        return
    if not a.receipts:
        sys.exit("pass --receipts <dir> (ship) or --recheck (re-emit PROVENANCE.json from the shipped receipts)")
    os.makedirs(DEST, exist_ok=True)
    names = sorted(f for f in os.listdir(a.receipts)
                   if (f.startswith("K3ST_MEASURE_") or f.startswith("JC_CPU_MEASURE") or f.startswith("FRONTIER_PILOTS"))
                   and f.endswith(".json"))
    if not names:
        sys.exit("no K3ST_MEASURE_*.json / JC_CPU_MEASURE*.json / FRONTIER_PILOTS*.json in " + a.receipts)
    prov = {"producer": _producer_block(),
            "rewrite_rule": RULE,
            "receipts": []}
    for name in names:
        raw = open(os.path.join(a.receipts, name), "rb").read()
        d = json.loads(raw)
        pr = d.get("producer", {})
        if pr.get("package_git_dirty") is not False:
            sys.exit(f"{name}: producer.package_git_dirty is {pr.get('package_git_dirty')!r}; a shipped receipt "
                     f"names a committed, CLEAN package state; refusing to ship")
        roots = []
        top = pr.get("package_git_toplevel")
        rel = pr.get("package_relpath_in_repo")
        if top and rel:
            roots.append(os.path.join(top, rel))

        def find_root(o):
            if isinstance(o, dict):
                for v in o.values():
                    r = find_root(v)
                    if r: return r
            elif isinstance(o, list):
                for v in o:
                    r = find_root(v)
                    if r: return r
            elif isinstance(o, str) and "/pins/" in o:
                return o[:o.index("/pins/")]
            return None
        r0 = find_root(d)
        if r0 and r0 not in roots:
            roots.append(r0)
        log = set()
        d2 = relativize(d, roots, log)
        p2 = d2.get("producer", {})
        if "package_git_toplevel" in p2:
            p2["package_git_toplevel"] = "<repository toplevel on the producing host>"
            log.add("producer.package_git_toplevel")
        if isinstance(p2.get("launch"), str):
            p2["launch"] = reduce_launch(p2["launch"])
            log.add("producer.launch (absolute tokens -> basenames, the key=value form included)")
        if "host" in p2:
            del p2["host"]
            log.add("producer.host (removed)")
        d2["producer"] = p2
        rooted = _rooted_strings(d2)
        if rooted:
            sys.exit(f"{name}: {len(rooted)} rooted path string(s) survive the rewrite, e.g. "
                     f"{rooted[0][:80]!r}; refusing to ship")
        out = json.dumps(d2, indent=1, sort_keys=False, default=str).encode("utf-8")
        frag = rooted_in_text(out.decode("utf-8"))
        if frag:
            sys.exit(f"{name}: {len(frag)} rooted path fragment(s) survive in the receipt text, e.g. "
                     f"{frag[0][:80]!r}; refusing to ship")
        open(os.path.join(DEST, name), "wb").write(out)
        prov["receipts"].append({"name": name, "sha256_shipped": sha(out), "sha256_received": sha(raw),
                                 "producer": d2.get("producer", {}), "paths_rewritten": sorted(log)})
        print(f"{name}: received {sha(raw)[:16]} -> shipped {sha(out)[:16]} ({len(log)} path forms rewritten)")
    with open(os.path.join(DEST, "PROVENANCE.json"), "w") as f:
        json.dump(prov, f, indent=1)
    print("PROVENANCE.json written")
    _print_pins()


if __name__ == "__main__":
    main()
