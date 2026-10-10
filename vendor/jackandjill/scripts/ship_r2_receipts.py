#!/usr/bin/env python3
"""Ship the R2 measurement receipts (scripts/r2_measure.py output, and the
long-run assembly receipt of scripts/ship_long_run_assembly.py) under
pins/r2_measure/ -- and, with `--prefix JCR_R2_MEASURE_`, the JC+R
enclosure receipts (scripts/jcr_r2_measure.py output) under
pins/jcr_r2_measure/ -- so the package carries the records its GUIDE
quotes.  A receipt whose producer block records a dirty tree (or no
dirty flag at all) is refused by name: a shipped record names a
committed, clean package state.  A family's PROVENANCE.json is rewritten
on every ship; rows of receipts shipped earlier and not re-shipped in the
run are carried forward verbatim and the carry is recorded.

Every embedded certificate's recorded absolute paths (engine, rigor
document, calibration file) are rewritten to bundle-relative paths
('pins/...'), which px.verify_certificate re-anchors through the pin layer;
the producer block's repository toplevel and launch line are reduced to
their record-relative content (every absolute-path token of the launch
line, the '--key=/abs/path' form included) and a producer host name, if a
receipt carries one, is removed; nothing else in a receipt changes.  After
the rewrite no string in a shipped receipt may start with '/' and no
rooted path fragment may appear anywhere in the receipt's TEXT (both
asserted).  A
PROVENANCE.json beside them records the producer block of each receipt,
the rewrite rule, and the sha256 of the receipt before and after the
rewrite.  A row carried forward (a receipt of the family shipped earlier
and not re-shipped in the run) is not carried blind: the shipped bytes are
re-hashed against the row and the whole receipt text re-scanned with the
same text rule, and the scan is recorded per carried receipt
(carried_forward.text_scan) -- so the rule the record states holds for
every row it lists.  The shipped receipts are single-file pins: after
shipping, regenerate their entries in phyloexact/lanes/_pins.py PIN_SHA256
from the shipped bytes (this script prints them).

    python3 scripts/ship_r2_receipts.py --receipts <dir with R2_MEASURE_*.json>
    python3 scripts/ship_r2_receipts.py --receipts <dir> --prefix JCR_R2_MEASURE_
    python3 scripts/ship_r2_receipts.py --recheck [--prefix ...]   # re-emit PROVENANCE.json from the shipped receipts

--recheck re-emits a family's PROVENANCE.json from the SHIPPED receipts
alone: every row is carried (its received / shipped shas verbatim, the
shipped sha re-hashed against the bytes -- a mismatch refuses by name),
every shipped receipt's whole text re-scanned with the text rule and the
scan recorded per receipt, and the producer block binds THIS script (gate
V36 binds it to the shipped bytes and re-runs the same scan).
"""
import argparse, hashlib, json, os, sys
from datetime import datetime, timezone

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.dirname(HERE)
sys.path.insert(0, PKG)
if HERE not in sys.path:
    sys.path.insert(1, HERE)          # scripts/_producer.py: the ONE isolated git reader
from phyloexact.textscan import record_text_scan, record_text_findings, record_text_clean   # noqa: E402  (the ONE text rule)
# receipt-name prefix -> (destination under pins/, the pin keys of the shipped files)
FAMILIES = {
    "R2_MEASURE_": ("r2_measure", (("r2_measure_5min", "R2_MEASURE_5min_x32.json"),
                                   ("r2_measure_1min", "R2_MEASURE_1min_x8.json"),
                                   # the long-run assembly receipt (scripts/ship_long_run_assembly.py)
                                   ("r2_measure_long_12site", "R2_MEASURE_long_assembly_12site.json"),
                                   ("r2_measure_long_trnaq", "R2_MEASURE_long_assembly_trnaq.json"),
                                   ("r2_measure_provenance", "PROVENANCE.json"))),
    "JCR_R2_MEASURE_": ("jcr_r2_measure", (("jcr_r2_measure_ladder", "JCR_R2_MEASURE_ladder.json"),
                                           ("jcr_r2_measure_provenance", "PROVENANCE.json"))),
}


def sha(b):
    return hashlib.sha256(b).hexdigest()


def _git_head(path):
    """The 40-hex HEAD of the repository containing the package, or None when
    the package is not inside one (a tarball install); never a guess.  Read
    through the ONE isolated git invocation (scripts/_producer.py ->
    phyloexact.validate._git_isolated: plumbing under a scratch HOME with
    every program-valued configuration key neutralised)."""
    from _producer import git_head
    return git_head()


def _git_tree(path):
    """The 40-hex TREE sha of HEAD of the repository containing the package
    (git rev-parse HEAD^{tree}), or None outside a repository.  Recorded
    beside the head: the tree is invariant under a history rewrite that
    touches commit messages, so a record names the package state it ran
    from even after one (gate V36 holds the recorded head to RESOLVE in the
    delivered history with exactly this tree; scripts/
    rebind_producer_heads.py re-binds a head a rewrite has orphaned to the
    commit of the same tree)."""
    from _producer import git_tree
    return git_tree()


def _git_dirty(path):
    """True when the package tree carries uncommitted changes at ship time
    (decided by object: the delivered files' tree sha against HEAD's
    committed subtree, never `git status`), False when clean, None outside
    a repository."""
    from _producer import git_dirty
    return git_dirty()


def relativize(obj, roots, log):
    """Rewrite absolute path strings under any of `roots` to bundle-relative."""
    if isinstance(obj, dict):
        return {k: relativize(v, roots, log) for k, v in obj.items()}
    if isinstance(obj, list):
        return [relativize(v, roots, log) for v in obj]
    if isinstance(obj, str):
        for root in roots:
            if obj.startswith(root + os.sep):
                rel = os.path.relpath(obj, root).replace(os.sep, "/")
                if rel.split("/")[0] in ("pins", "phyloexact"):
                    log.add(rel)
                    return rel
    return obj


def rooted_in_text(text):
    """Every path-shaped fragment the package's ONE text rule finds in a
    receipt's TEXT (phyloexact.textscan.record_text_scan on the raw text and
    on every decoded string of the parsed record, every class flattened: a
    rooted fragment anywhere in a string -- a 'key=/abs/path' token, a
    JSON-escaped or '../'-chained host path included -- a rooted string or
    token, a run-tree citation behind any prefix, a dot- or home-relative
    path, a fleet root, a fleet host name).  This script carries no rule of
    its own; every ship script imports this name, and gate V36 holds it to
    the package function by identity."""
    return record_text_findings(record_text_scan(text))


def reduce_launch(launch):
    """The launch line with EVERY absolute-path token reduced to its
    basename -- a bare token '/abs/x.json' and the '=' form
    '--key=/abs/x.json' alike (the '=' form once shipped its host path
    past the whole-string assertion)."""
    out = []
    for tok in launch.split(" "):
        if tok.startswith("/"):
            out.append(os.path.basename(tok))
        elif "=" in tok and tok.split("=", 1)[1].startswith("/"):
            k, v = tok.split("=", 1)
            out.append(k + "=" + os.path.basename(v))
        else:
            out.append(tok)
    return " ".join(out)


def _rooted_strings(obj, out=None):
    """Every string in the document that starts with '/' (a host path)."""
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


def _print_pins(DEST, pin_keys):
    for key, name in pin_keys:
        fp = os.path.join(DEST, name)
        if os.path.exists(fp):
            h = sha(open(fp, "rb").read())
            print(f'    "{key}": ("{h[:40]}"\n{" " * (len(key) + 7)}"{h[40:]}"),')


def _scan_carried(DEST, rows):
    """{name: scan} for rows carried verbatim: the shipped bytes re-hashed against the row and
    the whole text re-scanned (rooted_in_text + the string rule); refuses by name on a mismatch."""
    scans = {}
    for r in rows:
        raw_c = open(os.path.join(DEST, r["name"]), "rb").read()
        if sha(raw_c) != r.get("sha256_shipped"):
            sys.exit(f"{r['name']}: carried row's sha256_shipped {str(r.get('sha256_shipped'))[:16]} != the "
                     f"shipped bytes {sha(raw_c)[:16]}; refusing to carry a row that does not describe its file")
        frag_c = rooted_in_text(raw_c.decode("utf-8"))
        rooted_c = _rooted_strings(json.loads(raw_c))
        if frag_c or rooted_c:
            sys.exit(f"{r['name']}: {len(frag_c)} rooted fragment(s) / {len(rooted_c)} rooted string(s) in the "
                     f"carried receipt's text, e.g. {(frag_c or rooted_c)[0][:80]!r}; refusing to carry it")
        scans[r["name"]] = {"sha256_shipped": sha(raw_c), "rooted_fragments_in_text": 0, "rooted_strings": 0}
    return scans


def producer_block(script_file):
    """The ship step's producer block for ``script_file``: the script and its
    sha, the package head the ship step ran from WITH its tree sha
    (_git_tree), the dirty flag and the stamp -- the ONE form every ship
    script records (gate V36 binds the script by name and sha, and holds the
    head to resolve in the delivered history with exactly the recorded
    tree, a clean tree required)."""
    if HERE not in sys.path:
        sys.path.insert(0, HERE)
    from _producer import git_info as _gi_pb
    gi = _gi_pb()                        # state-gated: head / tree only in the package's OWN history ('repo')
    if gi.get("package_git_state") != "repo" or gi.get("package_git_dirty") is not False:
        # a ship step records a committed, CLEAN state of the package's own delivered history: a foreign /
        # untracked / unreadable repository (dirty 'undecidable') or a dirty tree is refused by name here,
        # for EVERY ship script (this is the one form they all record)
        sys.exit(f"producer_block({os.path.relpath(os.path.abspath(script_file), PKG)}): refusing to ship -- the "
                 f"package's repository state is {gi.get('package_git_state')!r} and package_git_dirty is "
                 f"{gi.get('package_git_dirty')!r}; a shipped record names a committed CLEAN state of the package's "
                 f"own history ({'; '.join(gi.get('package_git_status') or [])})")
    return {"script": os.path.relpath(os.path.abspath(script_file), PKG),
            "script_sha256": sha(open(script_file, "rb").read()),
            "package_git_head": gi["package_git_head"],
            "package_git_tree": gi["package_git_tree"],
            "package_git_dirty": gi["package_git_dirty"],
            "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")}


def _producer_block():
    return producer_block(__file__)


RULE = ("absolute paths under the producing package root rewritten to bundle-relative "
        "'pins/...' or 'phyloexact/...' paths; the producer's repository toplevel and "
        "launch line reduced to record-relative content (every absolute token, the "
        "key=value form included); a producer host name removed; every other byte of "
        "the receipt unchanged; no rooted path string and no rooted path fragment in the "
        "receipt text survives -- asserted on every receipt shipped in the run, and on every "
        "row carried forward by re-scanning its shipped bytes (carried_forward.text_scan)")


def recheck(prefix):
    dest_name, pin_keys = FAMILIES[prefix]
    DEST = os.path.join(PKG, "pins", dest_name)
    prev_path = os.path.join(DEST, "PROVENANCE.json")
    prev_raw = open(prev_path, "rb").read()
    prev = json.loads(prev_raw)
    rows = [r for r in prev.get("receipts", []) if os.path.exists(os.path.join(DEST, str(r.get("name"))))]
    if len(rows) != len(prev.get("receipts", [])) or not rows:
        sys.exit("a row of the previous PROVENANCE.json names a receipt that is not shipped; refusing to re-emit")
    scans = _scan_carried(DEST, rows)
    prov = {"producer": _producer_block(), "rewrite_rule": RULE, "receipts": rows,
            "carried_forward": {"names": [r["name"] for r in rows], "from_provenance_sha256": sha(prev_raw),
                                "text_scan": scans,
                                "note": "every row carried verbatim from the previous PROVENANCE.json (its sha256 "
                                        "recorded) by --recheck: no receipt re-shipped; every shipped receipt's bytes "
                                        "re-hashed against its row and its whole text re-scanned with the same text "
                                        "rule (rooted_in_text) and the string rule -- the counts are the scan's, not typed"}}
    with open(prev_path, "w") as f:
        json.dump(prov, f, indent=1)
    print(f"PROVENANCE.json ({dest_name}) re-emitted: {len(rows)} rows carried, text scan clean on every shipped receipt")
    _print_pins(DEST, pin_keys)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--receipts", default=None)
    ap.add_argument("--prefix", default="R2_MEASURE_", choices=sorted(FAMILIES))
    ap.add_argument("--recheck", action="store_true")
    a = ap.parse_args()
    if a.recheck:
        recheck(a.prefix)
        return
    if not a.receipts:
        sys.exit("pass --receipts <dir> (ship) or --recheck (re-emit PROVENANCE.json from the shipped receipts)")
    dest_name, pin_keys = FAMILIES[a.prefix]
    DEST = os.path.join(PKG, "pins", dest_name)
    os.makedirs(DEST, exist_ok=True)
    names = sorted(f for f in os.listdir(a.receipts) if f.startswith(a.prefix) and f.endswith(".json"))
    if not names:
        sys.exit(f"no {a.prefix}*.json in " + a.receipts)
    # the producer block: the package head the ship step ran from, with its
    # tree sha (the script above is the one committed there; gate V36 binds
    # the recorded sha to the SHIPPED script, so an edited ship script
    # without a re-ship fails there, and holds the head to resolve with that tree)
    prov = {"producer": _producer_block(),
            "rewrite_rule": RULE,
            "receipts": []}
    for name in names:
        raw = open(os.path.join(a.receipts, name), "rb").read()
        d = json.loads(raw)
        roots = []
        pr = d.get("producer", {})
        if pr.get("package_git_dirty") is not False:
            sys.exit(f"{name}: producer.package_git_dirty is {pr.get('package_git_dirty')!r} "
                     f"(status {pr.get('package_git_status')}); a shipped receipt names a committed, "
                     f"CLEAN package state -- re-cut it from the committed tree; refusing to ship")
        top = pr.get("package_git_toplevel")     # the key r2_measure.py emits
        rel = pr.get("package_relpath_in_repo")
        if top and rel:
            roots.append(os.path.join(top, rel))
        # the package root the certificates were produced from is also recoverable
        # from any engine path: the segment before '/pins/'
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
        # used ONLY when the producer block carries no toplevel: the first
        # '/pins/' prefix anywhere in the document is a heuristic and must
        # never sit beside the producer-derived root (it can be a launch-line
        # fragment that would then mangle the launch record)
        if not roots:
            r0 = find_root(d)
            if r0:
                roots.append(r0)
        log = set()
        d2 = relativize(d, roots, log)
        # the producer block: the repository toplevel and the launch line carry
        # host paths by construction; keep their record-relative content only
        p2 = d2.get("producer", {})
        if "package_git_toplevel" in p2:
            p2["package_git_toplevel"] = "<repository toplevel on the producing host>"
            log.add("producer.package_git_toplevel")
        if isinstance(p2.get("launch"), str):
            script = os.path.basename(pr["launch"].split(" ")[0]) if pr.get("launch") else ""
            p2["launch"] = reduce_launch(p2["launch"])
            log.add("producer.launch (absolute tokens -> basenames, the key=value form included)")
            if not (script and p2["launch"].startswith(script + " ") or p2["launch"] == script):
                sys.exit(f"{name}: the launch line {p2['launch']!r} no longer starts with the "
                         f"producer script basename {script!r} (the budget record would be "
                         f"corrupted); refusing to ship")
        if "host" in p2:
            del p2["host"]                        # a producing-host name is not part of the record
            log.add("producer.host (removed)")
        d2["producer"] = p2
        rooted = _rooted_strings(d2)
        if rooted:
            sys.exit(f"{name}: {len(rooted)} rooted path string(s) survive the rewrite, e.g. "
                     f"{rooted[0][:80]!r}; refusing to ship")
        out = json.dumps(d2, indent=1, sort_keys=False).encode("utf-8")
        # the whole receipt TEXT: no rooted path fragment anywhere in it
        frag = rooted_in_text(out.decode("utf-8"))
        if frag:
            sys.exit(f"{name}: {len(frag)} rooted path fragment(s) survive in the receipt text, e.g. "
                     f"{frag[0][:80]!r}; refusing to ship")
        open(os.path.join(DEST, name), "wb").write(out)
        prov["receipts"].append({"name": name, "sha256_shipped": sha(out), "sha256_received": sha(raw),
                                 "producer": d2.get("producer", {}), "paths_rewritten": sorted(log)})
        print(f"{name}: received {sha(raw)[:16]} -> shipped {sha(out)[:16]} ({len(log)} path forms rewritten)")
    # a receipt already shipped under DEST and NOT re-shipped in this run keeps
    # its row: the previous PROVENANCE.json's rows for names outside this run
    # are carried forward verbatim (the record stays complete when one receipt
    # of the family ships later than the others), and the carry is recorded
    prev_path = os.path.join(DEST, "PROVENANCE.json")
    if os.path.exists(prev_path):
        prev_raw = open(prev_path, "rb").read()
        prev = json.loads(prev_raw)
        carried = [r for r in prev.get("receipts", []) if r.get("name") not in names
                   and os.path.exists(os.path.join(DEST, str(r.get("name"))))]
        if carried:
            scans = _scan_carried(DEST, carried)
            prov["receipts"] = carried + prov["receipts"]
            prov["carried_forward"] = {
                "names": [r["name"] for r in carried],
                "from_provenance_sha256": sha(prev_raw),
                "text_scan": scans,
                "note": "rows of receipts shipped earlier and not re-shipped in this run, carried verbatim "
                        "from the previous PROVENANCE.json (its sha256 recorded); their shipped bytes are unchanged "
                        "(re-hashed against the rows here) and their whole text was re-scanned in this run with the "
                        "same text rule (rooted_in_text) and the string rule -- the counts are the scan's, not typed"}
            print(f"PROVENANCE.json: {len(carried)} earlier row(s) carried forward: {', '.join(r['name'] for r in carried)}")
    with open(prev_path, "w") as f:
        json.dump(prov, f, indent=1)
    print("PROVENANCE.json written")
    # the pin-table entries for the shipped bytes (paste into lanes/_pins.py
    # PIN_SHA256; never hand-typed)
    _print_pins(DEST, pin_keys)


if __name__ == "__main__":
    main()
