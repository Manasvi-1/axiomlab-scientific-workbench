#!/usr/bin/env python3
"""Ship the verifier's COVERAGE MATRIX under pins/verifier_coverage/: the
check rows of phyloexact/verify.py enumerated from the source by AST and
classified at their emit sites (phyloexact.coverage), the planted-defect
registry and its fixtures serialised against that enumeration
(phyloexact.plants), and the VALUE rows declared unreachable by name --
with a producer block (this script and its sha, the package head the ship
step ran from WITH ITS TREE sha and its dirty flag, through the ONE
producer helper scripts/_producer.git_info; never a host, a branch or a
path).  Gate V37 reads the matrix through the pin layer, holds the live
enumeration and registry to it (any drift fails by name), runs every
plant and its positive twin and holds every VALUE row to a plant; its
producer block is held under gate V36's ONE head law like every other
shipped record (V36_PRODUCER_RECORDS: the script bound by name and sha,
the head resolved in the delivered history with exactly the recorded
tree and the ship script's blob at that tree, a clean tree; the tarball
path a named skip).  Ship from a COMMITTED clean tree: the recorded head
must carry this script's own bytes.

The matrix is a single-file pin: regenerate its PIN_SHA256 entry in
phyloexact/lanes/_pins.py from the shipped bytes (printed here; never
hand-typed).  The record's text is held clean under the package's ONE
text rule (phyloexact.textscan) before it is written.

    python3 scripts/ship_coverage_matrix.py
    python3 scripts/ship_coverage_matrix.py --recheck
"""
import argparse, hashlib, json, os, sys
from datetime import datetime, timezone

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.dirname(HERE)
sys.path.insert(0, PKG)
sys.path.insert(0, HERE)
# the package FIRST: importing it installs the pin layer's finder, which
# governs the bundle's scripts/ tree -- so the producer helper below is
# executed from its SOURCE bytes under the bytecode law (never a stale
# scripts/__pycache__/_producer*.pyc the standard loader would honour)
from phyloexact import coverage                                      # noqa: E402
from phyloexact.lanes._pins import PIN_RELPATH                       # noqa: E402
from phyloexact.textscan import record_text_scan, record_text_clean  # noqa: E402  (the ONE text rule)
from _producer import git_info                                       # noqa: E402  (the ONE producer helper, through the finder)

DEST = os.path.join(PKG, "pins", "verifier_coverage")
NAME = "COVERAGE_MATRIX.json"
PIN_KEY = coverage.MATRIX_PIN


def sha(b):
    return hashlib.sha256(b).hexdigest()


def _producer_block():
    g = git_info()
    if not g.get("package_git_head") or not g.get("package_git_tree"):
        sys.exit("refusing: no git head / tree to record (ship from a checkout of the delivered history)")
    if g.get("package_git_dirty") is not False:
        # True (dirty) AND 'undecidable' both refuse: a record's package_git_dirty is False only when the helper DECIDED
        # it by object (the delivered files' tree sha == HEAD's committed subtree), never by default
        sys.exit("refusing: the package tree is dirty or its dirty flag is undecidable (ship from a committed clean tree of the "
                 "package's own history: " + "; ".join(g.get("package_git_status", [])[:5]) + ")")
    return {"script": os.path.relpath(os.path.abspath(__file__), PKG),
            "script_sha256": sha(open(__file__, "rb").read()),
            "package_git_head": g["package_git_head"],
            "package_git_tree": g["package_git_tree"],
            "package_git_dirty": g["package_git_dirty"],          # decided False by object above (never hard-coded)
            "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")}


def _write(body, extra=None):
    rec = {"record": "the verifier's coverage matrix: every check row phyloexact/verify.py can emit, enumerated from the "
                     "source by AST and classified at its emit site (VALUE / NOT-VALUE with a reason); the planted-defect "
                     "registry (phyloexact.plants) and its fixtures serialised against that enumeration; the VALUE rows "
                     "declared unreachable by name; gate V37 holds the live enumeration and registry to this record and "
                     "runs every plant with its positive twin",
           **body, "producer": _producer_block()}
    if extra:
        rec.update(extra)
    text = json.dumps(rec, indent=1) + "\n"
    if not record_text_clean(record_text_scan(text)):
        sys.exit("refusing: the matrix's own text is not clean under the package's text rule")
    os.makedirs(DEST, exist_ok=True)
    with open(os.path.join(DEST, NAME), "w") as f:
        f.write(text)
    h = sha(text.encode("utf-8"))
    c = body["enumeration"]["counts"]
    print(f"{NAME} written: rows {c['rows']} (VALUE {c['VALUE']}, NOT-VALUE {c['NOT-VALUE']}, UNCLASSIFIED "
          f"{c['UNCLASSIFIED']}), sites {c['sites']}, plants {len(body['plants'])}, fixtures {len(body['fixtures'])}, "
          f"unreachable {len(body['value_rows_without_plant'])}")
    print(f'    "{PIN_KEY}": ("{h[:40]}"\n{" " * (len(PIN_KEY) + 7)}"{h[40:]}"),')
    return h


def ship():
    body = coverage.matrix_body()
    if body["enumeration"]["counts"]["UNCLASSIFIED"]:
        sys.exit("refusing: the enumeration carries UNCLASSIFIED rows; classify them at their emit sites first")
    _write(body)


def recheck():
    prev_path = os.path.join(DEST, NAME)
    prev_raw = open(prev_path, "rb").read()
    prev = json.loads(prev_raw)
    body = coverage.matrix_body()
    drift = coverage.matrix_drift(prev, body)
    if drift:
        sys.exit("refusing to re-emit: the shipped matrix differs from the live enumeration / registry: " + "; ".join(drift[:5]))
    _write(body, {"recheck": {"from_record_sha256": sha(prev_raw),
                              "note": "the enumeration and the registry re-derived from the source and equal to the previous "
                                      "record's (its sha256 recorded); a fresh producer block"}})


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--recheck", action="store_true")
    a = ap.parse_args()
    recheck() if a.recheck else ship()
