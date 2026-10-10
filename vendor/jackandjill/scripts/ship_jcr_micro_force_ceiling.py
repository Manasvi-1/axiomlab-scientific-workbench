#!/usr/bin/env python3
"""Ship the forced exact JC+R micro engine's ceiling record under
pins/jcr_micro_force/JCR_MICRO_FORCE_CEILING.json -- the record the two
verifier constants JCR_MICRO_FORCE_LATTICE_MAX and JCR_MICRO_FORCE_N_MAX
are bound to (gate V32 holds the constants to the record and the admitted
corner cells to its cells; the pin table holds the bytes).

Input: the two script-emitted measurement receipts of the engine (the
ceiling cell, N = N_max at the ceiling lattice, and the corner cells
N = 1..N_max at the largest r the lattice cap admits), each a JSON file
whose fields were emitted by the measuring run (never typed).  The shipped
record carries EVERY recorded fact of those receipts -- the lattice cap,
the N ceiling, the process count, and per cell N, r, lattice_points,
wall_s, Z_sha256, Z_digits and the stamp -- with exactly one class of
field removed: the producing host's name -- and a producer block naming
this script with its sha and the package head the ship step ran from
(gate V36 binds the record to this script by NAME and sha and requires a
committed clean head).  Nothing else changes; the
sha256 of each source receipt as received is recorded beside the rows.
After the rewrite no string starts with '/' and no rooted path fragment
appears anywhere in the record's text (scripts/ship_r2_receipts.py's
rooted_in_text; both asserted).  The shipped record is a single-file pin:
regenerate its PIN_SHA256 entry in phyloexact/lanes/_pins.py from the
shipped bytes (this script prints it; never hand-typed).

--recheck re-scans the SHIPPED record: its bytes are re-hashed, its text
re-scanned with the text rule, the cells re-checked against the cap
arithmetic (lattice_points == (rN+1)^5 <= lattice_cap, N <= N_max), the
record re-emitted with a fresh producer block (this script, the head and
tree of the recheck; the previous record's sha recorded) and the pin
entry printed.

    python3 scripts/ship_jcr_micro_force_ceiling.py --ceiling <CEILING receipt> --corners <CORNERS receipt>
    python3 scripts/ship_jcr_micro_force_ceiling.py --recheck
"""
import argparse, hashlib, json, os, sys
from datetime import datetime, timezone

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.dirname(HERE)
sys.path.insert(0, PKG)
sys.path.insert(0, HERE)
import phyloexact  # noqa: E402,F401  FIRST: the pin finder is installed before any scripts/ helper is imported (a stale helper .pyc is never honoured)
from ship_r2_receipts import rooted_in_text, producer_block   # noqa: E402  (the one text rule, imported)
DEST = os.path.join(PKG, "pins", "jcr_micro_force")
NAME = "JCR_MICRO_FORCE_CEILING.json"
PIN_KEY = "jcr_micro_force_ceiling"
HOST_FIELDS = ("host",)
RULE = ("every recorded fact of the two measurement receipts carried (the lattice cap, the N ceiling, the "
        "process count, and per cell N, r, lattice_points, wall_s, Z_sha256, Z_digits, stamp); the producing "
        "host's name removed; nothing else changed; the sha256 of each source receipt as received recorded; "
        "no rooted path string and no rooted path fragment in the record's text survives "
        "(scripts/ship_r2_receipts.py's rooted_in_text)")
CELL_KEYS = ("N", "r", "lattice_points", "wall_s", "Z_sha256", "Z_digits", "stamp")


def sha(b):
    return hashlib.sha256(b).hexdigest()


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


def _print_pin(fp):
    h = sha(open(fp, "rb").read())
    print(f'    "{PIN_KEY}": ("{h[:40]}"\n{" " * (len(PIN_KEY) + 7)}"{h[40:]}"),')


def _check_cells(rec):
    """The cap arithmetic on the shipped rows (never typed): every cell's
    lattice_points == (rN+1)^5 <= lattice_cap, N <= N_max, and the ceiling
    cell is the N_max cell at the ceiling lattice."""
    cap, nmax = int(rec["lattice_cap"]), int(rec["N_max"])
    for c in rec["cells"]:
        N, r, lat = int(c["N"]), int(c["r"]), int(c["lattice_points"])
        if lat != (r * N + 1) ** 5 or lat > cap or N > nmax or N < 1:
            sys.exit(f"cell N={N} r={r}: lattice_points {lat} is not (rN+1)^5 inside the cap {cap} at N <= {nmax}")
        if ((r + 1) * N + 1) ** 5 <= cap:
            sys.exit(f"cell N={N} r={r}: not the largest r the cap admits at this N")
    ns = sorted(int(c["N"]) for c in rec["cells"])
    if ns != list(range(1, nmax + 1)):
        sys.exit(f"cells cover N = {ns}, not 1..{nmax}")
    ce = rec["ceiling_cell"]
    if int(ce["N"]) != nmax or int(ce["lattice_points"]) != (int(ce["r"]) * nmax + 1) ** 5:
        sys.exit("ceiling_cell is not the N_max cell at its lattice")


def ship(ceiling_path, corners_path):
    raw_c = open(ceiling_path, "rb").read()
    raw_k = open(corners_path, "rb").read()
    ceil, corn = json.loads(raw_c), json.loads(raw_k)
    for key in ("N", "r", "lattice_points", "ceiling", "wall_s", "procs", "Z_sha256", "Z_digits", "stamp"):
        if key not in ceil:
            sys.exit(f"ceiling receipt lacks {key}")
    for key in ("lattice_cap", "N_max", "procs", "cells", "start", "end"):
        if key not in corn:
            sys.exit(f"corners receipt lacks {key}")
    if int(ceil["ceiling"]) != int(corn["lattice_cap"]):
        sys.exit("the two receipts name different lattice caps")
    if int(ceil["procs"]) != int(corn["procs"]):
        sys.exit("the two receipts name different process counts")
    cells = []
    for c in corn["cells"]:
        row = {k: c[k] for k in CELL_KEYS}
        for k in c:
            if k not in CELL_KEYS and k not in HOST_FIELDS:
                row[k] = c[k]
        cells.append(row)
    rec = {
        "record": "the forced exact JC+R micro engine's ceiling: the cost recorded cell by cell at the ceiling "
                  "lattice (verify.JCR_MICRO_FORCE_LATTICE_MAX == lattice_cap) for N = 1..N_max "
                  "(verify.JCR_MICRO_FORCE_N_MAX == N_max); recompute=True forces the engine only inside these cells",
        "lattice_cap": int(corn["lattice_cap"]),
        "N_max": int(corn["N_max"]),
        "procs": int(corn["procs"]),
        "cells": cells,
        "corners_started": corn["start"],
        "corners_ended": corn["end"],
        "corners_wall_max_s": corn.get("wall_max_s"),
        "ceiling_cell": {k: ceil[k] for k in ("N", "r", "lattice_points", "wall_s", "procs", "Z_sha256", "Z_digits", "stamp")},
        "sources": {"ceiling_receipt_sha256_received": sha(raw_c), "corners_receipt_sha256_received": sha(raw_k)},
        "rewrite_rule": RULE,
        # the package head the ship step ran from, its tree sha and its dirty
        # flag (the ONE form every ship script records; gate V36 binds the
        # record to THIS script by name and sha and holds the head to resolve
        # in the delivered history with that tree, a clean tree required)
        "producer": producer_block(__file__),
    }
    _check_cells(rec)
    text = json.dumps(rec, indent=1)
    frag, rooted = rooted_in_text(text), _rooted_strings(rec)
    assert not frag and not rooted, (frag[:2], rooted[:2])
    for h in HOST_FIELDS:
        assert h not in text.split('"'), h
    os.makedirs(DEST, exist_ok=True)
    fp = os.path.join(DEST, NAME)
    with open(fp, "w") as f:
        f.write(text)
    print(f"shipped {os.path.relpath(fp, PKG)}: {len(cells)} corner cells, cap {rec['lattice_cap']}, N_max {rec['N_max']}")
    _print_pin(fp)


def recheck():
    """Re-scan the SHIPPED record and re-emit it with a fresh producer block
    (this script's sha, the head and tree of the recheck): every cell
    re-checked against the cap arithmetic, the text re-scanned, every other
    byte of the record carried; the previous record's sha recorded."""
    fp = os.path.join(DEST, NAME)
    raw = open(fp, "rb").read()
    rec = json.loads(raw)
    _check_cells(rec)
    frag, rooted = rooted_in_text(raw.decode("utf-8")), _rooted_strings(rec)
    if frag or rooted:
        sys.exit(f"{NAME}: {len(frag)} rooted fragment(s) / {len(rooted)} rooted string(s) in the shipped record")
    rec["producer"] = producer_block(__file__)
    rec["recheck"] = {"from_record_sha256": sha(raw),
                      "note": "every cell re-checked against the cap arithmetic and the text re-scanned on the shipped "
                              "bytes; the rows carried; the producer block re-emitted (this script, the head and "
                              "tree of the recheck)"}
    text = json.dumps(rec, indent=1)
    assert not rooted_in_text(text) and not _rooted_strings(rec)
    with open(fp, "w") as f:
        f.write(text)
    print(f"{NAME}: {len(rec['cells'])} cells, cap {rec['lattice_cap']}, N_max {rec['N_max']}, text scan clean, "
          f"re-emitted from {sha(raw)[:16]}; sha256 {sha(text.encode('utf-8'))}")
    _print_pin(fp)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ceiling", default=None)
    ap.add_argument("--corners", default=None)
    ap.add_argument("--recheck", action="store_true")
    a = ap.parse_args()
    if a.recheck:
        recheck()
        return
    if not (a.ceiling and a.corners):
        sys.exit("pass --ceiling <receipt> --corners <receipt> (ship) or --recheck")
    ship(a.ceiling, a.corners)


if __name__ == "__main__":
    main()
