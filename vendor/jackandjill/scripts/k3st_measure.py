#!/usr/bin/env python3
"""Measure the K3ST exact micro engine's feasibility envelope with a
PRODUCER block (the receipt form of scripts/r2_measure.py).

Runs the pinned engine (pins/phylo_k3st_engine/engine.py) on every
composition class the envelope must cover -- one class repeated, N distinct
classes (several random draws), a two-class mix, and at N = 5 the gate's
own all-distinct corner (validate.py V35 check (e)) -- for N = 1..N_MAX on
both rational domains, and emits a receipt (JSON) with the packed-key
support size and the wall per call, stamped from the clock inside this
process; every row also records the a-priori denominator-bound check.  The
router constant K3ST_N_MAX is read off the receipt: the last N at which
every composition completed within the seconds budget the receipt names.
The PRODUCER block names the package state (git head, branch, dirty flag)
and the platform, never the producing host.  The support column of any
document that quotes this receipt is a maximum OVER THE RECEIPT'S
COMPOSITIONS, not over all count vectors.

    python3 scripts/k3st_measure.py --out K3ST_MEASURE_n6.json [--nmax 6] [--draws 5]
"""
import argparse
import json
import os
import random
import sys
import time

_HERE = os.path.dirname(os.path.abspath(__file__))
_PKG = os.path.dirname(_HERE)
sys.path.insert(0, _HERE)
sys.path.insert(0, _PKG)
from _producer import producer, sha_file, stamp   # noqa: E402
from phyloexact.lanes._pins import load_pinned    # noqa: E402

E = load_pinned("k3st_engine")                     # sha-verified on load
ENGINE_PIN_KEYS = ("k3st_engine",)
# the gate's N=5 all-distinct corner (validate.py V35 check (e)): CLASS_REPS
# indices 7, 19, 33, 47, 60
GATE_CORNER = (7, 19, 33, 47, 60)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--nmax", type=int, default=6)
    ap.add_argument("--draws", type=int, default=5)
    ap.add_argument("--seed", type=int, default=20260907)
    ap.add_argument("--seconds-budget", type=float, default=30.0,
                    help="the per-call budget the fence is read against")
    a = ap.parse_args()
    prod = producer(__file__, ENGINE_PIN_KEYS, seed=a.seed, draws_per_N=a.draws,
                    nmax=a.nmax, seconds_budget=a.seconds_budget,
                    engine="pins/phylo_k3st_engine/engine.py")
    print("PRODUCER " + json.dumps(prod, sort_keys=True), flush=True)
    rng = random.Random(a.seed)
    reps = E.CLASS_REPS
    rows = []
    for N in range(1, a.nmax + 1):
        comps = [("one-class", {reps[0]: N})]
        for k in range(a.draws):
            comps.append((f"distinct-{k}", {r: 1 for r in rng.sample(reps, N)}))
        comps.append(("two-class", {r: n for r, n in
                      zip(rng.sample(reps, 2), ((N + 1) // 2, N // 2)) if n}))
        if N == 5:
            comps.append(("gate-corner", {reps[i]: 1 for i in GATE_CORNER}))
        for name, u in comps:
            for dom in ("rect", "phys"):
                t0 = time.time()
                res = E.evidence_k3st(u, dom)
                wall = time.time() - t0
                desc, okb = E.bound_check(res["Z"], N, dom)
                rows.append({"N": N, "composition": name, "domain": dom,
                             "support": res["support"],
                             "wall_s": round(wall, 3),
                             "bound_divides": okb,
                             "Z": {"num": str(res["Z"].numerator), "den": str(res["Z"].denominator)},
                             "classes": [E.pat_name(r) for r in sorted(u)],
                             "counts": {E.pat_name(r): int(n) for r, n in sorted(u.items())}})
                print(f"ROW N={N} {name:12s} {dom:5s} support={res['support']:9d} "
                      f"wall={wall:7.3f}s bound={okb} {stamp()}", flush=True)
    by_n = {}
    for r in rows:
        by_n.setdefault(r["N"], []).append(r)
    summary = {N: {"max_wall_s": max(r["wall_s"] for r in rs), "min_wall_s": min(r["wall_s"] for r in rs),
                   "max_support": max(r["support"] for r in rs), "n_calls": len(rs),
                   "all_bounds_divide": all(r["bound_divides"] for r in rs),
                   "all_within_budget": all(r["wall_s"] <= a.seconds_budget for r in rs)}
               for N, rs in by_n.items()}
    fence = max([N for N, s in summary.items() if s["all_within_budget"]
                 and all(summary[M]["all_within_budget"] for M in range(1, N + 1))] or [0])
    prod["finished_utc"] = stamp()
    doc = {"producer": prod, "rows": rows, "summary_by_N": summary,
           "fence_N_max": fence,
           "fence_rule": "the largest N such that every composition at every N' <= N "
                         "completed within seconds_budget per call"}
    with open(a.out, "w") as fh:
        json.dump(doc, fh, indent=1)
    print("SUMMARY " + json.dumps({N: {"max_support": s["max_support"], "max_wall_s": s["max_wall_s"]}
                                  for N, s in summary.items()}), flush=True)
    print(f"FENCE N_max={fence} (seconds_budget={a.seconds_budget})", flush=True)
    print(f"DONE receipt {a.out} sha256 {sha_file(a.out)} {stamp()}", flush=True)


if __name__ == "__main__":
    main()
