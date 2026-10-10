#!/usr/bin/env python3
"""Measure the CPU exact JC69 lane's wall over the (N, m) plane and emit the
receipt the front door's register='auto' envelope is read from
(pins/frontier_measure/JC_CPU_MEASURE.json), with a PRODUCER block (the
receipt form of scripts/k3st_measure.py: package git head WITH its tree,
dirty flag, the engine pins, the platform -- never the producing host).

What is measured.  The exact register-R1 JC69 quartet lane (the pinned K2P
engine in gate mode, pins/phylo_k2p_engine, through px.evidence(...,
register='R1')) on SATURATED synthetic quartets -- N - m constant columns
plus m columns drawn uniformly from the patterns that are not
cherry-constant for the split 12|34 (scripts/r3_seed_sweep.synthetic_saturated:
a divergent representative of an (N, m) cell, its mixed columns spread over
every mixed pattern class; a natural alignment of the same N and m costs
about as much -- the pinned tRNA-Gln quartet's row is recorded beside the
(68, 25) cell so the receipt shows the two side by side (within a sixth of
each other on the reference host class, either one the slower from run to
run), and the budget below is set with margin over both) -- for every N of
N_GRID and m = M_STEP, 2 M_STEP, ...
until a call exceeds the seconds budget (that cell recorded and the ladder
for that N stopped; a cell still running at CELL_CAP_FACTOR x the budget is
killed and recorded as beyond the cap, wall_s null) or m reaches N; and on
the pinned tRNA-Gln quartet (trnaq_fasta: N = 68, m = 25 in the frame of
12|34) as a named natural row.  One call per cell in a child process of its
own, single-threaded, the wall stamped from the clock around the call; the
ladders of different N run in parallel, one process per ladder.

The FENCE the receipt derives (fence_rule): for each N of the grid, m_max(N)
= the largest measured m at that N whose wall, and every smaller measured
m's wall at that N, is at most SECONDS_BUDGET.  The router's auto envelope
(router.JC_AUTO_ENVELOPE) is this table: a request (N, m) is inside when m
<= m_max(N') for the smallest grid N' >= N (cost grows with N at fixed m: the
constant columns enter the exact lane's cone); gate V36 re-derives the
fence from the receipt's rows against the ROUTER's budget constant and
holds the router's table to it.

    python3 scripts/jc_cpu_measure.py --out JC_CPU_MEASURE.json --seconds-budget S
                                      [--stop-wall S] [--workers 5]
"""
import argparse
import itertools
import json
import os
import random
import sys
import time

_HERE = os.path.dirname(os.path.abspath(__file__))
_PKG = os.path.dirname(_HERE)
sys.path.insert(0, _HERE)
sys.path.insert(0, _PKG)
import phyloexact as px                                # noqa: E402  FIRST: the pin finder governs scripts/
from _producer import producer, sha_file, stamp       # noqa: E402
from phyloexact.lanes._pins import pin_path           # noqa: E402

ENGINE_PIN_KEYS = ("r1_engine", "trnaq_fasta")
N_GRID = (32, 48, 68, 100, 150)
M_STEP = 5
CELL_CAP_FACTOR = 2.0       # a cell is killed after CELL_CAP_FACTOR x seconds_budget and recorded as beyond the cap


def synthetic_saturated(N, m, seed):
    """N - m constant columns plus m columns drawn uniformly from the
    patterns that are MIXED for the split 12|34 (not xxxx, not xxyy) --
    the construction of scripts/r3_seed_sweep.py, repeated here so this
    receipt's rows are reproducible from this file alone."""
    rg = random.Random(seed)
    pats = ["".join(p) for p in itertools.product("ACGT", repeat=4)]
    mixed = [p for p in pats if not (p[0] == p[1] and p[2] == p[3])]
    cols = [rg.choice("ACGT") * 4 for _ in range(N - m)] + [rg.choice(mixed) for _ in range(m)]
    rg.shuffle(cols)
    return {t: "".join(c[i] for c in cols) for i, t in enumerate(("t1", "t2", "t3", "t4"))}


def _cell_run(rows_or_path, label, q):
    """Child process body: one exact call, its row put on the queue."""
    ds = px.Dataset.from_fasta(rows_or_path) if isinstance(rows_or_path, str) else px.Dataset.from_rows(rows_or_path)
    st = ds.stats("12|34")
    t0 = time.time()
    rep = px.evidence(ds, "12|34", "JC69", register="R1")
    wall = time.time() - t0
    v = rep.certificate["value"]
    q.put({"case": label, "N": int(st.N), "m": int(st.m), "register": rep.register, "wall_s": round(wall, 2),
           "timed_out": False, "Z_sha256": sha_str(v["num"] + "/" + v["den"]), "dataset_sha256": ds.sha256})


def _cell(rows_or_path, label, N, m, cap):
    """One cell in a child process with a hard cap: the row, or a timed-out
    row (wall_s None) when the call is still running at ``cap`` seconds."""
    import multiprocessing as mp
    ctx = mp.get_context("fork")
    q = ctx.Queue()
    p = ctx.Process(target=_cell_run, args=(rows_or_path, label, q))
    t0 = time.time()
    p.start()
    p.join(cap)
    if p.is_alive():
        p.terminate(); p.join(30)
        if p.is_alive():
            p.kill(); p.join(30)
        return {"case": label, "N": int(N), "m": int(m), "register": None, "wall_s": None, "timed_out": True,
                "cap_s": cap, "waited_s": round(time.time() - t0, 2), "Z_sha256": None, "dataset_sha256": None}
    try:
        return q.get(timeout=30)
    except Exception:
        return {"case": label, "N": int(N), "m": int(m), "register": None, "wall_s": None, "timed_out": True,
                "cap_s": cap, "waited_s": round(time.time() - t0, 2), "error": f"exit code {p.exitcode}: no row returned",
                "Z_sha256": None, "dataset_sha256": None}


def sha_str(s):
    import hashlib
    return hashlib.sha256(s.encode()).hexdigest()


def derive_fence(rows, budget):
    """{N: m_max} per grid N: the largest measured m whose wall and every
    smaller measured m's wall at that N is <= budget (0 when the first
    cell already exceeds it)."""
    fence = {}
    for N in sorted({r["N"] for r in rows if r["case"].startswith("sat_")}):
        ladder = sorted((r for r in rows if r["case"].startswith("sat_") and r["N"] == N), key=lambda r: r["m"])
        m_max = 0
        for r in ladder:
            if r.get("wall_s") is not None and not r.get("timed_out") and r["wall_s"] <= budget:
                m_max = r["m"]
            else:
                break
        fence[str(N)] = m_max
    return fence


def _ladder(N, seed, budget, cap, out_path):
    """One N's ladder (its own process; cells sequential, each in a capped
    child): m = M_STEP, 2 M_STEP, ... until a cell exceeds the budget (or is
    killed at the cap) or m reaches N; rows appended to out_path as JSON lines."""
    m = M_STEP
    while m <= N:
        r = _cell(synthetic_saturated(N, m, seed + 1000 * N + m), f"sat_N{N}_m{m}", N, m, cap)
        with open(out_path, "a") as fh:
            fh.write(json.dumps(r) + "\n")
        shown = f"{r['wall_s']:8.2f}s" if r.get("wall_s") is not None else f"> cap {cap:.0f}s (killed)"
        print(f"ROW sat    N={N:4d} m={m:3d} wall={shown} {stamp()}", flush=True)
        if r.get("wall_s") is None or r["wall_s"] > budget:
            break
        m += M_STEP


def _trnaq(cap, out_path):
    ds = px.Dataset.from_fasta(pin_path("trnaq_fasta"))
    st = ds.stats("12|34")
    r = _cell(pin_path("trnaq_fasta"), "trnaq (pinned tRNA-Gln quartet, natural)", st.N, st.m, cap)
    with open(out_path, "a") as fh:
        fh.write(json.dumps(r) + "\n")
    shown = f"{r['wall_s']:8.2f}s" if r.get("wall_s") is not None else f"> cap {cap:.0f}s (killed)"
    print(f"ROW trnaq  N={r['N']:4d} m={r['m']:3d} wall={shown} {stamp()}", flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--seconds-budget", type=float, required=True, help="the per-call budget the fence is read against")
    ap.add_argument("--workdir", default=None, help="scratch directory for the per-ladder row files (default: beside --out)")
    ap.add_argument("--seed", type=int, default=20260917)
    a = ap.parse_args()
    cap = CELL_CAP_FACTOR * a.seconds_budget
    prod = producer(__file__, ENGINE_PIN_KEYS, seed=a.seed, n_grid=list(N_GRID), m_step=M_STEP,
                    seconds_budget=a.seconds_budget, cell_cap_s=cap, parallel_ladders=len(N_GRID) + 1,
                    engine="pins/phylo_k2p_engine/engine.py (gate mode: the CPU exact JC69 lane)", threads_per_call=1)
    print("PRODUCER " + json.dumps(prod, sort_keys=True, default=str), flush=True)
    import multiprocessing as mp
    ctx = mp.get_context("fork")
    wd = a.workdir or os.path.dirname(os.path.abspath(a.out))
    os.makedirs(wd, exist_ok=True)
    procs, files = [], []
    for tag, target, args in [("trnaq", _trnaq, (cap,))] + [(f"N{N}", _ladder, (N, a.seed, a.seconds_budget, cap)) for N in sorted(N_GRID, reverse=True)]:
        fp = os.path.join(wd, f"jc_cpu_rows_{tag}.jsonl")
        if os.path.exists(fp):
            os.remove(fp)
        p = ctx.Process(target=target, args=args + (fp,))
        p.start(); procs.append(p); files.append(fp)
    for p in procs:
        p.join()
    rows = []
    for fp in files:
        if os.path.exists(fp):
            with open(fp) as fh:
                rows.extend(json.loads(line) for line in fh if line.strip())
    rows.sort(key=lambda r: (not r["case"].startswith("trnaq"), r["N"], r["m"]))
    fence = derive_fence(rows, a.seconds_budget)
    prod["finished_utc"] = stamp()
    doc = {"producer": prod, "rows": rows, "fence_m_max_by_N": fence,
           "fence_rule": ("per grid N, the largest measured m at that N whose wall and every smaller measured m's wall is at "
                          "most seconds_budget per call (saturated synthetic quartets: a divergent representative of the cell, a "
                          "natural alignment of the same N and m costing about as much -- the trnaq row beside the (68, 25) "
                          "cell; a cell killed at the cap counts as beyond the budget); a request (N, m) is inside the auto "
                          "envelope when m <= m_max(N') for the smallest grid N' >= N"),
           "trnaq_row": next((r for r in rows if r["case"].startswith("trnaq")), None)}
    with open(a.out, "w") as fh:
        json.dump(doc, fh, indent=1)
    print("FENCE " + json.dumps(fence) + f" (seconds_budget={a.seconds_budget})", flush=True)
    print(f"DONE receipt {a.out} sha256 {sha_file(a.out)} {stamp()}", flush=True)


if __name__ == "__main__":
    main()
