#!/usr/bin/env python3
"""MEASURE the R3 estimator lanes' seed spread against exact anchors and SHIP
the measurement as the package's grading record
(pins/r3_calibration_sweep/R3_SEED_SWEEP.json, a single-file pin).

What is measured.  For the JC69 lane and the K2P lane, every estimator mode
the front door serves (JC: 'v1' the default, 'v2', 'survey'; K2P: 'v1' the
default, 'v2'), at the budgets the lane's calibration table grades, over
SEEDS 0..S-1 (S = --seeds, 10 by default), on:
  * every case of the lane's pinned calibration table (its files held to the
    table's recorded shas; the exact anchor the table banks), AND
  * for JC69, synthetic quartets that fill the declared regime box up to its
    corners with SATURATED mixed columns (constant columns plus mixed
    columns drawn uniformly from the non-cherry-constant patterns: the data
    class the conserved calibration cases do not contain), N in {12, 20, 32}
    x m in {5, 9}, and the two published quartets on which the transferred
    tolerance was first seen to fail (N = 12, 20 with m = 9) -- their exact
    anchors computed HERE by the shipped R1 engine (rational arithmetic), AND
  * for BOTH lanes, the SYMMETRIC-ROWS family (SYMMETRIC_ROWS): quartets
    whose two row pairs are identical, or identical but for one site, with
    and without constant columns, each scored on the topology that splits
    the identical pairs (whose branch-length integrand is bimodal under the
    tree's automorphisms) and on the one that joins them -- anchors by the
    shipped exact JC69 / K2P lanes.
dev = logZ_estimate - logZ_exact per run; every run's internal replicate
spread (the certificate's replicates.spread_nats) is recorded beside it.
Per (lane, mode, budget): n,
max|dev|, mean|dev|, sd, and the DERIVED tolerance = 3 x max|dev| rounded
UP to two significant digits (the package's tolerance rule); a rung is
GRADED iff that tolerance is at most USEFUL_TOLERANCE_MAX nats, else the
rung is dropped (UNGRADED at that budget).  The regime the record declares
is the box swept: n_taxa 4, N <= the largest swept N, m <= the largest
swept m, the lane's DEFAULT prior only (a caller prior is never graded by
this record).

The record carries a producer block (this script and its sha, the package
head the run started from WITH its tree sha and dirty flag -- through the
ONE producer helper scripts/_producer.git_info; never a host, a branch tip
or a path), every case (the synthetic rows inline; the pinned cases by id
with their table's pin key), every anchor, every run and the derived table.
Run it from a COMMITTED clean tree (the recorded head must carry this
script's bytes); regenerate the pin entry in phyloexact/lanes/_pins.py from
the printed sha (never hand-typed).

    python3 scripts/r3_seed_sweep.py [--seeds 10] [--workers 12] [--out PATH]
"""
import argparse, hashlib, json, math, os, random, sys, time
from datetime import datetime, timezone

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.dirname(HERE)
sys.path.insert(0, PKG)
sys.path.insert(0, HERE)
import phyloexact as px                                              # noqa: E402  FIRST: the pin finder governs scripts/
from phyloexact.lanes import r3 as l3                                # noqa: E402
from phyloexact.evidence import canonical_topology                    # noqa: E402
from phyloexact.textscan import record_text_scan, record_text_clean  # noqa: E402
from _producer import git_info                                       # noqa: E402

DEST = os.path.join(PKG, "pins", "r3_calibration_sweep")
NAME = "R3_SEED_SWEEP.json"
USEFUL_TOLERANCE_MAX = 0.25     # nats: a rung whose derived tolerance exceeds this is dropped, not printed
LANES = {
    "jc": {"model": "JC69", "table": "v2", "modes": ["v1", "v2", "survey"], "default_mode": "v1", "budgets": [10000, 100000]},
    "k2p": {"model": "K2P", "table": "k2p-v2", "modes": ["v1", "v2"], "default_mode": "v1", "budgets": [100000, 500000]},
}
SAT_GRID = [(12, 5), (12, 9), (20, 5), (20, 9), (32, 5), (32, 9)]
# the SYMMETRIC-ROWS family: quartets whose two row pairs are identical (a with
# c, b with d) or one site off identical, with and without constant columns,
# each scored on the topology that SPLITS the identical pairs (12|34: the
# losing topology, whose branch-length integrand has two modes that are images
# of each other under the tree's automorphisms -- a single-chain pilot found
# one and read ln 2 low there) AND on the topology that joins them (13|24)
XY = ["ACAC", "AGAG", "CACA", "GTGT", "TATA", "ACAC", "CTCT", "GAGA", "TGTG"]
CONST4 = ["AAAA", "CCCC", "GGGG", "TTTT"]
SYMMETRIC_ROWS = {
    "sym_xyxy9": XY,                                   # N = 9, m = 9: a == c, b == d, no constant site
    "sym_8const_8xyxy": CONST4 * 2 + XY[:8],           # N = 16, m = 8
    "sym_4const_8xyxy": CONST4 + XY[:8],               # N = 12, m = 8
    "sym_8xyxy_1off": XY[:8] + ["AAAC"],               # N = 9, m = 9: b != d at one site
    "sym_8const_8xyxy_1off": CONST4 * 2 + XY[:8] + ["AAAC"],   # N = 17, m = 9
}
SYMMETRIC_TOPOLOGIES = ("12|34", "13|24")            # splitting the identical pairs / joining them


def sha(b):
    return hashlib.sha256(b).hexdigest()


def round_up_2sig(x):
    if x <= 0:
        return 0.0
    e = math.floor(math.log10(x)) - 1
    return math.ceil(x / 10 ** e) * 10 ** e


def synthetic_saturated(N, m, seed):
    """A quartet with N - m constant columns and m columns drawn uniformly
    from the patterns that are MIXED for the split 12|34 (not xxxx, not
    xxyy): the saturated corner of the (N, m) box."""
    rg = random.Random(seed)
    pats = ["".join(p) for p in __import__("itertools").product("ACGT", repeat=4)]
    mixed = [p for p in pats if not (p[0] == p[1] and p[2] == p[3])]
    cols = [rg.choice("ACGT") * 4 for _ in range(N - m)] + [rg.choice(mixed) for _ in range(m)]
    rg.shuffle(cols)
    return {t: "".join(c[i] for c in cols) for i, t in enumerate(("t1", "t2", "t3", "t4"))}


def published_cases():
    """The two quartets on which the transferred 0.03 tolerance was first
    seen to fail (N = 12 / 20, m = 9): their published construction."""
    random.seed(11)

    def mk(nconst, mixed):
        cols = [c * 4 for c in random.choices("ACGT", k=nconst)] + mixed
        return {t: "".join(c[i] for c in cols) for i, t in enumerate("abcd")}
    return {"pub_N12_m9": mk(3, ["ACGT", "AGCT", "ATAG", "CAGT", "GATC", "TGCA", "ACCA", "AGGA", "CTTC"]),
            "pub_N20_m9": mk(11, ["ACGT", "AGCT", "ATTG", "CAGT", "GATC", "TGCA", "ACCA", "AGGA", "CTTC"])}


def build_cases(workers=1):
    """[{lane, case, source, rows, taxa, topology, N, m, exact_logZ, exact}]"""
    out = []
    for lane, spec in LANES.items():
        cal = l3.calibration_table(spec["table"])
        pin = l3.calibration_pin(spec["table"])
        for cid in cal.cases:
            cds, tree, exact = l3.calibration_case_held(cal, cid)
            rows = dict(cds.rows)
            ds = px.Dataset.from_rows(rows)
            topo = canonical_topology(ds, tree)
            st = ds.stats(topo)
            out.append({"lane": lane, "case": cid, "source": f"pinned calibration table {cal.version} (pin {pin}); anchor banked by the table",
                        "rows": rows, "taxa": ds.taxa, "topology": topo, "newick": tree, "N": st.N, "m": st.m,
                        "exact_logZ": float(exact), "exact": None, "dataset_sha256": ds.sha256})
    # JC synthetic saturated grid + the two published quartets: anchors by the shipped R1 engine
    synth = {f"sat_N{N}_m{m}": synthetic_saturated(N, m, 1000 + 37 * N + m) for N, m in SAT_GRID}
    synth.update(published_cases())
    for cid, rows in synth.items():
        ds = px.Dataset.from_rows(rows)
        z = px.evidence(ds, "12|34", "JC69", register="R1").value
        st = ds.stats("12|34")
        out.append({"lane": "jc", "case": cid, "source": ("synthetic saturated quartet built here (seeded)" if cid.startswith("sat_") else
                                                          "published quartet (its printed construction, seed 11)") + "; anchor computed here by the shipped R1 engine",
                    "rows": rows, "taxa": ds.taxa, "topology": "12|34", "newick": None, "N": st.N, "m": st.m,
                    "exact_logZ": math.log(z.numerator) - math.log(z.denominator), "exact": {"num": str(z.numerator), "den": str(z.denominator)},
                    "dataset_sha256": ds.sha256})
    # the SYMMETRIC-ROWS family on BOTH lanes, each row set on both topologies: anchors by the shipped R1 engines
    # (JC69: the CPU exact lane; K2P: the exact pair-mode lane -- every case inside its envelope), computed on the
    # worker pool (each anchor is minutes of exact arithmetic on the K2P lane)
    jobs = [(lane, spec["model"], cid, topo) for lane, spec in LANES.items() for cid in SYMMETRIC_ROWS for topo in SYMMETRIC_TOPOLOGIES]
    import multiprocessing as mp
    with mp.get_context("fork").Pool(max(1, int(workers))) as pool:
        anchors = pool.map(_symmetric_anchor, jobs, chunksize=1)
    for (lane, model, cid, topo), z in zip(jobs, anchors):
        cols = SYMMETRIC_ROWS[cid]
        rows = {t: "".join(c[i] for c in cols) for i, t in enumerate("abcd")}
        ds = px.Dataset.from_rows(rows)
        st = ds.stats(topo)
        out.append({"lane": lane, "case": f"{cid}@{topo}",
                    "source": ("symmetric-rows quartet built here (row pairs identical" + (" but for one site" if "1off" in cid else "")
                               + (", constant columns added" if "const" in cid else ", no constant column")
                               + f"), scored on {topo} ({'the topology splitting the identical pairs' if topo == '12|34' else 'the topology joining them'})"
                               + f"; anchor computed here by the shipped exact {model} lane"),
                    "rows": rows, "taxa": ds.taxa, "topology": topo, "newick": None, "N": st.N, "m": st.m,
                    "exact_logZ": math.log(z.numerator) - math.log(z.denominator),
                    "exact": {"num": str(z.numerator), "den": str(z.denominator)}, "dataset_sha256": ds.sha256})
    return out


def _symmetric_anchor(job):
    """The exact R1 evidence (a Fraction) of one symmetric-rows case."""
    lane, model, cid, topo = job
    cols = SYMMETRIC_ROWS[cid]
    rows = {t: "".join(c[i] for c in cols) for i, t in enumerate("abcd")}
    return px.evidence(px.Dataset.from_rows(rows), topo, model, register="R1").value


def _one(job):
    import warnings
    warnings.filterwarnings("ignore")
    lane, cid, rows, topo, mode, budget, seed, exact = job
    ds = px.Dataset.from_rows(rows)
    t0 = time.time()
    rep = px.evidence(ds, topo, LANES[lane]["model"], register="R3", budget=budget, seed=seed, mode=mode)
    rb = rep.certificate.get("replicates") or {}
    return {"lane": lane, "case": cid, "mode": mode, "budget": budget, "seed": seed, "logZ": float(rep.certificate["point"]),
            "dev": float(rep.certificate["point"]) - exact, "spread": rb.get("spread_nats"), "R": rb.get("R"),
            "wall_s": round(time.time() - t0, 2)}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--seeds", type=int, default=10)
    ap.add_argument("--workers", type=int, default=12)
    ap.add_argument("--out", default=os.path.join(DEST, NAME))
    ap.add_argument("--smoke", action="store_true", help="a dirty-tree dry run into --out (never the pins path): 1 seed, few cases")
    a = ap.parse_args()
    prod = {"script": os.path.relpath(os.path.abspath(__file__), PKG), "script_sha256": sha(open(__file__, "rb").read()), **git_info(),
            "started_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")}
    prod.pop("package_git_toplevel", None)     # a host path: never recorded
    if not prod.get("package_git_head") or not prod.get("package_git_tree"):
        sys.exit("refusing: no git head / tree to record (run from a checkout of the delivered history)")
    if a.smoke and os.path.abspath(a.out).startswith(os.path.abspath(DEST)):
        sys.exit("refusing: --smoke never writes the pins path; pass --out elsewhere")
    if prod.get("package_git_dirty") is not False and not a.smoke:
        sys.exit("refusing: the package tree is dirty or its dirty flag is undecidable (run from a committed clean tree): "
                 + "; ".join(prod.get("package_git_status", [])[:5]))
    print("PRODUCER", json.dumps({k: prod[k] for k in ("script", "script_sha256", "package_git_head", "package_git_tree", "package_git_dirty")}), flush=True)
    cases = build_cases(a.workers)
    if a.smoke:
        a.seeds = 1
        cases = [c for c in cases if c["case"] in ("synth12a", "sat_N12_m5", "k2p12a", "sym_xyxy9@12|34")]
    print(f"CASES {len(cases)}: " + ", ".join(f"{c['lane']}:{c['case']}(N={c['N']},m={c['m']})" for c in cases), flush=True)
    jobs = []
    for c in cases:
        spec = LANES[c["lane"]]
        for mode in spec["modes"]:
            for b in spec["budgets"]:
                for s in range(a.seeds):
                    jobs.append((c["lane"], c["case"], c["rows"], c["topology"], mode, b, s, c["exact_logZ"]))
    print(f"RUNS {len(jobs)} on {a.workers} workers", flush=True)
    import multiprocessing as mp
    t0 = time.time()
    runs = []
    with mp.get_context("fork").Pool(a.workers) as pool:
        for i, r in enumerate(pool.imap_unordered(_one, jobs, chunksize=1), 1):
            runs.append(r)
            if i % 50 == 0 or i == len(jobs):
                print(f"  {i}/{len(jobs)} runs ({time.time() - t0:.0f} s)", flush=True)
    runs.sort(key=lambda r: (r["lane"], r["mode"], r["budget"], r["case"], r["seed"]))
    # the derived table
    table = {}
    for lane, spec in LANES.items():
        table[lane] = {"model": spec["model"], "calibration_table": spec["table"], "default_mode": spec["default_mode"], "modes": {}}
        for mode in spec["modes"]:
            per = {}
            for b in spec["budgets"]:
                devs = [r["dev"] for r in runs if r["lane"] == lane and r["mode"] == mode and r["budget"] == b]
                mx = max(abs(d) for d in devs)
                mean = sum(abs(d) for d in devs) / len(devs)
                mu = sum(devs) / len(devs)
                sd = math.sqrt(sum((d - mu) ** 2 for d in devs) / len(devs))
                tol = round_up_2sig(3.0 * mx)
                cell_runs = [r for r in runs if r["lane"] == lane and r["mode"] == mode and r["budget"] == b]
                worst = max(cell_runs, key=lambda r: abs(r["dev"]))
                spreads = [r["spread"] for r in cell_runs if r.get("spread") is not None]
                sym = [abs(r["dev"]) for r in cell_runs if r["case"].startswith("sym_")]
                per[str(b)] = {"n": len(devs), "max_abs_dev": mx, "mean_abs_dev": mean, "sd_dev": sd, "tolerance_3x_max": tol,
                               "graded": bool(tol <= USEFUL_TOLERANCE_MAX),
                               "max_replicate_spread": (max(spreads) if spreads else None),
                               "runs_spread_above_tolerance": sum(1 for x in spreads if x > tol),
                               "max_abs_dev_symmetric_rows": (max(sym) if sym else None),
                               "worst_run": {k: worst[k] for k in ("case", "seed", "dev")}}
            graded = {b: v["tolerance_3x_max"] for b, v in per.items() if v["graded"]}
            table[lane]["modes"][mode] = {"budgets": per, "run_abs_dev": graded,
                                          "first_graded_budget": (min(int(b) for b in graded) if graded else None)}
    jc_cases = [c for c in cases if c["lane"] == "jc"]; k_cases = [c for c in cases if c["lane"] == "k2p"]
    regime = {
        "jc": {"n_taxa": [4], "N_max": max(c["N"] for c in jc_cases), "m_max": max(c["m"] for c in jc_cases), "prior": "lane default only",
               "text": ("the JC69 lane's swept data class: quartets, N <= {N} usable sites, m <= {m} mixed sites (in the topology's frame; saturated "
                        "mixed columns swept), the lane's DEFAULT prior only (x_e ~ U(0,1) per edge) -- a caller BetaPrior is never graded by this "
                        "record").format(N=max(c["N"] for c in jc_cases), m=max(c["m"] for c in jc_cases))},
        "k2p": {"n_taxa": [4], "N_max": max(c["N"] for c in k_cases), "m_max": max(c["m"] for c in k_cases), "prior": "lane default only",
                "text": ("the K2P lane's swept data class: quartets, N <= {N} usable sites, m <= {m} mixed sites, the lane's DEFAULT prior only (the "
                         "mech cube's uniform prior) -- a caller BetaPrior is never graded by this record").format(N=max(c["N"] for c in k_cases), m=max(c["m"] for c in k_cases))},
    }
    rec = {
        "record": ("the R3 estimator lanes' SEED SWEEP: every mode the front door serves, at the budgets the lane's calibration table grades, "
                   f"over {a.seeds} seeds per cell, on the pinned calibration cases, (JC69) on saturated synthetic quartets filling the regime box "
                   "and the two published quartets, and (both lanes) on the SYMMETRIC-ROWS family -- quartets with identical or one-off "
                   "row pairs, with and without constant columns, scored on the topology that splits the pairs and on the one that joins "
                   "them -- against exact anchors; every run's internal replicate spread is recorded; the tolerance a certificate may print "
                   "at a budget is DERIVED here "
                   "(3 x the measured max|dev|, rounded up to two significant digits) and a rung whose derived tolerance exceeds "
                   f"{USEFUL_TOLERANCE_MAX} nats is DROPPED (ungraded at that budget); the regime declared is the box swept, the lane's default "
                   "prior only.  The producer and the verifier read the printed tolerances and the regime from THIS record (pin r3_seed_sweep)"),
        "record_id": "R3-seed-sweep-v2",
        "rule": {"tolerance": "3 x max|dev| over every swept case and seed at that (lane, mode, budget), rounded UP to two significant digits",
                 "graded_iff": f"tolerance <= {USEFUL_TOLERANCE_MAX} nats (USEFUL_TOLERANCE_MAX)", "seeds": list(range(a.seeds)),
                 "caller_priors": "UNGRADED: no swept case uses a caller prior; a certificate under prior= carries no tolerance",
                 "other_lanes": "the plug-in / zoo / GTR lanes are not swept: their points carry no tolerance from this record"},
        "regime": regime,
        "table": table,
        "cases": [{k: c[k] for k in ("lane", "case", "source", "taxa", "topology", "newick", "N", "m", "exact_logZ", "exact", "dataset_sha256", "rows")} for c in cases],
        "runs": runs,
        "producer": prod,
        "finished_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
    }
    text = json.dumps(rec, indent=1) + "\n"
    if not record_text_clean(record_text_scan(text)):
        sys.exit("refusing: the record's own text is not clean under the package's text rule: " + str(record_text_scan(text))[:300])
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    open(a.out, "w").write(text)
    h = sha(text.encode("utf-8"))
    print("TABLE", json.dumps({lane: {m: v["run_abs_dev"] for m, v in t["modes"].items()} for lane, t in table.items()}))
    for lane, t in table.items():
        for mode, v in t["modes"].items():
            for b, cell in v["budgets"].items():
                print(f"  {lane:4s} {mode:7s} budget {b:>7s}: n {cell['n']:4d} max|dev| {cell['max_abs_dev']:.5f} -> tolerance {cell['tolerance_3x_max']:g} "
                      f"{'GRADED' if cell['graded'] else 'DROPPED'} (worst {cell['worst_run']})")
    print(f"{NAME} written -> {a.out} sha256 {h}")
    print(f'    "r3_seed_sweep": ("{h[:40]}"\n{" " * 22}"{h[40:]}"),')


if __name__ == "__main__":
    main()
