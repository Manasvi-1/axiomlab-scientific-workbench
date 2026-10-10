#!/usr/bin/env python3
"""BANK the R3 estimator's calibration tables on the SHIPPED estimator: re-run
the previous tables' grids (the same cases, anchors, budgets and seeds) in
mode 'v1' through the pin layer and write NEW calibration versions --
data/calibration_v2/calibration.json (JC69, 6 synthetic cases x {1e4, 1e5}
x seeds 1..4, from 'v1') and data/calibration_k2p_v2/calibration.json (K2P,
the 21-case micro envelope x {1e5, 5e5, 2.5e6} x seeds 1..4, from
'k2p-v1.1') -- inside the vendored estimator package
(pins/phylo_r3_package/certified_evidence/data/).  The case input files are
copied beside the new table byte-for-byte (their recorded sha256 authorities
carried), the runs re-banked, the summary recomputed, the tolerances DERIVED
by the stated rule (run_abs_dev = 3 x max|dev| per budget rounded UP to one
significant digit; mean_abs_dev = 4 x mean|dev| rounded up likewise;
repro_logZ = 1e-6), and a provenance block naming the estimator modules'
sha256 (the pin table's authorities) and the previous table.  The producer
block is scripts/_producer.git_info's (head WITH tree, dirty flag; never a
host or a path).  Run it from a COMMITTED clean tree; then add the two pin
entries printed (phyloexact/lanes/_pins.py) -- never hand-typed.

    python3 scripts/r3_bank_calibration.py [--lane jc|k2p|all] [--workers 12]
                                            [--smoke --out DIR]
"""
import argparse, hashlib, json, math, os, shutil, sys, time
from datetime import datetime, timezone

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.dirname(HERE)
sys.path.insert(0, PKG)
sys.path.insert(0, HERE)
import phyloexact as px                                              # noqa: E402  FIRST: the pin finder governs scripts/
from phyloexact.lanes import r3 as l3                                # noqa: E402
from phyloexact.lanes._pins import PIN_SHA256, pin_path              # noqa: E402
from phyloexact.textscan import record_text_scan, record_text_clean  # noqa: E402
from _producer import git_info                                       # noqa: E402

DATA = os.path.join(PKG, "pins", "phylo_r3_package", "certified_evidence", "data")
LANES = {
    "jc": {"source": "v1", "dest_dir": "calibration_v2", "version": "R3-cal-synth-v2", "key": "v2",
           "budgets": [10000, 100000], "seeds": [1, 2, 3, 4], "model": "JC69"},
    "k2p": {"source": "k2p-v1.1", "dest_dir": "calibration_k2p_v2", "version": "R3-cal-k2p-v2", "key": "k2p-v2",
            "budgets": [100000, 500000, 2500000], "seeds": [1, 2, 3, 4], "model": "K2P"},
}
ESTIMATOR_GRADED = ("v1 multi-start mixture RQMC-IS: PILOT_CHAINS dispersed pilot-MH chains (pilot = min(50000, budget//5)), "
                    "one product-Beta component (method of moments, tail-tempered 0.7) per distinct mode, the tree's "
                    "automorphic images of every mode included, deterministic-mixture scrambled-Sobol importance sampling in "
                    "REPLICATES independent scramblings (the pooled number banked)")


def sha(b):
    return hashlib.sha256(b).hexdigest()


def round_up_1sig(x):
    if x <= 0:
        return 0.0
    e = math.floor(math.log10(x))
    return float(f"{math.ceil(x / 10 ** e) * 10 ** e:.1g}")


def _one(job):
    import warnings
    warnings.filterwarnings("ignore")
    lane, case, budget, seed = job
    spec = LANES[lane]
    ce = l3._ce()
    cal = l3.calibration_table(spec["source"])
    ds, tree, exact = l3.calibration_case_held(cal, case)
    model = ce.JC69() if lane == "jc" else ce.K2P()
    t0 = time.time()
    res = ce.Estimator(model=model, mode="v1", calibration=cal).evidence(ds, tree=tree, budget=budget, seed=seed)
    return {"lane": lane, "case": case, "budget": budget, "seed": seed, "logZ": float(res.logZ),
            "dev": float(res.logZ) - float(exact), "replicate_spread": float(res.replicate_spread),
            "n_evals": int(res.n_evals), "wall_s": round(time.time() - t0, 2)}


def bank(lane, runs, prod, out_root, smoke):
    spec = LANES[lane]
    src = l3.calibration_table(spec["source"])
    src_pin = l3.calibration_pin(spec["source"])
    dest = os.path.join(out_root, spec["dest_dir"])
    os.makedirs(dest, exist_ok=True)
    # the case input files, byte-for-byte, their recorded authorities re-checked on the copy
    for c in src.raw["cases"]:
        for field, rel in (("sha256_data", c["data"]), ("sha256_tree", c["newick"])):
            sp = os.path.join(src._dir, rel); dp = os.path.join(dest, rel)
            os.makedirs(os.path.dirname(dp), exist_ok=True)
            shutil.copyfile(sp, dp)
            if sha(open(dp, "rb").read()) != c[field]:
                sys.exit(f"refusing: copied case file {rel} does not hash to the source table's {field}")
    rows = sorted((r for r in runs if r["lane"] == lane), key=lambda r: (r["budget"], r["case"], r["seed"]))
    summary, run_tol, mean_tol = {}, {}, {}
    for b in spec["budgets"]:
        devs = [r["dev"] for r in rows if r["budget"] == b]
        if not devs:
            continue
        mad = sum(abs(d) for d in devs) / len(devs)
        mu = sum(devs) / len(devs)
        sd = math.sqrt(sum((d - mu) ** 2 for d in devs) / max(1, len(devs) - 1))
        mx = max(abs(d) for d in devs)
        summary[str(b)] = {"n": len(devs), "mean_abs_dev": mad, "sd_dev": sd, "max_abs_dev": mx,
                           "max_replicate_spread": max(r["replicate_spread"] for r in rows if r["budget"] == b)}
        run_tol[str(b)] = round_up_1sig(3.0 * mx)
        mean_tol[str(b)] = round_up_1sig(4.0 * mad)
    raw = dict(src.raw)
    raw.pop("scrub", None)
    table = {
        "calibration_version": spec["version"],
        "created": prod["started_utc"][:10],
        "model_label": raw.get("model_label", "JC"),
        "anchor_register": raw["anchor_register"],
        "register": l3._ce().REGISTER,
        "model": raw["model"],
        "estimator_graded": ESTIMATOR_GRADED + ("; d = 10 (K2P mech cube), a 5% uniform stratum in the mixture" if lane == "k2p" else "; d = 5"),
        "grading": raw["grading"],
        "provenance": {
            "cases": (raw.get("provenance") or {}).get("cases") if isinstance(raw.get("provenance"), dict) and "cases" in raw["provenance"]
                     else f"the cases, anchors and input files of the previous table {src.version} (pin {src_pin}), carried byte-for-byte",
            "previous_table": {"calibration_version": src.version, "pin": src_pin, "sha256": PIN_SHA256[src_pin],
                               "note": "the previous estimator's record (single-chain pilot, one product-Beta proposal); its banked "
                                       "runs are not this estimator's"},
            "engine": {name: PIN_SHA256[key] for name, key in sorted(l3.R3_PACKAGE_PINS.items())},
            "engine_note": "sha256 of every module of the estimator package these runs were banked on (the pin table's authorities "
                           "at the producer head)",
            "anchors_sha256": sha(json.dumps([[c["case"], c["exact"]] for c in raw["cases"]]).encode()),
            "runs_sha256": None,
        },
        "register_law": l3._ce().REGISTER_LAW,
        "design": {"cases": len(raw["cases"]), "budgets": spec["budgets"], "seeds": spec["seeds"], "runs": len(rows),
                   "quartets": sum(1 for c in raw["cases"] if int(c.get("ntaxa", 4)) == 4),
                   "quintets": sum(1 for c in raw["cases"] if int(c.get("ntaxa", 4)) == 5), "mode": "v1"},
        "tolerance_rule": {"repro_logZ": "1e-6 (v1 with the banked seeds is deterministic; 0.0 on the banking build)",
                           "run_abs_dev": "3 x max|dev| over the runs at that budget, rounded UP to one significant digit",
                           "mean_abs_dev": "4 x mean|dev| over the runs at that budget, rounded UP to one significant digit"},
        "cases": raw["cases"],
        "runs": [{k: r[k] for k in ("case", "budget", "seed", "logZ", "dev")} for r in rows],
        "run_details": [{k: r[k] for k in ("case", "budget", "seed", "replicate_spread", "n_evals", "wall_s")} for r in rows],
        "summary": summary,
        "tolerances": {"repro_logZ": 1e-06, "run_abs_dev": run_tol, "mean_abs_dev": mean_tol},
        "producer": prod,
    }
    for k in ("scope", "field_context"):
        if k in raw:
            table[k] = raw[k] if k != "scope" else f"the {len(raw['cases'])}-case grid of {src.version} re-banked on this estimator: " + str(raw[k])
    table["provenance"]["runs_sha256"] = sha(json.dumps(table["runs"]).encode())
    table["finished_utc"] = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    text = json.dumps(table, indent=1) + "\n"
    if not record_text_clean(record_text_scan(text)):
        sys.exit("refusing: the table's own text is not clean under the package's text rule: " + str(record_text_scan(text))[:300])
    outp = os.path.join(dest, "calibration.json")
    open(outp, "w").write(text)
    h = sha(text.encode())
    pin_key = {"jc": "r3_calibration_table_v2", "k2p": "r3_calibration_table_k2p_v2"}[lane]
    print(f"TABLE {lane} {spec['version']} -> {os.path.relpath(outp, PKG) if outp.startswith(PKG) else outp} sha256 {h}")
    for b, sm in summary.items():
        print(f"  budget {b:>8s}: n {sm['n']:3d} mean|dev| {sm['mean_abs_dev']:.5f} max|dev| {sm['max_abs_dev']:.5f} "
              f"max spread {sm['max_replicate_spread']:.4f} -> run_abs_dev {run_tol[b]:g} mean_abs_dev {mean_tol[b]:g}")
    print(f'    "{pin_key}": ("{h[:40]}"\n{" " * (len(pin_key) + 8)}"{h[40:]}"),')
    return outp, h


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--lane", default="all", choices=("jc", "k2p", "all"))
    ap.add_argument("--workers", type=int, default=12)
    ap.add_argument("--smoke", action="store_true", help="a dirty-tree dry run into --out (never the package path): seed 1, smallest budget")
    ap.add_argument("--dev", action="store_true", help="a dirty-tree FULL-grid run into --out (never the package path)")
    ap.add_argument("--out", default=None, help="output root for --smoke / --dev (the tables go to <out>/<dest_dir>/)")
    a = ap.parse_args()
    prod = {"script": os.path.relpath(os.path.abspath(__file__), PKG), "script_sha256": sha(open(__file__, "rb").read()), **git_info(),
            "started_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "python": sys.version.split()[0], "numpy": __import__("numpy").__version__, "scipy": __import__("scipy").__version__}
    prod.pop("package_git_toplevel", None)
    out_root = DATA
    if a.smoke or a.dev:
        if not a.out or os.path.abspath(a.out).startswith(os.path.abspath(PKG)):
            sys.exit("refusing: --smoke / --dev write only to an --out directory outside the package")
        out_root = a.out
    else:
        if not prod.get("package_git_head") or not prod.get("package_git_tree"):
            sys.exit("refusing: no git head / tree to record (run from a checkout of the delivered history)")
        if prod.get("package_git_dirty") is not False:
            sys.exit("refusing: the package tree is dirty or its dirty flag is undecidable (run from a committed clean tree): "
                     + "; ".join(prod.get("package_git_status", [])[:5]))
    print("PRODUCER", json.dumps({k: prod.get(k) for k in ("script", "script_sha256", "package_git_head", "package_git_tree", "package_git_dirty")}), flush=True)
    lanes = ["jc", "k2p"] if a.lane == "all" else [a.lane]
    jobs = []
    for lane in lanes:
        spec = LANES[lane]
        cal = l3.calibration_table(spec["source"])
        budgets, seeds = (spec["budgets"][:1], spec["seeds"][:1]) if a.smoke else (spec["budgets"], spec["seeds"])
        for c in cal.cases:
            for b in budgets:
                for s_ in seeds:
                    jobs.append((lane, c, b, s_))
    jobs.sort(key=lambda j: -j[2])          # the long cells first
    print(f"RUNS {len(jobs)} on {a.workers} workers", flush=True)
    import multiprocessing as mp
    t0 = time.time(); runs = []
    with mp.get_context("fork").Pool(a.workers) as pool:
        for i, r in enumerate(pool.imap_unordered(_one, jobs, chunksize=1), 1):
            runs.append(r)
            if i % 20 == 0 or i == len(jobs):
                print(f"  {i}/{len(jobs)} runs ({time.time() - t0:.0f} s)", flush=True)
    for lane in lanes:
        bank(lane, runs, dict(prod), out_root, a.smoke)
    print("DONE", datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"))


if __name__ == "__main__":
    main()
