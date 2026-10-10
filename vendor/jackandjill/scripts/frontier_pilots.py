#!/usr/bin/env python3
"""Run the three worked R3 plug-ins (examples/) at their documented pilot
budgets on the shipped tRNA-Gln quartet and emit a receipt (JSON) with
each wall, logZ and the embedded certificate, stamped from the clock inside
this process, under a PRODUCER block (the receipt form of
scripts/r2_measure.py: package git head, branch, dirty flag, the R3
estimator pins, the platform -- never the producing host).

    python3 scripts/frontier_pilots.py --out FRONTIER_PILOTS.json
"""
import argparse
import importlib.util
import json
import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
_PKG = os.path.dirname(_HERE)
sys.path.insert(0, _HERE)
sys.path.insert(0, _PKG)
from _producer import producer, sha_file, stamp   # noqa: E402

ENGINE_PIN_KEYS = ("r3_estimator", "r3_calibration", "trnaq_fasta")


def _load(name):
    path = os.path.join(_PKG, "examples", name + ".py")
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod, sha_file(path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    import phyloexact as px
    prod = producer(__file__, ENGINE_PIN_KEYS, capability_snapshot=dict(px.CAPABILITIES))
    print("PRODUCER " + json.dumps(prod, sort_keys=True, default=str), flush=True)
    rows = []
    for name, budget in (("covarion_plugin", 20000), ("cat_mixture_plugin", 20000),
                         ("msc_quartet_plugin", 2000)):
        mod, msha = _load(name)
        rep, wall = mod.main(budget) if name == "msc_quartet_plugin" else mod.main()
        est = rep.certificate["engine"]["estimator_certificate"]
        rows.append({"example": f"examples/{name}.py", "example_sha256": msha,
                     "model": rep.certificate["model"],
                     "dataset_sha256": rep.certificate["dataset_sha256"],
                     "N_used": rep.certificate["dataset"]["N_used"],
                     "register": rep.register, "logZ": rep.value,
                     "budget": est["budget"], "n_evals": est["n_evals"],
                     "seed": est["seed"], "estimator_mode": est["estimator_mode"],
                     "wall_s": round(wall, 2), "certificate": rep.certificate})
        print(f"RESULT {name} register={rep.register} logZ={rep.value:.4f} budget={est['budget']} "
              f"n_evals={est['n_evals']} wall={wall:.2f}s {stamp()}", flush=True)
    prod["finished_utc"] = stamp()
    doc = {"producer": prod, "rows": rows}
    with open(a.out, "w") as fh:
        json.dump(doc, fh, indent=1, default=str)
    print(f"DONE receipt {a.out} sha256 {sha_file(a.out)} {stamp()}", flush=True)


if __name__ == "__main__":
    main()
