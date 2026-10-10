#!/usr/bin/env python3
"""Measured stage-2 R2 enclosures on the v3 box path with a PRODUCER block.

Runs, on the 12-site count quartet the battery's V29 uses, at a stated
budget (minutes x processes): (1) the HKY85 form at its JC limit (kappa =
1, pi = 1/4, NCAT = 1) through the front door's caller-pinned zoo R2
route (px.evidence(..., pinned_point=...)) -- the exact JC69 R1 value must
lie inside the enclosure; (2) HKY85 at its rationalized ML point (zoo R2);
(3) GTR+Gamma4-Yang at its rationalized ML point (zoo R2); (4) the
engine's own pinned GTR+Gamma4 point ('GTR+G').  Every leg embeds its
certificate (the verifier's containment cross-check runs on the JC-limit
leg: it is pinned AT the JC point).  Every line of the receipt is emitted
by this script; the JSON beside it carries the certificates.  The PRODUCER
block names the package state (git head, branch, dirty flag with the
dirty file list when any) and the platform, never the producing host.

    python3 -m scripts.r2_measure --minutes 5 --procs 32 --out receipt.json
"""
import argparse, hashlib, json, os, platform, subprocess, sys, time
from datetime import datetime, timezone
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.dirname(HERE)
sys.path.insert(0, PKG)
import phyloexact as px                                   # noqa: E402
from phyloexact.evidence import evidence                  # noqa: E402
from phyloexact.lanes._pins import PIN_SHA256, PIN_RELPATH  # noqa: E402

# the engines a receipt depends on: the pin KEYS of lanes/_pins.py and the
# recorded sha authorities (never re-hashed here; the pin layer enforces
# them on use)
ENGINE_PIN_KEYS = ("r2_enclosure_v3", "r2_enclosure_v2", "r2_enclosure", "r2_rigor_v3")

FIXTURE = {"AAAA": 3, "AGCT": 1, "AACC": 2, "ACAC": 1, "GGTT": 1, "CCCC": 2, "TTTT": 1, "AATT": 1}
# the JC limit of HKY85, pinned by this script (kappa = 1, pi = 1/4; NCAT 1)
JC_POINT = {"kappa": "1", "pi": ["1/4", "1/4", "1/4", "1/4"]}


def stamp():
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha_file(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def _git(*args):
    """ONE isolated git invocation (scripts/_producer._git ->
    phyloexact.validate._git_isolated: plumbing under a scratch HOME, every
    program-valued configuration key neutralised, no lazy fetch) -- the
    measurement script reads the package's git identity exactly as the
    battery and the ship scripts do."""
    if HERE not in sys.path:
        sys.path.insert(1, HERE)
    from _producer import _git as _pg
    return _pg(*args)


def git_info():
    """The package's git identity through scripts/_producer.git_info: HEAD
    sha, tree, branch, the repository top level and PKG's path relative to
    it, and the DIRTY flag decided by object (the delivered files' tree
    sha against HEAD's committed subtree -- never `git status`)."""
    if HERE not in sys.path:
        sys.path.insert(1, HERE)
    from _producer import git_info as _pgi
    return _pgi()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--minutes", type=float, default=5.0)
    ap.add_argument("--procs", type=int, default=32)
    ap.add_argument("--out", required=True)
    ap.add_argument("--legs", default="jclimit,hky,gtrg4yang,gtrg")
    a = ap.parse_args()
    ds = px.Dataset.from_counts(FIXTURE)
    producer = {
        "script": os.path.relpath(os.path.abspath(__file__), PKG), "script_sha256": sha_file(__file__),
        **git_info(),
        "engine_pins": {k: {"relpath": PIN_RELPATH[k], "sha256": PIN_SHA256[k]} for k in ENGINE_PIN_KEYS},
        "python": platform.python_version(), "platform": platform.platform(),
        "cores_logical": os.cpu_count(), "launch": " ".join(sys.argv), "started_utc": stamp(),
        "dataset": {"counts": FIXTURE, "n_sites": sum(FIXTURE.values()), "sha256": ds.sha256, "taxa": list(ds.taxa)},
        "budget": {"minutes": a.minutes, "procs": a.procs},
    }
    print("PRODUCER " + json.dumps(producer, sort_keys=True), flush=True)
    out = {"producer": producer, "legs": {}}
    legs = a.legs.split(",")
    import math
    zj = evidence(ds, "12|34", model="JC69", register="R1").value
    out["exact_jc69_r1"] = {"num": str(zj.numerator), "den": str(zj.denominator),
                            "ln": math.log(zj.numerator) - math.log(zj.denominator)}
    def leg_record(r, t):
        c = r.certificate
        return {"register": r.register, "interval": list(r.interval), "width_nats": r.width, "one_sided": r.one_sided,
                "leaves": c.get("node_count", {}).get("leaves"), "wall_s": round(time.time() - t, 1),
                "pinned_point": c.get("pinned_point"), "partition_gate": c.get("partition_gate"),
                "box_path": c.get("box_path"), "engine_pin": c.get("engine", {}).get("pin"), "certificate": c}

    if "jclimit" in legs:
        t = time.time()
        r = evidence(ds, "12|34", model="HKY85", register="R2", minutes=a.minutes, procs=a.procs,
                     pinned_point=JC_POINT)
        c = r.certificate
        lo, hi = Fraction(c["enclosure"]["Z_lo"]), Fraction(c["enclosure"]["Z_hi"])
        two = lo > 0
        contained = (lo <= zj <= hi) if two else (zj <= hi)
        rec = leg_record(r, t)
        rec.update({"path": c.get("engine", {}).get("v3_model_path"), "two_sided": two,
                    "contains_exact_jc69": contained})
        out["legs"]["jclimit"] = rec
        print(f"RESULT jclimit minutes={a.minutes} procs={a.procs} path={rec['path']} register={r.register} "
              f"two_sided={two} [{r.interval[0]}, {r.interval[1]}] exact_ln={math.log(zj.numerator) - math.log(zj.denominator)} "
              f"contained={contained} leaves={rec['leaves']} gate={(c.get('partition_gate') or {}).get('passed')} "
              f"wall={rec['wall_s']}s {stamp()}", flush=True)
    for key, mdl in (("hky", "HKY85"), ("gtrg4yang", "GTR+G4-Yang"), ("gtrg", "GTR+G")):
        if key not in legs:
            continue
        t = time.time()
        r = evidence(ds, "12|34", model=mdl, register="R2", minutes=a.minutes, procs=a.procs)
        c = r.certificate
        rec = leg_record(r, t)
        out["legs"][key] = rec
        print(f"RESULT {key} model={mdl} minutes={a.minutes} procs={a.procs} register={r.register} "
              f"interval=[{r.interval[0]}, {r.interval[1]}] width={r.width} leaves={rec['leaves']} "
              f"gate={(c.get('partition_gate') or {}).get('passed')} pinned={json.dumps(c.get('pinned_point'))} wall={rec['wall_s']}s {stamp()}", flush=True)
    out["producer"]["finished_utc"] = stamp()
    with open(a.out, "w") as f:
        json.dump(out, f, indent=1, default=str)
    print(f"DONE receipt {a.out} sha256 {sha_file(a.out)} {stamp()}", flush=True)


if __name__ == "__main__":
    main()
