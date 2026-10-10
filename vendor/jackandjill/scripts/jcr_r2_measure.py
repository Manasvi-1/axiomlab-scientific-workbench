#!/usr/bin/env python3
"""Measured JC+R R2 enclosures (lanes.jcr_r2) with a PRODUCER block.

Runs the certified JC+R enclosure through the front door
(px.evidence(register='R2')) on prefixes of the pinned tRNA-Gln quartet
(the first L usable sites, the battery's own prefix rule) and on the full
quartet, at stated rate-class counts and process counts, and records per
leg: the grid (nodes per axis, outer-stick nodes, certified points), the
wall, the register delivered, the certified ln Z enclosure, the relative
width (Z_hi - Z_lo)/Z_lo as an exact-rational-derived float, the exact
containment verdict where the exact JC+R micro register reaches (the
pinned micro engine's rational must lie inside the enclosure), and the
verifier's verdict.  Every number in the receipt is emitted by this
script; nothing is typed.  The PRODUCER block names the package state
(git head, branch, dirty flag with the dirty file list when any), the
engine / rigor-doc / micro-engine / fixture shas, and the platform --
never the producing host's name or its load.  Shipping (pins/ under
`scripts/ship_r2_receipts.py --prefix JCR_R2_MEASURE_`) refuses a
receipt cut from a dirty tree and strips the launch line's host paths.

    python3 -m scripts.jcr_r2_measure --legs 12:2,16:2,30:2 --procs 32 \
        --out receipt.json
"""
import argparse, hashlib, json, os, platform, subprocess, sys, time
from datetime import datetime, timezone
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.dirname(HERE)
sys.path.insert(0, PKG)
import phyloexact as px                                   # noqa: E402
from phyloexact.evidence import evidence                  # noqa: E402
from phyloexact.verify import verify_certificate          # noqa: E402
from phyloexact.validate import _trnaq_prefix_dataset     # noqa: E402
from phyloexact.router import jcr_feasible                # noqa: E402
from phyloexact.lanes import jcr as ljcr, jcr_r2          # noqa: E402
from phyloexact.lanes._pins import pin_path, pin_sha256   # noqa: E402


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


def leg(L, r, procs, verify=True):
    ds, full = _trnaq_prefix_dataset(L)
    if L >= full.N:
        ds = full
    t0 = time.time()
    rep = evidence(ds, "12|34", f"JC+R{r}", register="R2", procs=procs)
    wall = time.time() - t0
    c = rep.certificate
    lo, hi = Fraction(c["enclosure"]["Z_lo"]), Fraction(c["enclosure"]["Z_hi"])
    row = {
        "N": ds.N, "r": r, "dataset_sha256": ds.sha256, "procs": procs,
        "gl_nodes_per_axis": c["node_count"]["gl_nodes_per_axis"],
        "outer_stick_nodes": c["node_count"]["outer_stick_nodes"],
        "grid_points": c["node_count"]["total_grid_points"],
        "classes": c["engine"]["stats"]["classes"],
        "wall_s": round(wall, 2), "lane_wall_s": c["engine"]["stats"]["wall_s"],
        "register": rep.register, "one_sided": rep.one_sided,
        "logZ_enclosure": c["enclosure"]["logZ_enclosure"],
        "logZ_lo_float": c["enclosure"]["logZ_lo_float"],
        "logZ_hi_float": c["enclosure"]["logZ_hi_float"],
        "rel_width": float((hi - lo) / lo) if lo > 0 else None,
        "Z_lo": c["enclosure"]["Z_lo"], "Z_hi": c["enclosure"]["Z_hi"],
    }
    okf, why = jcr_feasible(ds.N, r)
    if okf:
        t0 = time.time()
        Z = ljcr.jcr_evidence(ds.fold_counts((0, 1, 2, 3)), r)["Z"]
        row["exact_micro"] = {"contained": bool(lo <= Z <= hi), "wall_s": round(time.time() - t0, 2),
                              "Z": f"{Z.numerator}/{Z.denominator}"}
    else:
        row["exact_micro"] = {"contained": None, "skipped": why}
    if verify:
        t0 = time.time()
        v = verify_certificate(c, dataset=ds)
        row["verify"] = {"ok": v["ok"], "n_performed": v["n_performed"], "wall_s": round(time.time() - t0, 2),
                         "containment": next((x["status"] for x in v["checks"]
                                              if "containment" in x["check"] or "contained" in x["check"]), None)}
    return row, c


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--legs", required=True, help="comma-separated L:r pairs, e.g. 12:2,16:2,30:2")
    ap.add_argument("--procs", type=int, default=32)
    ap.add_argument("--out", required=True)
    ap.add_argument("--no-certs", action="store_true")
    a = ap.parse_args()
    import flint
    producer = {
        "script": os.path.relpath(os.path.abspath(__file__), PKG), "script_sha256": sha_file(__file__),
        **git_info(),
        "engine": {"path": "phyloexact/lanes/jcr_r2.py", "sha256": sha_file(jcr_r2.ENGINE_PATH)},
        "rigor_doc": {"path": "phyloexact/lanes/RIGOR_JCR_R2.md", "sha256": sha_file(jcr_r2.RIGOR_PATH)},
        "exact_micro_engine_sha256": pin_sha256("jcr_engine"),
        "fixture": {"path": "pins/phylo_gkz/realdata/trnaq_quartet.fasta", "sha256": pin_sha256("trnaq_fasta")},
        "python": platform.python_version(), "platform": platform.platform(),
        "python_flint": flint.__version__, "cores_logical": os.cpu_count(),
        "launch": " ".join(sys.argv), "started_utc": stamp(),
    }
    print("PRODUCER " + json.dumps(producer, sort_keys=True), flush=True)
    legs = [tuple(int(v) for v in s.split(":")) for s in a.legs.split(",")]
    rows, certs = [], {}
    for L, r in legs:
        print(f"[{stamp()}] leg N={L} r={r} procs={a.procs} ...", flush=True)
        row, c = leg(L, r, a.procs)
        row["finished_utc"] = stamp()
        rows.append(row)
        certs[f"N{row['N']}_r{r}"] = c
        print(f"[{stamp()}]   -> {row['register']} wall={row['wall_s']}s grid={row['grid_points']:.3e} "
              f"lnZ={row['logZ_enclosure']} relw={row['rel_width']} exact={row['exact_micro'].get('contained')} "
              f"verify={row.get('verify', {}).get('ok')}", flush=True)
        doc = {"producer": producer, "finished_utc": stamp(), "legs": rows}
        if not a.no_certs:
            doc["certificates"] = certs
        with open(a.out, "w") as fh:
            json.dump(doc, fh, indent=1, default=str)
    print(f"[{stamp()}] receipt -> {a.out}", flush=True)


if __name__ == "__main__":
    main()
