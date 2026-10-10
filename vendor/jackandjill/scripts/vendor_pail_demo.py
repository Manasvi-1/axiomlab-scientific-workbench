#!/usr/bin/env python3
"""Vendor the eighteen-locus PAIL demonstration (quartet fastas + the
archived exact JC69 R1 evidences per topology) into pins/pail_demo/ as
PAIL_DEMO_JC_R1.json with a producer block and, per archived value, the
sha256 of the source record it was read from.  Source names are recorded
record-relative (no host paths).

    python3 scripts/vendor_pail_demo.py --source <quartet_model_test dir>
"""
import argparse, hashlib, json, os, sys
from datetime import datetime, timezone

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.dirname(HERE)
DEST = os.path.join(PKG, "pins", "pail_demo")
TOPOS = ("12|34", "13|24", "14|23")


def sha(b):
    return hashlib.sha256(b).hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--source", required=True)
    a = ap.parse_args()
    res_dir = os.path.join(a.source, "results", "full")
    fa_dir = os.path.join(a.source, "data", "quartet_fasta")
    os.makedirs(DEST, exist_ok=True)
    loci = {}
    names = sorted({f.split("__")[0] for f in os.listdir(res_dir) if f.endswith("__JC.json")})
    for name in names:
        fa_src = os.path.join(fa_dir, f"{name}.quartet.fasta")
        raw = open(fa_src, "rb").read()
        open(os.path.join(DEST, f"{name}.quartet.fasta"), "wb").write(raw)
        legs = {}
        taxa = None
        for t in TOPOS:
            rec_name = f"{name}__{t.replace('|', '-')}__JC.json"
            rb = open(os.path.join(res_dir, rec_name), "rb").read()
            rec = json.loads(rb)
            if rec.get("register") != "R1" or rec.get("model") != "JC69" and not str(rec.get("model", "")).startswith("JC"):
                sys.exit(f"{rec_name}: not an R1 JC69 record ({rec.get('register')}, {rec.get('model')})")
            legs[t] = {"num": str(rec["fraction_num"]), "den": str(rec["fraction_den"]),
                       "logZ": rec.get("logZ"), "source_relpath": f"quartet_model_test/results/full/{rec_name}",
                       "record_sha256": sha(rb), "computed_at": rec.get("computed_at")}
            taxa = rec.get("taxa", taxa)
        loci[name] = {"fasta": f"pins/pail_demo/{name}.quartet.fasta", "fasta_sha256": sha(raw),
                      "fasta_source_relpath": f"quartet_model_test/data/quartet_fasta/{name}.quartet.fasta",
                      "taxa": taxa, "JC69_R1": legs}
    out = {"producer": {"script": os.path.relpath(os.path.abspath(__file__), PKG),
                        "script_sha256": sha(open(__file__, "rb").read()),
                        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")},
           "provenance": ("the eighteen-locus PAIL demonstration: exact R1 JC69 evidences per unrooted "
                          "quartet topology (register R1) read from the record's per-(locus, topology) "
                          "result files, each named record-relative with its sha256; fastas byte-identical"),
           "n_loci": len(loci), "loci": loci}
    p = os.path.join(DEST, "PAIL_DEMO_JC_R1.json")
    with open(p, "w") as f:
        json.dump(out, f, indent=1)
    print(f"{len(loci)} loci -> {p} sha256 {sha(open(p, 'rb').read())}")


if __name__ == "__main__":
    main()
