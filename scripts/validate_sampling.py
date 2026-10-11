#!/usr/bin/env python3
"""Seeded four-chain sampler matrix with analytic and independent-draw controls."""
import argparse
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'apps/axiomlab'))
from axiomlab.core import calculate
from axiomlab.runtime import source_fingerprint


def campaign():
    base=json.loads((ROOT/'apps/axiomlab/examples/gw_amplitude.json').read_text());rows=[]
    for seed in (2026,65537,104729,8675309):
        for prior in (.5,1,10):
            spec={**base,'tool':'gw_sampler','seed':seed,'prior_sigma':prior}
            rows.append({'seed':seed,'prior_sigma':prior,'report':calculate(spec)})
    bad=calculate({**base,'tool':'gw_sampler','proposal_scale':.001})
    checks={'reference_matrix':all(r['report']['status']=='VERIFIED' for r in rows),
            'stuck_sampler_rejected':bad['status']=='REJECTED'}
    return {'schema_version':1,'implementation':source_fingerprint(),'cases':rows,'checks':checks,
            'scope':'One-amplitude normal likelihood/prior; four Metropolis chains, moment and split-chain diagnostics, independent Normal draws. No multidimensional convergence claim.'}


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',default='reports/sampling-validation.json');args=p.parse_args()
    report=campaign();path=Path(args.output);path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'checks':report['checks'],'cases':len(report['cases'])}))
    return int(not all(report['checks'].values()))


if __name__=='__main__':raise SystemExit(main())
