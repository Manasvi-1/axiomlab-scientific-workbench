#!/usr/bin/env python3
"""Show correct coverage and deliberate overconfidence from a wrong PSD.

Noise is drawn in the time domain, independently of the frequency-domain
noise generator in gw.py. This is a white-noise amplitude model, not an
observational detector pipeline.
"""
import argparse
import json
import math
from pathlib import Path
import platform
import random
import sys
from statistics import NormalDist

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'apps/axiomlab'))
from axiomlab.core import calculate
from axiomlab.gw import wilson
from axiomlab.runtime import source_fingerprint

CASES={'calibrated':(1,1), 'understated_noise':(2,1), 'corrected_noise':(2,4)}

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--output',default='reports/gw-robustness.json')
    args=parser.parse_args()
    spec=json.loads((ROOT/'apps/axiomlab/examples/gw_amplitude.json').read_text())
    spec.update(prior_mean=0,prior_sigma=1)
    n=len(spec['template'])
    # Unit-variance white samples have a one-sided interior-bin PSD of 2/fs.
    spec['psd']=[2/spec['sample_rate_hz']]*(n//2+1)
    trials=512
    rng=random.Random(65537)
    results={name:{'covered':0,'numerical_contracts_passed':0,'ranks':[]} for name in CASES}
    for _ in range(trials):
        truth=rng.gauss(0,1)
        white=[rng.gauss(0,1) for _ in range(n)]
        for name,(noise_std,psd_scale) in CASES.items():
            request={**spec,'data':[truth*h+noise_std*z for h,z in zip(spec['template'],white)],
                     'psd':[value*psd_scale for value in spec['psd']]}
            report=calculate(request)
            row=results[name]
            row['numerical_contracts_passed']+=report['status']=='VERIFIED'
            value=report['result']
            row['covered']+=value['credible_interval'][0]<=truth<=value['credible_interval'][1]
            row['ranks'].append(NormalDist(value['posterior_mean'],value['posterior_sigma']).cdf(truth))
    for name,row in results.items():
        row['coverage']=row['covered']/trials
        row['coverage_wilson_95']=wilson(row['covered'],trials)
        ranks=sorted(row.pop('ranks'))
        row['rank_ks']=max(max((i+1)/trials-x,x-i/trials) for i,x in enumerate(ranks))
        row['true_noise_std'],row['assumed_psd_scale']=CASES[name]
    def includes_nominal(name):
        lo,hi=results[name]['coverage_wilson_95']
        return lo<=.9<=hi
    checks={
        'all_numerical_contracts_pass':all(r['numerical_contracts_passed']==trials for r in results.values()),
        'calibrated_coverage':includes_nominal('calibrated'),
        'corrected_coverage':includes_nominal('corrected_noise'),
        'negative_control_detects_overconfidence':results['understated_noise']['coverage_wilson_95'][1]<.9,
        'corrected_coverage_improves':results['corrected_noise']['coverage']>results['understated_noise']['coverage'],
    }
    data={'schema_version':1,'seed':65537,'trials_per_case':trials,'python':platform.python_version(),
          'implementation':source_fingerprint(),'cases':results,'checks':checks,
          'scope':'Prior-predictive fixed-template signed amplitude with independently drawn white time-domain noise. Deliberately wrong PSD retains numerical agreement while losing interval coverage. No real-detector claim.'}
    path=ROOT/args.output;path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(data,indent=2)+'\n')
    print(json.dumps({k:v for k,v in data.items() if k!='implementation'},indent=2))
    return 0 if all(checks.values()) else 1

if __name__=='__main__':raise SystemExit(main())
