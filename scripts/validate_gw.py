#!/usr/bin/env python3
"""Seeded prior-predictive amplitude calibration; no observational claim."""
import argparse, json, math, platform, random, sys
from pathlib import Path
from statistics import NormalDist
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'apps/axiomlab'))
from axiomlab.core import calculate
from axiomlab.gw import fft, prepare, noise_spectrum, wilson
from axiomlab.runtime import source_fingerprint, POLICY

def main():
 parser=argparse.ArgumentParser();parser.add_argument('--output',default='reports/gw-validation.json');args=parser.parse_args()
 spec=json.loads((ROOT/'apps/axiomlab/examples/gw_amplitude.json').read_text());spec.update(prior_mean=0,prior_sigma=1)
 p=prepare(spec);rng=random.Random(104729);ranks=[];covered=0;verified=0;trials=512
 for _ in range(trials):
  truth=rng.gauss(0,1);spectrum=noise_spectrum(p,rng)
  for k in p['bins']:spectrum[p['n']-k]=spectrum[k].conjugate()
  noise=[z.real*p['fs'] for z in fft(spectrum,True)]
  request={**spec,'data':[truth*h+n for h,n in zip(spec['template'],noise)]}
  report=calculate(request);verified+=report['status']=='VERIFIED';result=report['result']
  covered+=result['credible_interval'][0]<=truth<=result['credible_interval'][1]
  ranks.append(NormalDist(result['posterior_mean'],result['posterior_sigma']).cdf(truth))
 ranks.sort();ks=max(max((i+1)/trials-x,x-i/trials) for i,x in enumerate(ranks));threshold=1.63/math.sqrt(trials)
 interval=wilson(covered,trials);checks={'every_numerical_contract_passes':verified==trials,'rank_uniformity_99_percent_asymptotic':ks<threshold,'nominal_coverage_in_wilson_95':interval[0]<=.9<=interval[1]}
 data={'schema_version':1,'seed':104729,'trials':trials,'python':platform.python_version(),'implementation':source_fingerprint(),'policy':POLICY,'checks':checks,'covered':covered,'observed_90_percent_coverage':covered/trials,'coverage_wilson_95':interval,'rank_ks_statistic':ks,'rank_ks_99_percent_asymptotic_threshold':threshold,'posterior_ranks':ranks,'scope':'Prior-predictive signed-amplitude experiment under the same known PSD Gaussian model used for inference. Tests code calibration, not physical waveform accuracy or real detector confidence.'}
 target=ROOT/args.output;target.parent.mkdir(parents=True,exist_ok=True);target.write_text(json.dumps(data,indent=2)+'\n');print(json.dumps({k:v for k,v in data.items() if k not in ('posterior_ranks','implementation','policy')},indent=2));return 0 if all(checks.values()) else 1
if __name__=='__main__':raise SystemExit(main())
