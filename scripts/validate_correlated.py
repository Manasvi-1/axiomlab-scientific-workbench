#!/usr/bin/env python3
"""AR(1) matrix reference and fixed-trial simultaneous coverage evidence."""
import argparse
import json
import math
from pathlib import Path
import random
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'apps/axiomlab'))
import numpy as np
from scipy import stats
from axiomlab.core import calculate
from axiomlab.confidence import exact_lower
from axiomlab.inference import prepare
from axiomlab.runtime import source_fingerprint

TRIALS=4096
SEED=71829
RHOS=(-.8,0,.8)
LEVEL=.99
FAMILY_CONFIDENCE=.99
MINIMUM_COVERAGE=.98


def simulated(spec,rng,rho,a,v):
    noise=[rng.gauss(0,math.sqrt(v))]
    for _ in range(1,len(spec['template'])):noise.append(rho*noise[-1]+rng.gauss(0,math.sqrt(v*(1-rho*rho))))
    return [a*h+e for h,e in zip(spec['template'],noise)]


def model(base,rho,data):
    return {**base,'data':data,'noise_model':'stationary_gaussian_ar1_unknown_variance',
        'noise_correlation':rho,'correlation_source':'declared-ar1-covariance-v1'}


def campaign():
    base=json.loads((ROOT/'apps/axiomlab/examples/gw_joint_inference.json').read_text());base['credible_level']=LEVEL
    reference=[]
    for n in (32,63,128):
        h=np.sin(np.arange(n)*.19)+.3;d=np.cos(np.arange(n)*.37)
        for rho in (-.95,-.8,0,.8,.95):
            spec=model({**base,'template':h.tolist()},rho,d.tolist());*_,mn,kn,an,bn,lineage=prepare(spec)
            index=np.arange(n);cov=rho**np.abs(index[:,None]-index[None,:]);inverse=np.linalg.solve(cov,np.column_stack((h,d)))
            independent_kn=base['prior_precision']+float(h@inverse[:,0]);independent_mn=(base['prior_precision']*base['prior_mean']+float(h@inverse[:,1]))/independent_kn
            residual=d-independent_mn*h;independent_bn=base['prior_scale']+.5*(float(residual@np.linalg.solve(cov,residual))+base['prior_precision']*(independent_mn-base['prior_mean'])**2)
            errors={'precision':abs(kn-independent_kn)/kn,'center':abs(mn-independent_mn)/max(abs(mn),1),'scale':abs(bn-independent_bn)/bn}
            reference.append({'n':n,'rho':rho,'relative_errors':errors,'passed':max(errors.values())<1e-9})
    gibbs=[]
    for rho in RHOS:
        for seed in (2026,104729):
            rng=random.Random(seed);spec=model({**base,'seed':seed},rho,simulated(base,rng,rho,1.5,.49));report=calculate(spec)
            a=report['result']['analytic'];tails=[.005,.995]
            intervals={'amplitude':stats.t.ppf(tails,a['amplitude_student_t_df'],loc=a['amplitude_mean'],scale=a['amplitude_student_t_scale']).tolist(),
                'noise_variance':stats.invgamma.ppf(tails,a['posterior_shape'],scale=a['posterior_scale']).tolist()}
            errors={name:max(abs(x-y) for x,y in zip(report['result']['sampling'][name]['credible_interval'],interval))/math.sqrt(a['amplitude_variance'] if name=='amplitude' else a['noise_variance_variance']) for name,interval in intervals.items()}
            gibbs.append({'rho':rho,'seed':seed,'status':report['status'],'interval_error_in_sigma':errors,'passed':report['status']=='VERIFIED' and max(errors.values())<.25})
    rows=[];wrong=0;truth_rows=[]
    # Fixed trial count, seeds, population and gates above are not tuned to results.
    base={**base,'template':[1.0]*64};rng=random.Random(SEED)
    for rho in RHOS:
        counts={'amplitude':0,'noise_variance':0}
        for trial in range(TRIALS):
            v=base['prior_scale']/rng.gammavariate(base['prior_shape'],1);a=rng.gauss(base['prior_mean'],math.sqrt(v/base['prior_precision']))
            data=simulated(base,rng,rho,a,v);spec=model(base,rho,data);*_,mn,kn,an,bn,lineage=prepare(spec)
            tail=(1-LEVEL)/2
            ai=stats.t.ppf([tail,1-tail],2*an,loc=mn,scale=math.sqrt(bn/(an*kn)));vi=stats.invgamma.ppf([tail,1-tail],an,scale=bn)
            counts['amplitude']+=int(ai[0]<=a<=ai[1]);counts['noise_variance']+=int(vi[0]<=v<=vi[1])
            if rho==.8:
                *_,wm,wk,wa,wb,lineage=prepare({**base,'data':data})
                wi=stats.t.ppf([tail,1-tail],2*wa,loc=wm,scale=math.sqrt(wb/(wa*wk)));wrong+=int(wi[0]<=a<=wi[1])
        for parameter,k in counts.items():rows.append({'id':f"rho-{str(rho).replace('-','minus').replace('.','p')}-{parameter}",'successes':k,'trials':TRIALS})
    request={'tool':'calibration_bound','groups':rows,'family_confidence_level':FAMILY_CONFIDENCE,'minimum_coverage':MINIMUM_COVERAGE,
        'evidence_source':'seeded-ar1-prior-predictive-71829','trial_assumption':'independent_fixed_trials_per_group',
        'scope':'Exact 99% reference posterior intervals, stationary Gaussian AR(1), three known correlations, proper declared NIG prior and fixed 64-sample constant template. Not empirical Gibbs-tail coverage or observational validation.'}
    evidence=calculate(request)
    wrong_request={**request,'groups':[{'id':'misspecified-white-amplitude','successes':wrong,'trials':TRIALS}]};negative=calculate(wrong_request)
    bound_references=[]
    for n,k in ((1,0),(1,1),(30,20),(64,1),(64,63),(4096,4055),(8192,8110)):
        for groups in (1,6,8):
            alpha=(1-FAMILY_CONFIDENCE)/groups;actual=exact_lower(k,n,alpha);expected=0 if k==0 else float(stats.beta.ppf(alpha,k,n-k+1))
            bound_references.append({'n':n,'k':k,'groups':groups,'absolute_error':abs(actual-expected),'passed':abs(actual-expected)<1e-10})
    for row in evidence['result']['groups']:
        expected=float(stats.beta.ppf((1-FAMILY_CONFIDENCE)/len(rows),row['successes'],row['trials']-row['successes']+1))
        bound_references.append({'group':row['id'],'absolute_error':abs(row['lower_confidence_bound']-expected),'passed':abs(row['lower_confidence_bound']-expected)<1e-10})
    checks={'matrix_reference':all(r['passed'] for r in reference),'gibbs_reference':all(r['passed'] for r in gibbs),
        'exact_bound_reference':all(r['passed'] for r in bound_references),'simultaneous_coverage_lower_bounds':evidence['status']=='VERIFIED',
        'correlation_misspecification_rejected':negative['status']=='REJECTED' and wrong/TRIALS<.95,
        'insufficient_evidence_rejected':calculate({**request,'groups':[{'id':'tiny-study','successes':10,'trials':10}]})['status']=='REJECTED'}
    return {'schema_version':1,'implementation':source_fingerprint(),'fixed_design':{'trials_per_correlation':TRIALS,'seed':SEED,'rho_grid':list(RHOS),'posterior_level':LEVEL,'family_confidence_level':FAMILY_CONFIDENCE,'minimum_coverage':MINIMUM_COVERAGE},
        'reference_versions':{'numpy':np.__version__,'scipy':__import__('scipy').__version__},'matrix_reference':reference,'gibbs_reference':gibbs,
        'bound_reference':bound_references,'evidence_request':request,'evidence_report':evidence,'misspecified_white_report':negative,'checks':checks,
        'limits':['Exact-interval prior-predictive calibration is separate from six finite Gibbs-interval reference comparisons.',
            'A declared 99% simultaneous confidence procedure does not establish universal 99% scientific correctness.','Fixed seeds test reproducibility; coverage interpretation assumes independent realizations of the declared population.']}


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',default='reports/correlated-confidence.json');args=p.parse_args()
    r=campaign();path=Path(args.output);path.parent.mkdir(parents=True,exist_ok=True);path.write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'checks':r['checks'],'coverage':r['evidence_report']['result']['groups'],'misspecified_white':r['misspecified_white_report']['result']['groups']}));return int(not all(r['checks'].values()))
if __name__=='__main__':raise SystemExit(main())
