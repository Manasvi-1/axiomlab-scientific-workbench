#!/usr/bin/env python3
"""Independent numerical references and fixed one-step forecast calibration."""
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
from axiomlab.inference import prepare,predictive_parameters
from axiomlab.student_t import student_t_quantile,student_t_cdf
from axiomlab.runtime import source_fingerprint
from validate_correlated import model,simulated

TRIALS=4096
SEED=93721
RHOS=(-.8,0,.8)
LEVEL=.99


def campaign():
    quantiles=[]
    for df in (36,36.000001,64,127.999,128,129,256,1000,10000,1000000,2000512):
        for p in (.005,.025,.25,.5,.75,.975,.995):
            actual=student_t_quantile(p,df)
            error=abs(actual-float(stats.t.ppf(p,df)))
            cdf_error=abs(student_t_cdf(actual,df)-float(stats.t.cdf(actual,df)))
            quantiles.append({'df':df,'p':p,'quantile_error':error,'cdf_error':cdf_error,'passed':error<1e-9 and cdf_error<3e-12})
    cdf_grid=[]
    for df in (36,127.999,128,2000512):
        for x in (-8,-4,-1,0,1,4,8):
            error=abs(student_t_cdf(x,df)-float(stats.t.cdf(x,df)))
            cdf_grid.append({'df':df,'x':x,'absolute_error':error,'passed':error<3e-12})
    base=json.loads((ROOT/'apps/axiomlab/examples/gw_correlated_inference.json').read_text())
    base.update(prediction_mode='ar1_next_sample',credible_level=LEVEL,probe_template=.7)
    matrix=[];gibbs=[]
    for rho in (-.95,-.8,0,.8,.95):
        n=len(base['data']);spec={**base,'noise_correlation':rho}
        *_,mn,kn,an,bn,lineage=prepare(spec)
        mode,x,offset,nf,center,factor,q,amp_scale,scale=predictive_parameters(spec,mn,kn,an,bn,.7,LEVEL)
        index=np.arange(n);cov=rho**np.abs(index[:,None]-index[None,:]);cross=rho**(n-index)
        weights=np.linalg.solve(cov,cross)
        independent_offset=float(weights@np.array(spec['data']))
        independent_x=.7-float(weights@np.array(spec['template']))
        independent_nf=1-float(cross@weights)
        errors=[abs(offset-independent_offset),abs(x-independent_x),abs(nf-independent_nf)]
        matrix.append({'rho':rho,'maximum_absolute_error':max(errors),'passed':max(errors)<1e-9})
        for seed in (2026,104729):
            r=calculate({**spec,'seed':seed});out=r['result'];pred=out['predictive']
            expected=stats.t.ppf([.005,.995],2*an,loc=center,scale=scale)
            interval_error=max(abs(a-b) for a,b in zip(pred['analytic_credible_interval'],expected))/scale
            empirical_error=max(abs(a-b) for a,b in zip(pred['credible_interval'],expected))/math.sqrt(pred['analytic_variance'])
            amp_expected=stats.t.ppf([.005,.995],2*an,loc=mn,scale=amp_scale)
            amp_error=max(abs(a-b) for a,b in zip(out['sampling']['amplitude']['analytic_credible_interval'],amp_expected))/amp_scale
            gibbs.append({'rho':rho,'seed':seed,'status':r['status'],'analytic_error_in_scale':max(interval_error,amp_error),'empirical_error_in_sigma':empirical_error,'passed':bool(r['status']=='VERIFIED' and max(interval_error,amp_error)<1e-9 and empirical_error<.25)})
    rows=[];wrong=0;reference_disagreements=0
    base.update(template=[1.0]*64);rng=random.Random(SEED)
    for rho in RHOS:
        successes=0
        for trial in range(TRIALS):
            v=base['prior_scale']/rng.gammavariate(base['prior_shape'],1)
            amplitude=rng.gauss(base['prior_mean'],math.sqrt(v/base['prior_precision']))
            data=simulated(base,rng,rho,amplitude,v);spec=model(base,rho,data)
            *_,mn,kn,an,bn,lineage=prepare(spec)
            mode,x,offset,nf,center,factor,q,amp_scale,scale=predictive_parameters(spec,mn,kn,an,bn,.7,LEVEL)
            future=amplitude*.7+rho*(data[-1]-amplitude)+rng.gauss(0,math.sqrt(v*(1-rho*rho)))
            passed=center-q*scale<=future<=center+q*scale
            successes+=int(passed)
            ref=stats.t.ppf([.005,.995],2*an,loc=center,scale=scale)
            reference_disagreements+=int(passed!=bool(ref[0]<=future<=ref[1]))
            if rho==.8:wrong+=int(mn*.7-q*scale<=future<=mn*.7+q*scale)
        rows.append({'id':f'forecast-rho-{rho}','successes':successes,'trials':TRIALS})
    request={'tool':'calibration_bound','groups':rows,'family_confidence_level':.99,'minimum_coverage':.98,
        'evidence_source':'fixed-forecast-prior-predictive-93721','trial_assumption':'independent_fixed_trials_per_group',
        'scope':'Numerically evaluated 99% Student-t one-step predictive intervals, three declared known AR(1) correlations, proper NIG prior, fixed 64-sample constant template and next template 0.7. No observational or universal correctness claim.'}
    evidence=calculate(request)
    negative=calculate({**request,'groups':[{'id':'omitted-last-residual','successes':wrong,'trials':TRIALS}]})
    checks={'student_t_reference':all(r['passed'] for r in quantiles+cdf_grid),'conditional_covariance_reference':all(r['passed'] for r in matrix),
        'gibbs_predictive_reference':all(r['passed'] for r in gibbs),'independent_interval_classifications':reference_disagreements==0,
        'simultaneous_coverage_lower_bounds':evidence['status']=='VERIFIED','omitted_conditioning_rejected':negative['status']=='REJECTED'}
    return {'schema_version':1,'implementation':source_fingerprint(),'fixed_design':{'trials_per_correlation':TRIALS,'seed':SEED,'rho_grid':RHOS,'predictive_level':LEVEL,'family_confidence':.99,'minimum_coverage':.98},
        'reference_versions':{'numpy':np.__version__,'scipy':__import__('scipy').__version__},'student_t_reference':quantiles,'cdf_grid':cdf_grid,'conditional_covariance_reference':matrix,
        'gibbs_reference':gibbs,'independent_classification_disagreements':reference_disagreements,'evidence_request':request,'evidence_report':evidence,'omitted_conditioning_report':negative,'checks':checks,
        'limits':['Fixed prior-predictive synthetic population; source assumptions are declared, not authenticated.','Adaptive quadrature and inversion are binary64 numerical evaluations, not rigorous interval arithmetic.','One-step forecasting does not validate multi-step trajectories or real detector noise.','Gibbs-tail checks are finite-draw comparisons, separate from analytic predictive calibration.']}


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',default='reports/prediction-validation.json');args=p.parse_args()
    report=campaign();path=Path(args.output);path.parent.mkdir(parents=True,exist_ok=True);path.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'checks':report['checks'],'coverage':report['evidence_report']['result']['groups'],'negative':report['omitted_conditioning_report']['result']['groups']}))
    return int(not all(report['checks'].values()))
if __name__=='__main__':raise SystemExit(main())
