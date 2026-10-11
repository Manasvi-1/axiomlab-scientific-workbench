#!/usr/bin/env python3
"""Full-matrix references and fixed taper/AR(1) projection calibration."""
import argparse,json,math,random,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'apps/axiomlab'))
import numpy as np
from scipy.stats import norm
from axiomlab.core import calculate
from axiomlab.conditioning import tukey,ar1_quadratic
from axiomlab.runtime import source_fingerprint

TRIALS=4096;SEED=318271;LEVEL=.99

def campaign():
    reference=[]
    for n in (32,63,128,512):
        index=np.arange(n);h=np.sin(index*.31)+.7;data=np.cos(index*.17)
        for rho in (-.95,-.8,0,.8,.95):
            covariance=rho**np.abs(index[:,None]-index[None,:])
            for alpha in (0,.25,1):
                spec={'tool':'gw_conditioning','data':data.tolist(),'template':h.tolist(),'noise_model':'stationary_gaussian_ar1_known_variance','noise_variance':.49,'noise_correlation':rho,'data_source':'matrix-data','correlation_source':'declared-covariance','taper_alpha':alpha}
                r=calculate(spec);w=np.array(r['result']['window']);b=w*w*h;den=float(np.sum((w*h)**2));expected=.49*float(b@covariance@b)/den**2
                actual=r['result']['projection_variance_covariance_aware'];error=abs(actual/expected-1)
                reference.append({'n':n,'rho':rho,'alpha':alpha,'relative_error':error,'status':r['status'],'passed':r['status']=='VERIFIED' and error<1e-9})
    rows=[];negative_rows=[];statistics=[];rng=random.Random(SEED);critical=float(norm.ppf((1+LEVEL)/2))
    for rho in (-.8,0,.8):
        for alpha in (0,1):
            n=64;h=[1.0]*n;w=tukey(n,alpha);b=[x*x for x in w];den=math.fsum(b)
            known=.49*ar1_quadratic(b,rho)/den**2;wrong=.49*math.fsum(x*x for x in b)/den**2
            successes=bad=0;estimates=[]
            for _ in range(TRIALS):
                e=rng.gauss(0,.7);noise=[e]
                for i in range(1,n):e=rho*e+rng.gauss(0,.7*math.sqrt(1-rho*rho));noise.append(e)
                estimate=math.fsum(weight*(1.5+sample) for weight,sample in zip(b,noise))/den
                estimates.append(estimate)
                successes+=int(abs(estimate-1.5)<=critical*math.sqrt(known));bad+=int(abs(estimate-1.5)<=critical*math.sqrt(wrong))
            bias=float(np.mean(estimates))-1.5;ratio=float(np.var(estimates,ddof=1))/known
            statistics.append({'rho':rho,'alpha':alpha,'analytic_variance':known,'empirical_variance_ratio':ratio,'bias':bias,'bias_in_standard_errors':bias/math.sqrt(known/TRIALS),'passed':abs(ratio-1)<.1 and abs(bias)/math.sqrt(known/TRIALS)<4})
            rows.append({'id':f'rho-{rho}-alpha-{alpha}','successes':successes,'trials':TRIALS})
            if rho==.8:negative_rows.append({'id':f'ignored-correlation-alpha-{alpha}','successes':bad,'trials':TRIALS})
    request={'tool':'calibration_bound','groups':rows,'family_confidence_level':.99,'minimum_coverage':.98,'evidence_source':'fixed-taper-ar1-318271','trial_assumption':'independent_fixed_trials_per_group','scope':'99% Gaussian zero-lag tapered projection intervals; fixed 64-sample constant template, amplitude 1.5, marginal variance 0.49, known stationary AR(1) correlations and fixed taper grid. Synthetic population only.'}
    evidence=calculate(request);negative=calculate({**request,'groups':negative_rows})
    checks={'matrix_reference':all(r['passed'] for r in reference),'variance_and_bias':all(r['passed'] for r in statistics),'simultaneous_coverage_lower_bounds':evidence['status']=='VERIFIED','ignored_correlation_rejected':negative['status']=='REJECTED' and all(r['observed_coverage']<.95 for r in negative['result']['groups'])}
    return {'schema_version':1,'implementation':source_fingerprint(),'fixed_design':{'seed':SEED,'trials_per_group':TRIALS,'rho_grid':[-.8,0,.8],'taper_grid':[0,1],'nominal_level':LEVEL,'family_confidence_level':.99,'minimum_coverage':.98,'variance_relative_tolerance':.1,'bias_standard_error_limit':4},'reference_versions':{'numpy':np.__version__,'scipy':__import__('scipy').__version__},'matrix_reference':reference,'projection_statistics':statistics,'evidence_request':request,'evidence_report':evidence,'ignored_correlation_report':negative,'checks':checks,'limits':['Known stationary covariance and fixed synthetic population only.','Projection is not generalized least squares or a detection statistic.','No observational authentication, arbitrary covariance, PSD whitening or lag-search false-alarm claim.']}

def main():
    p=argparse.ArgumentParser();p.add_argument('--output',default='reports/conditioning-validation.json');args=p.parse_args();r=campaign();path=Path(args.output);path.parent.mkdir(parents=True,exist_ok=True);path.write_text(json.dumps(r,indent=2,allow_nan=False)+'\n');print(json.dumps({'checks':r['checks'],'coverage':r['evidence_report']['result']['groups'],'negative':r['ignored_correlation_report']['result']['groups']}));return int(not all(r['checks'].values()))
if __name__=='__main__':raise SystemExit(main())
