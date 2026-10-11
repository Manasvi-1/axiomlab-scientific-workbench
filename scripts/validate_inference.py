#!/usr/bin/env python3
"""Independent ArviZ/SciPy references and prior-predictive calibration."""
import argparse
import json
import math
from pathlib import Path
import random
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'apps/axiomlab'))
import arviz as az
import numpy as np
from scipy import stats,signal
from axiomlab.core import calculate
from axiomlab.diagnostics import diagnose
from axiomlab.inference import prepare
from axiomlab.runtime import source_fingerprint


def campaign():
    if az.__version__!='0.22.0':raise RuntimeError('Pinned ArviZ 0.22.0 required.')
    diagnostic_rows=[]
    for kind in ('normal','correlated','antithetic','ties','scale','drift','cauchy'):
        for count in (1024,1025):
            rng=random.Random(1701);chains=[]
            for k in range(4):
                x=0;values=[]
                for i in range(count):
                    innovation=rng.gauss(0,1)
                    if kind=='correlated':x=.8*x+innovation
                    elif kind=='antithetic':x=-.8*x+innovation
                    elif kind=='cauchy':x=math.tan(math.pi*(rng.random()-.5))
                    else:x=innovation
                    values.append(round(x) if kind=='ties' else x*(k+1) if kind=='scale' else x+i*k/512 if kind=='drift' else x)
                chains.append(values)
            actual=diagnose(chains);a=np.array(chains)
            expected={'rank_normalized_rhat':float(az.rhat(a)),'ess_bulk':float(az.ess(a)), 'ess_tail':float(az.ess(a,method='tail'))}
            errors={key:abs(actual[key]-value)/max(abs(value),1e-12) for key,value in expected.items()}
            diagnostic_rows.append({'kind':kind,'draws':count,'actual':actual,'reference':expected,'relative_errors':errors,'passed':max(errors.values())<1e-8})
    base=json.loads((ROOT/'apps/axiomlab/examples/gw_joint_inference.json').read_text());joint=[]
    for seed in (2026,65537,104729):
        for shape,precision in ((3,.5),(3,10),(10,.5),(10,10)):
            spec={**base,'seed':seed,'prior_shape':shape,'prior_precision':precision};report=calculate(spec)
            a=report['result']['analytic'];df=a['amplitude_student_t_df'];scale=a['amplitude_student_t_scale'];center=a['amplitude_mean'];an=a['posterior_shape'];bn=a['posterior_scale']
            refs={'amplitude_mean':float(stats.t.mean(df,loc=center,scale=scale)), 'amplitude_variance':float(stats.t.var(df,loc=center,scale=scale)),
                  'noise_variance_mean':float(stats.invgamma.mean(an,scale=bn)),'noise_variance_variance':float(stats.invgamma.var(an,scale=bn))}
            h=np.array(spec['template']);d=np.array(spec['data']);kn=precision+float(h@h);mn=(precision*spec['prior_mean']+float(h@d))/kn
            independent_bn=spec['prior_scale']+.5*(float((d-mn*h)@(d-mn*h))+precision*(mn-spec['prior_mean'])**2)
            errors={key:abs(a[key]-value)/max(abs(value),1e-12) for key,value in refs.items()}
            errors['independent_posterior_scale']=abs(bn-independent_bn)/bn
            tail=(1-spec['credible_level'])/2
            intervals={'amplitude':stats.t.ppf([tail,1-tail],df,loc=center,scale=scale).tolist(),
                       'noise_variance':stats.invgamma.ppf([tail,1-tail],an,scale=bn).tolist()}
            interval_errors={name:max(abs(x-y) for x,y in zip(report['result']['sampling'][name]['credible_interval'],interval))/math.sqrt(a['amplitude_variance'] if name=='amplitude' else a['noise_variance_variance']) for name,interval in intervals.items()}
            joint.append({'seed':seed,'shape':shape,'precision':precision,'status':report['status'],'moment_relative_errors':errors,'interval_reference':intervals,'interval_error_in_sigma':interval_errors,
                'passed':report['status']=='VERIFIED' and max(errors.values())<1e-10 and max(interval_errors.values())<.12})
    conditioning=[]
    for n in (32,63,128,512):
        for alpha in (0,.01,.25,1):
            spec={'tool':'gw_conditioning','data':[math.sin(i*.37) for i in range(n)],'template':[math.cos(i*.19) for i in range(n)],'taper_alpha':alpha,'noise_model':'white_gaussian_known_variance','noise_variance':.5,'data_source':'synthetic-conditioning-v1'}
            r=calculate(spec);out=r['result'];w=signal.windows.tukey(n,alpha,sym=True)
            reference=signal.correlate(np.array(spec['data'])*w,np.array(spec['template'])*w,mode='full',method='direct')
            error=float(np.max(np.abs(reference-np.array(out['linear_correlation']))));window_error=float(np.max(np.abs(w-np.array(out['window']))))
            conditioning.append({'n':n,'alpha':alpha,'maximum_correlation_error':error,'maximum_window_error':window_error,'passed':r['status']=='VERIFIED' and error<1e-9 and window_error<1e-12})
    # Coverage checks an exact declared model, not the real detector noise law.
    rng=random.Random(449);covered_a=covered_v=0;trials=256
    for _ in range(trials):
        v=base['prior_scale']/rng.gammavariate(base['prior_shape'],1)
        a=rng.gauss(base['prior_mean'],math.sqrt(v/base['prior_precision']))
        spec={**base,'data':[a*h+rng.gauss(0,math.sqrt(v)) for h in base['template']]}
        *_,mn,kn,an,bn,lineage=prepare(spec)
        ai=stats.t.ppf([.05,.95],2*an,loc=mn,scale=math.sqrt(bn/(an*kn)));vi=stats.invgamma.ppf([.05,.95],an,scale=bn)
        covered_a+=int(ai[0]<=a<=ai[1]);covered_v+=int(vi[0]<=v<=vi[1])
    coverage={'trials':trials,'nominal':.9,'amplitude':covered_a/trials,'noise_variance':covered_v/trials,'absolute_tolerance':.08,
        'scope':'Seeded prior-predictive coverage of exact SciPy intervals; empirical Gibbs intervals separately compared above.'}
    checks={'diagnostics_reference':all(r['passed'] for r in diagnostic_rows),'joint_reference':all(r['passed'] for r in joint),
        'conditioning_reference':all(r['passed'] for r in conditioning),'prior_predictive_coverage':abs(coverage['amplitude']-.9)<.08 and abs(coverage['noise_variance']-.9)<.08,
        'scale_disagreement_detected':all(r['actual']['rank_normalized_rhat']>1.01 for r in diagnostic_rows if r['kind']=='scale'),
        'drift_detected':all(r['actual']['rank_normalized_rhat']>1.01 for r in diagnostic_rows if r['kind']=='drift')}
    return {'schema_version':1,'implementation':source_fingerprint(),'reference_versions':{'arviz':az.__version__,'numpy':np.__version__,'scipy':__import__('scipy').__version__},
            'diagnostics':diagnostic_rows,'joint':joint,'conditioning':conditioning,'coverage':coverage,'checks':checks}


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',default='reports/inference-validation.json');args=p.parse_args()
    report=campaign();path=Path(args.output);path.parent.mkdir(parents=True,exist_ok=True);path.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'checks':report['checks'],'coverage':report['coverage']}));return int(not all(report['checks'].values()))
if __name__=='__main__':raise SystemExit(main())
