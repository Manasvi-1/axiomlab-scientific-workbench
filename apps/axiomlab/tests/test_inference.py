import json
import math
from pathlib import Path
import random
import unittest
from axiomlab.core import InputError, ProvenanceError, calculate
from axiomlab.diagnostics import diagnose
from axiomlab.runtime import execute,replay

class InferenceTests(unittest.TestCase):
    def spec(self,name):return json.loads((Path(__file__).parents[1]/'examples'/f'{name}.json').read_text())
    def test_joint_replay(self):
        spec=self.spec('gw_joint_inference');report=execute(spec)
        self.assertEqual(report['status'],'VERIFIED');self.assertTrue(replay({'request':spec,'report':report})['reproduced'])
    def test_joint_bounds_and_model(self):
        spec=self.spec('gw_joint_inference')
        for key,value in [('noise_model','colored'),('prior_shape',2),('prior_precision',0),('prior_scale',0),('draws',513),('seed',True),('data',[0]*513),('template',[0]*64),('prior_mean',float('nan'))]:
            with self.subTest(key=key),self.assertRaises(InputError):calculate({**spec,key:value})
    def test_prior_leakage(self):
        spec=self.spec('gw_joint_inference')
        with self.assertRaises(ProvenanceError):calculate({**spec,'prior_source':spec['data_source']})
    def test_conditioning_edge_no_wrap(self):
        spec=self.spec('gw_conditioning');spec.update(data=[0]*31+[1],template=[1]+[0]*31,taper_alpha=0)
        r=calculate(spec);self.assertEqual(r['status'],'VERIFIED');out=r['result'];peak=out['lags_samples'][max(range(63),key=out['linear_correlation'].__getitem__)]
        self.assertEqual(peak,31);self.assertAlmostEqual(out['linear_correlation'][30],0,places=10)
    def test_covariance_calibration(self):
        spec=self.spec('gw_conditioning');rng=random.Random(1337);h=spec['template'];w=calculate(spec)['result']['window'];norm=sum((a*b)**2 for a,b in zip(w,h));values=[]
        for _ in range(2048):values.append(sum(wi**2*hi*rng.gauss(0,math.sqrt(spec['noise_variance'])) for wi,hi in zip(w,h))/norm)
        from statistics import variance
        expected=calculate(spec)['result']['projection_variance_covariance_aware']
        self.assertLess(abs(variance(values)/expected-1),.1)
    def test_rank_detects_scale(self):
        rng=random.Random(1701);chains=[[rng.gauss(0,k+1) for _ in range(1024)] for k in range(4)];d=diagnose(chains)
        self.assertLess(d['split_rhat'],1.01);self.assertGreater(d['rank_normalized_rhat'],1.1);self.assertLess(d['ess_tail'],400)
    def test_diagnostic_invalid(self):
        for chains in ([[1]*64,[1]*64],[[True]*64,[2]*64],[[float('inf')]*64,[2]*64],[[1]*64,[2]*65]):
            with self.assertRaises(InputError):diagnose(chains)

    def test_forecast_conditional_moments(self):
        spec={**self.spec('gw_correlated_inference'),'prediction_mode':'ar1_next_sample','probe_template':.7}
        result=calculate(spec)['result'];a=result['analytic'];p=result['predictive'];rho=spec['noise_correlation']
        x=.7-rho*spec['template'][-1]
        self.assertAlmostEqual(p['analytic_mean'],rho*spec['data'][-1]+a['amplitude_mean']*x)
        self.assertAlmostEqual(p['analytic_variance'],a['noise_variance_mean']*(1-rho*rho+x*x/a['posterior_precision']))
        self.assertLess(p['analytic_credible_interval'][0],p['analytic_mean'])
        self.assertGreater(p['analytic_credible_interval'][1],p['analytic_mean'])
    def test_prediction_mode_rejects_unsupported(self):
        for mode in ('multi_step',True,[],{}):
            with self.subTest(mode=mode),self.assertRaises(InputError):calculate({**self.spec('gw_joint_inference'),'prediction_mode':mode})
        with self.assertRaises(InputError):calculate({**self.spec('gw_joint_inference'),'prediction_mode':'ar1_next_sample'})
    def test_independent_probe_backward_contract(self):
        out=calculate(self.spec('gw_joint_inference'))['result'];p=out['predictive'];a=out['analytic']
        self.assertEqual(p['mode'],'independent_probe')
        self.assertAlmostEqual(p['analytic_mean'],a['amplitude_mean']*p['probe_template'])
        self.assertAlmostEqual(p['analytic_variance'],a['noise_variance_mean']*(1+p['probe_template']**2/a['posterior_precision']))
        self.assertEqual(len(p['credible_interval']),2)
    def test_student_t_validation_and_symmetry(self):
        from axiomlab.student_t import student_t_cdf,student_t_quantile
        for p,df in ((True,64),(.004,64),(.996,64),(.9,True),(.9,35),(.9,2000513),(.9,float('nan'))):
            with self.subTest(p=p,df=df),self.assertRaises(InputError):student_t_quantile(p,df)
        for x in (True,float('nan'),9):
            with self.assertRaises(InputError):student_t_cdf(x,64)
        self.assertEqual(student_t_quantile(.5,64),0)
        for df in (36,128,2000512):
            q=student_t_quantile(.995,df)
            self.assertAlmostEqual(student_t_quantile(.005,df),-q,places=11)
            self.assertAlmostEqual(student_t_cdf(q,df),.995,places=11)

    def test_forecast_zero_correlation_matches_probe(self):
        from axiomlab.inference import prepare,predictive_parameters
        spec={**self.spec('gw_correlated_inference'),'noise_correlation':0}
        *_,mn,kn,an,bn,lineage=prepare(spec)
        independent=predictive_parameters(spec,mn,kn,an,bn,.7,.99)
        forecast=predictive_parameters({**spec,'prediction_mode':'ar1_next_sample'},mn,kn,an,bn,.7,.99)
        self.assertEqual(independent[1:],forecast[1:])
    def test_forecast_cancelled_template_uncertainty(self):
        from axiomlab.inference import prepare,predictive_parameters
        spec={**self.spec('gw_correlated_inference'),'prediction_mode':'ar1_next_sample'}
        *_,mn,kn,an,bn,lineage=prepare(spec)
        rho=spec['noise_correlation'];probe=rho*spec['template'][-1]
        parameters=predictive_parameters(spec,mn,kn,an,bn,probe,.99)
        self.assertEqual(parameters[1],0)
        self.assertEqual(parameters[5],1-rho*rho)
        self.assertAlmostEqual(parameters[4],rho*spec['data'][-1])

    def test_correlated_taper_closed_form(self):
        spec={**self.spec('gw_conditioning'),'data':[1.5]*32,'template':[1]*32,'taper_alpha':0,'noise_model':'stationary_gaussian_ar1_known_variance','noise_correlation':.8,'correlation_source':'independent-covariance'}
        out=calculate(spec)['result'];expected=spec['noise_variance']/32**2*(32+2*math.fsum((32-k)*.8**k for k in range(1,32)))
        self.assertAlmostEqual(out['projection_variance_covariance_aware'],expected)
        self.assertAlmostEqual(out['projection_amplitude'],1.5)
    def test_correlated_taper_zero_matches_white(self):
        spec=self.spec('gw_conditioning');white=calculate(spec)['result'];ar=calculate({**spec,'noise_model':'stationary_gaussian_ar1_known_variance','noise_correlation':0,'correlation_source':'independent-covariance'})['result']
        for key in ('projection_amplitude','projection_variance_covariance_aware','linear_correlation'):self.assertEqual(white[key],ar[key])
    def test_correlated_taper_rejects_bad_declarations(self):
        spec={**self.spec('gw_conditioning'),'noise_model':'stationary_gaussian_ar1_known_variance','noise_correlation':.8,'correlation_source':'independent-covariance'}
        for key,value in (('noise_correlation',True),('noise_correlation',.951),('noise_correlation',-.951),('noise_correlation',float('nan')),('correlation_source',''),('correlation_source',[]),('noise_model','arbitrary_covariance')):
            with self.subTest(key=key,value=value),self.assertRaises(InputError):calculate({**spec,key:value})
        with self.assertRaises(InputError):calculate({**self.spec('gw_conditioning'),'noise_correlation':0})
    def test_correlated_taper_lineage(self):
        spec={**self.spec('gw_conditioning'),'noise_model':'stationary_gaussian_ar1_known_variance','noise_correlation':.8}
        with self.assertRaises(ProvenanceError):calculate({**spec,'correlation_source':spec['data_source']})
        with self.assertRaises(ProvenanceError):calculate({**spec,'correlation_source':'cov','parents':{'cov':['shared'],'inference-laboratory-v1':['shared'],spec['data_source']:['shared']}})
    def test_correlated_taper_negative_rho_positive(self):
        from axiomlab.conditioning import ar1_quadratic
        for rho in (-.95,-.8,.8,.95):
            weights=[(-1)**i*(i+1) for i in range(32)]
            expected=math.fsum(x*y*rho**abs(i-j) for i,x in enumerate(weights) for j,y in enumerate(weights))
            self.assertGreater(ar1_quadratic(weights,rho),0)
            self.assertAlmostEqual(ar1_quadratic(weights,rho)/expected,1,places=11)
    def test_stationary_covariance_lags_match_independent_quadratic(self):
        from axiomlab.conditioning import stationary_covariance_cholesky
        base=self.spec('gw_conditioning');n=len(base['data'])
        lags=[.65**k*.7+(-.25)**k*.3 for k in range(n)]
        spec={**base,'noise_model':'stationary_gaussian_known_covariance','noise_covariance_lags':lags,'correlation_source':'independent-covariance'}
        out=calculate(spec)['result'];b=[w*w*h for w,h in zip(out['window'],spec['template'])]
        quadratic=math.fsum(b[i]*b[j]*lags[abs(i-j)] for i in range(n) for j in range(n))
        norm=math.fsum((w*h)**2 for w,h in zip(out['window'],spec['template']))
        self.assertAlmostEqual(out['projection_variance_covariance_aware'],spec['noise_variance']*quadratic/norm**2,places=14)
        self.assertEqual(len(stationary_covariance_cholesky(lags)),n)
    def test_stationary_covariance_rejects_invalid_and_inherited_models(self):
        base=self.spec('gw_conditioning');n=len(base['data']);lags=[.65**k*.7+(-.25)**k*.3 for k in range(n)]
        spec={**base,'noise_model':'stationary_gaussian_known_covariance','noise_covariance_lags':lags,'correlation_source':'independent-covariance'}
        for values in ([1]+[0]*(n-2),[1,2]+[0]*(n-2),[0]+[0]*(n-1),[1,.9,-.9]+[0]*(n-3)):
            with self.subTest(values=values[:3]),self.assertRaises(InputError):calculate({**spec,'noise_covariance_lags':values})
        with self.assertRaises(InputError):calculate({**spec,'noise_correlation':.2})
        with self.assertRaises(ProvenanceError):calculate({**spec,'correlation_source':spec['data_source']})
    def test_correlated_conditioning_replay(self):
        spec=self.spec('gw_correlated_conditioning');report=execute(spec)
        self.assertEqual(report['status'],'VERIFIED');self.assertTrue(replay({'request':spec,'report':report})['reproduced'])
