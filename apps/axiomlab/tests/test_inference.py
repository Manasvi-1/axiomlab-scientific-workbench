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
