import json
from pathlib import Path
import unittest
from axiomlab.confidence import exact_lower
from axiomlab.core import calculate,InputError,ProvenanceError
from axiomlab.inference import prepare
from axiomlab.runtime import execute,replay

class ConfidenceTests(unittest.TestCase):
    def spec(self):return {'tool':'calibration_bound','groups':[{'id':'covered','successes':4055,'trials':4096}], 'evidence_source':'declared-test-population','trial_assumption':'independent_fixed_trials_per_group','scope':'Synthetic fixed-trial test population.'}
    def test_exact_edge_bounds(self):
        self.assertEqual(exact_lower(0,30,.01),0);self.assertAlmostEqual(exact_lower(30,30,.01),.01**(1/30),places=14)
    def test_insufficient_perfect_evidence(self):
        r=calculate({**self.spec(),'groups':[{'id':'tiny','successes':10,'trials':10}]});self.assertEqual(r['status'],'REJECTED');self.assertIsNone(r['result']['universal_confidence_score'])
    def test_family_adjustment(self):
        one=calculate(self.spec());two=calculate({**self.spec(),'groups':self.spec()['groups']+[{'id':'second','successes':4055,'trials':4096}]});self.assertEqual(one['status'],'VERIFIED');self.assertLess(two['result']['groups'][0]['lower_confidence_bound'],one['result']['groups'][0]['lower_confidence_bound'])
    def test_monotone_counts(self):
        values=[exact_lower(k,30,.01) for k in (0,1,10,20,29,30)];self.assertEqual(values,sorted(values));self.assertEqual(len(set(values)),len(values))
    def test_bounds_not_requested_score(self):
        r=calculate({**self.spec(),'minimum_coverage':.999});self.assertEqual(r['status'],'REJECTED');self.assertLess(r['result']['groups'][0]['lower_confidence_bound'],.99)
    def test_invalid_counts(self):
        for groups in ([],[{'id':'x','successes':True,'trials':10}],[{'id':'x','successes':11,'trials':10}],[{'id':'x','successes':10,'trials':0}],[{'id':'x','successes':10,'trials':8193}],[{'id':'x','successes':10,'trials':10}]*2,[{'id':'x','successes':10,'trials':10,'extra':0}],[{'id':str(i),'successes':1,'trials':8192} for i in range(5)]):
            with self.subTest(groups=groups),self.assertRaises(InputError):calculate({**self.spec(),'groups':groups})
    def test_adaptive_trials_refused(self):
        with self.assertRaises(InputError):calculate({**self.spec(),'trial_assumption':'stop_when_passed'})
    def test_receipt_replay(self):
        spec=self.spec();r=execute(spec);self.assertEqual(r['status'],'VERIFIED');self.assertTrue(replay({'request':spec,'report':r})['reproduced'])
    def joint(self):return json.loads((Path(__file__).parents[1]/'examples/gw_joint_inference.json').read_text())
    def test_rho_zero_preserves_posterior(self):
        spec=self.joint();white=prepare(spec);ar=prepare({**spec,'noise_model':'stationary_gaussian_ar1_unknown_variance','noise_correlation':0,'correlation_source':'declared-covariance'});self.assertEqual(white[:10],ar[:10])
    def test_nonzero_first_sample_is_retained(self):
        spec={**self.joint(),'data':[2.0]*64,'template':[1.0]*64,'noise_model':'stationary_gaussian_ar1_unknown_variance','noise_correlation':.8,'correlation_source':'declared-covariance'};d,h,*_=prepare(spec);self.assertEqual(d[0],2);self.assertEqual(h[0],1);self.assertAlmostEqual(d[1],2/3);self.assertAlmostEqual(h[1],1/3)
    def test_correlation_contract(self):
        base={**self.joint(),'noise_model':'stationary_gaussian_ar1_unknown_variance','correlation_source':'declared-covariance'}
        for rho in (True,-1,1,float('nan'),.951):
            with self.subTest(rho=rho),self.assertRaises(InputError):calculate({**base,'noise_correlation':rho})
        with self.assertRaises(InputError):calculate({**self.joint(),'noise_correlation':0})
        with self.assertRaises(ProvenanceError):calculate({**base,'noise_correlation':.8,'correlation_source':base['data_source']})
