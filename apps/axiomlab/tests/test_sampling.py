import json
import os
from pathlib import Path
import subprocess
import unittest
from unittest.mock import patch
from axiomlab.core import InputError,calculate
from axiomlab.runtime import execute,replay
from axiomlab.sampling import diagnose
from axiomlab.reference import metrics

class SamplingTests(unittest.TestCase):
    def setUp(self):self.spec=json.loads((Path(__file__).parents[1]/'examples/gw_sampler.json').read_text())
    def test_seeded_reference(self):
        first=calculate(self.spec);self.assertEqual(first['status'],'VERIFIED');self.assertEqual(first,calculate(self.spec))
    def test_stuck_proposal(self):self.assertEqual(calculate({**self.spec,'proposal_scale':.001})['status'],'REJECTED')
    def test_invalid_bounds(self):
        for field,value in [('seed',True),('seed',-1),('draws',513),('draws',8193),('warmup',0),('proposal_scale',0)]:
            with self.subTest(field=field,value=value),self.assertRaises(InputError):calculate({**self.spec,field:value})
    def test_constant_chains(self):
        with self.assertRaises(InputError):diagnose([[1]*64,[1]*64])
    def test_worker_credentials(self):
        original=subprocess.Popen;captured={}
        def popen(*args,**kwargs):captured.update(kwargs['env']);return original(*args,**kwargs)
        with patch.dict(os.environ,{'AXIOMLAB_TEST_SECRET':'private','OPENAI_API_KEY':'dummy'}),patch('axiomlab.runtime.subprocess.Popen',side_effect=popen):
            report=execute({'tool':'integrate_polynomial','coefficients':['1'],'lower':'0','upper':'1'})
        self.assertEqual(report['status'],'VERIFIED');self.assertNotIn('AXIOMLAB_TEST_SECRET',captured);self.assertNotIn('OPENAI_API_KEY',captured)
        if os.name=='posix':self.assertEqual(report['containment']['platform_resource_limits']['RLIMIT_CORE'],0)
    def test_deadlines(self):
        for timeout in (True,float('nan'),float('inf'),0,61):
            with self.assertRaises(ValueError):execute(self.spec,timeout)
    def test_reference_controls(self):
        self.assertEqual(metrics([1+2j,3+4j],[1+2j,3+4j])['complex_relative_error'],0)
        self.assertGreater(metrics([2+4j,6+8j],[1+2j,3+4j])['complex_relative_error'],.9)
        with self.assertRaises(InputError):metrics([1j,1j],[0j,1j])

    def test_replay_policy_body_tamper(self):
        report=execute(self.spec);report['policy']={}
        self.assertFalse(replay({'request':self.spec,'report':report})['reproduced'])
    def test_replay_source_inventory_tamper(self):
        report=execute(self.spec);report['implementation']['files']={}
        self.assertFalse(replay({'request':self.spec,'report':report})['reproduced'])
