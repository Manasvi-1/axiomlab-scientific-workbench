import copy
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from axiomlab.core import InputError,digest
from axiomlab.experiments import FORMAT,validate_manifest,run_experiment,replay_experiment,seal,save_checkpoint
from axiomlab.capabilities import capabilities
from axiomlab.runtime import read_file
from axiomlab.experiments import MAX_EXPERIMENT_BYTES,MAX_EXPERIMENT_NODES,MAX_EXPERIMENT_DEPTH

REQUEST={'tool':'integrate_polynomial','coefficients':['0','1'],'lower':'0','upper':'2'}
def manifest():
    return {'format':FORMAT,'stages':[{'id':'integral','request':REQUEST},{'id':'bound','needs':['integral'],
        'request':{'tool':'integrate_polynomial','coefficients':['1'],'lower':'0'},
        'bindings':{'upper':{'stage':'integral','path':['value','re']}}}]}

class ExperimentTests(unittest.TestCase):
    def test_binding_replay_and_partial_resume(self):
        m=manifest();r=run_experiment(m);self.assertEqual(r['status'],'ACCEPTED')
        self.assertEqual(r['stages'][1]['receipt']['request']['upper'],'2')
        self.assertTrue(replay_experiment(r)['reproduced'])
        r['stages']=r['stages'][:1];r['status']='RUNNING';seal(r)
        resumed=run_experiment(m,r);self.assertEqual(resumed['status'],'ACCEPTED');self.assertEqual(resumed['stages'][0],r['stages'][0])
    def test_topological_order(self):
        m=manifest();m['stages'].reverse();self.assertEqual([s['id'] for s in validate_manifest(m)],['integral','bound'])
    def test_declared_rejection_control(self):
        m=manifest();m['stages'][0]['request']={**REQUEST,'candidate':'99'};m['stages'][0]['expected_status']='REJECTED'
        self.assertEqual(run_experiment(m)['status'],'ACCEPTED')
    def test_failed_dependency_blocks(self):
        m=manifest();m['stages'][0]['request']={**REQUEST,'candidate':'99'}
        r=run_experiment(m);self.assertEqual([s['state'] for s in r['stages']],['FAILED','BLOCKED'])
        self.assertFalse(replay_experiment(r)['reproduced'])
    def test_invalid_manifest_shapes(self):
        for m in [None,[],{}, {'format':FORMAT,'stages':[]}, {'format':FORMAT,'stages':[{'id':'x','request':{'tool':[]}}]}]:
            with self.subTest(m=m),self.assertRaises(InputError):validate_manifest(m)
    def test_dependency_errors(self):
        for kind in ('cycle','missing','self','duplicate'):
            m=manifest()
            if kind=='cycle':m['stages'][0]['needs']=['bound']
            elif kind=='missing':m['stages'][1]['needs']=['missing']
            elif kind=='self':m['stages'][0]['needs']=['integral']
            else:m['stages'][1]['id']='integral'
            with self.subTest(kind=kind),self.assertRaises(InputError):validate_manifest(m)
    def test_bounds(self):
        for change in ({'stages':[{'id':f's{i}','request':REQUEST} for i in range(17)]},{'total_timeout_seconds':121},{'total_timeout_seconds':True}):
            with self.subTest(change=change),self.assertRaises(InputError):validate_manifest({**manifest(),**change})
    def test_no_dynamic_code(self):
        m=manifest();m['stages'][0]['request']={'tool':'shell','command':'anything'}
        with self.assertRaises(InputError):validate_manifest(m)
        m=manifest();m['stages'][1]['bindings']['tool']=m['stages'][1]['bindings'].pop('upper')
        with self.assertRaises(InputError):validate_manifest(m)
    def test_bad_binding(self):
        m=manifest();m['stages'][1]['bindings']['upper']['path']=['missing']
        self.assertEqual(run_experiment(m)['stages'][1]['state'],'FAILED')
        m['stages'][1]['needs']=[]
        with self.assertRaises(InputError):validate_manifest(m)
    def test_forged_rehashed_result_rejected(self):
        m=manifest();r=run_experiment(m);r['stages'][0]['receipt']['report']['result']['value']['re']='99'
        r['stages']=r['stages'][:1];r['stages'][0]['sha256']=digest({k:v for k,v in r['stages'][0].items() if k!='sha256'});seal(r)
        with self.assertRaises(InputError):run_experiment(m,r)
    def test_source_and_manifest_changes_rejected(self):
        m=manifest();r=run_experiment(m)
        for field in ('implementation','manifest_sha256','policy'):
            altered=copy.deepcopy(r);altered[field]={};seal(altered)
            with self.subTest(field=field),self.assertRaises(InputError):run_experiment(m,altered)
    def test_chain_tamper(self):
        m=manifest();r=run_experiment(m);r['stages'][0]['previous_sha256']='bad';seal(r)
        with self.assertRaises(InputError):run_experiment(m,r)
    def test_deadline(self):
        m=manifest();m['total_timeout_seconds']=.000001
        self.assertEqual(run_experiment(m)['status'],'FAILED')
    def test_checkpoint_cli(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'manifest.json';out=Path(tmp)/'checkpoint.json';path.write_text(json.dumps(manifest()))
            for args in [('experiment',str(path),'--out',str(out)),('experiment',str(path),'--out',str(out),'--resume'),('replay-experiment',str(out))]:
                result=subprocess.run([sys.executable,'-m','axiomlab',*args],capture_output=True,text=True,timeout=15)
                self.assertEqual(result.returncode,0,result.stderr)
            with self.assertRaises(InputError):run_experiment(manifest(),output=out)
            self.assertEqual(len(list(Path(tmp).iterdir())),2)
    def test_symlink_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            target=Path(tmp)/'target';target.write_text('intact');link=Path(tmp)/'link'
            try:link.symlink_to(target)
            except OSError:self.skipTest('Symlink privilege unavailable')
            with self.assertRaises(InputError):save_checkpoint(link,run_experiment(manifest()))
            self.assertEqual(target.read_text(),'intact')
    def test_registry(self):
        r=capabilities();self.assertEqual(len(r['tools']),11);self.assertEqual(len({t['id'] for t in r['tools']}),11)
        self.assertIn('draws',next(t['accepted_fields'] for t in r['tools'] if t['id']=='gw_sampler'))

    def test_sixteen_array_stages_round_trip(self):
        h=[math.cos(2*math.pi*5*j/512) for j in range(512)]
        spec={'tool':'gw_matched_filter','data':h,'template':h,'psd':[.01]*257,
            'sample_rate_hz':512,'f_low_hz':4,'f_high_hz':6,'data_source':'injection',
            'psd_source':'model','noise_model':'unspecified'}
        m={'format':FORMAT,'stages':[{'id':f's{i}','request':spec} for i in range(16)]}
        with tempfile.TemporaryDirectory() as tmp:
            out=Path(tmp)/'checkpoint.json';r=run_experiment(m,output=out)
            self.assertEqual(r['status'],'ACCEPTED')
            loaded=read_file(out,MAX_EXPERIMENT_BYTES,MAX_EXPERIMENT_NODES,MAX_EXPERIMENT_DEPTH)
            self.assertEqual(loaded,r);self.assertTrue(replay_experiment(loaded)['reproduced'])
