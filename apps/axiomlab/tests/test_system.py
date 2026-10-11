from concurrent.futures import ThreadPoolExecutor
import http.client
import json
from pathlib import Path
import re
import sqlite3
import tempfile
import threading
import time
import unittest
from axiomlab.server import make_server
from axiomlab.store import Store
from axiomlab.runtime import execute
from axiomlab.lease import DatabaseLease

SPEC={'tool':'integrate_polynomial','coefficients':['0','0','1'],'lower':'0','upper':'1'}


class StoreTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.store=Store(Path(self.tmp.name)/'runs.sqlite3')
    def tearDown(self):self.tmp.cleanup()
    def test_lifecycle(self):
        i=self.store.create(SPEC);self.store.running(i);self.store.finish(i,execute(SPEC))
        self.assertEqual(self.store.get(i)['status'],'VERIFIED');self.assertTrue(self.store.audit()['ok'])
    def test_terminal_is_immutable_through_api(self):
        i=self.store.create(SPEC);r=execute(SPEC);self.store.finish(i,r)
        with self.assertRaises(ValueError):self.store.finish(i,r)
    def test_concurrent_chain(self):
        with ThreadPoolExecutor(max_workers=6) as pool:ids=list(pool.map(lambda _:self.store.create(SPEC),range(24)))
        self.assertEqual(len(set(ids)),24);self.assertTrue(self.store.audit()['ok'])
    def test_detect_event_tamper(self):
        self.store.create(SPEC)
        with self.store.connect() as c:c.execute("UPDATE events SET payload='{}'")
        self.assertFalse(self.store.audit()['ok'])
    def test_detect_run_tamper(self):
        self.store.create(SPEC)
        with self.store.connect() as c:c.execute("UPDATE runs SET request='{}'")
        self.assertFalse(self.store.audit()['ok'])
    def test_restart_marks_interruption(self):
        i=self.store.create(SPEC);self.store.running(i);self.store.recover()
        self.assertEqual(self.store.get(i)['report']['error']['type'],'Interrupted');self.assertTrue(self.store.audit()['ok'])
    def test_database_lease(self):
        path=Path(self.tmp.name)/'lease.sqlite3';first=DatabaseLease(path)
        try:
            with self.assertRaises(ValueError):DatabaseLease(path)
        finally:first.close()
        second=DatabaseLease(path);second.close()


class APITests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp=tempfile.TemporaryDirectory();cls.server=make_server(0,Path(cls.tmp.name)/'runs.sqlite3')
        cls.thread=threading.Thread(target=cls.server.serve_forever,daemon=True);cls.thread.start()
        cls.port=cls.server.server_port
    @classmethod
    def tearDownClass(cls):
        cls.server.shutdown();cls.server.server_close();cls.server.lab.close();cls.thread.join();cls.tmp.cleanup()
    def call(self,path,method='GET',data=None,headers=None):
        conn=http.client.HTTPConnection('127.0.0.1',self.port,timeout=10)
        hdr={'Content-Type':'application/json','X-Axiom-Token':self.server.lab.token};hdr.update(headers or {})
        conn.request(method,path,json.dumps(data) if data is not None else None,hdr)
        r=conn.getresponse();raw=r.read();status=r.status;conn.close()
        return status,json.loads(raw) if path!='/' else raw.decode()
    def replay_when_available(self,receipt):
        # A terminal run is persisted immediately before its worker releases
        # the shared execution slot. Retry the documented busy response in
        # that brief interval rather than treating it as a replay mismatch.
        for _ in range(100):
            status,result=self.call('/api/replay','POST',receipt)
            if status!=429:return status,result
            time.sleep(.01)
        return status,result
    def test_dashboard(self):
        status,html=self.call('/');self.assertEqual(status,200);self.assertIn('Experiment bench',html);self.assertNotIn('__TOKEN__',html)
    def test_health(self):self.assertEqual(len(self.call('/api/health')[1]['tools']),14)
    def test_run_export_replay_audit(self):
        status,result=self.call('/api/runs','POST',SPEC);self.assertEqual(status,202)
        for _ in range(100):
            _,run=self.call('/api/runs/'+result['id'])
            if run['status'] not in ['QUEUED','RUNNING']:break
            time.sleep(.02)
        self.assertEqual(run['status'],'VERIFIED');self.assertEqual(run['report']['result']['value']['re'],'1/3')
        status,replay=self.replay_when_available(run)
        self.assertEqual(status,200)
        self.assertTrue(replay['reproduced'])
        self.assertTrue(self.call('/api/audit')[1]['ok'])
        self.assertEqual(self.call('/api/runs/'+result['id']+'/report')[1]['id'],result['id'])
    def test_gw_examples_run_and_replay(self):
        for tool in ('gw_inspiral','gw_waveform','gw_matched_filter','gw_amplitude','gw_sampler','gw_sensitivity','gw_strain_check'):
            status,spec=self.call('/api/examples/'+tool);self.assertEqual(status,200)
            status,result=self.call('/api/runs','POST',spec);self.assertEqual(status,202)
            for _ in range(100):
                _,run=self.call('/api/runs/'+result['id'])
                if run['status'] not in ['QUEUED','RUNNING']:break
                time.sleep(.02)
            self.assertEqual(run['status'],'VERIFIED')
            status,replay=self.replay_when_available(run)
            self.assertEqual(status,200)
            self.assertTrue(replay['reproduced'])
    def test_research_snapshot(self):
        status,data=self.call('/api/research');self.assertEqual(status,200)
        self.assertEqual(data['checked_on'],'2026-10-10');self.assertEqual(len(data['papers']),4)
    def test_unknown_gw_example(self):
        self.assertEqual(self.call('/api/examples/unknown')[0],404)
    def test_csrf_missing_token(self):self.assertEqual(self.call('/api/runs','POST',SPEC,{'X-Axiom-Token':''})[0],403)
    def test_wrong_origin(self):self.assertEqual(self.call('/api/runs','POST',SPEC,{'Origin':'https://untrusted.example'})[0],403)
    def test_wrong_host(self):self.assertEqual(self.call('/api/health',headers={'Host':'untrusted.example'})[0],403)
    def test_unknown_route(self):self.assertEqual(self.call('/does-not-exist')[0],404)
    def test_malformed_input(self):self.assertEqual(self.call('/api/runs','POST',[])[0],400)


if __name__=='__main__':unittest.main()
