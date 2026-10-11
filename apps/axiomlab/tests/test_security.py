import socket
"""HTTP admission, hostile inputs, and exported receipt regressions."""
import http.client
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import threading
import unittest
from unittest.mock import patch
from axiomlab.core import InputError
from axiomlab.runtime import read_json, execute, MAX_REQUEST_BYTES, MAX_RECEIPT_BYTES
from axiomlab.server import make_server, MAX_CONNECTIONS, BoundedHTTPServer

class JSONBoundaryTests(unittest.TestCase):
    def test_exponent_overflow(self):
        for value in ('1e999','-1e999','NaN','Infinity'):
            with self.subTest(value=value),self.assertRaises(InputError):
                read_json('{"value":'+value+'}')

    def test_depth_and_duplicate_keys(self):
        for value in ('{"x":'+'['*40+'0'+']'*40+'}','{"x":{"a":1,"a":2}}'):
            with self.assertRaises(InputError):read_json(value)

    def test_node_budget(self):
        with self.assertRaises(InputError):read_json(json.dumps({'x':[0]*33000}),MAX_RECEIPT_BYTES)

    def test_execute_nonfinite(self):
        with self.assertRaises(InputError):execute({'tool':'gw_inspiral','mass1_solar':float('inf')})

    def test_worker_duplicate_keys(self):
        p=subprocess.run([sys.executable,'-m','axiomlab.worker'],input='{"tool":"solve_linear","tool":"root_bracket"}',text=True,capture_output=True,check=True)
        self.assertEqual(json.loads(p.stdout)['status'],'INPUT_ERROR')

class HTTPBoundaryTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp=tempfile.TemporaryDirectory()
        cls.server=make_server(0,Path(cls.tmp.name)/'runs.sqlite3')
        cls.thread=threading.Thread(target=cls.server.serve_forever,daemon=True)
        cls.thread.start();cls.port=cls.server.server_port

    @classmethod
    def tearDownClass(cls):
        cls.server.shutdown();cls.server.server_close();cls.server.lab.close();cls.thread.join();cls.tmp.cleanup()

    def request(self,path,body=None,extra=(),omit=()):
        c=http.client.HTTPConnection('127.0.0.1',self.port,timeout=10)
        c.putrequest('POST' if body is not None else 'GET',path,skip_host=True)
        headers=[('Host',f'127.0.0.1:{self.port}')]
        if body is not None:
            body=body.encode();headers += [('Content-Type','application/json'),('Content-Length',str(len(body))),('X-Axiom-Token',self.server.lab.token)]
        for key,value in headers:
            if key not in omit:c.putheader(key,value)
        for key,value in extra:c.putheader(key,value)
        c.endheaders(body);r=c.getresponse();result=(r.status,dict(r.getheaders()),r.read());c.close();return result

    def test_csp_assets_and_traversal(self):
        status,headers,html=self.request('/')
        self.assertEqual(status,200);self.assertNotIn('unsafe-inline',headers['Content-Security-Policy'])
        self.assertNotIn(b'<script>',html);self.assertNotIn(b'style=',html)
        self.assertEqual(headers['X-Frame-Options'],'DENY')
        self.assertEqual(headers['Cross-Origin-Resource-Policy'],'same-origin')
        self.assertEqual(self.request('/static/app.js')[0],200)
        self.assertEqual(self.request('/static/styles.css')[0],200)
        self.assertEqual(self.request('/static/../server.py')[0],404)

    def test_cross_site(self):
        self.assertEqual(self.request('/api/runs',extra=[('Sec-Fetch-Site','cross-site')])[0],403)

    def test_ambiguous_identity(self):
        for key,value in [('Host',f'localhost:{self.port}'),('Origin','http://bad.example'),('X-Axiom-Token',self.server.lab.token)]:
            with self.subTest(key=key):self.assertEqual(self.request('/api/runs','{}',[(key,value)])[0],403)

    def test_non_ascii_token(self):
        self.assertEqual(self.request('/api/runs','{}',[('X-Axiom-Token','é')],omit=['X-Axiom-Token'])[0],403)

    def test_rejected_body_preserves_response(self):
        for token in ('é','invalid'):
            with self.subTest(token=token):
                self.assertEqual(self.request('/api/replay','x'*MAX_RECEIPT_BYTES,[('X-Axiom-Token',token)],omit=['X-Axiom-Token'])[0],403)

    def test_half_close_drain_is_bounded(self):
        class Incoming:
            def __init__(self):self.events=[];self.read_bytes=0
            def shutdown(self,how):self.events.append(('shutdown',how))
            def settimeout(self,value):self.events.append(('timeout',value))
            def recv(self,count):self.read_bytes+=count;return b'x'*count
            def close(self):self.events.append(('close',None))
        incoming=Incoming()
        with patch('axiomlab.server.time.monotonic',return_value=1):
            self.server.shutdown_request(incoming)
        self.assertEqual(incoming.events[0],('shutdown',socket.SHUT_WR))
        self.assertEqual(incoming.read_bytes,MAX_RECEIPT_BYTES)
        self.assertEqual(incoming.events[-1],('close',None))
        self.assertTrue(all(0<value<=.051 for event,value in incoming.events if event=='timeout'))
        incoming=Incoming()
        with patch('axiomlab.server.time.monotonic',side_effect=[1,1.02,1.03,1.06]):
            self.server.shutdown_request(incoming)
        self.assertEqual(incoming.read_bytes,4096)
        self.assertEqual(incoming.events[-1],('close',None))

    def test_ambiguous_framing(self):
        for extra in [[('Content-Length','2')],[('Transfer-Encoding','chunked')]]:
            self.assertEqual(self.request('/api/runs','{}',extra)[0],400)
        self.assertEqual(self.request('/api/runs','{}',[('Content-Length','+2')],omit=['Content-Length'])[0],400)

    def test_wrong_type(self):
        self.assertEqual(self.request('/api/runs','{}',[('Content-Type','text/plain')],omit=['Content-Type'])[0],415)

    def test_size_limits(self):
        self.assertEqual(self.request('/api/runs','x'*(MAX_REQUEST_BYTES+1))[0],413)
        self.assertEqual(self.request('/api/replay','{}',[('Content-Length',str(MAX_RECEIPT_BYTES+1))],omit=['Content-Length'])[0],413)

    def test_invalid_tool_history(self):
        for tool in ([],12,'absent'):
            self.assertEqual(self.request('/api/runs',json.dumps({'tool':tool}))[0],400)
        self.assertEqual(self.request('/api/runs')[0],200)

    def test_connection_capacity_recovers(self):
        slots=self.server.connection_slots
        for _ in range(MAX_CONNECTIONS):slots.acquire()
        try:
            status,headers,_=self.request('/api/health')
            self.assertEqual(status,503);self.assertEqual(headers['Retry-After'],'1')
        finally:
            for _ in range(MAX_CONNECTIONS):slots.release()
        self.assertEqual(self.request('/api/health')[0],200)

    def test_overload_idle_client_has_bounded_close(self):
        slots=self.server.connection_slots
        for _ in range(MAX_CONNECTIONS):slots.acquire()
        try:
            with socket.create_connection(('127.0.0.1',self.port),timeout=1) as client:
                response=b''
                while True:
                    part=client.recv(4096)
                    if not part:break
                    response+=part
                self.assertIn(b'503 Service Unavailable',response)
        finally:
            for _ in range(MAX_CONNECTIONS):slots.release()
        self.assertEqual(self.request('/api/health')[0],200)

    def test_replay_worker_admission(self):
        entered,release=threading.Event(),threading.Event();results=[]
        def slow(receipt):
            entered.set()
            if not release.wait(5):raise RuntimeError('Test failed to release replay')
            return {'reproduced':True}
        with patch('axiomlab.server.replay',slow):
            thread=threading.Thread(target=lambda:results.append(self.request('/api/replay','{}')[0]));thread.start()
            try:
                self.assertTrue(entered.wait(3));self.assertEqual(self.request('/api/replay','{}')[0],429)
                self.assertEqual(self.request('/api/health')[0],200)
            finally:release.set();thread.join(5)
        self.assertEqual(results,[200])

    def test_large_real_receipt(self):
        h=[1e-21*(math.sin(2*math.pi*31*j/512)+.5*math.cos(2*math.pi*57*j/512)) for j in range(512)]
        spec={'tool':'gw_matched_filter','data':h,'template':h,'psd':[1e-44]*257,'sample_rate_hz':512,'f_low_hz':10,'f_high_hz':200,'data_source':'injection','psd_source':'known-model','noise_model':'stationary_gaussian_known_psd','background_trials':256,'seed':7}
        receipt={'request':spec,'report':execute(spec)}
        self.assertEqual(receipt['report']['status'],'VERIFIED')
        encoded=json.dumps(receipt,indent=2);self.assertGreater(len(encoded.encode()),MAX_REQUEST_BYTES)
        status,_,body=self.request('/api/replay',encoded)
        self.assertEqual(status,200);self.assertTrue(json.loads(body)['reproduced'])
        path=Path(self.tmp.name)/'large-receipt.json';path.write_text(encoded)
        p=subprocess.run([sys.executable,'-m','axiomlab','replay',str(path)],capture_output=True,text=True)
        self.assertEqual(p.returncode,0,p.stderr)

if __name__=='__main__':unittest.main()
