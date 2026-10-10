"""Single-user loopback API and dashboard. Not an Internet-facing service."""
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
from pathlib import Path
import queue
import re
import secrets
import threading
from urllib.parse import urlsplit
from .core import InputError, get_tools
from .runtime import execute, read_json, replay
from .store import Store
from .lease import DatabaseLease
from . import __version__


class Lab:
    def __init__(self,db):
        self.lease=DatabaseLease(db)
        try:self.store=Store(db);self.store.recover()
        except Exception:self.lease.close();raise
        self.token=secrets.token_urlsafe(32)
        self.jobs=queue.Queue();self.slots=threading.BoundedSemaphore(32)
        self.thread=threading.Thread(target=self.work,daemon=True);self.thread.start()

    def submit(self,spec):
        if not self.slots.acquire(blocking=False):raise OverflowError('Run queue is full; wait for a calculation to finish.')
        try:
            ident=self.store.create(spec);self.jobs.put((ident,spec));return ident
        except Exception:self.slots.release();raise

    def work(self):
        while True:
            item=self.jobs.get()
            if item is None:self.jobs.task_done();return
            ident,spec=item
            try:
                self.store.running(ident);self.store.finish(ident,execute(spec))
            except Exception as exc:
                try:self.store.finish(ident,{'status':'ERROR','error':{'type':type(exc).__name__,'message':str(exc)[:300]}})
                except Exception:pass
            finally:self.slots.release();self.jobs.task_done()

    def close(self):
        while True:
            try:item=self.jobs.get_nowait()
            except queue.Empty:break
            if item is not None:
                ident,_=item
                self.store.finish(ident,{'status':'ERROR','error':{'type':'Interrupted','message':'Queued run cancelled during server shutdown; resubmit to retry.'}})
                self.slots.release()
            self.jobs.task_done()
        self.jobs.put(None);self.thread.join(timeout=20)
        if not self.thread.is_alive():self.lease.close()


def make_server(port,db):
    lab=Lab(db)
    class Handler(BaseHTTPRequestHandler):
        def log_message(self,*args):pass
        def setup(self):
            super().setup();self.connection.settimeout(10)
        def allowed(self):
            allowed={f'127.0.0.1:{self.server.server_port}',f'localhost:{self.server.server_port}'}
            if self.headers.get('Host') not in allowed:
                self.send_json({'error':'Host is not allowed.'},403);return False
            origin=self.headers.get('Origin')
            if origin and origin not in {f'http://{h}' for h in allowed}:
                self.send_json({'error':'Origin is not allowed.'},403);return False
            return True
        def send_data(self,data,kind,status=200):
            self.send_response(status)
            self.send_header('Content-Type',kind);self.send_header('Content-Length',str(len(data)))
            self.send_header('Cache-Control','no-store');self.send_header('X-Content-Type-Options','nosniff')
            self.send_header('Content-Security-Policy',"default-src 'self'; script-src 'self' 'unsafe-inline'; style-src 'self' 'unsafe-inline'; object-src 'none'; base-uri 'none'; frame-ancestors 'none'")
            self.end_headers()
            try:self.wfile.write(data)
            except (BrokenPipeError,ConnectionResetError):pass
        def send_json(self,data,status=200):self.send_data(json.dumps(data,allow_nan=False).encode(),'application/json',status)
        def do_GET(self):
            if not self.allowed():return
            path=urlsplit(self.path).path
            if path=='/':
                html=(Path(__file__).parent/'static/index.html').read_text().replace('__TOKEN__',lab.token)
                self.send_data(html.encode(),'text/html; charset=utf-8');return
            if path=='/api/health':self.send_json({'status':'ok','version':__version__,'tools':list(get_tools())});return
            if path=='/api/research':
                self.send_json(json.loads((Path(__file__).parent/'data/research.json').read_text()));return
            m=re.fullmatch(r'/api/examples/(gw_inspiral|gw_waveform|gw_matched_filter|gw_amplitude)',path)
            if m:
                self.send_json(json.loads((Path(__file__).parent/'data/examples.json').read_text())[m[1]]);return
            if path=='/api/runs':self.send_json({'runs':lab.store.list()});return
            if path=='/api/audit':self.send_json(lab.store.audit());return
            m=re.fullmatch(r'/api/runs/([a-f0-9]{32})(/report)?',path)
            if m:
                row=lab.store.get(m[1]);self.send_json(row if row else {'error':'Run not found.'},200 if row else 404);return
            self.send_json({'error':'Not found.'},404)
        def do_POST(self):
            if not self.allowed():return
            if not secrets.compare_digest(self.headers.get('X-Axiom-Token',''),lab.token):
                self.send_json({'error':'Session token required; open the local dashboard.'},403);return
            if self.headers.get('Transfer-Encoding'):
                self.send_json({'error':'Transfer encoding is unsupported.'},400);return
            try:
                length=int(self.headers.get('Content-Length','0'))
                if not 0<length<=65536:raise InputError('Body must be 1..65536 bytes.')
                data=read_json(self.rfile.read(length).decode('utf-8'))
                path=urlsplit(self.path).path
                if path=='/api/runs':self.send_json({'id':lab.submit(data),'status':'QUEUED'},202)
                elif path=='/api/replay':self.send_json(replay(data))
                else:self.send_json({'error':'Not found.'},404)
            except (InputError,UnicodeError,ValueError) as exc:self.send_json({'error':str(exc)},400)
            except OverflowError as exc:self.send_json({'error':str(exc)},429)
            except Exception:self.send_json({'error':'Internal server error.'},500)
    try:server=ThreadingHTTPServer(('127.0.0.1',port),Handler)
    except Exception:lab.close();raise
    server.lab=lab
    return server


def serve(port=8765,db='axiomlab-data.sqlite3'):
    server=make_server(port,db)
    print(f'AxiomLab is running at http://127.0.0.1:{server.server_port}',flush=True)
    print('Local single-user mode. Press Ctrl+C to stop.',flush=True)
    try:server.serve_forever()
    except KeyboardInterrupt:pass
    finally:server.server_close();server.lab.close()

