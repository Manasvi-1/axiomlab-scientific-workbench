"""Single-user loopback API with bounded admission and same-origin controls."""
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
from pathlib import Path
import queue
import re
import secrets
import socket
import threading
import time
from urllib.parse import urlsplit
from .core import InputError, get_tools
from .runtime import execute, read_json, replay, MAX_REQUEST_BYTES, MAX_RECEIPT_BYTES
from .store import Store
from .lease import DatabaseLease
from . import __version__

MAX_CONNECTIONS = 16
MAX_PENDING_RUNS = 32
CSP = ("default-src 'none'; script-src 'self'; style-src 'self'; "
       "connect-src 'self'; img-src 'self'; object-src 'none'; "
       "base-uri 'none'; frame-ancestors 'none'; form-action 'none'")
STATIC_FILES = {'/static/app.js': ('app.js', 'text/javascript; charset=utf-8'),
                '/static/styles.css': ('styles.css', 'text/css; charset=utf-8')}


class BoundedHTTPServer(ThreadingHTTPServer):
    """Reject excess connections before spawning threads; never queue workers."""
    daemon_threads = False

    def __init__(self, address, handler, max_connections=MAX_CONNECTIONS):
        self.connection_slots = threading.BoundedSemaphore(max_connections)
        super().__init__(address, handler)

    def process_request(self, request, client_address):
        if not self.connection_slots.acquire(blocking=False):
            try:
                request.settimeout(1)
                request.sendall(b'HTTP/1.0 503 Service Unavailable\r\n'
                                b'Content-Length: 0\r\nRetry-After: 1\r\n'
                                b'Connection: close\r\n\r\n')
            except OSError:
                pass
            finally:
                self.shutdown_request(request)
            return
        try:
            super().process_request(request, client_address)
        except Exception:
            self.connection_slots.release()
            raise

    def shutdown_request(self, request):
        # Return a complete response before bounded input draining. Rejected
        # POSTs can still have body bytes arriving after header validation;
        # immediate close with unread TCP input may reset responses on Windows.
        try:
            request.shutdown(socket.SHUT_WR)
            deadline=time.monotonic()+.05
            remaining_bytes=MAX_RECEIPT_BYTES
            while remaining_bytes and time.monotonic()<deadline:
                request.settimeout(max(.001,deadline-time.monotonic()))
                chunk=request.recv(min(4096,remaining_bytes))
                if not chunk:break
                remaining_bytes-=len(chunk)
        except OSError:
            pass
        finally:
            super().shutdown_request(request)

    def process_request_thread(self, request, client_address):
        try:
            super().process_request_thread(request, client_address)
        finally:
            self.connection_slots.release()


class Lab:
    def __init__(self, db):
        self.lease = DatabaseLease(db)
        try:
            self.store = Store(db)
            self.store.recover()
        except Exception:
            self.lease.close()
            raise
        self.token = secrets.token_urlsafe(32)
        self.jobs = queue.Queue()
        self.slots = threading.BoundedSemaphore(MAX_PENDING_RUNS)
        self.execution_slot = threading.BoundedSemaphore(1)
        self.thread = threading.Thread(target=self.work, daemon=True)
        self.thread.start()

    def submit(self, spec):
        if not isinstance(spec.get('tool'), str) or spec['tool'] not in get_tools():
            raise InputError('Choose a supported calculation tool.')
        if not self.slots.acquire(blocking=False):
            raise OverflowError('Run queue is full; wait for a calculation to finish.')
        try:
            ident = self.store.create(spec)
            self.jobs.put((ident, spec))
            return ident
        except Exception:
            self.slots.release()
            raise

    def replay(self, receipt):
        if not self.execution_slot.acquire(blocking=False):
            raise OverflowError('A calculation is running; retry replay after it finishes.')
        try:
            return replay(receipt)
        finally:
            self.execution_slot.release()

    def work(self):
        while True:
            item = self.jobs.get()
            if item is None:
                self.jobs.task_done()
                return
            ident, spec = item
            try:
                with self.execution_slot:
                    self.store.running(ident)
                    self.store.finish(ident, execute(spec))
            except Exception as exc:
                try:
                    self.store.finish(ident, {'status': 'ERROR', 'error': {
                        'type': type(exc).__name__, 'message': str(exc)[:300]}})
                except Exception:
                    pass
            finally:
                self.slots.release()
                self.jobs.task_done()

    def close(self):
        while True:
            try:
                item = self.jobs.get_nowait()
            except queue.Empty:
                break
            if item is not None:
                ident, _ = item
                self.store.finish(ident, {'status': 'ERROR', 'error': {
                    'type': 'Interrupted', 'message': 'Queued run cancelled during shutdown; resubmit to retry.'}})
                self.slots.release()
            self.jobs.task_done()
        self.jobs.put(None)
        self.thread.join(timeout=20)
        if not self.thread.is_alive():
            self.lease.close()


def make_server(port, db):
    lab = Lab(db)

    class Handler(BaseHTTPRequestHandler):
        server_version = 'AxiomLab'
        sys_version = ''

        def log_message(self, *args):
            pass

        def setup(self):
            super().setup()
            self.connection.settimeout(10)

        def allowed(self):
            hosts = {f'127.0.0.1:{self.server.server_port}', f'localhost:{self.server.server_port}'}
            if len(self.headers.get_all('Host', [])) != 1 or self.headers.get('Host') not in hosts:
                self.send_json({'error': 'Host is not allowed.'}, 403)
                return False
            origins = self.headers.get_all('Origin', [])
            if len(origins) > 1 or (origins and origins[0] not in {f'http://{h}' for h in hosts}):
                self.send_json({'error': 'Origin is not allowed.'}, 403)
                return False
            if self.headers.get('Sec-Fetch-Site') == 'cross-site':
                self.send_json({'error': 'Cross-site browser requests are not allowed.'}, 403)
                return False
            return True

        def send_data(self, data, kind, status=200):
            self.send_response(status)
            self.send_header('Content-Type', kind)
            self.send_header('Content-Length', str(len(data)))
            self.send_header('Cache-Control', 'no-store')
            self.send_header('X-Content-Type-Options', 'nosniff')
            self.send_header('Content-Security-Policy', CSP)
            self.send_header('X-Frame-Options', 'DENY')
            self.send_header('Referrer-Policy', 'no-referrer')
            self.send_header('Cross-Origin-Resource-Policy', 'same-origin')
            if status in (429, 503):
                self.send_header('Retry-After', '1')
            self.end_headers()
            try:
                self.wfile.write(data)
            except (OSError, socket.timeout):
                pass

        def send_json(self, data, status=200):
            self.send_data(json.dumps(data, allow_nan=False).encode(), 'application/json', status)

        def do_GET(self):
            if not self.allowed():
                return
            path = urlsplit(self.path).path
            root = Path(__file__).parent
            if path == '/':
                html = (root/'static/index.html').read_text().replace('__TOKEN__', lab.token)
                self.send_data(html.encode(), 'text/html; charset=utf-8')
            elif path in STATIC_FILES:
                name, kind = STATIC_FILES[path]
                self.send_data((root/'static'/name).read_bytes(), kind)
            elif path == '/api/health':
                self.send_json({'status': 'ok', 'version': __version__, 'tools': list(get_tools()),
                                'limits': {'connections': MAX_CONNECTIONS, 'pending_runs': MAX_PENDING_RUNS,
                                           'concurrent_calculations': 1, 'request_bytes': MAX_REQUEST_BYTES,
                                           'receipt_bytes': MAX_RECEIPT_BYTES}})
            elif path == '/api/research':
                self.send_json(json.loads((root/'data/research.json').read_text()))
            elif path.startswith('/api/examples/'):
                name = path.removeprefix('/api/examples/')
                examples = json.loads((root/'data/examples.json').read_text())
                self.send_json(examples[name] if name in examples else {'error': 'Not found.'},
                               200 if name in examples else 404)
            elif path == '/api/runs':
                self.send_json({'runs': lab.store.list()})
            elif path == '/api/audit':
                self.send_json(lab.store.audit())
            else:
                match = re.fullmatch(r'/api/runs/([a-f0-9]{32})(/report)?', path)
                row = lab.store.get(match[1]) if match else None
                self.send_json(row if row else {'error': 'Not found.'}, 200 if row else 404)

        def do_POST(self):
            if not self.allowed():
                return
            tokens = self.headers.get_all('X-Axiom-Token', [])
            if len(tokens) != 1 or not re.fullmatch(r'[A-Za-z0-9_-]{43}', tokens[0]) or not secrets.compare_digest(tokens[0], lab.token):
                self.send_json({'error': 'Session token required; open the local dashboard.'}, 403)
                return
            path = urlsplit(self.path).path
            if path not in ('/api/runs', '/api/replay'):
                self.send_json({'error': 'Not found.'}, 404)
                return
            if self.headers.get_all('Transfer-Encoding', []):
                self.send_json({'error': 'Transfer encoding is unsupported.'}, 400)
                return
            content_types = self.headers.get_all('Content-Type', [])
            if len(content_types) != 1 or content_types[0].split(';')[0].strip().lower() != 'application/json':
                self.send_json({'error': 'Content-Type must be application/json.'}, 415)
                return
            try:
                lengths = self.headers.get_all('Content-Length', [])
                if len(lengths) != 1 or not re.fullmatch(r'[0-9]{1,8}', lengths[0]):
                    raise InputError('Exactly one decimal Content-Length is required.')
                length = int(lengths[0])
                limit = MAX_RECEIPT_BYTES if path == '/api/replay' else MAX_REQUEST_BYTES
                if not 0 < length <= limit:
                    self.send_json({'error': f'Body must be 1..{limit} bytes.'}, 413)
                    return
                raw = self.rfile.read(length)
                if len(raw) != length:
                    raise InputError('Request body ended before Content-Length.')
                data = read_json(raw.decode('utf-8'), max_bytes=limit)
                if path == '/api/runs':
                    self.send_json({'id': lab.submit(data), 'status': 'QUEUED'}, 202)
                else:
                    self.send_json(lab.replay(data))
            except (InputError, UnicodeError, ValueError) as exc:
                self.send_json({'error': str(exc)}, 400)
            except OverflowError as exc:
                self.send_json({'error': str(exc)}, 429)
            except (socket.timeout, TimeoutError):
                self.send_json({'error': 'Request body read timed out.'}, 408)
            except Exception:
                self.send_json({'error': 'Internal server error.'}, 500)

    try:
        server = BoundedHTTPServer(('127.0.0.1', port), Handler)
    except Exception:
        lab.close()
        raise
    server.lab = lab
    return server


def serve(port=8765, db='axiomlab-data.sqlite3'):
    server = make_server(port, db)
    print(f'AxiomLab is running at http://127.0.0.1:{server.server_port}', flush=True)
    print('Local single-user mode. Press Ctrl+C to stop.', flush=True)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        server.server_close()
        server.lab.close()
