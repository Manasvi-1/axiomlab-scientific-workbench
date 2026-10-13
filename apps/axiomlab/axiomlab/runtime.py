"""Bounded execution and reproducibility envelope."""
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import subprocess
import sys
import tempfile
import threading
import time
from . import __version__
from .core import InputError, canonical, digest
from .gw import GW_POLICY
from .observations import OBSERVATION_POLICY
from .sampling import SAMPLER_POLICY
from .inference import INFERENCE_POLICY
from .confidence import CONFIDENCE_POLICY

POLICY={"version":7,"arithmetic":"per-tool-contract","exact_tool_tolerance":"zero",
        "gravitational_wave":GW_POLICY,
        "observational_data":OBSERVATION_POLICY,
        "sampling":SAMPLER_POLICY,"joint_inference":INFERENCE_POLICY,"calibration_evidence":CONFIDENCE_POLICY,
        "worker_environment":"system-setting allowlist; no parent service credentials",
        "worker_limits":"POSIX CPU, address space, file size and core limits; deadline on all platforms",
        "complex_components":["re","im"],"unexpected_exceptions":"ERROR",
        "missing_data":"MISSING_INPUT","fit_check_ancestry":"disjoint-declared",
        "skip_promotion":False}

MAX_REQUEST_BYTES = 65536
MAX_RECEIPT_BYTES = 1024 * 1024
MAX_JSON_DEPTH = 32
MAX_JSON_NODES = 32768


def read_json(text, max_bytes=MAX_REQUEST_BYTES, max_nodes=MAX_JSON_NODES, max_depth=MAX_JSON_DEPTH):
    def pairs(items):
        result={}
        for k,v in items:
            if k in result:raise InputError(f"Duplicate JSON key: {k}")
            result[k]=v
        return result
    def reject_constant(s):raise InputError("Non-finite JSON numbers are forbidden.")
    def finite_float(s):
        value = float(s)
        if not math.isfinite(value):
            raise InputError("JSON number exceeds the finite floating-point range.")
        return value
    if len(text.encode()) > max_bytes:
        raise InputError(f"JSON exceeds the {max_bytes}-byte limit.")
    try:
        value=json.loads(text,object_pairs_hook=pairs,parse_constant=reject_constant,
                         parse_float=finite_float)
    except (ValueError,RecursionError) as exc:
        raise InputError(str(exc)[:200]) from exc
    if not isinstance(value,dict):raise InputError("Request must be a JSON object.")
    pending = [(value, 0)]
    nodes = 0
    while pending:
        item, depth = pending.pop()
        nodes += 1
        if depth > max_depth or nodes > max_nodes:
            raise InputError("JSON nesting or node count exceeds the supported limit.")
        if isinstance(item, dict):
            pending.extend((child, depth + 1) for child in item.values())
        elif isinstance(item, list):
            pending.extend((child, depth + 1) for child in item)
    return value


def read_file(path, max_bytes=MAX_REQUEST_BYTES, max_nodes=MAX_JSON_NODES, max_depth=MAX_JSON_DEPTH):
    """Bound bytes before decoding files supplied through the command line."""
    with Path(path).open('rb') as stream:
        raw = stream.read(max_bytes + 1)
    if len(raw) > max_bytes:
        raise InputError(f"JSON exceeds the {max_bytes}-byte limit.")
    return read_json(raw.decode('utf-8'), max_bytes=max_bytes, max_nodes=max_nodes, max_depth=max_depth)


def source_fingerprint():
    root=Path(__file__).parent
    files={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(root.glob('*.py'))}
    return {"files":files,"sha256":digest(files)}


def _run_worker(encoded, timeout, env, cwd):
    """Run the reviewed worker while keeping captured stdout within the receipt limit."""
    # A bounded request file avoids blocking on a pipe when a worker never reads
    # stdin. The child inherits its own handle, so the parent can close this one.
    with tempfile.TemporaryFile() as request:
        request.write(encoded.encode('utf-8'))
        request.seek(0)
        proc = subprocess.Popen([sys.executable, '-m', 'axiomlab.worker'],
                                stdin=request, stdout=subprocess.PIPE,
                                stderr=subprocess.DEVNULL, env=env, cwd=cwd)
    output = bytearray()
    overflow = threading.Event()

    def drain_stdout():
        while True:
            chunk = proc.stdout.read1(65536)
            if not chunk:
                return
            remaining = MAX_RECEIPT_BYTES - len(output)
            if len(chunk) > remaining:
                if remaining > 0:
                    output.extend(chunk[:remaining])
                overflow.set()
                try:
                    proc.kill()
                except OSError:
                    pass
            elif not overflow.is_set():
                output.extend(chunk)

    reader = threading.Thread(target=drain_stdout, name='axiomlab-worker-output', daemon=True)
    reader.start()
    started = time.monotonic()
    try:
        remaining = timeout - (time.monotonic() - started)
        if remaining <= 0:
            raise subprocess.TimeoutExpired(proc.args, timeout)
        returncode = proc.wait(timeout=remaining)
    except (BrokenPipeError, OSError):
        if proc.poll() is None:
            proc.kill()
        proc.wait()
        raise
    except subprocess.TimeoutExpired:
        if proc.poll() is None:
            proc.kill()
        proc.wait()
        raise
    finally:
        reader.join()
        if proc.stdout:
            proc.stdout.close()
    return returncode, bytes(output), overflow.is_set()


def execute(spec, timeout=8.0):
    if isinstance(timeout,bool) or not isinstance(timeout,(int,float)) or not math.isfinite(timeout) or not 0<timeout<=60:raise ValueError("timeout must be within (0,60].")
    try:
        encoded=canonical(spec)
    except (ValueError, TypeError, RecursionError) as exc:
        raise InputError("Calculation inputs must be finite JSON values.") from exc
    read_json(encoded)
    started=time.monotonic()
    # Built-ins need interpreter/system settings, not service credentials.
    env={key:os.environ[key] for key in ('PATH','SYSTEMROOT','WINDIR','TEMP','TMP','LANG','LC_ALL') if key in os.environ}
    env['PYTHONPATH']=str(Path(__file__).resolve().parent.parent)
    env['PYTHONHASHSEED']='0'
    try:
        returncode, stdout, overflow = _run_worker(
            encoded, timeout, env, str(Path(__file__).resolve().parent.parent))
        if overflow:
            report={"status":"ERROR","error":{"type":"WorkerProtocol","message":"Worker report exceeds the allowed receipt size."}}
        elif returncode!=0:
            report={"status":"ERROR","error":{"type":"WorkerExit","message":f"Worker exited with code {returncode}."}}
        else:
            try:
                report=read_json(stdout.decode('utf-8'),max_bytes=MAX_RECEIPT_BYTES)
                if not isinstance(report.get('status'),str):
                    raise InputError("Worker report has no string status.")
            except (InputError,UnicodeError,ValueError,TypeError):
                report={"status":"ERROR","error":{"type":"WorkerProtocol","message":"Worker returned an invalid JSON report."}}
    except subprocess.TimeoutExpired:
        report={"status":"TIMEOUT","error":{"type":"DeadlineExceeded","message":f"Calculation exceeded {timeout:g} seconds; worker was terminated."}}
    except OSError as exc:
        report={"status":"ERROR","error":{"type":type(exc).__name__,"message":str(exc)[:300]}}
    report.update({"schema_version":1,"input_sha256":digest(spec),"policy_sha256":digest(POLICY),
                   "policy":POLICY,"implementation":source_fingerprint(),
                   "runtime":{"python":platform.python_version(),"platform":platform.system(),
                              "axiomlab":__version__,"elapsed_ms":round((time.monotonic()-started)*1000,3),"timeout_seconds":timeout}})
    return report


def replay(receipt, timeout=8.0):
    if not isinstance(receipt,dict) or not isinstance(receipt.get('request'),dict) or not isinstance(receipt.get('report'),dict):
        raise InputError("Receipt requires request and report objects.")
    previous=receipt['report']
    if digest(receipt['request'])!=previous.get('input_sha256'):
        return {"reproduced":False,"reason":"Input digest mismatch."}
    if previous.get('policy')!=POLICY or previous.get('policy_sha256')!=digest(POLICY):
        return {"reproduced":False,"reason":"Verification policy has changed."}
    implementation = previous.get('implementation')
    if not isinstance(implementation, dict) or implementation!=source_fingerprint():
        return {"reproduced":False,"reason":"Implementation version differs; do not silently replay under different code."}
    current=execute(receipt['request'], timeout)
    keys=['schema_version','tool','status','result','checks','contract','arithmetic','label_scope','error','input_sha256','policy_sha256']
    reproduced=all(previous.get(k)==current.get(k) for k in keys)
    return {"reproduced":reproduced,"status":current['status'],
            "reason":"Semantic report matches." if reproduced else "Semantic report differs.",
            "limits":"Reproduction is not a signature, trusted timestamp or independent scientific proof."}

