"""Bounded execution and reproducibility envelope."""
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import time
from . import __version__
from .core import InputError, canonical, digest
from .gw import GW_POLICY

POLICY={"version":2,"arithmetic":"per-tool-contract","exact_tool_tolerance":"zero",
        "gravitational_wave":GW_POLICY,
        "complex_components":["re","im"],"unexpected_exceptions":"ERROR",
        "missing_data":"MISSING_INPUT","fit_check_ancestry":"disjoint-declared",
        "skip_promotion":False}


def read_json(text):
    def pairs(items):
        result={}
        for k,v in items:
            if k in result:raise InputError(f"Duplicate JSON key: {k}")
            result[k]=v
        return result
    def reject_constant(s):raise InputError("Non-finite JSON numbers are forbidden.")
    if len(text.encode())>65536:raise InputError("Maximum request size is 64 KiB.")
    try:
        value=json.loads(text,object_pairs_hook=pairs,parse_constant=reject_constant)
    except (ValueError,RecursionError) as exc:
        raise InputError(str(exc)[:200]) from exc
    if not isinstance(value,dict):raise InputError("Request must be a JSON object.")
    return value


def source_fingerprint():
    root=Path(__file__).parent
    files={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(root.glob('*.py'))}
    return {"files":files,"sha256":digest(files)}


def execute(spec, timeout=8.0):
    if not 0<timeout<=60:raise ValueError("timeout must be within (0,60].")
    encoded=canonical(spec)
    if len(encoded.encode())>65536:raise InputError("Maximum request size is 64 KiB.")
    started=time.monotonic()
    env=dict(os.environ)
    env['PYTHONPATH']=str(Path(__file__).resolve().parent.parent)
    env['PYTHONHASHSEED']='0'
    try:
        proc=subprocess.run([sys.executable,'-m','axiomlab.worker'],input=encoded,
            text=True,capture_output=True,timeout=timeout,env=env,
            cwd=str(Path(__file__).resolve().parent.parent))
        if proc.returncode!=0:
            report={"status":"ERROR","error":{"type":"WorkerExit","message":f"Worker exited with code {proc.returncode}."}}
        else:
            try:report=json.loads(proc.stdout)
            except ValueError:report={"status":"ERROR","error":{"type":"WorkerProtocol","message":"Worker did not return a JSON report."}}
    except subprocess.TimeoutExpired:
        report={"status":"TIMEOUT","error":{"type":"DeadlineExceeded","message":f"Calculation exceeded {timeout:g} seconds; worker was terminated."}}
    except OSError as exc:
        report={"status":"ERROR","error":{"type":type(exc).__name__,"message":str(exc)[:300]}}
    report.update({"schema_version":1,"input_sha256":digest(spec),"policy_sha256":digest(POLICY),
                   "policy":POLICY,"implementation":source_fingerprint(),
                   "runtime":{"python":platform.python_version(),"platform":platform.system(),
                              "axiomlab":__version__,"elapsed_ms":round((time.monotonic()-started)*1000,3),"timeout_seconds":timeout}})
    return report


def replay(receipt):
    if not isinstance(receipt,dict) or not isinstance(receipt.get('request'),dict) or not isinstance(receipt.get('report'),dict):
        raise InputError("Receipt requires request and report objects.")
    previous=receipt['report']
    if digest(receipt['request'])!=previous.get('input_sha256'):
        return {"reproduced":False,"reason":"Input digest mismatch."}
    if previous.get('policy_sha256')!=digest(POLICY):
        return {"reproduced":False,"reason":"Verification policy has changed."}
    if previous.get('implementation',{}).get('sha256')!=source_fingerprint()['sha256']:
        return {"reproduced":False,"reason":"Implementation version differs; do not silently replay under different code."}
    current=execute(receipt['request'])
    keys=['status','result','checks','contract','error','input_sha256','policy_sha256']
    reproduced=all(previous.get(k)==current.get(k) for k in keys)
    return {"reproduced":reproduced,"status":current['status'],
            "reason":"Semantic report matches." if reproduced else "Semantic report differs.",
            "limits":"Reproduction is not a signature, trusted timestamp or independent scientific proof."}

