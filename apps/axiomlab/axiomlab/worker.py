"""One calculation per process; input never selects executable code."""
import json
import sys
import os
from .core import calculate, classify_exception
from .runtime import read_json


def limit_resources():
    """POSIX containment for reviewed built-ins, not an untrusted sandbox."""
    if os.name!='posix':return {'mode':'deadline-only','platform_resource_limits':False}
    import resource
    applied={}
    for name,value in [('RLIMIT_CPU',60),('RLIMIT_AS',512*1024*1024),('RLIMIT_FSIZE',8*1024*1024),('RLIMIT_CORE',0)]:
        if not hasattr(resource,name):continue
        kind=getattr(resource,name)
        try:
            soft,hard=resource.getrlimit(kind)
            ceiling=value if hard==resource.RLIM_INFINITY else min(value,hard)
            resource.setrlimit(kind,(ceiling,ceiling));applied[name]=ceiling
        except (OSError,ValueError):continue
    return {'mode':'reviewed-built-in-process','platform_resource_limits':applied,
        'scope':'Resource limits do not isolate malicious code, filesystem or network access.'}


def main(containment=None):
    containment=containment or {}
    try:
        spec=read_json(sys.stdin.read(65537))
        report=calculate(spec)
    except Exception as exc:
        report={"status":classify_exception(exc),"error":{"type":type(exc).__name__,"message":str(exc)[:1000]}}
    report['containment']=containment
    print(json.dumps(report,sort_keys=True,allow_nan=False))
    return 0


if __name__=="__main__":
    raise SystemExit(main(limit_resources()))

