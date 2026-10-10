"""One calculation per process; input never selects executable code."""
import json
import sys
from .core import calculate, classify_exception
from .runtime import read_json


def main():
    try:
        spec=read_json(sys.stdin.read(65537))
        report=calculate(spec)
    except Exception as exc:
        report={"status":classify_exception(exc),"error":{"type":type(exc).__name__,"message":str(exc)[:1000]}}
    print(json.dumps(report,sort_keys=True,allow_nan=False))
    return 0


if __name__=="__main__":
    raise SystemExit(main())

