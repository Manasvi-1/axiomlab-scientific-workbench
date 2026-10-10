#!/usr/bin/env python3
"""HILL H4 — large-m bench harness: the GPU runner (refuses cleanly
off-device).

  run_case(case_path, ...)   the m-bench runner (one shape per invocation:
      truncated-shape CPU-vs-GPU byte-identity gate + planted
      mutation, then ONE timed full-shape prime; OOM caught and recorded as
      the measured verdict).  GPU-ONLY: on a box without CUDA it raises
      BenchUnavailable BY NAME before touching torch state — never a
      silent CPU fallback, never a crash.  CLI:
          python -m phyloexact.hill.bench run --case CASE.json
              [--kit DIR] [--steps gate,bench] [--full-mutation] [--out DIR]

The kit default resolves through the package gpu_kit pin; the
CUDA-presence refusal is hoisted to the entry (BenchUnavailable by
name).  Fences (riding): measured numbers only; beyond-envelope cells
are projections, never results; no biology claims.
"""
import argparse
import hashlib
import json
import os
import sys
import time
import traceback

from ..lanes._pins import pin_dir

HERE = os.path.dirname(os.path.abspath(__file__))


class BenchUnavailable(RuntimeError):
    """Named refusal: the GPU leg cannot run on this box; reason in
    args[0] together with the smallest capability that would unlock it."""


def device_id():
    import torch
    d = dict(torch=torch.__version__, cuda_available=torch.cuda.is_available())
    if d['cuda_available']:
        pr = torch.cuda.get_device_properties(0)
        d.update(gpu=pr.name, total_mem_bytes=int(pr.total_memory),
                 cuda=torch.version.cuda)
    return d


def require_cuda():
    """Refuse BY NAME (BenchUnavailable) unless a CUDA device is present."""
    try:
        import torch
    except ImportError:
        raise BenchUnavailable(
            "BenchUnavailable: torch is not importable on this box; the H4 "
            "m-bench runner is GPU-only (smallest unlock: a CUDA box with "
            "torch and a large-memory data-center card).")
    if not torch.cuda.is_available():
        raise BenchUnavailable(
            "BenchUnavailable: torch sees no CUDA device on this box; the "
            "H4 m-bench runner is GPU-only (smallest unlock: a CUDA card "
            "with memory sized to the case's mem_model_gb).")


def sha(path):
    return hashlib.sha256(open(path, 'rb').read()).hexdigest()


# --------------------------------------------------------------- GPU runner

def run_case(case_path, kit=None, steps=('gate', 'bench'),
             full_mutation=False, out=None):
    """One bench case (gate + bench steps).  GPU-only; refuses by name
    off-device.  Returns the exit code the staged runner would sys.exit."""
    require_cuda()
    kit = kit or pin_dir('gpu_kit')
    if kit not in sys.path:
        sys.path.insert(0, kit)
    from parseval_engine import find_parseval_primes
    from gpu_spec import Z_spec_gpu, DEV
    from core_spec import Z_spec

    case = json.load(open(case_path))
    name = case['name']
    out = out or os.path.join(os.path.dirname(os.path.abspath(case_path)),
                              'results')
    os.makedirs(out, exist_ok=True)
    dev = device_id()
    print(f"[h4] case={name} N={case['N']} m={case['m']} M={case['M']} "
          f"dev={DEV} {dev.get('gpu', 'cpu-only')}", flush=True)

    if 'gate' in steps:
        ut = case['trunc_u']
        Mt = max(sum(v for k, v in ut.items()
                     if k not in ('xxxx', 'xxyy')) + 1, 2)
        primes = find_parseval_primes(Mt, 2)
        rec = dict(case=name, step='gate', trunc_u=ut, Mt=Mt,
                   primes=primes, device=dev, checks=[])
        ok = True
        for p, w in primes:
            zc = int(Z_spec(ut, p, w))
            zg = int(Z_spec_gpu(ut, p, w))
            good = (zc == zg)
            ok &= good
            rec['checks'].append(dict(p=p, w=w, cpu=zc, gpu=zg,
                                      byte_identical=good))
            print(f"  [gate] p={p} cpu={zc} gpu={zg} "
                  f"{'OK' if good else 'FAIL'}", flush=True)
        p, w = primes[0]
        zmut = int(Z_spec_gpu(ut, p, w, corrupt=((0, 1, 0, 1, 0), 1)))
        fired = (zmut != rec['checks'][0]['gpu'])
        ok &= fired
        rec['planted_mutation'] = dict(p=p, clean=rec['checks'][0]['gpu'],
                                       mutated=zmut, fired=fired)
        rec['PASS'] = bool(ok)
        print(f"  [gate] mutation fired={fired}  GATE "
              f"{'PASS' if ok else 'FAIL'}", flush=True)
        json.dump(rec, open(f'{out}/{name}_gate.json', 'w'), indent=1)
        if not ok:
            return 1

    if 'bench' in steps:
        mani = json.load(open(os.path.join(
            os.path.dirname(os.path.abspath(case_path)), case['manifest'])))
        p, w = mani[0]
        rec = dict(case=name, step='bench', N=case['N'], m=case['m'],
                   M=case['M'], L0=case['L0'], P=case['P'],
                   nprime_per_set=case['nprime_per_set'],
                   tier1_jobs=case['tier1_jobs'], p=p, w=w, device=dev,
                   case_sha256=sha(case_path),
                   mem_model_gb=case['mem_model_gb'])
        tm = {}
        t0 = time.time()
        try:
            z = Z_spec_gpu(case['u'], p, w, timers=tm, log_every=50)
            rec.update(Z=int(z), secs=round(time.time() - t0, 2),
                       timers={k: (round(v, 2) if isinstance(v, float)
                                   else v) for k, v in tm.items()},
                       verdict='RAN')
            print(f"  [bench] p={p} Z={int(z)} {rec['secs']}s "
                  f"timers={rec['timers']}", flush=True)
            if full_mutation:
                t1 = time.time()
                zm = int(Z_spec_gpu(case['u'], p, w,
                                    corrupt=((0, 1, 0, 1, 0), 1)))
                rec['full_mutation'] = dict(
                    mutated=zm, fired=bool(zm != int(z)),
                    secs=round(time.time() - t1, 2))
                print(f"  [bench] full-shape mutation fired="
                      f"{rec['full_mutation']['fired']}", flush=True)
        except Exception as e:
            import torch
            rec.update(verdict='FAILED', error=repr(e)[:2000],
                       secs=round(time.time() - t0, 2),
                       traceback=traceback.format_exc()[-4000:])
            if isinstance(e, torch.cuda.OutOfMemoryError):
                rec['verdict'] = 'OOM'
                try:
                    rec['allocator'] = {
                        k: int(v) for k, v in
                        torch.cuda.memory_stats().items()
                        if k in ('allocated_bytes.all.peak',
                                 'reserved_bytes.all.peak')}
                except Exception:
                    pass
            print(f"  [bench] {rec['verdict']}: {rec['error'][:200]}",
                  flush=True)
        json.dump(rec, open(f'{out}/{name}_bench.json', 'w'), indent=1)
        return 0 if rec['verdict'] in ('RAN', 'OOM') else 1
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(
        prog="python -m phyloexact.hill.bench",
        description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run", help="GPU m-bench runner (refuses off-device)")
    r.add_argument("--case", required=True)
    r.add_argument("--kit", default=None)
    r.add_argument("--steps", default="gate,bench")
    r.add_argument("--full-mutation", action="store_true")
    r.add_argument("--out", default=None)
    a = ap.parse_args(argv)
    try:
        return run_case(a.case, kit=a.kit, steps=a.steps.split(","),
                        full_mutation=a.full_mutation, out=a.out)
    except BenchUnavailable as e:
        print(str(e), file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
