"""REGRESSION GATE: re-run the banked calibration grid of the default JC
calibration table (6 synthetic cases) and diff against the shipped table.

    python -m certified_evidence.gate            # full: 6 x 2 budgets x 4 seeds
    python -m certified_evidence.gate --quick    # 6 cases x smallest budget x 2 seeds
    python -m certified_evidence.gate --mode v2  # accuracy-gate another mode

Checks (tolerances are BANKED in the calibration file by its stated rule,
not chosen at run time):
  REPRO     (mode v1 only)  |logZ_new - logZ_banked| <= tol.repro_logZ
            per run.  v1 with the banked seeds is deterministic; on the
            build that banked the table the diff is exactly 0.0.
  ACCURACY  (every mode)    |logZ_new - exact| <= tol.run_abs_dev[budget]
            per run, and mean|dev| <= tol.mean_abs_dev[budget] per budget.

This is the gate any estimator change must pass -- against a table banked
ON the changed estimator (a new calibration version cut from its runs;
the previous table stays shipped as the previous estimator's record) --
before an estimate may carry the calibration reference.  Exit code 0 =
PASS, 1 = FAIL.
"""
import argparse
import json
import os
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor

from .calibration import load_calibration, DEFAULT_VERSION


def _run_one(job):
    """Worker: one (case, budget, seed) cell.  Fresh objects per process."""
    case, budget, seed, mode, cal_version = job
    warnings.filterwarnings('ignore')          # Sobol power-of-2 notice
    from .calibration import load_calibration as _lc
    from .estimator import Estimator
    from .models import JC69
    cal = _lc(cal_version)
    ds, tree, exact = cal.calibration_case(case)
    t0 = time.time()
    res = Estimator(model=JC69(), mode=mode, calibration=cal).evidence(
        ds, tree=tree, budget=budget, seed=seed)
    return dict(case=case, budget=budget, seed=seed, logZ=res.logZ,
                dev=res.logZ - exact, n_evals=res.n_evals,
                wall_s=time.time() - t0)


def run_gate(mode='v1', cal_version=DEFAULT_VERSION, budgets=None, seeds=None,
             quick=False, workers=None, report=None):
    cal = load_calibration(cal_version)
    tol = cal.tolerances
    budgets = list(budgets) if budgets else list(cal.budgets)
    seeds = list(seeds) if seeds else list(cal.seeds)
    if quick:
        budgets, seeds = [min(budgets)], seeds[:2]
    jobs = [(c, b, s, mode, cal_version)
            for c in cal.case_ids for b in budgets for s in seeds]
    workers = workers or min(len(jobs), os.cpu_count() or 4, 36)

    print(f'REGRESSION GATE  calibration={cal.version}  estimator={mode}')
    print(f'  {len(cal.case_ids)} cases x budgets {budgets} x seeds {seeds} '
          f'= {len(jobs)} runs on {workers} workers')
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=workers) as ex:
        rows = list(ex.map(_run_one, jobs))
    wall = time.time() - t0

    # ---- checks ----
    failures = []
    per_budget = {b: [] for b in budgets}
    check_repro = (mode == 'v1')
    hdr = (f"{'case':<14}{'budget':>9}{'seed':>5}{'logZ':>16}{'dev':>12}"
           + ("{:>14}".format('repro_diff') if check_repro else ''))
    print('\n' + hdr)
    for r in rows:
        b = r['budget']
        per_budget[b].append(abs(r['dev']))
        line = (f"{r['case']:<14}{b:>9}{r['seed']:>5}{r['logZ']:>16.6f}"
                f"{r['dev']:>12.2e}")
        # ACCURACY per run (tolerance banked per budget; unbanked budgets
        # use the loosest banked tolerance)
        tol_run = tol['run_abs_dev'].get(
            str(b), max(tol['run_abs_dev'].values()))
        if abs(r['dev']) > tol_run:
            failures.append(f"ACCURACY {r['case']} b={b} s={r['seed']}: "
                            f"|dev|={abs(r['dev']):.2e} > {tol_run}")
            line += '  FAIL-acc'
        # REPRO per run against the banked cell (v1 only)
        if check_repro:
            banked = cal.banked(r['case'], b, r['seed'])
            if banked is None:
                line += f"{'(unbanked)':>14}"
            else:
                diff = abs(r['logZ'] - banked['logZ'])
                r['repro_diff'] = diff
                line += f'{diff:>14.2e}'
                if diff > tol['repro_logZ']:
                    failures.append(
                        f"REPRO {r['case']} b={b} s={r['seed']}: "
                        f"|logZ-banked|={diff:.2e} > {tol['repro_logZ']}")
                    line += '  FAIL-repro'
        print(line)

    print()
    for b in budgets:
        devs = per_budget[b]
        mean_dev = sum(devs) / len(devs)
        tol_mean = tol['mean_abs_dev'].get(
            str(b), max(tol['mean_abs_dev'].values()))
        banked_sum = cal.summary().get(str(b))
        ok = mean_dev <= tol_mean
        if not ok:
            failures.append(f'ACCURACY budget {b}: mean|dev|={mean_dev:.2e} '
                            f'> {tol_mean}')
        print(f'budget {b:>8}: mean|dev| {mean_dev:.2e} '
              f'(tol {tol_mean:.0e}'
              + (f", banked {banked_sum['mean_abs_dev']:.2e}" if banked_sum
                 else '')
              + f"), max|dev| {max(devs):.2e}  "
              + ('OK' if ok else 'FAIL'))

    verdict = 'PASS' if not failures else 'FAIL'
    print(f'\nGATE {verdict}  ({len(jobs)} runs, {wall:.0f}s wall)')
    for f in failures:
        print('  ' + f)

    if report:
        json.dump(dict(gate=verdict, calibration=cal.version, mode=mode,
                       budgets=budgets, seeds=seeds, wall_s=wall,
                       tolerances=tol, failures=failures, runs=rows),
                  open(report, 'w'), indent=1)
        print(f'report -> {report}')
    return verdict == 'PASS'


def main(argv=None):
    ap = argparse.ArgumentParser(
        prog='python -m certified_evidence.gate',
        description='Re-run the banked calibration grid of the default JC '
                    'calibration table (6 cases) and diff against the '
                    'shipped table (the estimator-change gate).')
    ap.add_argument('--mode', default='v1', choices=('v1', 'v2'),
                    help="estimator mode to gate (default v1 = the banked repro "
                         "path; v2 gets the accuracy gate only)")
    ap.add_argument('--calibration', default=DEFAULT_VERSION,
                    help=f'shipped JC calibration version key (default {DEFAULT_VERSION})')
    ap.add_argument('--budgets', type=int, nargs='*', default=None)
    ap.add_argument('--seeds', type=int, nargs='*', default=None)
    ap.add_argument('--quick', action='store_true',
                    help='smallest budget x 2 seeds (smoke gate)')
    ap.add_argument('--workers', type=int, default=None)
    ap.add_argument('--report', default=None, help='write JSON report here')
    args = ap.parse_args(argv)
    ok = run_gate(mode=args.mode, cal_version=args.calibration,
                  budgets=args.budgets, seeds=args.seeds, quick=args.quick,
                  workers=args.workers, report=args.report)
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
