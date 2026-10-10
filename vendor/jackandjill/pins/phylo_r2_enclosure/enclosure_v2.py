#!/usr/bin/env python3
"""R2 v2: TWO-SIDED certified GTR+Gamma4 enclosure.

Fixes v1's stage-2 lower-bound collapse (see RIGOR_V2.md section 3):
  (a) the mean-value pass is ALWAYS on (v1's lcut economy suppressed it on
      every box holding posterior mass, so lower bounds stayed ~0);
  (b) float-MAP warm-start presplit so peak-scale boxes activate the
      mean-value form immediately (placement is float heuristics; every
      BOUND is arb/fmpq — see RIGOR_V2.md register split);
  (c) priority queue on per-box radius (= contribution to total enclosure
      width; volume is inside the radius), crash-safe .jsonl cell log.

JC sanity gate has two legs (RIGOR_V2.md):
  leg A: the adaptive-box machinery (the exact code path used for GTR)
         run on JC; gate = exact-fmpq CONTAINMENT of the banked rational Z,
         width reported honestly (O(h^2) box forms cannot reach 1e-3 nat in
         5-D at any feasible budget: N ~ (8*sqrt(5/eps))^5 ~ 1e13 cells).
  leg B: v2's sub-box tensor Gauss-Legendre evaluator (EXACT for the
         polynomial JC integrand, degree <= #sites per axis) on a 2-box
         decomposition of [0,1]^5; gate = containment AND width <= 1e-3.

All v1 code is reused read-only via module import; v1 files unmodified.
"""
import argparse
import heapq
import importlib.util
import json
import math
import os
import sys
import time
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location('enclosure_v1',
                                               os.path.join(HERE, 'enclosure.py'))
v1 = importlib.util.module_from_spec(_spec)
sys.modules['enclosure_v1'] = v1        # so fork children can unpickle v1._g_box
_spec.loader.exec_module(v1)

CASE = 'trnaq_12-34'
TOPO_KEY = '12|34'
ORIG_GTR = (list(v1.GTR_S), list(v1.GTR_PI))


def set_model(model):
    """Configure v1 module globals for 'jc' (NCAT=1, rate 1, pi=1/4, s=1)
    or 'gtr' (v1 defaults: GTR point + certified Gamma4 alpha=1/2 rates).
    Returns (ncat, pi_pairs, Q_pairs, CQ_pair, rk_pairs)."""
    if model == 'jc':
        v1.GTR_S = [(1, 1)] * 6
        v1.GTR_PI = [(1, 4)] * 4
        ncat, rk_pairs = 1, [(1, 1, 1, 1)]
    elif model == 'gtr':
        v1.GTR_S, v1.GTR_PI = list(ORIG_GTR[0]), list(ORIG_GTR[1])
        ncat, rk_pairs = 4, v1.gamma_rates_certified()
    else:
        raise ValueError(model)
    pi, Q, CQ = v1.gtr_Q()
    pi_pairs = [(int(p.p), int(p.q)) for p in pi]
    Q_pairs = [[(int(x.p), int(x.q)) for x in row] for row in Q]
    CQ_pair = (int(CQ.p), int(CQ.q))
    return ncat, pi_pairs, Q_pairs, CQ_pair, rk_pairs


# ---------------- fast certified P-matrix overrides ------------------------
# v1's _pmats uses arb_mat.exp over the (wide) branch-time interval, which is
# both slow and loose on coarse boxes.  v2 overrides v1._pmats per model:
#   JC : P_same=(1+3u)/4, P_diff=(1-u)/4, QP_same=-u, QP_diff=u/3 (exact
#        linear in u; classical closed form of exp(Q_JC t) at u=exp(-4t/3)).
#   GTR: certified spectral form.  D^(1/2) Q D^(-1/2) is symmetric (exact
#        rational similarity), so Q has real spectrum; charpoly roots are
#        enclosed rigorously (fmpz_mat.charpoly + fmpz_poly.complex_roots),
#        pairwise-disjoint enclosures certify simplicity; lambda=0 is exact
#        (row sums).  Frobenius covariants M_i = prod_{j!=i}(Q-lambda_j)/
#        (lambda_i-lambda_j) give  exp(Q r t) = sum_i u^(-(3/4) r lambda_i)
#        M_i  and  Q exp(Q r t) = sum_i lambda_i u^(...) M_i;  interval
#        evaluation of every ingredient => certified enclosures, tight even
#        on wide u-intervals (arb ball power, no matrix exp).

def _ball_pairs(x):
    """arb ball -> (lo_p, lo_q, hi_p, hi_q) exact fmpq bounds (outward)."""
    from flint import fmpq
    mm, me = x.mid().man_exp()
    rm, re = x.rad().man_exp()
    lo = fmpq(int(mm)) * fmpq(2)**int(me) - fmpq(int(rm)) * fmpq(2)**int(re)
    hi = fmpq(int(mm)) * fmpq(2)**int(me) + fmpq(int(rm)) * fmpq(2)**int(re)
    return (int(lo.p), int(lo.q), int(hi.p), int(hi.q))


def _pairs_ball(p, arb, fmpq):
    return arb(fmpq(p[0], p[1])).union(arb(fmpq(p[2], p[3])))


def spectral_certified(prec=256):
    """Certified spectral data for the CURRENT v1 GTR point.
    Returns dict(lams=[pairs or None(=exact 0)], Ms=[[pairs]4x4]x4) or None
    if the spectrum is not certified simple (caller falls back to v1)."""
    from flint import arb, ctx, fmpq, fmpz_mat, fmpz_poly
    old = ctx.prec
    ctx.prec = prec
    try:
        piq, Qq, _ = v1.gtr_Q()
        den = 1
        for row in Qq:
            for x in row:
                den = den * int(x.q) // math.gcd(den, int(x.q))
        A = fmpz_mat([[int(x.p) * (den // int(x.q)) for x in row]
                      for row in Qq])
        cp = A.charpoly()
        roots = cp.complex_roots()
        if any(m != 1 for (_r, m) in roots) or len(roots) != 4:
            return None
        lams = []
        for (r, _m) in roots:
            # scaled eigenvalue of den*Q; realness is rigorous (D^1/2 Q
            # D^-1/2 symmetric => real spectrum), so the real-part
            # enclosure contains the true root
            tn = type(r).__name__
            if tn in ('int', 'fmpz'):
                lam = arb(fmpq(int(r), den))
            elif tn == 'acb':
                lam = r.real / den
            else:
                lam = arb(r) / den
            lams.append(lam)
        # exact-zero eigenvalue (row sums are 0 => 0 is a TRUE root; it
        # lies in exactly one of the disjoint enclosures): snap it
        zi = [i for i, l in enumerate(lams)
              if _ball_pairs(l)[0] * _ball_pairs(l)[2] <= 0]
        if len(zi) != 1:
            return None
        zero_i = zi[0]
        lams[zero_i] = arb(0)
        # certified simplicity: pairwise disjoint enclosures
        for i in range(4):
            for j in range(i + 1, 4):
                if not (lams[i] < lams[j] or lams[j] < lams[i]):
                    return None
        Qb = [[arb(x) for x in row] for row in Qq]
        Ms = []
        for i in range(4):
            M = [[arb(1) if r == c else arb(0) for c in range(4)]
                 for r in range(4)]
            for j in range(4):
                if j == i:
                    continue
                sc = 1 / (lams[i] - lams[j])
                # M <- M @ (Qb - lam_j I) * sc
                N = [[arb(0)] * 4 for _ in range(4)]
                for r in range(4):
                    for c in range(4):
                        s = arb(0)
                        for t in range(4):
                            B = Qb[t][c] - lams[j] if t == c else Qb[t][c]
                            s += M[r][t] * B
                        N[r][c] = s * sc
                M = N
            Ms.append(M)
        # defense-in-depth containment checks (not needed for rigor)
        for r in range(4):
            for c in range(4):
                sI = sum((Ms[i][r][c] for i in range(4)), arb(0))
                sQ = sum((lams[i] * Ms[i][r][c] for i in range(4)), arb(0))
                dI = _ball_pairs(sI - (arb(1) if r == c else arb(0)))
                dQ = _ball_pairs(sQ - Qb[r][c])
                assert dI[0] <= 0 <= dI[2]
                assert dQ[0] <= 0 <= dQ[2]
        return dict(lams=[None if i == zero_i else _ball_pairs(l)
                          for i, l in enumerate(lams)],
                    Ms=[[[_ball_pairs(M[r][c]) for c in range(4)]
                         for r in range(4)] for M in Ms])
    finally:
        ctx.prec = old


_G2 = {}


def _pmats_jc(iv, k):
    """Exact-linear certified (P, QP) for JC (NCAT=1, unit rate)."""
    key = (iv[0], iv[1], iv[2], iv[3], k)
    memo = v1._G['memo']
    if key in memo:
        return memo[key]
    arb, fmpq = v1._G['arb'], v1._G['fmpq']
    a, b = fmpq(iv[0], iv[1]), fmpq(iv[2], iv[3])
    sm = arb((1 + 3 * a) / 4).union(arb((1 + 3 * b) / 4))
    df = arb((1 - b) / 4).union(arb((1 - a) / 4))
    qs = arb(-b).union(arb(-a))
    qd = arb(a / 3).union(arb(b / 3))
    cP, c1 = v1._G['clampP'], v1._G['clamp1']
    sm, df = sm.intersection(cP), df.intersection(cP)
    qs, qd = qs.intersection(c1), qd.intersection(c1)
    P = [[sm if i == j else df for j in range(4)] for i in range(4)]
    QP = [[qs if i == j else qd for j in range(4)] for i in range(4)]
    if len(memo) > 20000:
        memo.clear()
    memo[key] = (P, QP)
    return memo[key]


def _pmats_spec(iv, k):
    """Certified (P, QP) via spectral covariants (GTR), u-power form."""
    key = (iv[0], iv[1], iv[2], iv[3], k)
    memo = v1._G['memo']
    if key in memo:
        return memo[key]
    arb, fmpq = v1._G['arb'], v1._G['fmpq']
    # endpoint balls (exact fmpq, strictly positive); the wide hull ball
    # would round below 0 and nan the power.  u^kappa is monotone in u for
    # kappa >= 0, so the union of the endpoint images encloses the range.
    ua, ub = arb(fmpq(iv[0], iv[1])), arb(fmpq(iv[2], iv[3]))
    lams, Ms, kap = _G2['lams'], _G2['Ms'], _G2['kappa']
    P = [[arb(0)] * 4 for _ in range(4)]
    QP = [[arb(0)] * 4 for _ in range(4)]
    for i in range(4):
        kv = kap[k][i]
        pw = arb(1) if kv is None else (ua ** kv).union(ub ** kv)
        lp = lams[i] * pw
        Mi = Ms[i]
        for r in range(4):
            Mr = Mi[r]
            Pr, Qr = P[r], QP[r]
            for c in range(4):
                Pr[c] += pw * Mr[c]
                Qr[c] += lp * Mr[c]
    cP, c1 = v1._G['clampP'], v1._G['clamp1']
    Pc = [[P[i][j].intersection(cP) for j in range(4)] for i in range(4)]
    QPc = [[QP[i][j].intersection(c1) for j in range(4)] for i in range(4)]
    if len(memo) > 20000:
        memo.clear()
    memo[key] = (Pc, QPc)
    return memo[key]


def _init_v2(ncat, patterns, pi_pairs, Q_pairs, CQ_pair, rk_pairs, prec,
             model='gtr', spec_data=None):
    from flint import arb, fmpq
    v1.NCAT = ncat          # BEFORE _g_init (it builds quarter = 1/NCAT)
    v1._g_init(patterns, pi_pairs, Q_pairs, CQ_pair, rk_pairs, prec)
    if model == 'jc':
        v1._pmats = _pmats_jc
    elif spec_data is not None:
        lams = [arb(0) if p is None else _pairs_ball(p, arb, fmpq)
                for p in spec_data['lams']]
        Ms = [[[_pairs_ball(spec_data['Ms'][i][r][c], arb, fmpq)
                for c in range(4)] for r in range(4)] for i in range(4)]
        c34 = arb(3) / 4
        rks = [_pairs_ball(p, arb, fmpq) for p in rk_pairs]
        kappa = [[None if spec_data['lams'][i] is None
                  else -c34 * rks[k] * lams[i]
                  for i in range(4)] for k in range(ncat)]
        _G2.update(lams=lams, Ms=Ms, kappa=kappa)
        v1._pmats = _pmats_spec


# ---------------- gap-2: float placement stage (NON-rigorous) --------------
# Register split: everything in this section is float and is used ONLY to
# decide WHERE to presplit boxes.  No bound depends on it.

def _float_model(case, model):
    import numpy as np
    set_model(model)
    pats = v1.gtr_patterns(case)
    cols = np.array([p[0] for p in pats])
    wts = np.array([p[1] for p in pats], dtype=float)
    piq, Qq, _ = v1.gtr_Q()
    pi = np.array([float(p.p) / float(p.q) for p in piq])
    Q = np.array([[float(x.p) / float(x.q) for x in row] for row in Qq])
    if model == 'jc':
        rk = np.array([1.0])
    else:
        from scipy.stats import gamma as sgamma
        from scipy.special import gammainc
        al = v1.ALPHA[0] / v1.ALPHA[1]
        edges = sgamma.ppf(np.arange(1, 4) / 4, al, scale=1.0 / al)
        Gv = np.concatenate([[0.0], gammainc(al + 1, al * edges), [1.0]])
        rk = 4 * np.diff(Gv)
    d = np.sqrt(pi)
    S = (Q * d[:, None]) / d[None, :]
    lam, V = np.linalg.eigh((S + S.T) / 2)
    Vl = V / d[:, None]
    Vr = (V * d[:, None]).T
    kap = np.outer(rk, -0.75 * lam)            # (ncat,4) exponents of u

    def loglik(u):
        """u: (5,) floats in (0,1). Returns log L (log-sum over patterns
        weighted), float."""
        Pm = np.empty((len(rk), 5, 4, 4))
        for k in range(len(rk)):
            for e in range(5):
                Pm[k, e] = (Vl * (u[e] ** kap[k])[None, :]) @ Vr
        tot = 0.0
        for c, w in zip(cols, wts):
            s = 0.0
            for k in range(len(rk)):
                P1, P2, P3, P4, P5 = Pm[k]
                acc = 0.0
                for a in range(4):
                    Ba = 0.0
                    for b in range(4):
                        Ba += P5[a, b] * P3[b, c[2]] * P4[b, c[3]]
                    acc += pi[a] * P1[a, c[0]] * P2[a, c[1]] * Ba
                s += acc
            tot += w * math.log(max(s / len(rk), 1e-320))
        return tot
    return loglik, sum(int(w) for w in wts)


def float_stage(case, model, out_path):
    """Float MAP + numeric Hessian (placement only). Writes json."""
    import numpy as np
    from scipy.optimize import minimize
    from scipy.stats import qmc
    ll, nsites = _float_model(case, model)
    sob = qmc.Sobol(5, scramble=True, seed=7)
    U = np.clip(sob.random(4096), 1e-6, 1 - 1e-6)
    vals = np.array([ll(u) for u in U])
    u0 = U[int(np.argmax(vals))]
    res = minimize(lambda u: -ll(u), u0, method='L-BFGS-B',
                   bounds=[(1e-9, 1 - 1e-9)] * 5)
    us = res.x
    H = np.zeros((5, 5))
    h = 1e-4
    f0 = ll(us)
    for i in range(5):
        for j in range(i, 5):
            ei = np.eye(5)[i] * h
            ej = np.eye(5)[j] * h
            if i == j:
                H[i, i] = -(ll(us + ei) - 2 * f0 + ll(us - ei)) / h**2
            else:
                H[i, j] = H[j, i] = -(ll(us + ei + ej) - ll(us + ei - ej)
                                      - ll(us - ei + ej)
                                      + ll(us - ei - ej)) / (4 * h**2)
    sig = [1.0 / math.sqrt(max(H[i, i], 1e-12)) for i in range(5)]
    out = dict(register='FLOAT (placement only; no bound depends on this)',
               case=case, model=model, n_sites=nsites,
               u_map=[float(x) for x in us], logL_map=float(f0),
               H_diag=[float(H[i, i]) for i in range(5)],
               H_full=[[float(x) for x in row] for row in H],
               sigma=[float(s) for s in sig],
               cells_per_nat_law='N ~ prod_e (range_e / h_e), '
                                 'h_e = sqrt(2*eps/(5*H_ee))')
    json.dump(out, open(out_path, 'w'), indent=1)
    return out


# ---------------- gap-3: adaptive driver (rigorous register) ---------------

def adaptive_run(case, model, minutes, target_nats, procs, prec, tag,
                 init_cells=6, batch=4096, presplit_rho=0.15):
    """Adaptive certified enclosure of Z. Crash-safe: every cell eval and
    every split is appended to v2_cells_<tag>.jsonl; rerun resumes."""
    from flint import fmpq
    t0 = time.time()
    procs = procs or min(os.cpu_count(), 96)
    ncat, pi_pairs, Q_pairs, CQ_pair, rk_pairs = set_model(model)
    spec_data = spectral_certified() if model == 'gtr' else None
    if model == 'gtr':
        print(f'[spectral] certified simple spectrum: '
              f'{"YES (u-power P-matrices)" if spec_data else "NO (v1 matrix-exp fallback)"}',
              flush=True)
    pats = v1.gtr_patterns(case)
    jsonl = os.path.join(HERE, f'v2_cells_{tag}.jsonl')

    # ---- float placement (heuristics register) ----
    fjson = os.path.join(HERE, f'v2_float_{model}_{case}.json')
    if not os.path.exists(fjson):
        float_stage(case, model, fjson)
    fdat = json.load(open(fjson))
    u_star = fdat['u_map']
    h_tgt = [min(math.sqrt(2 * presplit_rho / (5 * max(h, 1.0))), 0.5)
             for h in fdat['H_diag']]

    boxes, results, splitset = {}, {}, set()
    next_id = 0
    log = None
    if os.path.exists(jsonl):                       # ---- resume replay ----
        for line in open(jsonl):
            try:
                rec = json.loads(line)
            except json.JSONDecodeError:
                break                               # torn tail line
            if 'e' in rec:
                bid, ivs, mm, me, rm, re, sc = rec['e']
                ivs = tuple(tuple(iv) for iv in ivs)
                boxes[bid] = ivs
                results[bid] = (mm, me, rm, re, sc)
                next_id = max(next_id, bid + 1)
            else:
                splitset.add(rec['s'])
        for bid in splitset:
            boxes.pop(bid, None)
            results.pop(bid, None)
        print(f'[resume] {len(results)} leaves, next_id={next_id}',
              flush=True)
    log = open(jsonl, 'a', buffering=1 << 20)

    def emit_eval(r, ivs):
        log.write(json.dumps({'e': [r[0], [list(iv) for iv in ivs],
                                    r[1], r[2], r[3], r[4], r[5]]}) + '\n')

    todo = []
    if not results:
        cells = [(1, 1 << v1.B0_EXP, 1, init_cells)]
        for j in range(1, init_cells):
            cells.append((j, init_cells, j + 1, init_cells))
        from itertools import product as iproduct
        init_boxes = [tuple(cells[c] for c in combo)
                      for combo in iproduct(range(len(cells)), repeat=5)]
        # warm start: presplit the box containing u_star down to h_tgt
        from fractions import Fraction
        ustar_q = [Fraction(x).limit_denominator(1 << 40) for x in u_star]
        star = None
        for i, ivs in enumerate(init_boxes):
            if all(Fraction(iv[0], iv[1]) <= uq <= Fraction(iv[2], iv[3])
                   for iv, uq in zip(ivs, ustar_q)):
                star = i
                break
        if star is not None:
            fine = _presplit_frac(init_boxes[star], ustar_q, h_tgt)
            init_boxes = init_boxes[:star] + init_boxes[star + 1:] + fine
            print(f'[warm] presplit star box into {len(fine)} boxes',
                  flush=True)
        for ivs in init_boxes:
            boxes[next_id] = ivs
            todo.append((next_id, ivs, -1e18))
            next_id += 1

    heap = []
    mtot = rtot = 0.0
    deadline = t0 + minutes * 60.0
    stop_rel = math.tanh(target_nats / 2.0) * 0.9
    rounds = 0
    with Pool(procs, initializer=_init_v2,
              initargs=(ncat, pats, pi_pairs, Q_pairs, CQ_pair, rk_pairs,
                        prec, model, spec_data)) as pool:
        if todo:
            out = pool.map(v1._g_box, todo, chunksize=8)
            for r in out:
                results[r[0]] = r[1:]
                emit_eval(r, boxes[r[0]])
        for bid, v in results.items():
            heapq.heappush(heap, (-v1._radf(v[2], v[3]), bid))

        def fresh_sums():
            # full recompute every time: incremental float sums are USELESS
            # here (per-box scales span ~1e-3..1e-110; cancellation residue
            # from removed coarse boxes dwarfs the true remaining sum and
            # even goes negative)
            m = math.fsum(v1._radf(v[0], v[1]) for v in results.values())
            r = math.fsum(v1._radf(v[2], v[3]) for v in results.values())
            return m, r

        mtot, rtot = fresh_sums()
        print(f'[init] leaves={len(results)} Z~{mtot:.3e} rad~{rtot:.3e} '
              f'rel~{rtot / max(mtot, 1e-300):.3e}', flush=True)
        last_rep = time.time()
        while time.time() < deadline and heap:
            if len(results) < 150000 or rounds % 3 == 0:
                mtot, rtot = fresh_sums()
                if 0 < rtot <= stop_rel * mtot:
                    print(f'[stop] rel={rtot / mtot:.3e} <= {stop_rel:.3e}',
                          flush=True)
                    break
            rounds += 1
            batch_ids = []
            while heap and len(batch_ids) < batch:
                _negr, bid = heapq.heappop(heap)
                if bid in results:
                    batch_ids.append(bid)
            if not batch_ids:
                break
            newtodo = []
            for bid in batch_ids:
                ivs = boxes.pop(bid)
                v = results.pop(bid)
                log.write(json.dumps({'s': bid}) + '\n')
                dim = pick_split_dim(ivs, v[4])
                for child in split_children(ivs, dim):
                    boxes[next_id] = child
                    newtodo.append((next_id, child, -1e18))
                    next_id += 1
            out = pool.map(v1._g_box, newtodo,
                           chunksize=max(1, len(newtodo) // (procs * 2)))
            for r in out:
                results[r[0]] = r[1:]
                emit_eval(r, boxes[r[0]])
                heapq.heappush(heap, (-v1._radf(r[3], r[4]), r[0]))
            if time.time() - last_rep > 30:
                last_rep = time.time()
                print(f'[round {rounds}] leaves={len(results)} '
                      f'Z~{mtot:.3e} rad~{rtot:.3e} '
                      f'rel~{rtot / max(mtot, 1e-300):.3e} '
                      f't={time.time() - t0:.0f}s', flush=True)
    log.close()
    # ---- exact fmpq assembly (rigorous register) ----
    mid, rad = _assemble(results.values())
    B0 = fmpq(1, 1 << v1.B0_EXP)
    strip_hi = 1 - (1 - B0)**5
    mid += strip_hi / 2
    rad += strip_hi / 2
    return dict(case=case, model=model, tag=tag, mid=mid, rad=rad,
                leaves=len(results), wall_s=time.time() - t0, prec=prec,
                procs=procs, rounds=rounds)


def pick_split_dim(ivs, scores):
    """Split-dimension choice (scheduling register — rigor-neutral).
    Mean-value-active boxes carry informative scores rad(G_e)*h_e: argmax.
    Plain-only boxes carry TIED scores h_e (v1 stores the halfwidths), and
    argmax-on-ties always picked dim 0 — pathological: it never isolates
    the u=1 faces (mismatch probs -> 0 there, positivity fails by ball
    slop) nor the deep near-0 columns (huge branch-time range T = -(3/4)
    log u -> wide P balls).  For near-tied scores use the structure:
    weight = T-range + h (x32 when the interval touches u=1 exactly).
    Plain-only detection: v1 stores scores[e] == halfwidth h_e exactly in
    the plain path (enclosure.py:611), and rad(G_e)*h_e otherwise."""
    hw = [(bn / bd - an / ad) / 2 for (an, ad, bn, bd) in ivs]
    plain = all(hw[e] == 0.0 or abs(scores[e] - hw[e]) <= 1e-9 * hw[e]
                for e in range(5))
    if not plain:
        return max(range(5), key=lambda e: scores[e])
    best, bv = 0, -1.0
    for e, (an, ad, bn, bd) in enumerate(ivs):
        a, b = an / ad, bn / bd
        tr = 0.75 * (math.log(b) - math.log(max(a, 1e-130)))
        w = tr + (32 * hw[e] if bn == bd else hw[e])
        if w > bv:
            bv, best = w, e
    return best


def split_children(ivs, dim):
    """Children of a split along dim.  Normally the v1 bisection.  For a
    DEEP COLUMN interval [a,b] (a <= 2^-100, b >= 2^-90) one bisection per
    queue visit descends the column only one level per round; instead emit
    the 15 dyadic shells [b/2^{j+1}, b/2^j] plus the tail [a, b/2^15] in
    ONE operation.  The children tile [a,b] exactly (same exact-partition
    invariant as bisection) => rigor-neutral scheduling.  Empirical basis:
    the tail's plain enclosure collapses once the column is cut ~2^-20
    (probe: rad 5.5e-125 for [2^-400,2^-20] x narrow others vs ~1e-112
    budget)."""
    an, ad, bn, bd = ivs[dim]
    if an / ad < 2.0**-100 and bn / bd > 2.0**-90:
        from flint import fmpq
        out = []
        hi = fmpq(bn, bd)
        for _j in range(15):
            lo = hi / 2
            child = list(ivs)
            child[dim] = (int(lo.p), int(lo.q), int(hi.p), int(hi.q))
            out.append(tuple(child))
            hi = lo
        child = list(ivs)
        child[dim] = (an, ad, int(hi.p), int(hi.q))
        out.append(tuple(child))
        return out
    return list(v1._split_box(ivs, dim))


def _presplit_frac(leaf_ivs, ustar_q, h_targets):
    """Presplit using Fractions for the star point (placement heuristic;
    resulting boxes are exact dyadic fmpq)."""
    out, cur = [], leaf_ivs
    for _ in range(400):
        widths = [iv[2] / iv[3] - iv[0] / iv[1] for iv in cur]
        over = [e for e in range(5) if widths[e] > h_targets[e]]
        if not over:
            break
        dim = max(over, key=lambda e: widths[e] / h_targets[e])
        left, right = v1._split_box(cur, dim)
        midq = left[dim][2] / left[dim][3]
        if float(ustar_q[dim]) < midq:
            out.append(right)
            cur = left
        else:
            out.append(left)
            cur = right
    out.append(cur)
    return out


def _assemble(vals):
    """Exact integer-shift interval assembly (v1 scheme, fmpq output)."""
    from flint import fmpq
    me_min = 0
    vals = list(vals)
    for (mm, me, rm, re, _s) in vals:
        if mm:
            me_min = min(me_min, me)
        if rm:
            me_min = min(me_min, re)
    midN = radN = 0
    for (mm, me, rm, re, _s) in vals:
        if mm:
            midN += mm << (me - me_min)
        if rm:
            radN += rm << (re - me_min)
    two = fmpq(2)
    return fmpq(midN) * two**me_min, fmpq(radN) * two**me_min


# ---------------- gap-4 leg B: sub-box tensor GL (JC, polynomial-exact) ----

_GLB = {}


def _glb_init(classes, n, prec, axes_pairs):
    """Per-axis certified GL tables on sub-intervals axes_pairs[e] =
    (an,ad,bn,bd).  Node x = c + h*t, weight w*h (exact affine; degree
    preserved, so n-node GL stays EXACT for per-axis degree <= 2n-1)."""
    from flint import arb, ctx, fmpq
    ctx.prec = prec
    t_nodes, t_wts = [], []
    for k in range(n):
        x, w = arb.legendre_p_root(n, k, weight=True)
        t_nodes.append(x)
        t_wts.append(w)
    same, diff, wts = [], [], []
    for e in range(5):
        an, ad, bn, bd = axes_pairs[e]
        a, b = fmpq(an, ad), fmpq(bn, bd)
        c, h = arb((a + b) / 2), arb((b - a) / 2)
        xs = [c + h * t for t in t_nodes]
        same.append([(1 + 3 * x) / 4 for x in xs])
        diff.append([(1 - x) / 4 for x in xs])
        wts.append([w * h for w in t_wts])
    # leaf-pair table for axes 3,4 per class
    D, wt34 = [], []
    for (col, wgt) in classes:
        tab = []
        for i3 in range(n):
            m3 = [same[2][i3] if a == col[2] else diff[2][i3]
                  for a in range(4)]
            for i4 in range(n):
                m4 = [same[3][i4] if a == col[3] else diff[3][i4]
                      for a in range(4)]
                tab.append([m3[b] * m4[b] for b in range(4)])
        D.append(tab)
    wt34 = [wts[2][i3] * wts[3][i4] for i3 in range(n) for i4 in range(n)]
    _GLB.update(classes=classes, n=n, same=same, diff=diff, wts=wts,
                D=D, wt34=wt34, arb=arb)


def _glb_pair(args):
    """Sum over (i5,i3,i4) for one (i1,i2). Returns dyadic ball parts."""
    i1, i2 = args
    arb = _GLB['arb']
    n = _GLB['n']
    classes = _GLB['classes']
    same, diff, wts = _GLB['same'], _GLB['diff'], _GLB['wts']
    D, wt34 = _GLB['D'], _GLB['wt34']
    quarter = arb(1) / 4
    K = len(classes)
    Us, Ss = [], []
    for (col, wgt) in classes:
        m1 = [same[0][i1] if a == col[0] else diff[0][i1] for a in range(4)]
        m2 = [same[1][i2] if a == col[1] else diff[1][i2] for a in range(4)]
        U = [m1[a] * m2[a] for a in range(4)]
        Us.append(U)
        Ss.append(U[0] + U[1] + U[2] + U[3])
    total = arb(0)
    npair = n * n
    for i5 in range(n):
        d5, sd5 = diff[4][i5], same[4][i5] - diff[4][i5]
        Wt = [[d5 * Ss[k] + sd5 * Us[k][b] for b in range(4)]
              for k in range(K)]
        inner = arb(0)
        for j in range(npair):
            term = None
            for k in range(K):
                Dk = D[k][j]
                Wk = Wt[k]
                s = (Wk[0] * Dk[0] + Wk[1] * Dk[1]
                     + Wk[2] * Dk[2] + Wk[3] * Dk[3]) * quarter
                p = s ** classes[k][1]
                term = p if term is None else term * p
            inner += wt34[j] * term
        total += wts[4][i5] * inner
    total = total * wts[0][i1] * wts[1][i2]
    mm, me = total.mid().man_exp()
    rm, re = total.rad().man_exp()
    return (int(mm), int(me), int(rm), int(re))


def jc_gl_boxes(case, procs=96, prec=128):
    """v2 GL evaluator on the 2-box decomposition [0,1/2]|[1/2,1] x [0,1]^4
    (exercises sub-box affine GL + multi-box exact assembly)."""
    from flint import fmpq
    t0 = time.time()
    rows = v1.read_data_nex(f'{v1.CASES}/{case}.data.nex')
    taxa = v1.quartet_layout(f'{v1.CASES}/{case}.tre')
    classes = v1.fold_classes(rows, taxa)
    N = sum(w for _, w in classes)
    n = (N + 2) // 2
    assert 2 * n - 1 >= N
    full = (0, 1, 1, 1)
    decomp = [((0, 1, 1, 2), full, full, full, full),
              ((1, 2, 1, 1), full, full, full, full)]
    mid = fmpq(0)
    rad = fmpq(0)
    per_box = []
    pairs = [(i1, i2) for i1 in range(n) for i2 in range(n)]
    for axes in decomp:
        with Pool(procs, initializer=_glb_init,
                  initargs=(classes, n, prec, axes)) as pool:
            parts = pool.map(_glb_pair, pairs, chunksize=8)
        bm, br = _assemble([(mm, me, rm, re, None)
                            for (mm, me, rm, re) in parts])
        per_box.append((bm, br))
        mid += bm
        rad += br
    return dict(case=case, model='jc', tag='jc_glB', mid=mid, rad=rad,
                leaves=len(decomp), gl_nodes=n, n_sites=N,
                wall_s=time.time() - t0, prec=prec, procs=procs)


# ---------------- gates / reporting ----------------------------------------

def exact_Z():
    from flint import fmpq, fmpz
    ex = json.load(open(v1.EXACT_JSON))['topologies'][TOPO_KEY]
    return fmpq(fmpz(ex['num']), fmpz(ex['den'])), ex['logZ']


def report(res, check_exact=False, width_gate=None):
    """Exact containment test + certified log width; writes result json."""
    from flint import arb, ctx, fmpq
    ctx.prec = 256
    mid, rad = res['mid'], res['rad']
    lo, hi = mid - rad, mid + rad
    out = dict(tag=res['tag'], case=res['case'], model=res['model'],
               leaves=res['leaves'], wall_s=round(res['wall_s'], 1),
               prec=res['prec'], procs=res['procs'])
    if lo > 0:
        logball = arb(lo).union(arb(hi)).log()
        out['logZ_enclosure'] = logball.str(40, radius=True)
        # float() rounds to NEAREST, not outward: push 1 ulp outward so the
        # double endpoints certifiably bracket the arb bounds (matters when
        # the certified width < double resolution, e.g. the GL leg)
        out['logZ_lo'] = math.nextafter(float(arb(lo).log().lower()),
                                        -math.inf)
        out['logZ_hi'] = math.nextafter(float(arb(hi).log().upper()),
                                        math.inf)
        # report schema: width_nats must
        # equal logZ_hi - logZ_lo; both floats are outward-rounded, so
        # hi - lo >= the certified width (still a true width bound)
        out['width_nats'] = out['logZ_hi'] - out['logZ_lo']
        out['width_nats_certified'] = math.nextafter(
            float(arb(hi / lo).log().upper()), math.inf)   # outward
    else:
        out['logZ_enclosure'] = 'lower endpoint <= 0: one-sided only'
        out['logZ_lo'] = float('-inf')
        # same outward push as the two-sided branch (float() rounds to
        # NEAREST; the enclosure's outward-rounding law)
        out['logZ_hi'] = (math.nextafter(float(arb(hi).log().upper()),
                                         math.inf) if hi > 0 else None)
        out['width_nats'] = float('inf')
    out['containment'] = None
    if check_exact:
        zx, logs = exact_Z()
        out['GATE_contains_exact_rational'] = bool(abs(zx - mid) <= rad)
        out['containment'] = out['GATE_contains_exact_rational']
        out['logZ_exact_reference'] = logs
    if width_gate is not None:
        out['GATE_width_target_nats'] = width_gate
        out['GATE_width_pass'] = bool(out['width_nats'] <= width_gate)
    path = os.path.join(HERE, f"v2_result_{res['tag']}.json")
    json.dump(out, open(path, 'w'), indent=1, default=str)
    if res['model'] == 'gtr':
        # case-named copy of the report (GTR/pinned-point model only)
        json.dump(out, open(os.path.join(
            HERE, f"v2_result_{res['case']}.json"), 'w'),
            indent=1, default=str)
    print(json.dumps(out, indent=1, default=str), flush=True)
    return out


def assemble_only(tag, model):
    """Exact assembly of the CURRENT leaf partition in v2_cells_<tag>.jsonl
    (no further evaluation).  Every leaf enclosure was certified when
    evaluated; the sum over any logged leaf partition is a valid enclosure,
    so banking mid-run progress is rigorous."""
    from flint import fmpq
    t0 = time.time()
    results, splits = {}, set()
    for line in open(os.path.join(HERE, f'v2_cells_{tag}.jsonl')):
        try:
            rec = json.loads(line)
        except json.JSONDecodeError:
            break
        if 'e' in rec:
            bid, _ivs, mm, me, rm, re, sc = rec['e']
            results[bid] = (mm, me, rm, re, sc)
        else:
            splits.add(rec['s'])
    for s in splits:
        results.pop(s, None)
    mid, rad = _assemble(results.values())
    B0 = fmpq(1, 1 << v1.B0_EXP)
    strip_hi = 1 - (1 - B0)**5
    mid += strip_hi / 2
    rad += strip_hi / 2
    return dict(case=CASE, model=model, tag=tag, mid=mid, rad=rad,
                leaves=len(results), wall_s=time.time() - t0, prec=128,
                procs=0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('cmd', choices=['float', 'jcbox', 'jcgl', 'gtr',
                                    'assemble'])
    ap.add_argument('--model', default='jc')
    ap.add_argument('--minutes', type=float, default=30.0)
    ap.add_argument('--target-nats', type=float, default=1.0)
    ap.add_argument('--procs', type=int, default=96)
    ap.add_argument('--prec', type=int, default=128)
    ap.add_argument('--init-cells', type=int, default=6)
    ap.add_argument('--batch', type=int, default=4096)
    ap.add_argument('--tag', default=None)
    args = ap.parse_args()
    try:
        os.nice(10)
    except OSError:
        pass
    if args.cmd == 'float':
        out = float_stage(CASE, args.model,
                          os.path.join(HERE,
                                       f'v2_float_{args.model}_{CASE}.json'))
        print(json.dumps(out, indent=1))
    elif args.cmd == 'jcbox':
        res = adaptive_run(CASE, 'jc', args.minutes, args.target_nats,
                           args.procs, args.prec, args.tag or 'jc_boxA',
                           init_cells=args.init_cells, batch=args.batch)
        report(res, check_exact=True, width_gate=1e-3)
    elif args.cmd == 'jcgl':
        res = jc_gl_boxes(CASE, args.procs, args.prec)
        report(res, check_exact=True, width_gate=1e-3)
    elif args.cmd == 'gtr':
        res = adaptive_run(CASE, 'gtr', args.minutes, args.target_nats,
                           args.procs, args.prec, args.tag or 'gtr_g4',
                           init_cells=args.init_cells, batch=args.batch)
        report(res, check_exact=False, width_gate=args.target_nats)
    elif args.cmd == 'assemble':
        res = assemble_only(args.tag, args.model)
        report(res, check_exact=(args.model == 'jc'),
               width_gate=args.target_nats)


if __name__ == '__main__':
    main()
