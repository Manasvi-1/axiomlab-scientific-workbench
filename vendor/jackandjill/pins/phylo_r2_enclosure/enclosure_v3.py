#!/usr/bin/env python3
"""R2 v3: box-path upgrades over enclosure_v2 (2026-07-11).

Four mandatory changes (RIGOR_V3.md has the bound chain):
 1. SECOND-ORDER CENTERED FORMS: on a box with expansion point m,
        l(x) = l(m) + grad l(m).delta + (1/2) delta^T H(xi) delta
    (Taylor/Lagrange along the segment, xi in the convex box).  With
    c_e = mid(H_ee(box)) the per-axis diagonal quadratic is integrated
    EXACTLY (erf/erfi closed forms, arb-certified); the error is
        rho2 = 1/2 sum_e rad(H_ee(box)) h_e^2
             + sum_{e<f} mag(H_ef(box)) h_e h_f
    i.e. cross-Hessian + O(h^3) — vs v2's first-order O(sum_e H_ee h_e^2).
 2. LOG-U (T-SPACE) CHART per axis when the axis interval has b_e <= 1/16:
    the axis variable becomes branch time t = -(3/4) log u; dP/dt = r Q P
    and d2P/dt2 = r^2 Q^2 P are BOUNDED (no 3/(4u) blowup), the prior
    Jacobian (4/3)e^{-4t/3} is exactly linear in log space and folds into
    the linear term.  Partition stays in exact u-space rationals.
 3. CORNER-MONOTONE POSITIVITY: per pattern, axis-signs of dp/dx certified
    from the box jets give the minimizing/maximizing corner; point
    evaluation there replaces the sloppy interval lower bound — unlocks
    the centered form on u=1-face boxes at current box sizes.
 4. Crash-safe partition logging: a root MANIFEST is written
    first; children eval records (carrying their parent id) are written
    and fsync'd BEFORE the parent's split tombstone; replay drops orphan
    children (parent not tombstoned).  MANDATORY assembly gate: leaf
    volumes must sum EXACTLY (Fraction arithmetic) to (1-2^-400)^5, else
    no result json is emitted.  No partition identity, no bound.

Register split unchanged: float heuristics for PLACEMENT only; every bound
in arb balls with outward rounding; containment tests in exact rationals.
v1/v2 files are imported READ-ONLY and never modified.
"""
import argparse
import heapq
import importlib.util
import json
import math
import os
import sys
import time
from fractions import Fraction
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
_s2 = importlib.util.spec_from_file_location('enclosure_v2',
                                             os.path.join(HERE, 'enclosure_v2.py'))
v2 = importlib.util.module_from_spec(_s2)
sys.modules['enclosure_v2'] = v2      # fork children unpickle by module name
_s2.loader.exec_module(v2)
v1 = v2.v1                            # enclosure_v1 registered by v2's loader

CASE = v2.CASE
TCHART_B = (1, 16)      # axis uses t-chart iff b_e <= 1/16 (exact fmpq test)
TRANGE_GUARD = 8.0      # skip 2nd-order pass if any axis t-range > this
RHO_CAP = 500.0

_G3 = {}


def _init_w3(ncat, patterns, pi_pairs, Q_pairs, CQ_pair, rk_pairs, prec,
             model, spec_data):
    """Worker init: v2's init (P/QP overrides, spectral tables) + v3 extras."""
    from flint import arb, fmpq
    v2._init_v2(ncat, patterns, pi_pairs, Q_pairs, CQ_pair, rk_pairs, prec,
                model=model, spec_data=spec_data)
    G = v1._G
    Qb = [[G['Q'][i, j] for j in range(4)] for i in range(4)]
    spec = None
    if model != 'jc':
        if spec_data is None:
            raise RuntimeError('v3 GTR path requires certified spectral data')
        spec = dict(lams=v2._G2['lams'], Ms=v2._G2['Ms'],
                    kappa=v2._G2['kappa'])
    _G3.update(arb=arb, fmpq=fmpq, model=model, ncat=ncat, Qb=Qb,
               spec=spec, dmemo={}, zero4=[arb(0)] * 4)


def _dmats(iv, k, chart):
    """Certified (D1, D2) derivative matrices of P w.r.t. the CHART variable
    (u or t) over the u-interval iv.  D2 may be None (identically zero, JC
    u-chart).  Memoized per (iv, k, chart)."""
    key = (iv[0], iv[1], iv[2], iv[3], k, chart)
    memo = _G3['dmemo']
    if key in memo:
        return memo[key]
    arb, fmpq = _G3['arb'], _G3['fmpq']
    if chart == 't':
        # dP/dt = r QP;  d2P/dt2 = r^2 Q (QP)   (P = exp(Q r t))
        _P, QP = v1._pmats(iv, k)
        r = v1._G['rks'][k]
        Qb = _G3['Qb']
        D1 = [[r * QP[i][j] for j in range(4)] for i in range(4)]
        r2 = r * r
        D2 = [[r2 * sum((Qb[i][b] * QP[b][j] for b in range(4)), arb(0))
               for j in range(4)] for i in range(4)]
    elif _G3['model'] == 'jc':
        # P_same=(1+3u)/4, P_diff=(1-u)/4: dP/du exact consts, d2 = 0
        q34, qm4 = arb(fmpq(3, 4)), arb(fmpq(-1, 4))
        D1 = [[q34 if i == j else qm4 for j in range(4)] for i in range(4)]
        D2 = None
    else:
        # spectral u-chart: D1 = sum_i kap u^(kap-1) M_i,
        #                   D2 = sum_i kap(kap-1) u^(kap-2) M_i.
        # u^x monotone in u for each fixed real x => endpoint-ball union
        # contains the range for every x in the exponent ball.
        spec = _G3['spec']
        ua, ub = arb(fmpq(iv[0], iv[1])), arb(fmpq(iv[2], iv[3]))
        one = arb(1)
        D1 = [[arb(0)] * 4 for _ in range(4)]
        D2 = [[arb(0)] * 4 for _ in range(4)]
        for i in range(4):
            kv = spec['kappa'][k][i]
            if kv is None:          # lambda=0 branch: u^0, derivative 0
                continue
            e1 = kv - one
            e2 = kv - 2
            pw1 = (ua ** e1).union(ub ** e1)
            pw2 = (ua ** e2).union(ub ** e2)
            c1 = kv * pw1
            c2 = (kv * e1) * pw2
            Mi = spec['Ms'][i]
            for r_ in range(4):
                for c_ in range(4):
                    D1[r_][c_] += c1 * Mi[r_][c_]
                    D2[r_][c_] += c2 * Mi[r_][c_]
    if len(memo) > 20000:
        memo.clear()
    memo[key] = (D1, D2)
    return memo[key]


def _iqe(g, c, A, B):
    """Certified enclosure of  I = int_A^B exp(g x + (c/2) x^2) dx  for every
    g* in ball g (c, A, B balls too; A <= B).  Always-valid product bound
    (exact linear integral x quadratic-range factor) intersected, when the
    sign of c is certified, with the exact erf/erfi closed form."""
    arb = _G3['arb']
    hx = A.union(B)
    A2, B2 = A * A, B * B
    hx2 = A2.union(B2)
    if not (A > 0 or B < 0):
        hx2 = hx2.union(arb(0))     # x^2 range includes 0
    qf = ((c / 2) * hx2).exp()      # contains exp(c x^2/2) for all x in [A,B]
    if (g > 0) or (g < 0):
        lin = ((g * B).exp() - (g * A).exp()) / g      # exact linear integral
    else:
        lin = (B - A) * (g * hx).exp()                 # mean-value fallback
    I = lin * qf
    try:
        if c < 0:
            s = (-c / 2).sqrt()
            off = g / c
            pref = (-(g * g) / (2 * c)).exp() * arb.pi().sqrt() / (2 * s)
            cf = pref * ((s * (B + off)).erf() - (s * (A + off)).erf())
            if cf.is_finite():
                I = I.intersection(cf)
        elif c > 0:
            s = (c / 2).sqrt()
            off = g / c
            pref = (-(g * g) / (2 * c)).exp() * arb.pi().sqrt() / (2 * s)
            cf = pref * ((s * (B + off)).erfi() - (s * (A + off)).erfi())
            if cf.is_finite():
                I = I.intersection(cf)
    except (ValueError, ZeroDivisionError, OverflowError):
        pass                        # product bound alone is still valid
    return I


def _site_one(ivs_m, col):
    """Value-only certified site probability for ONE pattern on (possibly
    mixed point/interval) axes ivs_m.  Used for corner evaluations."""
    arb = _G3['arb']
    G = v1._G
    pi, quarter, unit = G['pi'], G['quarter'], G['clampP']
    c1, c2, c3, c4 = col
    s = arb(0)
    for k in range(_G3['ncat']):
        Ps = [v1._pmats(ivs_m[e], k)[0] for e in range(5)]
        P1, P2, P3, P4, P5 = Ps
        acc = arb(0)
        for a in range(4):
            Ba = arb(0)
            for b in range(4):
                Ba += P5[a][b] * (P3[b][c3] * P4[b][c4])
            acc += pi[a] * P1[a][c1] * P2[a][c2] * Ba
        s += acc
    return (s * quarter).intersection(unit)

CROSS = [(e, f) for e in range(5) for f in range(e + 1, 5)]


def _fq(q):
    """float of an fmpq (int true division: correctly rounded, big-int safe;
    scheduling register only)."""
    return int(q.p) / int(q.q)


def _jets(ivs, charts, want2):
    """Certified jets of the site probabilities over box ivs, in the CHART
    variables (charts[e] in {'u','t'}).  Returns per-pattern lists
    (f0, f1[5][s], f2d[5][s], f2c[10][s]) with the 1/NCAT factor included;
    f2* are None when want2 is False.  All balls contain the pointwise true
    values simultaneously for every x in the box (each factor is a box
    enclosure evaluated at the same x)."""
    arb = _G3['arb']
    G = v1._G
    pi, quarter = G['pi'], G['quarter']
    pats = G['patterns']
    ncat = _G3['ncat']
    z4 = _G3['zero4']
    K = len(pats)
    f0 = [arb(0)] * K
    f1 = [[arb(0)] * K for _ in range(5)]
    f2d = [[arb(0)] * K for _ in range(5)] if want2 else None
    f2c = [[arb(0)] * K for _ in range(10)] if want2 else None
    for k in range(ncat):
        mats = []
        for e in range(5):
            P = v1._pmats(ivs[e], k)[0]
            D1, D2 = _dmats(ivs[e], k, charts[e])
            mats.append((P, D1, D2))
        for si, (col, _w) in enumerate(pats):
            c1, c2, c3, c4 = col
            m1 = [[mats[0][d][a][c1] for a in range(4)]
                  if mats[0][d] is not None else None for d in range(3)]
            m2 = [[mats[1][d][a][c2] for a in range(4)]
                  if mats[1][d] is not None else None for d in range(3)]
            m3 = [[mats[2][d][b][c3] for b in range(4)]
                  if mats[2][d] is not None else None for d in range(3)]
            m4 = [[mats[3][d][b][c4] for b in range(4)]
                  if mats[3][d] is not None else None for d in range(3)]
            P5 = [mats[4][d] for d in range(3)]

            def w34(d3, d4):
                a3 = m3[d3] if m3[d3] is not None else z4
                a4 = m4[d4] if m4[d4] is not None else z4
                if m3[d3] is None or m4[d4] is None:
                    return z4
                return [a3[b] * a4[b] for b in range(4)]

            def bvec(d3, d4, d5, w):
                M = P5[d5]
                if M is None or w is z4:
                    return z4
                return [M[a][0] * w[0] + M[a][1] * w[1]
                        + M[a][2] * w[2] + M[a][3] * w[3] for a in range(4)]

            w00 = w34(0, 0)
            B000 = bvec(0, 0, 0, w00)
            B001 = bvec(0, 0, 1, w00)
            B100 = bvec(1, 0, 0, w34(1, 0))
            B010 = bvec(0, 1, 0, w34(0, 1))

            def uvec(d1, d2):
                a1 = m1[d1]
                a2 = m2[d2]
                if a1 is None or a2 is None:
                    return z4
                return [pi[a] * a1[a] * a2[a] for a in range(4)]

            U00 = uvec(0, 0)
            U10 = uvec(1, 0)
            U01 = uvec(0, 1)

            def dot(U, Bv):
                if U is z4 or Bv is z4:
                    return arb(0)
                return (U[0] * Bv[0] + U[1] * Bv[1]
                        + U[2] * Bv[2] + U[3] * Bv[3])

            f0[si] += dot(U00, B000)
            f1[0][si] += dot(U10, B000)
            f1[1][si] += dot(U01, B000)
            f1[2][si] += dot(U00, B100)
            f1[3][si] += dot(U00, B010)
            f1[4][si] += dot(U00, B001)
            if want2:
                B002 = bvec(0, 0, 2, w00)
                B200 = bvec(2, 0, 0, w34(2, 0))
                B020 = bvec(0, 2, 0, w34(0, 2))
                B110 = bvec(1, 1, 0, w34(1, 1))
                B101 = bvec(1, 0, 1, w34(1, 0))
                B011 = bvec(0, 1, 1, w34(0, 1))
                U20 = uvec(2, 0)
                U02 = uvec(0, 2)
                U11 = uvec(1, 1)
                f2d[0][si] += dot(U20, B000)
                f2d[1][si] += dot(U02, B000)
                f2d[2][si] += dot(U00, B200)
                f2d[3][si] += dot(U00, B020)
                f2d[4][si] += dot(U00, B002)
                # CROSS order: (0,1)(0,2)(0,3)(0,4)(1,2)(1,3)(1,4)(2,3)(2,4)(3,4)
                f2c[0][si] += dot(U11, B000)
                f2c[1][si] += dot(U10, B100)
                f2c[2][si] += dot(U10, B010)
                f2c[3][si] += dot(U10, B001)
                f2c[4][si] += dot(U01, B100)
                f2c[5][si] += dot(U01, B010)
                f2c[6][si] += dot(U01, B001)
                f2c[7][si] += dot(U00, B110)
                f2c[8][si] += dot(U00, B101)
                f2c[9][si] += dot(U00, B011)
    f0 = [x * quarter for x in f0]
    f1 = [[x * quarter for x in row] for row in f1]
    if want2:
        f2d = [[x * quarter for x in row] for row in f2d]
        f2c = [[x * quarter for x in row] for row in f2c]
    return f0, f1, f2d, f2c


def _corner_refine(ivs, charts, si, f1, pball):
    """Monotone-corner refinement of one pattern's probability ball.
    Axis-sign of dp/du: for 't' chart dp/dt = -(4/3) u dp/du flips the sign.
    Uncertified axes keep their full interval (still a valid relaxation:
    the box min/max is bracketed by the mixed corner/hull evaluations)."""
    lo_ivs, hi_ivs = [], []
    any_sign = False
    for e in range(5):
        d = f1[e][si]
        if d > 0:
            sgn = 1
        elif d < 0:
            sgn = -1
        else:
            sgn = 0
        if charts[e] == 't' and sgn:
            sgn = -sgn              # dp/du sign from dp/dt sign
        an, ad, bn, bd = ivs[e]
        if sgn > 0:
            lo_ivs.append((an, ad, an, ad))
            hi_ivs.append((bn, bd, bn, bd))
            any_sign = True
        elif sgn < 0:
            lo_ivs.append((bn, bd, bn, bd))
            hi_ivs.append((an, ad, an, ad))
            any_sign = True
        else:
            lo_ivs.append(ivs[e])
            hi_ivs.append(ivs[e])
    if not any_sign:
        return pball
    col = v1._G['patterns'][si][0]
    pmin = _site_one(tuple(lo_ivs), col)
    pmax = _site_one(tuple(hi_ivs), col)
    try:
        return pball.intersection(pmin.union(pmax))
    except ValueError:
        return pball                # disjoint would be a bug; stay valid


def _g_box3(task):
    """v3 per-box certified enclosure.  task=(bid, ivs).  Returns
    (bid, mid_man, mid_exp, rad_man, rad_exp, [split_scores]).
    Plain-only boxes store scores == halfwidths exactly (float), so v2's
    structural pick_split_dim keeps working."""
    bid, ivs = task[0], task[1]
    arb, fmpq = _G3['arb'], _G3['fmpq']
    G = v1._G
    unit = G['clampP']
    pats = G['patterns']
    K = len(pats)
    a = [fmpq(iv[0], iv[1]) for iv in ivs]
    b = [fmpq(iv[2], iv[3]) for iv in ivs]
    mid = [(x + y) / 2 for (x, y) in zip(a, b)]
    hw = [(y - x) / 2 for (x, y) in zip(a, b)]
    vol = fmpq(1)
    for (x, y) in zip(a, b):
        vol *= (y - x)
    volb = arb(vol)
    tq = fmpq(*TCHART_B)
    charts = tuple('t' if b[e] <= tq else 'u' for e in range(5))
    # t-range guard (scheduling economy only): huge-log boxes are plain-only
    tr_max = 0.0
    for e in range(5):
        af = max(_fq(a[e]), 1e-130)
        tr_max = max(tr_max, 0.75 * (math.log(_fq(b[e])) - math.log(af)))
    want2 = tr_max <= TRANGE_GUARD
    # pass 1: box jets (value + gradient; + Hessian when want2)
    f0, f1, f2d, f2c = _jets(ivs, charts, want2)
    pvals = [f0[s].intersection(unit) for s in range(K)]
    # corner-monotone refinement for patterns not certified positive
    for s in range(K):
        if not (pvals[s] > 0):
            pvals[s] = _corner_refine(ivs, charts, s, f1, pvals[s])
    Lbox = None
    for s in range(K):
        p = pvals[s] ** pats[s][1]
        Lbox = p if Lbox is None else Lbox * p
    Lbox = Lbox.intersection(unit)
    contrib = Lbox * volb
    scores = [_fq(h) for h in hw]           # plain default (== halfwidths)
    positive = all((p > 0) for p in pvals)
    if positive and want2:
        # Hessian balls over the box (chart variables)
        Hd = [arb(0)] * 5
        Hc = [arb(0)] * 10
        for s in range(K):
            w = arb(pats[s][1])
            invp = 1 / pvals[s]
            r1 = [f1[e][s] * invp for e in range(5)]
            for e in range(5):
                Hd[e] += w * (f2d[e][s] * invp - r1[e] * r1[e])
            for ci, (e, f) in enumerate(CROSS):
                Hc[ci] += w * (f2c[ci][s] * invp - r1[e] * r1[f])
        # expansion point = u-midpoint (exact rational); point jets
        mivs = tuple((int(m.p), int(m.q), int(m.p), int(m.q)) for m in mid)
        p0, p1, _d, _c = _jets(mivs, charts, False)
        pm = [p0[s].intersection(unit) for s in range(K)]
        if all((p > 0) for p in pm):
            Lm = None
            gpt = [arb(0)] * 5
            for s in range(K):
                w = pats[s][1]
                pw = pm[s] ** w
                Lm = pw if Lm is None else Lm * pw
                wq = arb(w)
                for e in range(5):
                    gpt[e] += wq * p1[e][s] / pm[s]
            Lm = Lm.intersection(unit)
            # per-axis geometry: offsets/halfwidths in chart variables
            c34 = arb(3) / 4
            As, Bs, habs, jfac = [], [], [], arb(1)
            for e in range(5):
                if charts[e] == 'u':
                    hb = arb(hw[e])
                    As.append(-hb)
                    Bs.append(hb)
                    habs.append(hb)
                else:
                    tau = -c34 * arb(mid[e]).log()
                    tlo = -c34 * arb(b[e]).log()
                    thi = -c34 * arb(a[e]).log()
                    A_, B_ = tlo - tau, thi - tau
                    As.append(A_)
                    Bs.append(B_)
                    habs.append((-A_).union(B_))
                    gpt[e] = gpt[e] - arb(fmpq(4, 3))   # prior Jacobian slope
                    jfac *= arb(fmpq(4, 3) * mid[e])   # (4/3) u* exact
            rho2 = arb(0)
            for e in range(5):
                rho2 += arb(Hd[e].rad()) * habs[e] * habs[e] / 2
            for ci, (e, f) in enumerate(CROSS):
                mg = abs(Hc[ci])
                mg = arb(mg.mid()) + arb(mg.rad())          # mag upper bound
                rho2 += mg * habs[e] * habs[f]
            if float(rho2.mid() + rho2.rad()) < RHO_CAP:
                enc = Lm * jfac
                for e in range(5):
                    ce = arb(Hd[e].mid())
                    enc *= _iqe(gpt[e], ce, As[e], Bs[e])
                enc *= (rho2.union(-rho2)).exp()
                if enc.is_finite():
                    try:
                        contrib = contrib.intersection(enc)
                    except ValueError:
                        pass                    # both valid; keep plain
                    sc = []
                    for e in range(5):
                        se = arb(Hd[e].rad()) * habs[e] * habs[e] / 2
                        for ci, (x_, y_) in enumerate(CROSS):
                            if e in (x_, y_):
                                o = habs[y_] if e == x_ else habs[x_]
                                mg = abs(Hc[ci])
                                mg = arb(mg.mid()) + arb(mg.rad())
                                se += mg * habs[e] * o / 2
                        v = float(se.mid() + se.rad())
                        if not math.isfinite(v):
                            v = _fq(hw[e]) * 1e300
                        sc.append(v + 1e-30 * _fq(hw[e]))
                    scores = sc
    mm, me = contrib.mid().man_exp()
    rm, re = contrib.rad().man_exp()
    out_sc = []
    for e in range(5):
        s = scores[e]
        if not (isinstance(s, float) and math.isfinite(s)):
            s = _fq(hw[e]) * 1e300
        out_sc.append(s)
    return (bid, int(mm), int(me), int(rm), int(re), out_sc)


# ---------------- gap-4 core: exact partition-identity gate ----------------

def partition_gate(ivs_iter):
    """MANDATORY assembly gate: leaf volumes must sum EXACTLY
    (Fraction arithmetic) to the domain volume (1-2^-B0)^5.  Bucket sums by
    reduced denominator keep this fast.  Returns dict(pass=..., leaves=...,
    deficit=str)."""
    dom = (1 - Fraction(1, 1 << v1.B0_EXP)) ** 5
    buckets = {}
    n = 0
    for ivs in ivs_iter:
        v = Fraction(1)
        for (an, ad, bn, bd) in ivs:
            v *= Fraction(bn * ad - an * bd, ad * bd)
        buckets[v.denominator] = buckets.get(v.denominator, 0) + v.numerator
        n += 1
    tot = sum((Fraction(p, q) for q, p in buckets.items()), Fraction(0))
    ok = (tot == dom)
    d = dom - tot
    return dict(passed=bool(ok), leaves=n,
                deficit=(('%d/%d' % (d.numerator, d.denominator))
                         if not ok else '0'),
                deficit_float=float(d))


# ---------------- crash-safe cell log (crash-safe protocol) -----------------
# Record types (one json per line):
#   {'roots': [[bid, ivs], ...]}                 manifest, FIRST line, fsync'd
#   {'e': [bid, ivs, mm, me, rm, re, sc], 'p': pid}   eval (pid=-1 for roots)
#   {'s': bid}                                   split tombstone
# Protocol: children 'e' records written+fsync'd BEFORE their parent's 's'.
# Replay: drop evals whose parent is neither -1 nor tombstoned (orphans of a
# torn tail — the parent is still a live leaf); drop tombstoned leaves;
# manifest roots without eval records are re-evaluated.

def _fsync(f):
    f.flush()
    os.fsync(f.fileno())


def replay_v3(jsonl):
    """Returns (boxes{bid:ivs}, results{bid:(mm,me,rm,re,sc)}, pending
    [(bid,ivs)], next_id, roots{bid:ivs}, dropped_orphans)."""
    roots, evals, parents, splits = {}, {}, {}, set()
    next_id = 0
    for line in open(jsonl):
        try:
            rec = json.loads(line)
        except json.JSONDecodeError:
            break                                   # torn tail line
        if 'roots' in rec:
            for bid, ivs in rec['roots']:
                roots[bid] = tuple(tuple(iv) for iv in ivs)
                next_id = max(next_id, bid + 1)
        elif 'e' in rec:
            bid, ivs, mm, me, rm, re_, sc = rec['e']
            evals[bid] = (tuple(tuple(iv) for iv in ivs),
                          (mm, me, rm, re_, sc))
            parents[bid] = rec.get('p', -1)
            next_id = max(next_id, bid + 1)
        else:
            splits.add(rec['s'])
    dropped = 0
    boxes, results = {}, {}
    for bid, (ivs, val) in evals.items():
        pid = parents[bid]
        if pid != -1 and pid not in splits:
            dropped += 1                            # orphan (torn tail)
            continue
        if bid in splits:
            continue                                # replaced by children
        boxes[bid] = ivs
        results[bid] = val
    pending = [(bid, ivs) for bid, ivs in roots.items()
               if bid not in evals and bid not in splits]
    return boxes, results, pending, next_id, roots, dropped


# ---------------- gap-2/3 driver -------------------------------------------

def adaptive_run3(case, model, minutes, target_nats, procs, prec, tag,
                  init_cells=6, batch=2048, presplit_rho=0.15):
    from flint import fmpq
    t0 = time.time()
    procs = procs or 48
    ncat, pi_pairs, Q_pairs, CQ_pair, rk_pairs = v2.set_model(model)
    spec_data = v2.spectral_certified() if model == 'gtr' else None
    if model == 'gtr' and spec_data is None:
        raise RuntimeError('spectral certification failed; v3 needs it')
    pats = v1.gtr_patterns(case)
    jsonl = os.path.join(HERE, f'v3_cells_{tag}.jsonl')

    fjson = os.path.join(HERE, f'v2_float_{model}_{case}.json')
    if not os.path.exists(fjson):                   # placement register only
        v2.float_stage(case, model, fjson)
    fdat = json.load(open(fjson))
    u_star = fdat['u_map']
    h_tgt = [min(math.sqrt(2 * presplit_rho / (5 * max(h, 1.0))), 0.5)
             for h in fdat['H_diag']]

    boxes, results, pending = {}, {}, []
    next_id = 0
    if os.path.exists(jsonl):
        boxes, results, pending, next_id, roots, dropped = replay_v3(jsonl)
        gate = partition_gate(list(boxes.values())
                              + [ivs for _b, ivs in pending])
        print(f'[resume] leaves={len(results)} pending={len(pending)} '
              f'orphans_dropped={dropped} partition_gate='
              f'{gate["passed"]}', flush=True)
        if not gate['passed']:
            raise SystemExit('resume partition gate FAILED: ' + str(gate))
        log = open(jsonl, 'a', buffering=1 << 20)
    else:
        cells = [(1, 1 << v1.B0_EXP, 1, init_cells)]
        for j in range(1, init_cells):
            cells.append((j, init_cells, j + 1, init_cells))
        from itertools import product as iproduct
        init_boxes = [tuple(cells[c] for c in combo)
                      for combo in iproduct(range(len(cells)), repeat=5)]
        ustar_q = [Fraction(x).limit_denominator(1 << 40) for x in u_star]
        star = None
        for i, ivs in enumerate(init_boxes):
            if all(Fraction(iv[0], iv[1]) <= uq <= Fraction(iv[2], iv[3])
                   for iv, uq in zip(ivs, ustar_q)):
                star = i
                break
        if star is not None:
            fine = v2._presplit_frac(init_boxes[star], ustar_q, h_tgt)
            init_boxes = init_boxes[:star] + init_boxes[star + 1:] + fine
            print(f'[warm] presplit star box into {len(fine)} boxes',
                  flush=True)
        for ivs in init_boxes:
            pending.append((next_id, ivs))
            next_id += 1
        gate = partition_gate([ivs for _b, ivs in pending])
        if not gate['passed']:
            raise SystemExit('initial partition gate FAILED: ' + str(gate))
        log = open(jsonl, 'a', buffering=1 << 20)
        log.write(json.dumps(
            {'roots': [[bid, [list(iv) for iv in ivs]]
                       for bid, ivs in pending]}) + '\n')
        _fsync(log)

    def emit_evals(rs, parent_of):
        for r in rs:
            log.write(json.dumps(
                {'e': [r[0], [list(iv) for iv in boxes[r[0]]],
                       r[1], r[2], r[3], r[4], r[5]],
                 'p': parent_of.get(r[0], -1)}) + '\n')
        _fsync(log)

    heap = []
    deadline = t0 + minutes * 60.0
    stop_rel = math.tanh(target_nats / 2.0) * 0.9
    rounds = 0
    with Pool(procs, initializer=_init_w3,
              initargs=(ncat, pats, pi_pairs, Q_pairs, CQ_pair, rk_pairs,
                        prec, model, spec_data)) as pool:
        if pending:
            for bid, ivs in pending:
                boxes[bid] = ivs
            out = pool.map(_g_box3, pending, chunksize=8)
            for r in out:
                results[r[0]] = r[1:]
            emit_evals(out, {})
        for bid, v in results.items():
            heapq.heappush(heap, (-v1._radf(v[2], v[3]), bid))

        def fresh_sums():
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
            newtodo, parent_of = [], {}
            for bid in batch_ids:
                ivs = boxes[bid]                    # keep until tombstoned
                v = results[bid]
                dim = v2.pick_split_dim(ivs, v[4])
                for child in v2.split_children(ivs, dim):
                    boxes[next_id] = child
                    parent_of[next_id] = bid
                    newtodo.append((next_id, child))
                    next_id += 1
            out = pool.map(_g_box3, newtodo,
                           chunksize=max(1, len(newtodo) // (procs * 2)))
            for r in out:
                results[r[0]] = r[1:]
                heapq.heappush(heap, (-v1._radf(r[3], r[4]), r[0]))
            emit_evals(out, parent_of)              # children FIRST + fsync
            for bid in batch_ids:                   # THEN parent tombstones
                log.write(json.dumps({'s': bid}) + '\n')
                boxes.pop(bid)
                results.pop(bid)
            _fsync(log)
            if time.time() - last_rep > 30:
                last_rep = time.time()
                print(f'[round {rounds}] leaves={len(results)} '
                      f'Z~{mtot:.3e} rad~{rtot:.3e} '
                      f'rel~{rtot / max(mtot, 1e-300):.3e} '
                      f't={time.time() - t0:.0f}s', flush=True)
    log.close()
    gate = partition_gate(boxes.values())
    print(f'[gate] partition identity: {gate}', flush=True)
    mid, rad = v2._assemble(results.values())
    B0 = fmpq(1, 1 << v1.B0_EXP)
    strip_hi = 1 - (1 - B0) ** 5
    mid += strip_hi / 2
    rad += strip_hi / 2
    return dict(case=case, model=model, tag=tag, mid=mid, rad=rad,
                leaves=len(results), wall_s=time.time() - t0, prec=prec,
                procs=procs, rounds=rounds, partition_gate=gate)


def assemble_only3(tag, model):
    """Exact assembly of the CURRENT leaf partition in the tag's crash-safe cell log,
    gated by the partition identity."""
    from flint import fmpq
    t0 = time.time()
    jsonl = os.path.join(HERE, f'v3_cells_{tag}.jsonl')
    boxes, results, pending, _n, _r, dropped = replay_v3(jsonl)
    if pending:
        raise SystemExit(f'{len(pending)} pending roots un-evaluated; '
                         'resume the run first')
    gate = partition_gate(boxes.values())
    print(f'[gate] partition identity: {gate} (orphans dropped: {dropped})',
          flush=True)
    mid, rad = v2._assemble(results.values())
    B0 = fmpq(1, 1 << v1.B0_EXP)
    strip_hi = 1 - (1 - B0) ** 5
    mid += strip_hi / 2
    rad += strip_hi / 2
    return dict(case=CASE, model=model, tag=tag, mid=mid, rad=rad,
                leaves=len(results), wall_s=time.time() - t0, prec=128,
                procs=0, partition_gate=gate)


def report_v3(res, check_exact=False, width_gate=None):
    """v2 report schema + MANDATORY partition gate: refuses to emit the
    result json unless the exact-Fraction partition identity holds."""
    from flint import arb, ctx
    gate = res.get('partition_gate')
    if not (gate and gate.get('passed')):
        raise SystemExit('PARTITION GATE FAILED — no result json emitted: '
                         + str(gate))
    ctx.prec = 256
    mid, rad = res['mid'], res['rad']
    lo, hi = mid - rad, mid + rad
    out = dict(tag=res['tag'], case=res['case'], model=res['model'],
               leaves=res['leaves'], wall_s=round(res['wall_s'], 1),
               prec=res['prec'], procs=res['procs'],
               partition_gate=gate)
    if lo > 0:
        logball = arb(lo).union(arb(hi)).log()
        out['logZ_enclosure'] = logball.str(40, radius=True)
        out['logZ_lo'] = math.nextafter(float(arb(lo).log().lower()),
                                        -math.inf)
        out['logZ_hi'] = math.nextafter(float(arb(hi).log().upper()),
                                        math.inf)
        out['width_nats'] = out['logZ_hi'] - out['logZ_lo']
        out['width_nats_certified'] = math.nextafter(
            float(arb(hi / lo).log().upper()), math.inf)
    else:
        out['logZ_enclosure'] = 'lower endpoint <= 0: one-sided only'
        out['logZ_lo'] = float('-inf')
        out['logZ_hi'] = (math.nextafter(float(arb(hi).log().upper()),
                                         math.inf) if hi > 0 else None)
        out['width_nats'] = float('inf')
    out['containment'] = None
    if check_exact:
        zx, logs = v2.exact_Z()
        out['GATE_contains_exact_rational'] = bool(abs(zx - mid) <= rad)
        out['containment'] = out['GATE_contains_exact_rational']
        out['logZ_exact_reference'] = logs
    if width_gate is not None:
        out['GATE_width_target_nats'] = width_gate
        out['GATE_width_pass'] = bool(out['width_nats'] <= width_gate)
    path = os.path.join(HERE, f"v3_result_{res['tag']}.json")
    json.dump(out, open(path, 'w'), indent=1, default=str)
    if res['model'] == 'gtr':
        json.dump(out, open(os.path.join(
            HERE, f"v3_result_{res['case']}.json"), 'w'),
            indent=1, default=str)
    print(json.dumps(out, indent=1, default=str), flush=True)
    return out


# ---------------- gap-1: single-box unit check ------------------------------

def _box_v2_baseline(ivs):
    """v2's per-box enclosure (v1._g_box with v2 P-matrices, no lcut skip)."""
    r = v1._g_box((0, ivs, -1e18))
    return r


def selftest(model='jc', procs=32, prec=128, subdiv=4):
    """gap-1: validity + tightening of the v3 form vs the v2 form on single
    boxes, referenced against a brute (subdiv^5) v3 subdivision sum."""
    from flint import arb, ctx, fmpq
    ncat, pi_pairs, Q_pairs, CQ_pair, rk_pairs = v2.set_model(model)
    spec_data = v2.spectral_certified() if model == 'gtr' else None
    pats = v1.gtr_patterns(CASE)
    _init_w3(ncat, pats, pi_pairs, Q_pairs, CQ_pair, rk_pairs, prec,
             model, spec_data)
    ctx.prec = prec

    def dy(n, d):
        return (n, d, n + 1, d)

    tests = [
        ('mass h=1/64', ((46, 64, 47, 64), (62, 64, 63, 64),
                         (51, 64, 52, 64), (56, 64, 57, 64),
                         (47, 64, 48, 64))),
        ('mass h=1/16', ((11, 16, 12, 16), (14, 16, 15, 16),
                         (12, 16, 13, 16), (14, 16, 15, 16),
                         (11, 16, 12, 16))),
        ('u=1 face', ((46, 64, 47, 64), (63, 64, 64, 64),
                      (51, 64, 52, 64), (56, 64, 57, 64),
                      (47, 64, 48, 64))),
        ('deep shell 2^-40', ((1, 1 << 40, 1, 1 << 39), (62, 64, 63, 64),
                              (51, 64, 52, 64), (56, 64, 57, 64),
                              (47, 64, 48, 64))),
    ]
    report = []
    for name, ivs in tests:
        r2 = _box_v2_baseline(ivs)
        r3 = _g_box3((0, ivs))
        rad2 = v1._radf(r2[3], r2[4])
        rad3 = v1._radf(r3[3], r3[4])
        # brute reference: subdiv^5 uniform v3 subdivision (exact tiling)
        subs = [ivs]
        for dim in range(5):
            nxt = []
            for bx in subs:
                an, ad, bn, bd = bx[dim]
                aq, bq = fmpq(an, ad), fmpq(bn, bd)
                st = (bq - aq) / subdiv
                for j in range(subdiv):
                    lo, hi2 = aq + st * j, aq + st * (j + 1)
                    nb = list(bx)
                    nb[dim] = (int(lo.p), int(lo.q), int(hi2.p), int(hi2.q))
                    nxt.append(tuple(nb))
            subs = nxt
        parts = [_g_box3((i, s)) for i, s in enumerate(subs)]
        bm, br = v2._assemble([p[1:] for p in parts])
        m3 = fmpq(r3[1]) * fmpq(2) ** r3[2]
        rd3 = fmpq(r3[3]) * fmpq(2) ** r3[4]
        m2 = fmpq(r2[1]) * fmpq(2) ** r2[2]
        rd2 = fmpq(r2[3]) * fmpq(2) ** r2[4]
        ok3 = (bm - br >= m3 - rd3) and (bm + br <= m3 + rd3)
        ok2 = (bm - br >= m2 - rd2) and (bm + br <= m2 + rd2)
        overlap = (bm - br <= m3 + rd3) and (m3 - rd3 <= bm + br)
        report.append(dict(
            box=name, rad_v2=rad2, rad_v3=rad3,
            tightening=(rad2 / rad3 if rad3 > 0 else float('inf')),
            brute_rad=float(arb(br)),
            brute_subset_of_v3=bool(ok3), brute_subset_of_v2=bool(ok2),
            v3_brute_overlap=bool(overlap)))
        print(json.dumps(report[-1]), flush=True)
    return report


# ---------------- CLI -------------------------------------------------------

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('cmd', choices=['selftest', 'jcbox', 'gtr', 'assemble',
                                    'gate'])
    ap.add_argument('--model', default='jc')
    ap.add_argument('--minutes', type=float, default=15.0)
    ap.add_argument('--target-nats', type=float, default=1e-3)
    ap.add_argument('--procs', type=int, default=48)
    ap.add_argument('--prec', type=int, default=128)
    ap.add_argument('--init-cells', type=int, default=6)
    ap.add_argument('--batch', type=int, default=2048)
    ap.add_argument('--tag', default=None)
    args = ap.parse_args()
    try:
        os.nice(10)
    except OSError:
        pass
    if args.cmd == 'selftest':
        selftest(model=args.model, procs=args.procs, prec=args.prec)
    elif args.cmd == 'jcbox':
        res = adaptive_run3(CASE, 'jc', args.minutes, args.target_nats,
                            args.procs, args.prec, args.tag or 'jc_v3',
                            init_cells=args.init_cells, batch=args.batch)
        report_v3(res, check_exact=True, width_gate=1e-3)
    elif args.cmd == 'gtr':
        res = adaptive_run3(CASE, 'gtr', args.minutes, args.target_nats,
                            args.procs, args.prec, args.tag or 'gtr_v3',
                            init_cells=args.init_cells, batch=args.batch)
        report_v3(res, check_exact=False, width_gate=args.target_nats)
    elif args.cmd == 'assemble':
        res = assemble_only3(args.tag, args.model)
        report_v3(res, check_exact=(args.model == 'jc'),
                  width_gate=args.target_nats)
    elif args.cmd == 'gate':
        jsonl = os.path.join(HERE, f'v3_cells_{args.tag}.jsonl')
        boxes, results, pending, _n, _r, dropped = replay_v3(jsonl)
        gate = partition_gate(list(boxes.values())
                              + [ivs for _b, ivs in pending])
        print(json.dumps(dict(gate=gate, pending=len(pending),
                              orphans_dropped=dropped), indent=1))


if __name__ == '__main__':
    main()

