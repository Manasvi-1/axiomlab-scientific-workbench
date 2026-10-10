#!/usr/bin/env python3
"""R2 register: RIGOROUS-ENCLOSURE evidence integrator (python-flint / arb).

Stage 1 (JC69 quartet, x-parameterization, uniform prior on [0,1]^5):
    Z = int_{[0,1]^5} prod_sites P(col | x) dx
  The integrand is a polynomial of degree <= N (=#sites) in EACH x_e
  separately (per-site pattern probability is multilinear in the edge
  variables; product over N sites).  Tensor-product Gauss-Legendre with
  n = ceil((N+1)/2) nodes per axis is therefore EXACT (classical GL
  exactness, degree 2n-1 >= N, applied axis by axis under Fubini).
  Every node, weight, and arithmetic operation is an arb ball, so the
  computed sum is a certified enclosure of the exact rational Z.
  Cross-process ball transfer is lossless (dyadic man_exp integers);
  the final interval assembly and the gate containment test
      |Z_exact_rational - mid| <= rad
  are done in EXACT fmpq arithmetic.  See RIGOR.md.

Stage 2 (GTR+Gamma quartet, branch lengths t_e ~ iid Exponential(rate 4/3)):
  substitute u_e = exp(-4 t_e / 3)  (so u_e ~ U(0,1), same cube),
  t(u) = -(3/4) log u.  Likelihood uses P_e = exp(Q r_k t_e) via arb's
  certified matrix exponential (acb_mat.exp), discrete-Gamma rates
  enclosed by rigorous bisection on arb's regularized incomplete gamma.
  Integration: adaptive box subdivision of [0,1]^5; per box the integral
  is enclosed by intersecting (a) plain interval evaluation (clamped by
  0 <= L <= 1) with (b) a log-space mean-value form in which the linear
  term of log L is integrated exactly (sinh formula) and only the
  certified gradient deviation over the box (additive over sites) costs
  width.  The strip min_e u_e < 2^-400 is bounded analytically.  Output
  is a certified enclosure; width is budget-limited, reported honestly.
  See RIGOR.md.

Non-rigorous reference (dev only): betaqmc.py float pruning.
"""
import argparse
import json
import math
import os
import sys
import time
from collections import Counter
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
_PIN_BASE = os.path.dirname(HERE)

# RevBayes case bank + banked exact-rational control.  Resolution: an
# explicit env override when set, else the sibling directories of this
# pinned tree.  Left None when absent; the consuming entry points refuse
# loudly (never a silent fallback).
CASES = (os.environ.get('PHYLOEXACT_REVBAYES_CASES')
         or (lambda p: p if os.path.isdir(p) else None)(
             os.path.join(_PIN_BASE, 'phylo_revbayes', 'cases')))
EXACT_JSON = (os.environ.get('PHYLOEXACT_EXACT_CONTROL')
              or (lambda p: p if os.path.isfile(p) else None)(
                  os.path.join(_PIN_BASE, 'realdata_battery',
                               'trnaq-anchor-control.exact.json')))


def _cases():
    if CASES:
        return CASES
    raise FileNotFoundError(
        "enclosure.py: RevBayes case bank not found (no phylo_revbayes/"
        "cases directory beside this pinned tree); set "
        "PHYLOEXACT_REVBAYES_CASES to a directory of <case>.data.nex + "
        "<case>.tre files.")


def _exact_json():
    if EXACT_JSON:
        return EXACT_JSON
    raise FileNotFoundError(
        "enclosure.py: banked exact-rational control not found (no "
        "realdata_battery/trnaq-anchor-control.exact.json beside this "
        "pinned tree); set PHYLOEXACT_EXACT_CONTROL to the control JSON.")


B = {'A': 0, 'C': 1, 'G': 2, 'T': 3}


# ---------------- alignment / tree parsing (mirrors betaqmc.py) -----------

def parse_newick(s):
    s = s.strip().rstrip(';')
    pos = [0]

    def clade():
        if s[pos[0]] == '(':
            pos[0] += 1
            ch = [clade()]
            while s[pos[0]] == ',':
                pos[0] += 1
                ch.append(clade())
            assert s[pos[0]] == ')'
            pos[0] += 1
            return ('node', ch)
        j = pos[0]
        while pos[0] < len(s) and s[pos[0]] not in ',()':
            pos[0] += 1
        return ('leaf', s[j:pos[0]].strip())
    return clade()


def read_data_nex(path):
    rows, in_m = {}, False
    for ln in open(path).read().splitlines():
        t = ln.strip()
        if t.lower() == 'matrix':
            in_m = True
            continue
        if in_m:
            if t == ';':
                break
            p = t.split()
            if len(p) == 2:
                rows[p[0]] = p[1].upper()
    return rows


def quartet_layout(tre_path):
    """Return taxa in DFS order for the tree ((l1,l2),l3,l4);.
    Edge convention: x1,x2 = cherry leaf edges, x3,x4 = the other two leaf
    edges, x5 = the internal edge."""
    tree = parse_newick(open(tre_path).read())
    assert tree[0] == 'node' and len(tree[1]) == 3, 'expected trifurcation'
    cherry = [c for c in tree[1] if c[0] == 'node']
    outs = [c for c in tree[1] if c[0] == 'leaf']
    assert len(cherry) == 1 and len(outs) == 2, 'expected quartet cherry'
    ch = cherry[0][1]
    assert all(c[0] == 'leaf' for c in ch) and len(ch) == 2
    return [ch[0][1], ch[1][1], outs[0][1], outs[1][1]]


def fold_classes(rows, taxa):
    """JC fold: group columns by first-occurrence equality pattern.
    Returns list of (pattern_tuple, weight)."""
    seqs = [rows[t] for t in taxa]
    cnt = Counter()
    for i in range(len(seqs[0])):
        col = tuple(B[s[i]] for s in seqs)
        m, fold = {}, []
        for c in col:
            if c not in m:
                m[c] = len(m)
            fold.append(m[c])
        cnt[tuple(fold)] += 1
    return sorted(cnt.items())


# ---------------- stage 1: float dev-check (NON-rigorous) -----------------

def jc_float_tensor_gl(classes, n):
    """Float64 tensor Gauss-Legendre (numpy) — development check only."""
    import numpy as np
    from numpy.polynomial.legendre import leggauss
    x, w = leggauss(n)
    t = (x + 1.0) / 2.0
    wt = w / 2.0
    same = (1.0 + 3.0 * t) / 4.0
    diff = (1.0 - t) / 4.0

    def leafmsg(sym):
        # (4 states, n nodes)
        return np.where(np.arange(4)[:, None] == sym, same[None, :],
                        diff[None, :])

    total = 0.0
    for i1 in range(n):
        acc = np.ones((n, n, n, n))          # (i2,i5,i3,i4)
        for (c, wgt) in classes:
            m1 = leafmsg(c[0])[:, i1]                    # (4,)
            m2 = leafmsg(c[1])                           # (4,n)
            U = m1[:, None] * m2                         # (4,i2)
            S = U.sum(0)                                 # (i2,)
            W = (diff[None, None, :] * S[None, :, None]
                 + (same - diff)[None, None, :] * U[:, :, None])  # (4,i2,i5)
            m3 = leafmsg(c[2])                           # (4,i3)
            m4 = leafmsg(c[3])                           # (4,i4)
            site = 0.25 * np.einsum('bcf,bd,be->cfde', W, m3, m4)
            acc *= site ** wgt
        total += wt[i1] * np.einsum('c,f,d,e,cfde->', wt, wt, wt, wt, acc)
    return total


def jc_float_point(classes, xs):
    """Float likelihood at a single point (cross-check vs betaqmc)."""
    same = [(1.0 + 3.0 * x) / 4.0 for x in xs]
    diff = [(1.0 - x) / 4.0 for x in xs]
    L = 1.0
    for (c, wgt) in classes:
        U = [(same[0] if a == c[0] else diff[0])
             * (same[1] if a == c[1] else diff[1]) for a in range(4)]
        S = sum(U)
        site = 0.0
        for b in range(4):
            Wb = diff[4] * S + (same[4] - diff[4]) * U[b]
            site += Wb * (same[2] if b == c[2] else diff[2]) \
                       * (same[3] if b == c[3] else diff[3])
        L *= (0.25 * site) ** wgt
    return L


# ---------------- stage 1: rigorous arb tensor GL --------------------------

_W = {}     # worker globals


def _w_init(classes, n, prec):
    """Build per-process arb tables: certified GL nodes/weights on [0,1],
    per-node same/diff, and the (i3,i4) leaf-pair table per class."""
    from flint import arb, ctx
    ctx.prec = prec
    half = arb(1) / 2
    nodes, wts = [], []
    for k in range(n):
        x, w = arb.legendre_p_root(n, k, weight=True)
        nodes.append((x + 1) * half)
        wts.append(w * half)
    same = [(1 + 3 * t) / 4 for t in nodes]
    diff = [(1 - t) / 4 for t in nodes]

    def leafmsg(sym, i):
        return [same[i] if a == sym else diff[i] for a in range(4)]

    # D[c][i3*n+i4][b] = m3_b(i3) * m4_b(i4)
    D = []
    for (c, wgt) in classes:
        tab = []
        for i3 in range(n):
            m3 = leafmsg(c[2], i3)
            for i4 in range(n):
                m4 = leafmsg(c[3], i4)
                tab.append([m3[b] * m4[b] for b in range(4)])
        D.append(tab)
    # wt34[i3*n+i4]
    wt34 = [wts[i3] * wts[i4] for i3 in range(n) for i4 in range(n)]
    _W.update(classes=classes, n=n, nodes=nodes, wts=wts, same=same,
              diff=diff, D=D, wt34=wt34, arb=arb)


def _w_pair(args):
    """Partial sum over (i5,i3,i4) for one (i1,i2), times its weights.
    Returns the ball losslessly as dyadic integers (mid_man, mid_exp,
    rad_man, rad_exp)."""
    i1, i2 = args
    arb = _W['arb']
    n = _W['n']
    classes, same, diff = _W['classes'], _W['same'], _W['diff']
    D, wt34, wts = _W['D'], _W['wt34'], _W['wts']
    quarter = arb(1) / 4
    K = len(classes)
    # per-class U_a, S at (i1,i2)
    Us, Ss = [], []
    for (c, wgt) in classes:
        m1 = [same[i1] if a == c[0] else diff[i1] for a in range(4)]
        m2 = [same[i2] if a == c[1] else diff[i2] for a in range(4)]
        U = [m1[a] * m2[a] for a in range(4)]
        Us.append(U)
        Ss.append(U[0] + U[1] + U[2] + U[3])
    total = arb(0)
    npair = n * n
    for i5 in range(n):
        d5, sd5 = diff[i5], same[i5] - diff[i5]
        # W[c][b]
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
        total += wts[i5] * inner
    total = total * wts[i1] * wts[i2]
    mm, me = total.mid().man_exp()
    rm, re = total.rad().man_exp()
    return (int(mm), int(me), int(rm), int(re))


def jc_rigorous(case, n=None, prec=128, procs=None):
    """Certified enclosure of Z for a JC quartet case. Returns dict."""
    from flint import ctx, fmpq
    rows = read_data_nex(f'{_cases()}/{case}.data.nex')
    taxa = quartet_layout(f'{_cases()}/{case}.tre')
    classes = fold_classes(rows, taxa)
    N = sum(w for _, w in classes)
    if n is None:
        n = (N + 2) // 2          # 2n-1 >= N  (n = ceil((N+1)/2))
    assert 2 * n - 1 >= N
    procs = procs or min(os.cpu_count(), 96)
    t0 = time.time()
    pairs = [(i1, i2) for i1 in range(n) for i2 in range(n)]
    with Pool(procs, initializer=_w_init,
              initargs=(classes, n, prec)) as pool:
        parts = pool.map(_w_pair, pairs, chunksize=8)
    json.dump([[str(v) for v in p] for p in parts],
              open(f'{HERE}/.ckpt_{case}_n{n}_p{prec}.json', 'w'))
    # EXACT interval assembly in fmpq
    two = fmpq(2)
    mid = fmpq(0)
    rad = fmpq(0)
    for (mm, me, rm, re) in parts:
        mid += fmpq(mm) * two**me
        rad += fmpq(rm) * two**re
    wall = time.time() - t0
    return dict(case=case, n_sites=N, gl_nodes=n, prec_bits=prec,
                procs=procs, classes=len(classes), wall_s=wall,
                mid=mid, rad=rad)


def fmpq_interval_log_str(mid, rad, prec=256, dps=40):
    """Certified decimal enclosure of log of the fmpq interval [mid-rad,
    mid+rad] (requires positive lower endpoint)."""
    from flint import arb, ctx
    old = ctx.prec
    ctx.prec = prec
    lo, hi = mid - rad, mid + rad
    assert lo > 0
    ball = arb(lo).union(arb(hi))       # arb(fmpq) is a containing ball
    out = ball.log()
    s = out.str(dps, radius=True)
    ctx.prec = old
    return s, out


def jc_gate(case='trnaq_12-34', topo_key='12|34', n=None, prec=128,
            procs=None):
    """Run stage-1 and verify containment of the exact rational Z."""
    from flint import fmpq, fmpz, arb, ctx
    res = jc_rigorous(case, n=n, prec=prec, procs=procs)
    ex = json.load(open(_exact_json()))['topologies'][topo_key]
    z_exact = fmpq(fmpz(ex['num']), fmpz(ex['den']))
    mid, rad = res['mid'], res['rad']
    contained = abs(z_exact - mid) <= rad          # EXACT rational test
    ctx.prec = 256
    rel_width = float(arb(2 * rad / mid))
    logs, logball = fmpq_interval_log_str(mid, rad)
    ctx.prec = 256
    mid_str = str(arb(mid).str(30))
    rad_str = str(arb(rad).str(10))
    out = dict(
        stage=1, model='JC69 x-param, uniform prior [0,1]^5',
        method=('tensor Gauss-Legendre, exact for per-axis degree '
                '<= 2n-1; all arithmetic in arb balls; interval assembly '
                'and containment test in exact fmpq'),
        case=res['case'], n_sites=res['n_sites'], fold_classes=res['classes'],
        gl_nodes_per_axis=res['gl_nodes'],
        total_grid_points=res['gl_nodes']**5,
        prec_bits=res['prec_bits'], procs=res['procs'],
        wall_seconds=round(res['wall_s'], 2),
        Z_mid=mid_str, Z_rad=rad_str,
        rel_width=rel_width,
        logZ_enclosure=logs,
        logZ_exact_reference=ex['logZ'],
        exact_rational_source=EXACT_JSON,
        GATE_contains_exact_rational=bool(contained),
    )
    return out


# ---------------- stage 2: GTR + Gamma -------------------------------------
#
# Fixed rational GTR point (any fixed point is in-scope for stage 2):
#   pi = (A,C,G,T) base frequencies, s = (AC,AG,AT,CG,CT,GT) exchangeabilities,
#   Q_ij = s_ij pi_j (i != j), rows sum to 0, normalized to 1 expected
#   substitution per unit branch length (all exact fmpq).
# Rate heterogeneity: discrete Gamma, NCAT categories, shape ALPHA,
#   Yang-1994 mean-category rates, enclosed rigorously (bisection on arb's
#   regularized incomplete gamma).
# Branch prior: t_e ~ iid Exponential(rate 4/3); substitution
#   u_e = exp(-4 t_e/3) ~ U(0,1);  t(u) = -(3/4) log u.
# Z = int_{[0,1]^5} prod_sites p_site(t(u)) du, root frequencies pi.

GTR_S = [(2, 1), (8, 1), (1, 1), (3, 1), (10, 1), (1, 1)]
GTR_PI = [(3, 10), (1, 4), (1, 5), (1, 4)]
ALPHA = (1, 2)
NCAT = 4
B0_EXP = 400          # strip [0, 2^-B0_EXP] per axis handled analytically


def gtr_Q():
    """Exact rational normalized GTR generator. Returns (pi, Q, CQ) fmpq."""
    from flint import fmpq
    pi = [fmpq(*p) for p in GTR_PI]
    s = [fmpq(*x) for x in GTR_S]
    idx = {(0, 1): 0, (0, 2): 1, (0, 3): 2, (1, 2): 3, (1, 3): 4, (2, 3): 5}
    Q = [[fmpq(0)] * 4 for _ in range(4)]
    for i in range(4):
        for j in range(4):
            if i != j:
                Q[i][j] = s[idx[(min(i, j), max(i, j))]] * pi[j]
    for i in range(4):
        Q[i][i] = -sum(Q[i][j] for j in range(4) if j != i)
    mu = -sum(pi[i] * Q[i][i] for i in range(4))
    Q = [[Q[i][j] / mu for j in range(4)] for i in range(4)]
    CQ = max(-Q[i][i] for i in range(4)) * 2      # row abs sum bound
    return pi, Q, CQ


def gamma_rates_certified(prec=256, iters=110):
    """Certified enclosures of the Yang-1994 mean-category rates for
    Gamma(shape=ALPHA, mean 1), NCAT categories.  Bin edges c_k solve
    P(a, a c_k) = k/NCAT (certified bisection, exact dyadic brackets);
    r_k = NCAT * (P(a+1, a c_k) - P(a+1, a c_{k-1})), c_0=0, c_NCAT=inf.
    Returns list of (lo_num, lo_den, hi_num, hi_den) int tuples."""
    from flint import arb, ctx, fmpq
    old = ctx.prec
    ctx.prec = prec
    a = fmpq(*ALPHA)
    aa = arb(a)

    def cdf(x_fmpq):
        return (arb(x_fmpq) * aa).gamma_lower(aa, regularized=1)

    edges = []
    for k in range(1, NCAT):
        tgt = arb(fmpq(k, NCAT))
        lo, hi = fmpq(0), fmpq(1)
        while not (cdf(hi) > tgt):
            hi *= 2
            assert hi < 1000
        for _ in range(iters):
            m = (lo + hi) / 2
            v = cdf(m)
            if v < tgt:
                lo = m
            elif v > tgt:
                hi = m
            else:
                break                    # bracket still certified
        edges.append((lo, hi))

    a1 = aa + 1

    def G(ball):                          # P(a+1, a*x) on a ball
        return (ball * aa).gamma_lower(a1, regularized=1)

    Gs = [arb(0)]
    for (lo, hi) in edges:
        Gs.append(G(arb(lo).union(arb(hi))))
    Gs.append(arb(1))
    out = []
    for k in range(NCAT):
        r = (Gs[k + 1] - Gs[k]) * NCAT
        mm, me = r.mid().man_exp()
        rm, re = r.rad().man_exp()
        lo = fmpq(int(mm)) * fmpq(2)**int(me) - fmpq(int(rm)) * fmpq(2)**int(re)
        hi = fmpq(int(mm)) * fmpq(2)**int(me) + fmpq(int(rm)) * fmpq(2)**int(re)
        assert lo > 0
        out.append((int(lo.p), int(lo.q), int(hi.p), int(hi.q)))
    ctx.prec = old
    return out


def gtr_patterns(case):
    """Distinct site columns (no folding — GTR breaks JC symmetry) in edge
    order (cherry1, cherry2, out1, out2). Returns [(col, weight)]."""
    rows = read_data_nex(f'{_cases()}/{case}.data.nex')
    taxa = quartet_layout(f'{_cases()}/{case}.tre')
    seqs = [rows[t] for t in taxa]
    cnt = Counter()
    for i in range(len(seqs[0])):
        cnt[tuple(B[s[i]] for s in seqs)] += 1
    return sorted(cnt.items())


# ----- per-box enclosure: log-space mean-value form ------------------------
#
# For a box X = prod [m_e - h_e, m_e + h_e] on which every site probability
# is certified positive, write l(u) = log L(u) = sum_s w_s log p_s(u).
# Ball evaluation of the site jets gives G_e containing d_e l(x) for ALL
# x in X (additive over sites -> no product-of-sites blowup).  Fix the
# dyadic center g_e = mid(G_e).  By the mean value theorem, for u in X:
#     l(u) = l(m) + grad l(xi_u) . delta  in  l(m) + g.delta +- rho,
#     rho = sum_e rad(G_e) h_e.
# Hence  int_X L du  is contained in
#     L(m) * vol * prod_e [sinh(g_e h_e)/(g_e h_e)] * exp([-rho, +rho]),
# using int_{-h}^{h} exp(g x) dx = 2h sinh(gh)/(gh).  The linear term is
# integrated EXACTLY, so the enclosure width is O(h^2) per box with a
# constant additive over sites; this is what makes 5-D subdivision converge
# at product-likelihood scale.  Fallback (always intersected): plain
# interval evaluation with the global bound 0 <= L <= 1.

_G = {}


def _g_init(patterns, pi_pairs, Q_pairs, CQ_pair, rk_pairs, prec):
    from flint import arb, arb_mat, ctx, fmpq
    ctx.prec = prec
    pi = [arb(fmpq(p, q)) for (p, q) in pi_pairs]
    Q = arb_mat([[arb(fmpq(p, q)) for (p, q) in row] for row in Q_pairs])
    rks = [arb(fmpq(a, b)).union(arb(fmpq(c, d)))
           for (a, b, c, d) in rk_pairs]
    cq = arb(fmpq(*CQ_pair))
    unit = arb(0).union(arb(1))
    clampP = unit
    clamp1 = (-cq).union(cq)
    _G.update(patterns=patterns, pi=pi, Q=Q, rks=rks,
              clampP=clampP, clamp1=clamp1,
              arb=arb, fmpq=fmpq, memo={}, quarter=arb(fmpq(1, NCAT)))


def _pm_key(iv, k):
    return (iv[0], iv[1], iv[2], iv[3], k)


def _pmats(iv, k):
    """Certified (P, QP) for u in the interval iv=(an,ad,bn,bd), rate
    category k.  P = exp(Q r_k t(u)), clamped entrywise to [0,1] (P is
    stochastic); QP clamped to [-CQ,CQ] (row abs sums of Q).  Memoized."""
    key = _pm_key(iv, k)
    memo = _G['memo']
    if key in memo:
        return memo[key]
    arb, fmpq = _G['arb'], _G['fmpq']
    # t(u) = -(3/4) log u is monotone: enclose via endpoint images (the
    # wide ball U itself may round below 0 and break log)
    aa, bb = arb(fmpq(iv[0], iv[1])), arb(fmpq(iv[2], iv[3]))
    c34 = arb(3) / 4
    T = (-c34 * aa.log()).union(-c34 * bb.log())
    M = _G['Q'] * (_G['rks'][k] * T)
    P = M.exp()
    QP = _G['Q'] * P
    cP, c1 = _G['clampP'], _G['clamp1']
    Pc = [[P[i, j].intersection(cP) for j in range(4)] for i in range(4)]
    QPc = [[QP[i, j].intersection(c1) for j in range(4)] for i in range(4)]
    if len(memo) > 20000:
        memo.clear()
    memo[key] = (Pc, QPc)
    return memo[key]


def _site_values(box_ivs):
    """Per-pattern probability balls p_s and the plain likelihood ball
    L = prod p_s^{w_s} (clamped to [0,1]) over a box/point."""
    arb = _G['arb']
    pi, quarter = _G['pi'], _G['quarter']
    pats = _G['patterns']
    unit = _G['clampP']
    Ps = [[_pmats(box_ivs[e], k)[0] for k in range(NCAT)] for e in range(5)]
    pvals, L = [], None
    for (col, w) in pats:
        c1, c2, c3, c4 = col
        s = arb(0)
        for k in range(NCAT):
            P1, P2, P3, P4, P5 = (Ps[0][k], Ps[1][k], Ps[2][k], Ps[3][k],
                                  Ps[4][k])
            acc = arb(0)
            for a in range(4):
                Ba = arb(0)
                for b in range(4):
                    Ba += P5[a][b] * (P3[b][c3] * P4[b][c4])
                acc += pi[a] * P1[a][c1] * P2[a][c2] * Ba
            s += acc
        s = (s * quarter).intersection(unit)
        pvals.append(s)
        p = s ** w
        L = p if L is None else L * p
    return pvals, L.intersection(unit)


def _grad_logL(box_ivs, pvals):
    """Balls G_e containing d_e log L (e = u_1..u_5) everywhere on the box.
    Requires every pattern ball in pvals to be certified positive."""
    arb, fmpq = _G['arb'], _G['fmpq']
    pi, rks, quarter = _G['pi'], _G['rks'], _G['quarter']
    pats = _G['patterns']
    c34 = arb(3) / 4
    dt1 = []
    for e in range(5):
        an, ad, bn, bd = box_ivs[e]
        aa, bb = arb(fmpq(an, ad)), arb(fmpq(bn, bd))
        dt1.append((-c34 / aa).union(-c34 / bb))
    mats = []
    for e in range(5):
        row = []
        for k in range(NCAT):
            P, QP = _pmats(box_ivs[e], k)
            f1 = rks[k] * dt1[e]
            Pu = [[QP[i][j] * f1 for j in range(4)] for i in range(4)]
            row.append((P, Pu))
        mats.append(row)
    zero = arb(0)
    G = [arb(0) for _ in range(5)]
    for si, (col, w) in enumerate(pats):
        c1, c2, c3, c4 = col
        g = [zero] * 5
        for k in range(NCAT):
            P1, P1u = mats[0][k]
            P2, P2u = mats[1][k]
            P3, P3u = mats[2][k]
            P4, P4u = mats[3][k]
            P5, P5u = mats[4][k]
            for a in range(4):
                Bv = B3 = B4 = B5 = zero
                for b in range(4):
                    v34 = P3[b][c3] * P4[b][c4]
                    Bv += P5[a][b] * v34
                    B3 += P5[a][b] * (P3u[b][c3] * P4[b][c4])
                    B4 += P5[a][b] * (P3[b][c3] * P4u[b][c4])
                    B5 += P5u[a][b] * v34
                pa = pi[a]
                Uv = pa * (P1[a][c1] * P2[a][c2])
                U1 = pa * (P1u[a][c1] * P2[a][c2])
                U2 = pa * (P1[a][c1] * P2u[a][c2])
                g = [g[0] + U1 * Bv, g[1] + U2 * Bv, g[2] + Uv * B3,
                     g[3] + Uv * B4, g[4] + Uv * B5]
        p = pvals[si]
        wq = arb(w)
        for e in range(5):
            G[e] += wq * (g[e] * quarter) / p
    return G


def _g_box(task):
    """Evaluate one box: certified enclosure of its integral contribution.
    task = (box_id, ((an,ad,bn,bd),)*5, lcut).  Returns (box_id, mid_man,
    mid_exp, rad_man, rad_exp, [split_scores]).  lcut: float log2 cutoff —
    boxes whose plain-enclosure contribution upper bound is below 2^lcut
    skip the gradient pass (scheduling economy only; rigor unaffected)."""
    box_id, ivs, lcut = task
    arb, fmpq = _G['arb'], _G['fmpq']
    a = [fmpq(iv[0], iv[1]) for iv in ivs]
    b = [fmpq(iv[2], iv[3]) for iv in ivs]
    mid = [(x + y) / 2 for (x, y) in zip(a, b)]
    hw = [(y - x) / 2 for (x, y) in zip(a, b)]
    vol = fmpq(1)
    for (x, y) in zip(a, b):
        vol *= (y - x)
    volb = arb(vol)
    hwb = [arb(h) for h in hw]
    # pass 1: plain interval enclosure (always valid; L clamped to [0,1])
    pvals, Lbox = _site_values(ivs)
    contrib = Lbox * volb
    scores = [float(h.mid()) for h in hwb]
    positive = all((p > 0) for p in pvals)
    ub = contrib.mid() + contrib.rad()
    skip = True
    if positive:
        try:
            skip = (float(ub.log() / arb(2).log()) < lcut)
        except (ValueError, OverflowError):
            skip = False
    if positive and not skip:
        # pass 2: log-space mean-value form
        G = _grad_logL(ivs, pvals)
        mid_ivs = tuple((int(m.p), int(m.q), int(m.p), int(m.q))
                        for m in mid)
        _pv, Lm = _site_values(mid_ivs)
        prodS = arb(1)
        rho = arb(0)
        for e in range(5):
            gmid = G[e].mid()
            rho += arb(G[e].rad()) * hwb[e]
            gam = arb(gmid) * hwb[e]
            if gam.is_zero():
                continue
            prodS *= gam.sinh() / gam
        if float(rho.mid() + rho.rad()) < 500.0:
            encB = Lm * volb * prodS * (rho.union(-rho)).exp()
            if encB.is_finite():
                try:
                    contrib = contrib.intersection(encB)
                except ValueError:
                    pass                        # both valid; keep plain
            scores = [float(arb(G[e].rad()) * hwb[e]) + 1e-30
                      * float(hwb[e].mid()) for e in range(5)]
    mm, me = contrib.mid().man_exp()
    rm, re = contrib.rad().man_exp()
    sc = []
    for e in range(5):
        s = scores[e]
        if not (isinstance(s, float) and math.isfinite(s)):
            s = float(hwb[e].mid()) * 1e300
        sc.append(s)
    return (box_id, int(mm), int(me), int(rm), int(re), sc)


def _split_box(ivs, dim):
    from flint import fmpq
    an, ad, bn, bd = ivs[dim]
    a, bq = fmpq(an, ad), fmpq(bn, bd)
    m = (a + bq) / 2
    left = list(ivs)
    right = list(ivs)
    left[dim] = (an, ad, int(m.p), int(m.q))
    right[dim] = (int(m.p), int(m.q), bn, bd)
    return tuple(left), tuple(right)


def gtr_rigorous(case, minutes=45.0, procs=None, prec=128, init_cells=8,
                 batch=4096, report_every=60, pool_map=None):
    """Adaptive certified enclosure of Z under GTR+Gamma. Returns dict.

    pool_map: optional injected mapper ``pool_map(cfg, tasks, procs)``
    returning the ``_g_box`` rows in task order, where cfg is the
    ``_g_init`` argument tuple.  The default (None) uses a module-local
    multiprocessing.Pool whose worker state is inherited from the parent,
    which is only start-method-safe under fork; package callers inject a
    start-method-neutral mapper instead (the workers then reload this
    module by qualified name and rebuild the tables from cfg, correct
    under both fork and spawn)."""
    import heapq
    from flint import arb, ctx, fmpq
    procs = procs or min(os.cpu_count(), 96)
    t0 = time.time()
    pats = gtr_patterns(case)
    pi, Q, CQ = gtr_Q()
    rk_pairs = gamma_rates_certified()
    pi_pairs = [(int(p.p), int(p.q)) for p in pi]
    Q_pairs = [[(int(x.p), int(x.q)) for x in row] for row in Q]
    CQ_pair = (int(CQ.p), int(CQ.q))
    # initial boxes: per-dim cells [2^-B0_EXP, 1/n], [1/n,2/n], ...
    from itertools import product as iproduct
    cells = [(1, 1 << B0_EXP, 1, init_cells)]
    for j in range(1, init_cells):
        cells.append((j, init_cells, j + 1, init_cells))
    boxes = {}
    next_id = 0
    todo = []
    for combo in iproduct(range(len(cells)), repeat=5):
        ivs = tuple(cells[c] for c in combo)
        todo.append((next_id, ivs, -1e18))
        boxes[next_id] = ivs
        next_id += 1
    results = {}      # id -> (mm,me,rm,re,scores)
    heap = []
    mtot = rtot = 0.0                     # incremental float (scheduling)
    deadline = t0 + minutes * 60.0

    cfg = (pats, pi_pairs, Q_pairs, CQ_pair, rk_pairs, prec)
    if pool_map is None:
        pool = Pool(procs, initializer=_g_init, initargs=cfg)
        _run = lambda tasks, cs: pool.map(_g_box, tasks, chunksize=cs)
    else:
        pool = None
        _run = lambda tasks, cs: pool_map(cfg, tasks, procs)
    try:
        out = _run(todo, 8)
        for r in out:
            results[r[0]] = r[1:]
            heapq.heappush(heap, (-_radf(r[3], r[4]), r[0]))
        rounds = 0
        while time.time() < deadline and heap:
            rounds += 1
            batch_ids = []
            rmax = 0.0
            while heap and len(batch_ids) < batch:
                negr, bid = heapq.heappop(heap)
                if bid in results:
                    batch_ids.append(bid)
                    rmax = max(rmax, -negr)
            if not batch_ids:
                break
            # cutoff from the worst box in this batch (driftless): boxes
            # 2^-40 below it cannot matter for scheduling
            lcut = math.log2(max(rmax, 1e-300)) - 40.0
            newtodo = []
            for bid in batch_ids:
                ivs = boxes.pop(bid)
                scores = results.pop(bid)[4]
                dim = max(range(5), key=lambda e: scores[e])
                for child in _split_box(ivs, dim):
                    boxes[next_id] = child
                    newtodo.append((next_id, child, lcut))
                    next_id += 1
            out = _run(newtodo, max(1, len(newtodo) // (procs * 2)))
            for r in out:
                results[r[0]] = r[1:]
                heapq.heappush(heap, (-_radf(r[3], r[4]), r[0]))
            if rounds % report_every == 0:
                mtot = sum(_radf(v[0], v[1]) for v in results.values())
                rtot = sum(_radf(v[2], v[3]) for v in results.values())
                print(f'[round {rounds}] leaves={len(results)} '
                      f'Z~{mtot:.3e} rad~{rtot:.3e} '
                      f'rel~{rtot/max(mtot,1e-300):.3e} '
                      f't={time.time()-t0:.0f}s', flush=True)
    finally:
        if pool is not None:
            pool.terminate()
    # exact assembly: integer-shift accumulation (mm * 2^me terms)
    vals = list(results.values())
    me_min = 0
    for (mm, me, rm, re, _s) in vals:
        if mm:
            me_min = min(me_min, me)
        if rm:
            me_min = min(me_min, re)
    midN = 0
    radN = 0
    for (mm, me, rm, re, _s) in vals:
        if mm:
            midN += mm << (me - me_min)
        if rm:
            radN += rm << (re - me_min)
    two = fmpq(2)
    mid = fmpq(midN) * two**me_min
    rad = fmpq(radN) * two**me_min
    # analytic strip [0, 1-(1-B0)^5] x L in [0,1]
    B0 = fmpq(1, 1 << B0_EXP)
    strip_hi = 1 - (1 - B0)**5
    mid += strip_hi / 2
    rad += strip_hi / 2
    wall = time.time() - t0
    return dict(case=case, patterns=len(pats), mid=mid, rad=rad,
                leaves=len(results), wall_s=wall, prec=prec, procs=procs,
                rk_pairs=rk_pairs, Q_pairs=Q_pairs, pi_pairs=pi_pairs)


def _radf(man, exp):
    """Crude float of man*2^exp for scheduling only (never for rigor)."""
    try:
        return math.ldexp(float(man), exp) if abs(man) < 1e15 \
            else float(man) * (2.0 ** exp)
    except OverflowError:
        return float('inf')


# ---------------- stage 2 dev: float IS estimate (NON-rigorous) ------------

def gtr_float_logZ(case, n_est=400000, seed=1):
    import numpy as np
    from scipy.stats import qmc
    from scipy.special import logsumexp, betaln, gammainc
    from scipy.stats import gamma as sgamma
    pats = gtr_patterns(case)
    cols = np.array([p[0] for p in pats])
    wts = np.array([p[1] for p in pats], dtype=float)
    piq, Qq, _ = gtr_Q()
    pi = np.array([float(p.p) / float(p.q) for p in piq])
    Q = np.array([[float(x.p) / float(x.q) for x in row] for row in Qq])
    al = ALPHA[0] / ALPHA[1]
    edges = sgamma.ppf(np.arange(1, NCAT) / NCAT, al, scale=1.0 / al)
    Gv = np.concatenate([[0.0], gammainc(al + 1, al * edges), [1.0]])
    rk = NCAT * np.diff(Gv)
    # eigendecomposition of the reversible generator
    d = np.sqrt(pi)
    S = (Q * d[:, None]) / d[None, :]      # D^{1/2} Q D^{-1/2}, symmetric
    lam, V = np.linalg.eigh((S + S.T) / 2)
    Vl = V / d[:, None]
    Vr = (V * d[:, None]).T

    def loglik(Ux):
        t = -0.75 * np.log(Ux)                       # (n,5)
        n = Ux.shape[0]
        Pmats = np.empty((n, 5, NCAT, 4, 4))
        for e in range(5):
            for k in range(NCAT):
                E = np.exp(lam[None, :] * (rk[k] * t[:, e])[:, None])[:, None, :]
                Pmats[:, e, k] = (Vl[None] * E) @ Vr[None]
        ll = np.zeros(n)
        for ci, w in zip(cols, wts):
            v3 = Pmats[:, 2, :, :, ci[2]]
            v4 = Pmats[:, 3, :, :, ci[3]]
            Bt = np.einsum('nkab,nkb->nka', Pmats[:, 4], v3 * v4)
            site = np.einsum('a,nka,nka,nka->nk', pi,
                             Pmats[:, 0, :, :, ci[0]],
                             Pmats[:, 1, :, :, ci[1]], Bt).mean(axis=1)
            ll += w * np.log(site)
        return ll

    rng = np.random.default_rng(seed)
    # short MH pilot in u-space
    x = np.full(5, 0.7)
    lx = loglik(x[None])[0]
    keep = []
    for it in range(4000):
        p = np.clip(x + 0.1 * rng.standard_normal(5), 1e-9, 1 - 1e-9)
        lp = loglik(p[None])[0]
        if np.log(rng.random()) < lp - lx:
            x, lx = p, lp
        if it % 5 == 0:
            keep.append(x.copy())
    Xp = np.array(keep[len(keep) // 4:])
    m, v = Xp.mean(0), Xp.var(0) + 1e-12
    kk = m * (1 - m) / v - 1.0
    a = 1.0 + 0.7 * (np.maximum(m * kk, 1e-2) - 1.0)
    b = 1.0 + 0.7 * (np.maximum((1 - m) * kk, 1e-2) - 1.0)
    from scipy.stats import beta as sbeta
    sob = qmc.Sobol(d=5, scramble=True, seed=seed)
    lws = []
    done = 0
    while done < n_est:
        mch = min(50000, n_est - done)
        U0 = np.clip(sob.random(mch), 1e-12, 1 - 1e-12)
        X = np.clip(sbeta.ppf(U0, a[None], b[None]), 1e-12, 1 - 1e-12)
        lq = ((a - 1) * np.log(X) + (b - 1) * np.log1p(-X)
              - betaln(a, b)).sum(axis=1)
        lws.append(loglik(X) - lq)
        done += mch
    lw = np.concatenate(lws)
    return float(logsumexp(lw) - np.log(len(lw)))


def gtr_report(case, minutes, procs, out_path=None):
    from flint import arb, ctx, fmpq
    res = gtr_rigorous(case, minutes=minutes, procs=procs)
    mid, rad = res['mid'], res['rad']
    ctx.prec = 256
    if mid - rad > 0:
        logs, _ = fmpq_interval_log_str(mid, rad)
        lo = float(arb(mid - rad).log())
    else:
        logs = 'lower endpoint <= 0: only certified upper bound available'
        lo = float('-inf')
    rel = float(arb(2 * rad / mid))
    hi = float(arb(mid + rad).log())
    print('running non-rigorous float IS cross-check...', flush=True)
    try:
        est = gtr_float_logZ(case)
    except Exception as e:
        est = None
        print('float check failed:', e)
    out = dict(
        stage=2,
        model=(f'GTR+Gamma{NCAT} (alpha={ALPHA[0]}/{ALPHA[1]}, Yang-1994 '
               'mean-category rates, certified), branch prior '
               'Exponential(rate 4/3) via u=exp(-4t/3) substitution'),
        gtr_pi=[f'{p}/{q}' for (p, q) in res['pi_pairs']],
        gtr_s=[f'{p}/{q}' for (p, q) in GTR_S],
        case=res['case'], patterns=res['patterns'],
        method=('adaptive dyadic box subdivision; per box: log-space '
                'mean-value enclosure (midpoint value x exact integral of '
                'the linear log-term via sinh, x exp(+-rho) with rho = '
                'sum_e rad(grad_e logL over box) h_e) intersected with '
                'plain interval evaluation clamped to 0<=L<=1; transition '
                'matrices exp(Q r_k t) via arb_mat.exp (certified); '
                'exact integer-shift interval assembly; strip u_e < 2^-'
                + str(B0_EXP) + ' bounded by 0 <= L <= 1'),
        leaves=res['leaves'], prec_bits=res['prec'], procs=res['procs'],
        wall_seconds=round(res['wall_s'], 1),
        Z_mid=str(arb(mid).str(20)), Z_rad=str(arb(rad).str(8)),
        rel_width=rel,
        logZ_enclosure=logs, logZ_lo=lo, logZ_hi=hi,
        logZ_float_IS_check=est,
        float_check_inside=(est is not None and lo <= est <= hi),
    )
    s = json.dumps(out, indent=1)
    print(s)
    if out_path:
        open(out_path, 'w').write(s + '\n')
    return out


# ---------------- CLI ------------------------------------------------------

def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest='cmd', required=True)
    g = sub.add_parser('jc-gate')
    g.add_argument('--case', default='trnaq_12-34')
    g.add_argument('--topo', default='12|34')
    g.add_argument('--nodes', type=int, default=None)
    g.add_argument('--prec', type=int, default=128)
    g.add_argument('--procs', type=int, default=None)
    g.add_argument('--out', default=None)
    d = sub.add_parser('jc-dev')
    d.add_argument('--case', default='trnaq_12-34')
    d.add_argument('--nodes', type=int, default=35)
    r = sub.add_parser('gtr-run')
    r.add_argument('--case', default='trnaq_12-34')
    r.add_argument('--minutes', type=float, default=45.0)
    r.add_argument('--procs', type=int, default=None)
    r.add_argument('--out', default=None)
    v = sub.add_parser('gtr-dev')
    v.add_argument('--case', default='trnaq_12-34')
    args = ap.parse_args()

    if args.cmd == 'jc-dev':
        rows = read_data_nex(f'{_cases()}/{args.case}.data.nex')
        taxa = quartet_layout(f'{_cases()}/{args.case}.tre')
        classes = fold_classes(rows, taxa)
        print('taxa order:', taxa)
        print('classes:', classes)
        z = jc_float_tensor_gl(classes, args.nodes)
        print('float tensor-GL  Z =', z, ' logZ =', math.log(z))
        # point check vs betaqmc
        newmc = os.environ.get('PHYLOEXACT_NEWMC_DIR')
        if not newmc:
            sys.exit('jc-dev point check needs betaqmc.py; set '
                     'PHYLOEXACT_NEWMC_DIR to the directory '
                     'containing it.')
        sys.path.insert(0, newmc)
        import numpy as np
        import betaqmc
        TL = betaqmc.TreeLik(f'{_cases()}/{args.case}.tre', rows)
        rng = np.random.default_rng(0)
        X = rng.random((5, 5))
        ll_ref = TL.loglik(X)
        # betaqmc DFS edge order: (leaf1, leaf2, internal, leaf3, leaf4);
        # ours: (leaf1, leaf2, leaf3, leaf4, internal)
        ll_new = np.array([math.log(jc_float_point(
            classes, [x[0], x[1], x[3], x[4], x[2]])) for x in X])
        print('point check max|dlogL| =', np.abs(ll_ref - ll_new).max())
    elif args.cmd == 'jc-gate':
        out = jc_gate(args.case, args.topo, n=args.nodes, prec=args.prec,
                      procs=args.procs)
        s = json.dumps(out, indent=1)
        print(s)
        if args.out:
            open(args.out, 'w').write(s + '\n')
    elif args.cmd == 'gtr-run':
        gtr_report(args.case, args.minutes, args.procs, args.out)
    elif args.cmd == 'gtr-dev':
        pats = gtr_patterns(args.case)
        print('patterns:', len(pats))
        rk = gamma_rates_certified()
        for i, (a, b, c, d2) in enumerate(rk):
            print(f'r_{i+1} in [{a/b:.12f}, {c/d2:.12f}]')
        est = gtr_float_logZ(args.case, n_est=200000)
        print('float IS logZ estimate:', est)


if __name__ == '__main__':
    main()
