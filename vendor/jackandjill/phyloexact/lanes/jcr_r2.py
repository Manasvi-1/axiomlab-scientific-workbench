"""JC+R R2 lane: certified enclosure of the integer-rate JC-mixture evidence.

Model (the JC+R registry entry, MODELS.md): unrooted quartet 12|34 (pendant
edges e1..e4, internal edge e5), uniform root, JC69 in the x-parameterization
P_same(x) = (1+3x)/4, P_diff(x) = (1-x)/4, branch prior x_e ~ U(0,1) iid;
r integer rate classes on the ladder rho = (1..r) — a class-j site evolves
with every spectral variable exponentiated, x_e -> x_e^j; mixture weights
(w_1..w_r) ~ Dirichlet(1,..,1) (uniform on the simplex, a proper prior).
Per-site likelihood for fold class c:

    p_c^mix(x, w) = sum_j w_j p_c^JC(x_1^j, ..., x_5^j),

and the evidence Z = int_simplex int_[0,1]^5 prod_c (p_c^mix)^{u_c} dx dDir(w).

The enclosure route (RIGOR_JCR_R2.md beside this file states the argument
step by step):

  * weights: the simplex is parameterized by stick-breaking coordinates
    v_1..v_{r-1} in [0,1]^{r-1}, under which dDir(w) = (r-1)! prod_{j<=r-2}
    (1-v_j)^{r-1-j} dv (an exact polynomial density); the integrand is a
    polynomial in every v_j.  The outer sticks v_1..v_{r-2} are integrated
    by certified Gauss-Legendre (exact for their degree); the LAST stick
    v_{r-1} is integrated EXACTLY in arb_poly arithmetic (the integrand is
    a product of powers of affine polynomials in v_{r-1}; its antiderivative
    is evaluated at 1).  At r=2 this is the whole weight integral (w = v_1
    uniform on [0,1]); at r=1 there is no weight integral.
  * branches: the integrand is a polynomial of degree <= r*N in each x_e
    separately, so the tensor-product Gauss-Legendre rule with
    n = ceil((r*N+1)/2) certified nodes per axis is an exact identity
    (classical GL exactness, degree 2n-1 >= rN, axis by axis under Fubini).
  * every node, weight and arithmetic operation is an arb ball (python-
    flint); the per-task partial sums are shipped as exact dyadic integers
    and assembled in exact fmpq, exactly as the stage-1 JC lane does.  The
    result is a certified two-sided enclosure [Z_lo, Z_hi]; the delivered
    register is labeled by measurement (R2 iff Z_lo > 0).

At r=1 the tables and the per-node arithmetic are built in the SAME order
as the pinned stage-1 JC worker (pins/phylo_r2_enclosure/enclosure.py), so
the r=1 enclosure reproduces the JC69 stage-1 enclosure (the same integral;
gate V32 checks the endpoints).

Feasibility (the router's `jcr_r2_feasible`, shared with the lane
preflight): the certified grid holds n^5 * prod_j n_j points (n_j the
outer-stick node counts); the cutoff is the stage-1 grid ceiling
JCR_R2_GRID_MAX = 76^5 (the same wall-sanity rule as forced R2 on JC,
AMBIGUITIES.md A4).  Measured walls per (N, r) are recorded in the
shipped receipt pins/jcr_r2_measure/JCR_R2_MEASURE_ladder.json (sha-pinned,
read by gate V36; MODELS.md cites it).
"""
import math
import os
import time

from . import _pool
from ..dataset import file_sha256

_HERE = os.path.dirname(os.path.abspath(__file__))
ENGINE_PATH = os.path.abspath(__file__)
RIGOR_PATH = os.path.join(_HERE, "RIGOR_JCR_R2.md")

_REQUIRES = ("python-flint is required for R2 (arb ball arithmetic)",
             "pip install python-flint")


def lane_id(mode):
    return {"path": ENGINE_PATH, "sha256": file_sha256(ENGINE_PATH),
            "lane": "phyloexact/lanes/jcr_r2.py", "mode": mode,
            "stage": ("stage-1 tensor-GL over the branch cube x exact "
                      "weight integral (certified)")}


def rigor_doc():
    return {"path": RIGOR_PATH, "sha256": file_sha256(RIGOR_PATH)}


# ---------------- grid geometry (pure integer arithmetic) ----------------

def gl_nodes_needed(degree):
    """Smallest n with 2n-1 >= degree (GL exactness), n >= 1."""
    return max(1, (int(degree) + 2) // 2)


def grid_shape(N, r):
    """(n_branch, [n_v1, .., n_v(r-2)]) -- the certified node counts.
    Branch axes: degree r*N -> n = ceil((rN+1)/2).  Outer stick v_j
    (j = 1..r-2): degree N + (r-1-j) (the integrand's degree N times the
    Jacobian factor (1-v_j)^{r-1-j}).  The last stick v_{r-1} is integrated
    exactly (arb_poly), so it carries no node count."""
    N, r = int(N), int(r)
    n = gl_nodes_needed(r * N)
    outer = [gl_nodes_needed(N + (r - 1 - j)) for j in range(1, r - 1)]
    return n, outer


def grid_points(N, r):
    n, outer = grid_shape(N, r)
    g = n ** 5
    for m in outer:
        g *= m
    return g


# ---------------- worker-side tables (per process) ----------------

_W = {}


def _w_init(classes, R, n, prec, outer_nodes):
    """Per-process arb tables.  For rho = 1..R: certified GL nodes on [0,1]
    raised to rho, same/diff per node, the (i3,i4) leaf-pair tables per
    class; wt34; the outer-stick GL nodes/weights.  At R = 1 the tables are
    built in the stage-1 worker's operation order (scalar lists); at R >= 2
    the leaf-pair tables are 4 x n^2 arb matrices with the 1/4 root factor
    folded in, so each site value over the (i3,i4) grid is one certified
    arb_mat product."""
    from flint import arb, arb_mat, ctx
    ctx.prec = prec
    half = arb(1) / 2
    quarter = arb(1) / 4
    nodes, wts = [], []
    for k in range(n):
        x, w = arb.legendre_p_root(n, k, weight=True)
        nodes.append((x + 1) * half)
        wts.append(w * half)
    same, diff, D = {}, {}, {}
    for rho in range(1, R + 1):
        tr = nodes if rho == 1 else [t ** rho for t in nodes]
        same[rho] = [(1 + 3 * t) / 4 for t in tr]
        diff[rho] = [(1 - t) / 4 for t in tr]

        def leafmsg(sym, i, s=same[rho], d=diff[rho]):
            return [s[i] if a == sym else d[i] for a in range(4)]

        Dr = []
        for (c, wgt) in classes:
            tab = []
            for i3 in range(n):
                m3 = leafmsg(c[2], i3)
                for i4 in range(n):
                    m4 = leafmsg(c[3], i4)
                    tab.append([m3[b] * m4[b] for b in range(4)])
            if R == 1:
                Dr.append(tab)
            else:
                # 4 x n^2 matrix, entry [b, j] = m3_b(i3) m4_b(i4) / 4
                Dr.append(arb_mat(4, n * n, [tab[j][b] * quarter
                                             for b in range(4)
                                             for j in range(n * n)]))
        D[rho] = Dr
    wt34 = [wts[i3] * wts[i4] for i3 in range(n) for i4 in range(n)]
    # outer sticks v_1..v_{R-2}: certified GL nodes/weights on [0,1] and the
    # Jacobian factor (1-v_j)^{R-1-j} folded into the weight
    sticks = []
    for j, m in enumerate(outer_nodes, start=1):
        nd, wt = [], []
        for k in range(m):
            x, w = arb.legendre_p_root(m, k, weight=True)
            v = (x + 1) * half
            nd.append(v)
            wt.append(w * half * (1 - v) ** (R - 1 - j))
        sticks.append((nd, wt))
    _W.update(classes=classes, R=R, n=n, nodes=nodes, wts=wts, same=same,
              diff=diff, D=D, wt34=wt34, sticks=sticks, arb=arb,
              arb_mat=arb_mat, fact=math.factorial(R - 1))


def _outer_grid(sticks):
    """All combinations of outer-stick nodes: [(weight_ball, [w_1..w_{R-2}]
    prefactors, remaining stick product P)] -- w_j = v_j prod_{i<j}(1-v_i),
    P = prod_j (1-v_j)."""
    from itertools import product
    if not sticks:
        return None
    out = []
    for combo in product(*[range(len(nd)) for nd, _ in sticks]):
        wgt = None
        ws = []
        P = None
        for (nd, wt), k in zip(sticks, combo):
            v = nd[k]
            wgt = wt[k] if wgt is None else wgt * wt[k]
            ws.append(v if P is None else P * v)
            P = (1 - v) if P is None else P * (1 - v)
        out.append((wgt, ws, P))
    return out


def _w_pair(args):
    """Partial sum over (i5, i3, i4) [and the weight simplex] for one
    (i1, i2), times its weights.  Returns the ball losslessly as dyadic
    integers (mid_man, mid_exp, rad_man, rad_exp)."""
    from flint import arb_poly
    i1, i2 = args
    arb, arb_mat = _W["arb"], _W["arb_mat"]
    n, R = _W["n"], _W["R"]
    classes, same, diff = _W["classes"], _W["same"], _W["diff"]
    D, wt34, wts = _W["D"], _W["wt34"], _W["wts"]
    quarter = arb(1) / 4
    one = arb(1)
    K = len(classes)
    rhos = range(1, R + 1)
    outer = _outer_grid(_W["sticks"])
    fact = _W["fact"]
    # per-class, per-rho U_a and S at (i1, i2)
    Us = {rho: [] for rho in rhos}
    Ss = {rho: [] for rho in rhos}
    for rho in rhos:
        s_, d_ = same[rho], diff[rho]
        for (c, wgt) in classes:
            m1 = [s_[i1] if a == c[0] else d_[i1] for a in range(4)]
            m2 = [s_[i2] if a == c[1] else d_[i2] for a in range(4)]
            U = [m1[a] * m2[a] for a in range(4)]
            Us[rho].append(U)
            Ss[rho].append(U[0] + U[1] + U[2] + U[3])
    total = arb(0)
    npair = n * n
    for i5 in range(n):
        Wt = {}
        for rho in rhos:
            d5, sd5 = diff[rho][i5], same[rho][i5] - diff[rho][i5]
            Wt[rho] = [[d5 * Ss[rho][k] + sd5 * Us[rho][k][b]
                        for b in range(4)] for k in range(K)]
        inner = arb(0)
        if R == 1:
            # the stage-1 worker's operation order, term for term
            W1, D1 = Wt[1], D[1]
            for j in range(npair):
                term = None
                for k in range(K):
                    Dk = D1[k][j]
                    Wk = W1[k]
                    s = (Wk[0] * Dk[0] + Wk[1] * Dk[1]
                         + Wk[2] * Dk[2] + Wk[3] * Dk[3]) * quarter
                    p = s ** classes[k][1]
                    term = p if term is None else term * p
                inner += wt34[j] * term
            total += wts[i5] * inner
            continue
        # site values p_c^JC(x^rho) over the whole (i3,i4) grid: one
        # certified arb_mat product per (rho, class) -- sum_b W_b D_b / 4
        PV = [list(zip(*[(arb_mat(1, 4, Wt[rho][k]) * D[rho][k]).entries()
                         for k in range(K)])) for rho in rhos]
        # PV[rho-1][j] = (p_1(x^rho), .., p_K(x^rho)) at grid point j
        us = [wgt for (_, wgt) in classes]
        for j in range(npair):
            pv = [P[j] for P in PV]
            if R == 2:
                # w = v_1 ~ U(0,1): site_c(w) = b_c + (a_c - b_c) w with
                # a_c = p_c(x), b_c = p_c(x^2); exact integral over [0,1]
                F = None
                for a, b, u in zip(pv[0], pv[1], us):
                    f = arb_poly([b, a - b])
                    if u != 1:
                        f = f ** u
                    F = f if F is None else F * f
                val = F.integral()(one)
            else:
                # outer sticks by GL; the last stick v exactly:
                # site_c(v) = A_c + B_c v, A_c = sum_{j<=R-2} w_j p_c^(j)
                # + P p_c^(R), B_c = P (p_c^(R-1) - p_c^(R))
                val = arb(0)
                for (wgt, ws, P) in outer:
                    F = None
                    for k in range(K):
                        A = P * pv[R - 1][k]
                        for jj, wj in enumerate(ws):
                            A += wj * pv[jj][k]
                        B = P * (pv[R - 2][k] - pv[R - 1][k])
                        f = arb_poly([A, B]) ** classes[k][1]
                        F = f if F is None else F * f
                    val += wgt * F.integral()(one)
                val *= fact
            inner += wt34[j] * val
        total += wts[i5] * inner
    total = total * wts[i1] * wts[i2]
    mm, me = total.mid().man_exp()
    rm, re = total.rad().man_exp()
    return (int(mm), int(me), int(rm), int(re))


# ---------------- driver ----------------

def jcr_enclosure(classes, n_rates, prec=128, procs=None, preflight=True):
    """Certified two-sided enclosure of the JC+R evidence for JC fold
    classes [(int-tuple pattern, weight)] with r = n_rates integer rate
    classes.  Node counts are NEVER reduced (they make the quadrature an
    identity).  Returns dict with exact fmpq mid/rad."""
    try:
        from flint import fmpq
    except ImportError:
        from ..registers import RegisterUnavailable
        raise RegisterUnavailable(*_REQUIRES)
    R = int(n_rates)
    if R < 1:
        raise ValueError(f"r must be a positive integer (got {R})")
    classes = tuple(sorted((tuple(int(v) for v in c), int(w))
                           for c, w in classes if int(w)))
    N = sum(w for _, w in classes)
    if N == 0:
        raise ValueError("empty count vector")
    if preflight:
        from ..router import jcr_r2_feasible
        from ..registers import RegisterUnavailable
        ok, why = jcr_r2_feasible(N, R)
        if not ok:
            raise RegisterUnavailable(
                f"JC+R enclosure lane walled: {why}",
                "truncate the window or lower the rate-class count")
    n, outer = grid_shape(N, R)
    assert 2 * n - 1 >= R * N, "GL node count must keep the quadrature exact"
    procs = procs or min(os.cpu_count() or 4, 96)
    t0 = time.time()
    parts = _pool.jcr_r2_pairs(classes, R, n, prec, tuple(outer), procs)
    two = fmpq(2)
    mid = fmpq(0)
    rad = fmpq(0)
    for (mm, me, rm, re) in parts:
        mid += fmpq(mm) * two ** me
        rad += fmpq(rm) * two ** re
    return dict(n_sites=N, n_rates=R, gl_nodes=n, outer_stick_nodes=outer,
                grid_points=grid_points(N, R), prec_bits=prec, procs=procs,
                classes=len(classes), wall_s=time.time() - t0,
                mid=mid, rad=rad)
