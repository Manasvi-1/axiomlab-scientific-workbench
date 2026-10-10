#!/usr/bin/env python
"""ml_rank.py -- Avenue 3 prototype: certified MAXIMUM-LIKELIHOOD ranking of the
15 rooted five-lineage topologies (register change vs. the marginal-likelihood
engine: profile likelihood instead of integral under the U(0,1)^7 edge prior).

Verdict semantics
-----------------
  M_T = sup_{x in [0,1]^7} l_T(x),   l_T(x) = sum_c n_c ln P_c^T(x),
  P_c^T(x) = p_c(x)/2^16 multilinear with exact integer coefficients
  (same qe_model tables as the marginal engine; model/prior conventions of
  ENGINE.md sections 1-2 unchanged, the PRIOR simply plays no role).

  CERTIFIED winner T* iff  lb(M_T*) > ub(M_T)  for every rival T, where
    lb(M_T*): exact-integer evaluation of every class polynomial at a dyadic
              point (the scipy argmax snapped to the 2^-30 grid), with
              directed-rounded logs;
    ub(M_T):  branch-and-bound over dyadic boxes; a box is pruned when its
              certified upper bound falls below lb(M_T*).  A rival is EXCLUDED
              when every box is pruned; sup over pruned bounds is a certified
              upper bound on M_T.

Certified per-box upper bounds (all are theorems; float error handled below)
  A  sup_box l <= sum_c n_c ln(max over 2^7 vertices of P_c)
     (per-class vertex max: P_c multilinear => vertex extremum; decorrelated).
  B  l(x) <= l(m) + U_m(x),  U_m(x) = sum_c n_c (P_c(x)/P_c(m) - 1)
     (ln t <= t-1).  U_m is MULTILINEAR => its box max is at a vertex, with the
     cross-class signed sum formed before maximizing (correlation retained).
     m = box midpoint.
  C  same inequality anchored at a FIXED point xhat (the rival's own numeric
     argmax, evaluated exactly): l(x) <= ub(l(xhat)) + sum_c (n_c/P_c(xhat)) P_c(x) - L.
     Near the rival's summit the gradient term vanishes, so ub ~ M_T + O(L r^2):
     sharp exactly where exclusion is hardest.
  Per box: ub = min(A, B, C).

Float / rounding register (WEAKER than the marginal engine's pure-integer
dyadics -- stated honestly): certified quantities here are IEEE-754 doubles
with explicit outward error padding.  Every dot product of length <= 135 with
monomials in [0,1] carries |err| <= K_EPS * sum|coeff|/2^16 with
K_EPS = 1e-13 (~6x the standard gamma_n = n*u bound at n=142, u=2^-53); logs
carry 4-ulp multiplicative padding plus a flat 1e-8 additive pad per sum;
ln 2 enters only through hard rational two-sided constants.  The certified
claim is thus "exact modulo the IEEE-754 round-to-nearest model".  A
production port would either keep this register (standard in validated
numerics) or re-verify surviving margins in the engine's integer dyadics.

Exact ties / near-ties: if a rival's own certified lb comes within DELTA_TIE
of the leader's lb (e.g. both maxima on a shared contracted-tree boundary),
no exclusion is attempted -- honest abstention, the rival survives.

Compiled hot loop: the branch-and-bound stage (box_ub/
reduce_box/exclude_rival) has a C transcription in fastbnb.c, auto-used when
fastbnb.so is present (build_fastbnb.sh; --no-fast forces the numpy path).
Same certified register, same padding constants; the exact-integer
certificate layer (snap/cert_point/make_anchor) and the numeric stage stay in
this file and are shared by both modes, so thresholds are bit-identical.
Exactness arguments + verification receipts: PORT.md, port_verification/.
Measured: bnb-stage ~27-34x, blended ~13x in-process (25x vs the banked
gate100 blended walls); verdicts/surviving sets/eval counts identical on
30 fuzz + 20 gate100 loci; rival sup_ub deltas <= 2e-12.

CLI:  ml_rank.py --fasta F [--cap N] [--starts K] [--json OUT] [--selfcheck]
                 [--fast | --no-fast]
"""

import argparse
import heapq
import json
import math
import os
import sys
import time

ENGINE_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ENGINE_DIR)

import numpy as np
from scipy.optimize import minimize

import qe_model as qm
from qe_trees import TOPOLOGIES, TAXA

qm.build_tables()

NV = 7
NP = 128
SCALE = float(1 << qm.SCALE_BITS)          # 2^16
K_EPS = 1e-13         # padded dot-product error coefficient (see module docstring)
LOG_PAD = 1e-8        # flat additive pad per log-sum (covers libm log slack * L)
BGRID = 30            # exact anchor points live on the 2^-BGRID dyadic grid
EEXP = qm.SCALE_BITS + NV * BGRID          # exact class value = int / 2^EEXP
DELTA_TIE = 1e-6      # nats; gaps below this are declared unresolvable (abstain)
MIN_GAP = 0.005       # nats; rivals closer than this are NEAR_TIE without an
                      # exclusion attempt.  Kept tiny on purpose: measured on
                      # uce-4847, a 0.0494-nat separation was certified in
                      # 2,927 box evals (flat surfaces make the bounds near
                      # exact), so exclusion difficulty is NOT a simple
                      # function of the gap; the two-round budget scheme in
                      # adjudicate() is the cost control, not this threshold.
LN2_LO = 0.6931471805599452                # < ln 2 < LN2_HI (2-sided rational-checked)
LN2_HI = 0.6931471805599454

# masks/derivative index tables
_MASKS = np.arange(NP)
_DVAR_SRC = [np.where(_MASKS >> i & 1, _MASKS ^ (1 << i), 0) for i in range(NV)]
_DVAR_HAS = [(_MASKS >> i & 1).astype(bool) for i in range(NV)]


# ---------------------------------------------------------------------------
# compiled hot loop (fastbnb.so): C transcription of box_ub/exclude_rival.
# Same formulas, same padding constants, same certified register (PORT.md);
# built with -ffp-contract=off so every C double op is one IEEE-754 rounding.
# Default ON when the library is present; --no-fast forces the numpy path.
# ---------------------------------------------------------------------------

import ctypes

_FASTLIB = None
_FASTLIB_SKIP = None   # named reason when the compiled path is refused
_ATTAIN_CB = ctypes.CFUNCTYPE(ctypes.c_double, ctypes.POINTER(ctypes.c_double))


def _vendored_so_isa_ok():
    """Named architecture check for the VENDORED fastbnb.so, which is
    built -march=x86-64-v3 (AVX2): on an older x86-64 CPU the library
    LOADS fine (valid ELF) and the first call dies with SIGILL, so it
    must be refused BY NAME up front, never loaded and crashed into.
    Only the vendored artifact is checked -- a library named by
    $PHYLOEXACT_FASTBNB_SO was built for this machine and skips this.
    Returns (ok, reason)."""
    import platform
    if platform.machine().lower() not in ("x86_64", "amd64"):
        return True, None       # foreign-arch load fails cleanly (OSError)
    try:
        with open("/proc/cpuinfo") as fh:
            for line in fh:
                if line.startswith("flags"):
                    if " avx2" in line:
                        return True, None
                    return False, (
                        "fastbnb.so refused by name: the vendored library "
                        "is compiled -march=x86-64-v3 (AVX2) and this CPU "
                        "reports no avx2 flag, so calling into it would "
                        "die with SIGILL.  The prototype (numpy) path "
                        "runs instead -- same verdicts, slower.  For the "
                        "compiled path on this machine: rebuild with "
                        "build_fastbnb.sh (its flags are load-bearing, "
                        "see PORT.md) to a path OUTSIDE the vendored "
                        "tree, point $PHYLOEXACT_FASTBNB_SO at the "
                        "result, and re-run validate (gate V23 "
                        "re-adjudicates the loaded library against the "
                        "pinned fixture banks).")
            return True, None   # no flags line: the load-time guard stands
    except OSError:
        return True, None       # cannot probe (no /proc): load-time guard


def _load_fastlib():
    global _FASTLIB, _FASTLIB_SKIP
    if _FASTLIB is not None:
        return _FASTLIB
    import warnings
    override = os.environ.get("PHYLOEXACT_FASTBNB_SO")
    if override:
        path = override
    else:
        path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                            "fastbnb.so")
        isa_ok, reason = _vendored_so_isa_ok()
        if not isa_ok:
            _FASTLIB_SKIP = reason
            warnings.warn(reason, RuntimeWarning)
            _FASTLIB = False
            return False
    try:
        lib = ctypes.CDLL(path)
    except OSError as e:
        if override:
            # an explicit override that does not load is named, never
            # silently degraded to the prototype path
            _FASTLIB_SKIP = (f"$PHYLOEXACT_FASTBNB_SO is set but did not "
                             f"load ({path}): {e}; the prototype (numpy) "
                             f"path runs instead")
            warnings.warn(_FASTLIB_SKIP, RuntimeWarning)
        _FASTLIB = False
        return False
    dp = ctypes.POINTER(ctypes.c_double)
    lib.exclude_rival_c.restype = ctypes.c_int
    lib.exclude_rival_c.argtypes = [
        ctypes.c_int, dp, dp, dp, ctypes.c_double,
        ctypes.c_int, dp, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_long, _ATTAIN_CB, dp]
    lib.eval_box_c.restype = ctypes.c_int
    lib.eval_box_c.argtypes = [
        ctypes.c_int, dp, dp, dp, ctypes.c_double,
        ctypes.c_int, dp, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_int, ctypes.c_double, dp, dp, dp]
    _FASTLIB = lib
    return lib


def fast_available():
    return bool(_load_fastlib())


def _dptr(a):
    return a.ctypes.data_as(ctypes.POINTER(ctypes.c_double))


# ---------------------------------------------------------------------------
# directed logs of big positive integers
# ---------------------------------------------------------------------------

def ln_lo_int(n):
    s = n.bit_length() - 53
    if s <= 0:
        v = math.log(n)
        return v * (1.0 - 4e-16) - 4e-16
    v = math.log(n >> s)                    # floor => underestimates n
    return v * (1.0 - 4e-16) - 4e-16 + s * LN2_LO


def ln_hi_int(n):
    s = n.bit_length() - 53
    if s <= 0:
        v = math.log(n)
        return v * (1.0 + 4e-16) + 4e-16
    v = math.log((n >> s) + 1)              # ceil => overestimates n
    return v * (1.0 + 4e-16) + 4e-16 + s * LN2_HI


# ---------------------------------------------------------------------------
# per-(locus, topology) data
# ---------------------------------------------------------------------------

class TopoData:
    __slots__ = ("topo", "Cf", "CfT", "n", "nint", "denses", "errv", "Lsum")

    def __init__(self, topo, keys, counts):
        self.topo = topo
        self.denses = [qm.get_dense(topo, k) for k in keys]
        C = np.array(self.denses, dtype=np.float64) / SCALE      # (ncls,128)
        # exactness of the float table: all |coeff| must fit in 53 bits
        assert max(abs(c) for d in self.denses for c in d) < (1 << 53)
        self.Cf = C
        self.CfT = np.ascontiguousarray(C.T)                     # (128,ncls)
        self.nint = list(counts)
        self.n = np.array(counts, dtype=np.float64)
        self.Lsum = float(self.n.sum())
        self.errv = K_EPS * np.abs(C).sum(axis=1)                # per-class abs err


def monomials(x):
    m = np.ones(1)
    for i in range(NV):
        m = np.concatenate([m, m * x[i]])
    return m                                                     # index == mask


def vertex_monomials(lo, hi):
    """(128 vertices, 128 masks); vertex bit i set <=> x_i = hi_i."""
    M = np.ones((1, 1))
    for i in range(NV):
        top = np.concatenate([M, M], axis=0)                     # masks w/o i
        bot = np.concatenate([M * lo[i], M * hi[i]], axis=0)     # masks with i
        M = np.concatenate([top, bot], axis=1)
    return M


# ---------------------------------------------------------------------------
# numeric (heuristic) stage: multi-start L-BFGS-B
# ---------------------------------------------------------------------------

def loglike_grad(x, td):
    mono = monomials(x)
    P = np.maximum(td.Cf @ mono, 1e-300)
    ll = float(td.n @ np.log(P))
    w = td.n / P
    g = np.empty(NV)
    for i in range(NV):
        dmono = np.where(_DVAR_HAS[i], mono[_DVAR_SRC[i]], 0.0)
        g[i] = float(w @ (td.Cf @ dmono))
    return ll, g


def numeric_ml(td, nstarts, rng):
    starts = [np.full(NV, 0.7), np.full(NV, 0.9)]
    while len(starts) < nstarts:
        starts.append(rng.uniform(0.25, 0.995, NV))
    best = (-np.inf, None)
    for x0 in starts:
        res = minimize(lambda x: tuple(-v for v in loglike_grad(x, td)),
                       x0, jac=True, method="L-BFGS-B",
                       bounds=[(0.0, 1.0)] * NV,
                       options={"maxiter": 150, "ftol": 1e-13, "gtol": 1e-9})
        if -res.fun > best[0]:
            best = (-res.fun, res.x.copy())
    return best                                                  # (lnum, xstar)


# ---------------------------------------------------------------------------
# exact-integer point evaluation (certified lb/ub of l at a dyadic point)
# ---------------------------------------------------------------------------

def snap(x):
    return [min(max(int(round(v * (1 << BGRID))), 0), (1 << BGRID) - 1) for v in x]


def exact_class_ints(td, a):
    monos = [0] * NP
    for mask in range(NP):
        v = 1
        k = 0
        for i in range(NV):
            if mask >> i & 1:
                v *= a[i]
                k += 1
        monos[mask] = v << (BGRID * (NV - k))
    out = []
    for dense in td.denses:
        s = 0
        for mask in range(NP):
            c = dense[mask]
            if c:
                s += c * monos[mask]
        out.append(s)
    return out                                # P_c = out[c] / 2^EEXP  (exact)


def cert_point(td, a):
    """Certified [lo, hi] of l_T at dyadic point a/2^BGRID, plus exact ints."""
    ps = exact_class_ints(td, a)
    lo = 0.0
    hi = 0.0
    for p, n in zip(ps, td.nint):
        if p <= 0:
            return -np.inf, -np.inf, ps       # boundary zero: useless point
        lo += n * (ln_lo_int(p) - EEXP * LN2_HI)
        hi += n * (ln_hi_int(p) - EEXP * LN2_LO)
    return lo - 1e-9, hi + 1e-9, ps


def make_anchor(td, ps, l_ub):
    """Summit anchor (form C): w_hi >= n_c / P_c(xhat), certified upper weights."""
    w = np.empty(len(ps))
    for i, (p, n) in enumerate(zip(ps, td.nint)):
        plo = float(p) * (1.0 - 6e-16) * math.pow(2.0, -EEXP)   # <= exact value
        w[i] = n / plo
    return {"w": w, "l_ub": l_ub, "werr": float(w @ td.errv), "L": td.Lsum}


# ---------------------------------------------------------------------------
# certified per-box upper bound
# ---------------------------------------------------------------------------

def reduce_box(td, lo, hi, V):
    """Certified monotonicity face-reduction.  Clamp variables on which
    dl/dx_i is certifiedly sign-definite over the box (the sup then lives on
    that face; simultaneous clamps compose, since each monotonicity holds for
    all values of the other variables in the box).  Interval bounds: P_c is
    multilinear => range over box from the 128 vertices; dP_c/dx_i is
    multilinear in the other variables => range from the 64 vertex pair
    differences (equal to w_i * dP_c, and w_i > 0 does not affect sign).
    Returns True if any variable was clamped (lo/hi modified in place)."""
    ncls = V.shape[1]
    errv = td.errv
    Pmax = np.maximum(V.max(axis=0) + errv, 1e-300)
    Pmin = V.min(axis=0) - errv
    pos = Pmin > 0
    Pmin_safe = np.where(pos, Pmin, 1.0)
    Vt = V.reshape((2,) * NV + (ncls,))
    changed = False
    for i in range(NV):
        if hi[i] - lo[i] <= 1e-12:
            continue
        D = np.diff(Vt, axis=NV - 1 - i).reshape(-1, ncls)       # 64 x ncls
        derr = 2.02 * errv
        Bmin = D.min(axis=0) - derr
        Bmax = D.max(axis=0) + derr
        inf_r = np.where(Bmin >= 0, Bmin / Pmax,
                         np.where(pos, Bmin / Pmin_safe, -np.inf))
        if float(td.n @ inf_r) > 0.0:                    # certifiedly increasing
            lo[i] = hi[i]
            changed = True
            continue
        sup_r = np.where(Bmax <= 0, Bmax / Pmax,
                         np.where(pos, Bmax / Pmin_safe, np.inf))
        if float(td.n @ sup_r) < 0.0:                    # certifiedly decreasing
            hi[i] = lo[i]
            changed = True
    return changed


def _ival_mul(alo, ahi, blo, bhi):
    p1, p2, p3, p4 = alo * blo, alo * bhi, ahi * blo, ahi * bhi
    return (np.minimum(np.minimum(p1, p2), np.minimum(p3, p4)),
            np.maximum(np.maximum(p1, p2), np.maximum(p3, p4)))


def quad_certificate(td, lo, hi, V, Pm, lm_ub, dPm):
    """Form D: quadratic exclusion certificate.  If the interval Hessian of
    l over the box is certifiedly negative definite (Gershgorin) on the free
    variables, then along the segment m->x Taylor gives
        l(x) <= l(m) + g(m).y + 1/2 y'H(xi)y <= lm_ub + max_t<=r2 (|g| t - c t^2 / 2)
    with c = -lambda_max_ub > 0, r2 = euclidean half-diagonal.  This prunes an
    entire concave summit basin with ONE box, removing the r ~ sqrt(gap/L)
    subdivision tax.  Pieces: P, dP/dx_i, d2P/dx_i dx_j are all multilinear,
    so their box ranges come from vertex (pair/quad) differences of V.
    Returns an upper bound or +inf if the certificate does not apply."""
    ncls = V.shape[1]
    errv = td.errv
    Pmin = V.min(axis=0) - errv
    if not np.all(Pmin > 0):
        return np.inf
    Pmax = V.max(axis=0) + errv
    w = hi - lo
    free = [i for i in range(NV) if w[i] > 1e-12]
    d = len(free)
    if d == 0:
        return lm_ub
    Vt = V.reshape((2,) * NV + (ncls,))
    iPlo, iPhi = 1.0 / Pmax, 1.0 / Pmin                  # 1/P interval
    # dP/dx_i ranges (pair differences / w_i), padded
    Glo = {}
    Ghi = {}
    for i in free:
        D = np.diff(Vt, axis=NV - 1 - i).reshape(-1, ncls)
        Glo[i] = (D.min(axis=0) - 2.02 * errv) / w[i]
        Ghi[i] = (D.max(axis=0) + 2.02 * errv) / w[i]
    # Hessian interval rows: H_ij = sum_c n_c ( [d2P]/[P] - [dPi][dPj]/[P]^2 )
    iP2lo, iP2hi = iPlo * iPlo, iPhi * iPhi
    Hlo = np.zeros((d, d))
    Hhi = np.zeros((d, d))
    for a in range(d):
        i = free[a]
        # diagonal: d2P/dxi2 = 0 (multilinear)
        sq_lo = np.where(Glo[i] * Ghi[i] > 0,
                         np.minimum(Glo[i] ** 2, Ghi[i] ** 2), 0.0)
        sq_hi = np.maximum(Glo[i] ** 2, Ghi[i] ** 2)
        Hlo[a, a] = -float(td.n @ (sq_hi * iP2hi)) * (1 + 1e-9)
        Hhi[a, a] = -float(td.n @ (sq_lo * iP2lo)) * (1 - 1e-9)
        for b in range(a + 1, d):
            j = free[b]
            DD = np.diff(np.diff(Vt, axis=NV - 1 - i), axis=NV - 1 - j)
            DD = DD.reshape(-1, ncls)
            Slo = (DD.min(axis=0) - 4.04 * errv) / (w[i] * w[j])
            Shi = (DD.max(axis=0) + 4.04 * errv) / (w[i] * w[j])
            t1lo, t1hi = _ival_mul(Slo, Shi, iPlo, iPhi)
            glo, ghi = _ival_mul(Glo[i], Ghi[i], Glo[j], Ghi[j])
            t2lo, t2hi = _ival_mul(glo, ghi, iP2lo, iP2hi)
            elo = float(td.n @ (t1lo - t2hi))
            ehi = float(td.n @ (t1hi - t2lo))
            pad = 1e-9 * (abs(elo) + abs(ehi)) + 1e-12
            Hlo[a, b] = Hlo[b, a] = elo - pad
            Hhi[a, b] = Hhi[b, a] = ehi + pad
    absH = np.maximum(np.abs(Hlo), np.abs(Hhi))
    gersh = max(Hhi[a, a] + absH[a].sum() - absH[a, a] for a in range(d))
    if gersh >= -1e-6:
        return np.inf                                    # not certifiedly concave
    c = -gersh
    # certified |g(m)| on free vars (midpoint gradient, padded float)
    g2 = 0.0
    for a, i in enumerate(free):
        gi = float(td.n @ (dPm[i] / Pm))
        gerr = 1.01 * float(td.n @ (errv / Pm + np.abs(dPm[i]) * errv / Pm ** 2))
        gi = abs(gi) * (1 + 1e-12) + gerr + 1e-12
        g2 += gi * gi
    gn = math.sqrt(g2) * (1 + 1e-12)
    r2 = math.sqrt(sum((0.5 * w[i]) ** 2 for i in free)) * (1 + 1e-12)
    t = min(gn / c, r2)
    return lm_ub + gn * t - 0.5 * c * t * t + LOG_PAD


def box_ub(td, lo, hi, anchor, theta=None):
    """Returns (ub, split_scores(7,), l_mid_float).  lo/hi may be clamped in
    place by face-reduction (sound: sup_box l is preserved).  If theta is
    given, late (more expensive) forms and scores are skipped once ub < theta."""
    M = vertex_monomials(lo, hi)
    V = M @ td.CfT                                       # (128, ncls)
    for _ in range(3):                                   # face-reduction passes
        if not reduce_box(td, lo, hi, V):
            break
        M = vertex_monomials(lo, hi)
        V = M @ td.CfT
    errv = td.errv
    l_mid = -np.inf

    # form C (summit anchor) -- cheapest, one matvec; try it first
    ub = np.inf
    if anchor is not None:
        uC = V @ anchor["w"]                                     # (128,)
        smax = float(uC.max())
        errS = K_EPS * float(np.abs(uC).max()) + anchor["werr"]
        ub = anchor["l_ub"] + smax + errS - anchor["L"] + LOG_PAD
        if theta is not None and ub < theta:
            return ub, np.zeros(NV), l_mid

    # form B (midpoint anchor) with ITERATED TANGENT reweighting:
    #   ln r <= ln r0_c + r/r0_c - 1  for ANY fixed r0_c > 0  (tangent of ln),
    # so l(x) <= l(m) + sum_c n_c [ln r0_c - 1] + sum_c (n_c/(P_c(m) r0_c)) P_c(x),
    # and the last sum is multilinear with positive weights => vertex max.
    # Round 0 is r0 = 1 (the engine's 3.4a bound); each later round re-tangents
    # at the ratios of the current argmax vertex, making the surrogate EXACT
    # there -- the bound then approaches max(vertex values of l), which prunes
    # far "shell" boxes in one evaluation instead of many splits.
    m = 0.5 * (lo + hi)
    mono = monomials(m)
    Pm = td.Cf @ mono
    l_mid = float(td.n @ np.log(np.maximum(Pm, 1e-300)))
    Pm_ok = bool(np.all(Pm > 1e3 * errv))
    if Pm_ok:
        Pm_lo = Pm - errv
        lm_ub = float(td.n @ np.log(Pm + errv)) + LOG_PAD
        rmax_c = (V.max(axis=0) + errv) / Pm_lo
        rmin_c = np.maximum((V.min(axis=0) - errv) / (Pm + errv), 1e-15)
        r0 = np.ones(V.shape[1])
        for _ in range(3):
            q = td.n / (Pm_lo * r0)
            u = V @ q
            uerr = float(q @ errv) * 1.01 + K_EPS * float(np.abs(u).max())
            vstar = int(u.argmax())
            const = float(td.n @ np.log(r0))
            ub = min(ub, lm_ub + const + float(u[vstar]) + uerr - td.Lsum + LOG_PAD)
            if theta is not None and ub < theta:
                return ub, np.zeros(NV), l_mid
            r0 = np.clip(V[vstar, :] / Pm, rmin_c, rmax_c)
            r0 = np.maximum(r0, 1e-12)

    # form A (per-class vertex max, decorrelated -- helps near x=1 corners)
    Pmax = V.max(axis=0) + errv
    ubA = float(td.n @ np.log(np.maximum(Pmax, 1e-300))) + LOG_PAD
    ub = min(ub, ubA)

    # form D (quadratic exclusion certificate) is implemented above but NOT in
    # the hot path: measured on the real loci, its interval-Hessian radii
    # (driven by 1/P^2 ranges near the x=1 faces where the summits live)
    # explode before the box is small enough for the certificate to beat the
    # tangent forms, so it never fires first.  Kept for the record; see MATH.md.

    if theta is not None and ub < theta:
        return ub, np.zeros(NV), l_mid                   # pruned: scores unused

    # Split scores (heuristic only): per-variable cross-class decorrelation.
    # For each class, how much its own vertex max loses when bit i flips,
    # n-weighted:  sum_c n_c [ln maxP_c - ln P_c(vmax_c ^ bit_i)]_+ .
    # This measures how far the per-class maxima DISAGREE along variable i --
    # exactly the looseness that splitting variable i repairs (validated
    # against true child-ub drops; see MATH.md).
    scores = np.zeros(NV)
    idx = V.argmax(axis=0)                                       # per class
    ar = np.arange(V.shape[1])
    lnPmax = np.log(np.maximum(V[idx, ar] + errv, 1e-300))
    for i in range(NV):
        Vf = V[idx ^ (1 << i), ar]
        d = lnPmax - np.log(np.maximum(Vf + errv, 1e-300))
        scores[i] = float(td.n @ np.maximum(d, 0.0))
    # curvature term (near-summit tax ~ 1/2 |H_ii| r_i^2, diag Hessian of a
    # multilinear-based log-likelihood = -sum_c n_c (dP_i/P)^2 at midpoint)
    if Pm_ok:
        for i in range(NV):
            ri = 0.5 * (hi[i] - lo[i])
            if ri > 1e-12:
                dmono = np.where(_DVAR_HAS[i], mono[_DVAR_SRC[i]], 0.0)
                gi = (td.Cf @ dmono) / Pm
                scores[i] += 0.5 * float(td.n @ gi ** 2) * ri * ri
    return ub, scores, l_mid


# ---------------------------------------------------------------------------
# branch-and-bound exclusion of one rival at threshold theta
# ---------------------------------------------------------------------------

def exclude_rival(td, theta, anchor, cap):
    """Prove sup l_T < theta.  Returns dict(status, evals, sup_ub, ...).
    status: EXCLUDED | ATTAINS | BUDGET."""
    lo0 = np.zeros(NV)
    hi0 = np.ones(NV)
    ub, sc, _ = box_ub(td, lo0, hi0, anchor, theta)
    evals = 1
    if ub < theta:
        return {"status": "EXCLUDED", "evals": evals, "sup_ub": ub}
    heap = [(-ub, 0, lo0, hi0, sc)]
    counter = 1
    prune_max = -np.inf
    attain_checks = 0
    while heap:
        negub, _, blo, bhi, sc = heapq.heappop(heap)
        top = -negub
        if top < theta:
            return {"status": "EXCLUDED", "evals": evals,
                    "sup_ub": max(top, prune_max)}
        if evals >= cap:
            return {"status": "BUDGET", "evals": evals,
                    "sup_ub": max(top, prune_max)}
        w = bhi - blo
        i = int(np.argmax(sc * (w > 1e-9)))
        if w[i] <= 1e-9:
            i = int(np.argmax(w))
            if w[i] <= 1e-9:                 # degenerate box that will not prune
                return {"status": "BUDGET", "evals": evals,
                        "sup_ub": max(top, prune_max)}
        mid = 0.5 * (blo[i] + bhi[i])
        for half in range(2):
            clo = blo.copy()
            chi = bhi.copy()
            if half == 0:
                chi[i] = mid
            else:
                clo[i] = mid
            cub, csc, clmid = box_ub(td, clo, chi, anchor, theta)
            evals += 1
            if clmid > theta - 1e-6 and attain_checks < 4:
                attain_checks += 1
                plo, _, _ = cert_point(td, snap(0.5 * (clo + chi)))
                if plo >= theta:
                    return {"status": "ATTAINS", "evals": evals,
                            "sup_ub": np.inf, "attain_lb": plo}
            if cub >= theta:
                heapq.heappush(heap, (-cub, counter, clo, chi, csc))
                counter += 1
            else:
                prune_max = max(prune_max, cub)
    return {"status": "EXCLUDED", "evals": evals, "sup_ub": prune_max}


def exclude_rival_fast(td, theta, anchor, cap):
    """Compiled counterpart of exclude_rival (fastbnb.so).  Same certified
    register (see PORT.md); attain checks call back into the exact-integer
    cert_point.  Returns the same dict shape as exclude_rival."""
    lib = _load_fastlib()
    if not lib:
        return exclude_rival(td, theta, anchor, cap)

    def _cb(midp):
        x = [midp[j] for j in range(NV)]
        plo, _, _ = cert_point(td, snap(x))
        return float(plo)

    cb = _ATTAIN_CB(_cb)
    out = np.zeros(4)
    if anchor is not None:
        aw = np.ascontiguousarray(anchor["w"])
        args_anchor = (1, _dptr(aw), float(anchor["l_ub"]),
                       float(anchor["werr"]), float(anchor["L"]))
    else:
        aw = np.zeros(1)
        args_anchor = (0, _dptr(aw), 0.0, 0.0, 0.0)
    st = lib.exclude_rival_c(
        td.CfT.shape[1], _dptr(td.CfT), _dptr(td.n), _dptr(td.errv),
        float(td.Lsum), *args_anchor, float(theta), int(cap), cb, _dptr(out))
    evals = int(out[1])
    if st == 0:
        return {"status": "EXCLUDED", "evals": evals, "sup_ub": float(out[2])}
    if st == 1:
        return {"status": "BUDGET", "evals": evals, "sup_ub": float(out[2])}
    if st == 2:
        return {"status": "ATTAINS", "evals": evals, "sup_ub": np.inf,
                "attain_lb": float(out[3])}
    raise RuntimeError(f"fastbnb exclude_rival_c returned status {st}")


def eval_box_fast(td, lo, hi, anchor, theta=None):
    """Compiled counterpart of box_ub (fastbnb.so), for selfcheck/fuzz
    cross-validation.  lo/hi are modified in place (face reduction)."""
    lib = _load_fastlib()
    out = np.zeros(2 + NV)
    if anchor is not None:
        aw = np.ascontiguousarray(anchor["w"])
        args_anchor = (1, _dptr(aw), float(anchor["l_ub"]),
                       float(anchor["werr"]), float(anchor["L"]))
    else:
        aw = np.zeros(1)
        args_anchor = (0, _dptr(aw), 0.0, 0.0, 0.0)
    lo = np.ascontiguousarray(lo, dtype=np.float64)
    hi = np.ascontiguousarray(hi, dtype=np.float64)
    st = lib.eval_box_c(
        td.CfT.shape[1], _dptr(td.CfT), _dptr(td.n), _dptr(td.errv),
        float(td.Lsum), *args_anchor,
        int(theta is not None), float(theta if theta is not None else 0.0),
        _dptr(lo), _dptr(hi), _dptr(out))
    if st != 0:
        raise RuntimeError(f"fastbnb eval_box_c returned status {st}")
    return float(out[0]), out[2:].copy(), float(out[1]), lo, hi


# ---------------------------------------------------------------------------
# per-locus adjudication
# ---------------------------------------------------------------------------

def adjudicate(fasta, cap=30000, total_budget=60000, nstarts=6, seed=20260723,
               fast=None):
    # fast=None: auto (compiled path when fastbnb.so loads); True: require it;
    # False: prototype numpy path.  Heuristic stages (numeric_ml) and ALL
    # exact-integer certificates (snap/cert_point/make_anchor) are shared
    # Python code in both modes -- thresholds are bit-identical by design.
    if fast is None:
        fast = fast_available()
    elif fast and not fast_available():
        raise SystemExit("--fast requested but fastbnb.so not available")
    excl = exclude_rival_fast if fast else exclude_rival
    t0 = time.perf_counter()
    seqs, L = qm.load_alignment(fasta, {t: t for t in TAXA})
    cnt = qm.column_counter(seqs, L)
    keys = sorted(cnt)
    counts = [cnt[k] for k in keys]
    tds = [TopoData(tp, keys, counts) for tp in TOPOLOGIES]
    t_setup = time.perf_counter() - t0

    rng = np.random.default_rng(seed)
    t1 = time.perf_counter()
    numeric = [numeric_ml(td, nstarts, rng) for td in tds]       # (lnum, xstar)
    t_opt = time.perf_counter() - t1

    t2 = time.perf_counter()
    cert = []
    for td, (lnum, xstar) in zip(tds, numeric):
        a = snap(xstar)
        plo, phi, ps = cert_point(td, a)
        cert.append({"lb": plo, "ub_at_point": phi, "ps": ps, "lnum": lnum})
    lead = max(range(15), key=lambda i: cert[i]["lb"])
    lbstar = cert[lead]["lb"]
    t_cert = time.perf_counter() - t2

    t3 = time.perf_counter()
    # easiest rivals first (largest certified gap): sure exclusions land before
    # hard rivals eat the budget, so abstentions come with small surviving sets
    rivals = sorted((i for i in range(15) if i != lead),
                    key=lambda i: cert[i]["lb"])
    riv_out = []
    excluded_all = True
    surviving = [TOPOLOGIES[lead].tid]
    total_evals = 0
    tie_only = True       # survivors are all ties/near-ties (no budget failures)
    round1_cap = max(2000, min(5000, cap))
    pending = []          # rivals that failed round 1 on budget
    recs = {}
    for i in rivals:
        gap = lbstar - cert[i]["lb"]
        if gap < MIN_GAP:
            recs[i] = {"tid": TOPOLOGIES[i].tid,
                       "status": ("TIE" if gap < DELTA_TIE else "NEAR_TIE"),
                       "gap_nats": gap, "evals": 0}
            continue
        budget_left = total_budget - total_evals
        if budget_left < 100:
            recs[i] = {"tid": TOPOLOGIES[i].tid, "status": "BUDGET",
                       "gap_nats": gap, "evals": 0,
                       "sup_ub_minus_lbstar": None}
            continue
        anchor = make_anchor(tds[i], cert[i]["ps"], cert[i]["ub_at_point"])
        r = excl(tds[i], lbstar, anchor, min(round1_cap, budget_left))
        total_evals += r["evals"]
        recs[i] = {"tid": TOPOLOGIES[i].tid, "status": r["status"],
                   "gap_nats": gap, "evals": r["evals"],
                   "sup_ub_minus_lbstar": (None if not np.isfinite(r["sup_ub"])
                                           else r["sup_ub"] - lbstar)}
        if r["status"] == "BUDGET":
            pending.append((i, anchor))
    # round 2: leftover budget on the round-1 budget failures (restarted from
    # scratch -- the round-1 evals are forfeited, a bounded ~round1_cap waste)
    for i, anchor in pending:
        budget_left = total_budget - total_evals
        if budget_left < 2 * round1_cap:
            break
        r = excl(tds[i], lbstar, anchor, min(cap, budget_left))
        total_evals += r["evals"]
        recs[i].update({"status": r["status"],
                        "evals": recs[i]["evals"] + r["evals"],
                        "sup_ub_minus_lbstar": (None if not np.isfinite(r["sup_ub"])
                                                else r["sup_ub"] - lbstar)})
    for i in rivals:
        rec = recs[i]
        riv_out.append(rec)
        if rec["status"] != "EXCLUDED":
            excluded_all = False
            surviving.append(TOPOLOGIES[i].tid)
            if rec["status"] not in ("TIE", "NEAR_TIE", "ATTAINS"):
                tie_only = False
    t_bnb = time.perf_counter() - t3

    # Verdict tiers:
    #   CERTIFIED_ML_WINNER -- every rival certifiedly below the leader's max.
    #   CERTIFIED_TOP_SET   -- every rival OUTSIDE the surviving set certifiedly
    #                          excluded; survivors are ties/near-ties of the
    #                          leader (structural under ML when the optimum has
    #                          a collapsed internal edge).  A certified claim:
    #                          "the ML topology is one of these k trees".
    #   ABSTAIN             -- some rival survived only because budget ran out.
    if excluded_all:
        verdict = "CERTIFIED_ML_WINNER"
    elif tie_only and len(surviving) < 15:
        verdict = "CERTIFIED_TOP_SET"
    else:
        verdict = "ABSTAIN"

    wall = time.perf_counter() - t0
    lnums = sorted(((TOPOLOGIES[i].tid, cert[i]["lnum"]) for i in range(15)),
                   key=lambda kv: -kv[1])
    return {
        "fasta": os.path.basename(fasta),
        "L": L, "n_classes": len(keys),
        "engine": "fastbnb-c" if fast else "python-numpy",
        "verdict": verdict,
        "winner": TOPOLOGIES[lead].tid if excluded_all else None,
        "leader": TOPOLOGIES[lead].tid,
        "leader_newick": TOPOLOGIES[lead].newick,
        "lb_star": lbstar,
        "surviving": sorted(surviving),
        "numeric_logmax_top5": lnums[:5],
        "min_rival_gap_nats": min(r["gap_nats"] for r in riv_out),
        "rivals": riv_out,
        "box_evals_total": total_evals,
        "timings_s": {"setup": round(t_setup, 4), "opt": round(t_opt, 4),
                      "cert_points": round(t_cert, 4), "bnb": round(t_bnb, 4),
                      "wall": round(wall, 4)},
    }


# ---------------------------------------------------------------------------
# self-checks (bound validity + symmetry)
# ---------------------------------------------------------------------------

def selfcheck(fasta):
    seqs, L = qm.load_alignment(fasta, {t: t for t in TAXA})
    cnt = qm.column_counter(seqs, L)
    keys = sorted(cnt)
    counts = [cnt[k] for k in keys]
    rng = np.random.default_rng(7)
    use_fast = fast_available()
    ok = 0
    okc = 0
    for td in [TopoData(tp, keys, counts) for tp in TOPOLOGIES[:4]]:
        lnum, xstar = numeric_ml(td, 4, rng)
        a = snap(xstar)
        plo, phi, ps = cert_point(td, a)
        assert plo <= lnum + 1e-6 and phi >= plo, (plo, lnum, phi)
        anchor = make_anchor(td, ps, phi)
        for _ in range(40):
            blo = rng.uniform(0.0, 0.9, NV)
            bhi = blo + rng.uniform(0.02, 0.1, NV)
            bhi = np.minimum(bhi, 1.0)
            blo0, bhi0 = blo.copy(), bhi.copy()      # pre-reduction box for C
            ub, _, _ = box_ub(td, blo, bhi, anchor)
            if use_fast:
                # C bound on the SAME original box.  Face-reduction preserves
                # the box sup, so ub_c must dominate l at every sampled point
                # even if clamp decisions diverge in the last bits.
                ub_c, _, _, _, _ = eval_box_fast(td, blo0, bhi0, anchor)
                assert abs(ub_c - ub) <= 1e-6 + 1e-9 * abs(ub), (ub_c, ub)
            for _ in range(24):
                x = rng.uniform(blo, bhi)
                ll, _ = loglike_grad(x, td)
                assert ll <= ub + 1e-7, (ll, ub, blo, bhi)
                ok += 1
                if use_fast:
                    assert ll <= ub_c + 1e-7, (ll, ub_c, blo0, bhi0)
                    okc += 1
    # exact lb at interior random points must bracket the float evaluation
    td = TopoData(TOPOLOGIES[0], keys, counts)
    for _ in range(20):
        x = rng.uniform(0.05, 0.95, NV)
        a = snap(x)
        plo, phi, _ = cert_point(td, a)
        xf = np.array(a) / (1 << BGRID)
        ll, _ = loglike_grad(xf, td)
        assert plo <= ll <= phi, (plo, ll, phi)
        ok += 1
    tag = f" + {okc} compiled-path checks" if use_fast else " (fastbnb.so absent)"
    print(f"selfcheck OK ({ok} point-in-bound checks passed{tag})")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--cap", type=int, default=30000,
                    help="box-eval budget per rival")
    ap.add_argument("--total", type=int, default=60000,
                    help="box-eval budget per call (across all rivals)")
    ap.add_argument("--starts", type=int, default=6)
    ap.add_argument("--json", default=None)
    ap.add_argument("--selfcheck", action="store_true")
    fastgrp = ap.add_mutually_exclusive_group()
    fastgrp.add_argument("--fast", dest="fast", action="store_true",
                         default=None, help="require compiled fastbnb.so path "
                         "(default: auto-on when the library is present)")
    fastgrp.add_argument("--no-fast", dest="fast", action="store_false",
                         help="force the prototype numpy path")
    args = ap.parse_args()
    if args.selfcheck:
        selfcheck(args.fasta)
        return
    out = adjudicate(args.fasta, cap=args.cap, total_budget=args.total,
                     nstarts=args.starts, fast=args.fast)
    js = json.dumps(out, indent=1, sort_keys=True)
    if args.json:
        with open(args.json, "w") as fh:
            fh.write(js + "\n")
    print(js)


if __name__ == "__main__":
    main()
