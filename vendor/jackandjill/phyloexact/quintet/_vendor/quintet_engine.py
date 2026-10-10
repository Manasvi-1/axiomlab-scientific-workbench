#!/usr/bin/env python3
"""quintet_engine.py -- exact-arithmetic certified ranker of the 15 rooted
five-lineage trees {H, OT, CO, RN | outgroup OG} from a 5-taxon DNA alignment.

Layer two of the quintet protocol.  See ENGINE.md (beside this file) for the
full contract: model and prior conventions, the multilinearity/vertex-extrema
argument, the outward-rounding policy, verdict semantics, and the CLI.

Summary:
  * JC69, per-edge x = exp(-(4/3) t) with independent Uniform(0,1) priors on
    the 7 edge x's (equivalently Exp(1) on (4/3) t).
  * Marginal likelihood I_T = int_{[0,1]^7} prod_c P_c(x)^{n_c} dx per topology,
    enclosed rigorously by adaptive box subdivision: each pattern-class
    polynomial P_c is multilinear, so its min/max on a box sit at the 2^7
    vertices, evaluated EXACTLY in integer arithmetic; bounds are combined
    with outward-rounded dyadic arithmetic (default 96-bit mantissa).
  * CERTIFIED winner T* iff lo_{T*} > hi_T for every rival T; else UNDECIDED
    with the surviving top set {T : hi_T >= max_T lo_T}.  Refinement is driven
    by the verdict question.

CLI:
  quintet_engine.py --fasta FILE --map H=n1,OT=n2,CO=n3,RN=n4,OG=n5
                    [--cap N] [--mant BITS] [--json OUT]
  quintet_engine.py --selftest [all|a,b,c,d,e]
"""

import argparse
import heapq
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from qe_dyadic import (ZERO, ONE, MANT_DEFAULT, dy_floor, dy_ceil, dy_mul_floor,
                       dy_mul_ceil, dy_pow_floor, dy_pow_ceil, dy_cmp,
                       dy_add_ceil, dy_recip_ceil, exp_upper, acc_add, acc_sub,
                       log2_key, log10_of, to_fraction, fmt)
from qe_trees import TOPOLOGIES, NEWICK_TO_TID, TAXA
from qe_model import (SCALE_BITS, NPATTERN, build_tables, get_dense,
                      load_alignment, column_counter, canon_column, IUPAC)

ENGINE_VERSION = "quintet_engine 1.0"
DEFAULT_CAP = 20000
_NOKEY = 10 ** 9          # heap sentinel: box with zero (ub-lb)
SELFTEST_DIR = Path(__file__).resolve().parent / "selftest"

_t0 = time.perf_counter()
build_tables()            # 15 x 51 pure-class tables, cached at import
TABLE_BUILD_SECONDS = time.perf_counter() - _t0


# ----------------------------------------------------------------------------
# box evaluation
# ----------------------------------------------------------------------------

def _vertex_values(dense, lo_nums, depths):
    """Exact values of a multilinear class polynomial at the 2^7 vertices of
    the box prod_i [a_i/2^{d_i}, (a_i+1)/2^{d_i}].

    Returns (vals, E): 128 scaled ints, value_j = vals[j] / 2^E exact.
    A butterfly substitutes one variable at a time (p = A + x_i B), keeping
    everything in scaled integers.  Because P is multilinear (degree <= 1 per
    variable, inherent to the 128-coefficient representation), its extrema on
    the box are attained at vertices: fixing all other variables it is affine
    in x_i, hence extremized at an endpoint; induction over the 7 variables.
    """
    arrays = [dense]
    E = SCALE_BITS
    for i in range(6, -1, -1):
        d = depths[i]
        a = lo_nums[i]
        b = a + 1
        E += d
        new = []
        for arr in arrays:
            h = len(arr) >> 1
            A = arr[:h]
            B = arr[h:]
            if d == 0 and a == 0:
                new.append(list(A))
                new.append([x + y for x, y in zip(A, B)])
            else:
                new.append([(x << d) + a * y for x, y in zip(A, B)])
                new.append([(x << d) + b * y for x, y in zip(A, B)])
        arrays = new
    return [arr[0] for arr in arrays], E


# For child-pair evaluation each class polynomial is reordered so the split
# variable becomes mask bit 0: the butterfly prefix over the other 6 variables
# is then shared between both children (and between the three substitution
# values lo/mid/hi of the split variable).  BITSWAP[i][m] = m with bits i,0
# swapped (defined in qe_centered, which shares the layout).
from qe_centered import (BITSWAP as _BITSWAP, CenteredAcc, ingest_class,
                         split_scores, LAM_K, geometry_single, taylor_single,
                         geometry_children, taylor_children)

# vertex-index bit -> original variable, for single boxes and for the two
# children of a split on variable i (see the layout checks in ENGINE.md)
_BITVAR_SINGLE = tuple(range(7))


def _bitvar_children(i):
    from qe_centered import VAR_OF_BIT
    varof = VAR_OF_BIT[i]
    return tuple(varof[p + 1] for p in range(6)) + (i,)


_BITVAR_CHILD = [_bitvar_children(i) for i in range(7)]




def _children_values(dense_sw, lo_nums, depths, i):
    """Exact vertex values for BOTH children of bisecting variable i, from the
    bit-swapped dense vector.  Returns (vlo, vmid, vhi, E): three lists of 64
    scaled ints at the lo/mid/hi endpoints of the split variable; child 0's
    128 vertices are vlo+vmid, child 1's are vmid+vhi (index-aligned across
    classes)."""
    arrays = [dense_sw]
    E = SCALE_BITS
    for j in range(6, 0, -1):
        v = 0 if j == i else j          # original variable at swapped bit j
        d = depths[v]
        a = lo_nums[v]
        b = a + 1
        E += d
        new = []
        for arr in arrays:
            h = len(arr) >> 1
            A = arr[:h]
            B = arr[h:]
            if d == 0 and a == 0:
                new.append(list(A))
                new.append([x + y for x, y in zip(A, B)])
            else:
                new.append([(x << d) + a * y for x, y in zip(A, B)])
                new.append([(x << d) + b * y for x, y in zip(A, B)])
        arrays = new
    # arrays: 64 pairs [c0, c1] = A + x_i * B; substitute the three dyadic
    # endpoints of the two children at depth d_i + 1.
    d1 = depths[i] + 1
    m0 = 2 * lo_nums[i]
    E += d1
    vlo = [(arr[0] << d1) + m0 * arr[1] for arr in arrays]
    vmid = [(arr[0] << d1) + (m0 + 1) * arr[1] for arr in arrays]
    vhi = [(arr[0] << d1) + (m0 + 2) * arr[1] for arr in arrays]
    return vlo, vmid, vhi, E


def _gm_lower(class_vals, E, mant):
    """Certified lower bound of the box-average of f = prod_c P_c^{n_c}: the
    geometric mean of f over the 2^7 box vertices.

    PROOF.  ln f is coordinatewise concave on the box (each P_c is affine and
    nonnegative per variable; a nonnegative affine function vanishing at an
    interior point of a segment vanishes identically, so ln P_c is defined and
    concave on each segment where f > 0).  A coordinatewise-concave function
    lies ABOVE its multilinear interpolant h through the 2^7 vertex values
    (1-D: chord below concave graph; induction over variables).  By Jensen,
    (1/vol) int_B f >= (1/vol) int_B e^h >= exp((1/vol) int_B h)
                     = exp(mean of vertex ln f)   [int of multilinear = vertex mean]
                     = geometric mean of the 128 vertex values of f.
    If any vertex value is 0 the bound degenerates to 0 (returned as ZERO).

    Computed exactly: per class, the integer product of the 128 scaled vertex
    values (pairwise tree), floor-rounded, powered by n_c; the 128th root is
    taken by seven nested floor-isqrt (floor(sqrt(floor(sqrt(x)))) =
    floor(x^(1/4)) etc.), every step rounding down."""
    total = ONE
    for vals, n in class_vals:
        if 0 in vals:
            return ZERO
        layer = vals
        while len(layer) > 1:
            layer = [layer[j] * layer[j + 1] for j in range(0, len(layer), 2)]
        p = layer[0]
        total = dy_mul_floor(total, dy_pow_floor(dy_floor(p, -128 * E, mant), n, mant), mant)
    if total[0] == 0:
        return ZERO
    m, e = total
    q, s = divmod(e, 128)          # value = (m*2^s)^(1/128) * 2^q, 0 <= s < 128
    # pre-scale by 2^(128*64) so the floor-root keeps ~64 bits of precision
    mm = m << (s + 128 * 64)
    for _ in range(7):
        mm = math.isqrt(mm)
    return (mm, q - 64) if mm else ZERO


def _fbig(x):
    """float of a nonnegative int, safe for any size (shortlist use only)."""
    b = x.bit_length()
    if b <= 1000:
        return float(x)
    return math.ldexp(float(x >> (b - 53)), b - 53)


def _f2dy_up(x):
    """Dyadic upper bound of a nonnegative float."""
    if x <= 0.0:
        return ZERO
    m, e = math.frexp(x)
    return (int(m * 9007199254740992.0) + 1, e - 53)


_UK = 64                      # fixed-point bits for exact vertex-U evaluations


def _exact_shortlist_max(class_vals, T0s, dE, W, eps, lin_int, lin_scale_shift):
    """Exact max over the float-shortlisted vertices of
    U(v) - lin(v), where U(v) = sum_c n_c (P_c(v)/P_c(m) - 1)  (ceil-rounded
    per class at 2^-_UK) and lin_int[v] is an EXACT integer linear part at
    scale 2^-(_UK + lin_scale_shift).  Returns an int at that same scale (or
    None).  Rigor: true max <= (returned)+2*eps because the float pass errs
    by < eps (see caller's budget)."""
    mW = max(W)
    thr = mW - eps
    N2K = sum(n for _, n in class_vals) << _UK
    best = None
    for v in range(NPATTERN):
        if W[v] >= thr:
            tot = 0
            for (vals, n), T0 in zip(class_vals, T0s):
                num = n * (vals[v] << dE)
                tot += -(((-num) << _UK) // T0)      # ceil per class
            tot = ((tot - N2K) << lin_scale_shift) - lin_int[v]
            if best is None or tot > best:
                best = tot
    return best


def _upper_bounds_u(class_vals, T0s, acc, rexp, bitvar, dE, mant):
    """Two certified upper bounds of the box integral of prod_c P_c^{n_c},
    both built on the exact multilinearity of U(x) = sum_c n_c u_c(x),
    u_c = P_c(x)/P_c(m) - 1  (so max over a box is attained at a vertex, and
    the cross-class SIGNED sum is formed before maximizing):

    (a) max-form:      int_B f <= vol * f(m) * exp( max_v U(v) )
    (b) integral-form: for ANY fixed vector lam_hat (here: midpoint of the
        accumulated Lambda interval), U(y) = sum_i lam_hat_i y_i + G(y) is an
        exact identity with G multilinear, so
        int_B f <= f(m) * exp( max_v G(v) ) * prod_i int_{-r_i}^{r_i}
                   e^{lam_hat_i y} dy,
        with the exact 1-D factor (e^{Lr} - e^{-Lr})/L <= min(2r e^{Lr},
        e^{Lr}/L), L = |lam_hat_i|.  The Laplace-tail factor removes the
        volume penalty where the gradient is genuinely large.
    Both use ln(1+u) <= u (valid wherever f > 0; trivial where f = 0).

    Float passes only SHORTLIST argmax candidates; every certified number is
    an exact integer/dyadic recomputation plus a 2*eps cushion with
    eps = (sum_c n_c max_v ratio_c + sum_p |c_p|) * 5e-13 + 1e-6, several
    hundred times the true float error.  Returns (ub_max, ub_int), both with
    the volume included."""
    scale = float(1 << dE)
    F = [0.0] * NPATTERN
    err_acc = 0.0
    for (vals, n), T0 in zip(class_vals, T0s):
        tf = _fbig(T0) / scale            # vertex vals carry 2^-dE vs T0
        nf = float(n)
        mx = 0.0
        for v in range(NPATTERN):
            r = _fbig(vals[v]) / tf
            F[v] += nf * (r - 1.0)
            if r > mx:
                mx = r
        err_acc += nf * mx
    # lam_hat (exact ints at 2^-LAM_K) and float linear coefficients per bit
    lamhat = [(acc.lam_lo[v] + acc.lam_hi[v]) >> 1 for v in range(7)]
    RMAX = max(rexp)
    SHIFT = (LAM_K - _UK) + RMAX          # lin scale 2^-(_UK+SHIFT) = 2^-(LAM_K+RMAX)
    cints = []                            # per index bit: lam_hat*r at 2^-(LAM_K+RMAX)
    cfls = []
    csum = 0.0
    for p in range(7):
        u = bitvar[p]
        ci = lamhat[u] << (RMAX - rexp[u])
        cints.append(ci)
        cf = float(ci) * math.ldexp(1.0, -(LAM_K + RMAX))
        cfls.append(cf)
        csum += abs(cf)
    eps = (err_acc + csum) * 5e-13 + 1e-6
    # (a) max-form
    zeros = [0] * NPATTERN
    best = _exact_shortlist_max(class_vals, T0s, dE, F, eps, zeros, 0)
    u_up = dy_ceil(best, -_UK, mant) if best and best > 0 else ZERO
    u_up = dy_add_ceil(u_up, _f2dy_up(2.0 * eps), mant)
    vol = (1, -sum(rexp) + 7)             # prod 2 r_i = 2^(7 - sum rexp)
    ub_max = dy_mul_ceil(dy_mul_ceil(acc.fm_hi, exp_upper(u_up, mant), mant),
                         vol, mant)
    # (b) integral-form
    lin_int = [0] * NPATTERN
    W = [0.0] * NPATTERN
    for v in range(NPATTERN):
        li = 0
        lf = 0.0
        for p in range(7):
            if (v >> p) & 1:
                li += cints[p]
                lf += cfls[p]
            else:
                li -= cints[p]
                lf -= cfls[p]
        lin_int[v] = li
        W[v] = F[v] - lf
    best = _exact_shortlist_max(class_vals, T0s, dE, W, eps, lin_int, SHIFT)
    g_up = dy_ceil(best, -(LAM_K + RMAX), mant) if best and best > 0 else ZERO
    g_up = dy_add_ceil(g_up, _f2dy_up(2.0 * eps), mant)
    prodF = exp_upper(g_up, mant)
    for v in range(7):
        L_int = lamhat[v] if lamhat[v] >= 0 else -lamhat[v]
        two_r = (1, 1 - rexp[v])
        if L_int > 0:
            t = dy_ceil(L_int, -LAM_K - rexp[v], mant)      # |lam_hat| * r
            e_t = exp_upper(t, mant)
            Fv = dy_mul_ceil(two_r, e_t, mant)
            F2 = dy_mul_ceil(e_t, dy_recip_ceil(dy_floor(L_int, -LAM_K, mant), mant), mant)
            if dy_cmp(F2, Fv) < 0:
                Fv = F2
        else:
            Fv = two_r
        prodF = dy_mul_ceil(prodF, Fv, mant)
    ub_int = dy_mul_ceil(acc.fm_hi, prodF, mant)
    return ub_max, ub_int


def _assemble_bounds(class_vals, T0s, E, acc, rexp, bitvar, const_lb, const_ub,
                     vshift, mant):
    """Final certified contribution enclosure of one box.

    lower = vol * const_lb * (geometric mean of f over the box vertices)
    upper = const_ub * min( vol * prod_c [max vertex P_c]^{n_c},  # base bound
                            vol * f(m) * exp(max_v U(v)),         # vertex-U max
                            f(m) e^{max G} prod int e^{lam_hat y})# integral form
    (the two U-forms include the volume themselves; only the base form is
    scaled by 2^vshift)."""
    base_ub = ONE
    for vals, n in class_vals:
        mx = max(vals)
        assert mx > 0, "class polynomial upper bound not positive"
        base_ub = dy_mul_ceil(base_ub, dy_pow_ceil(dy_ceil(mx, -E, mant), n, mant), mant)
    ub = (base_ub[0], base_ub[1] + vshift)
    scores = split_scores(acc, rexp)
    if class_vals:
        ub_max, ub_int = _upper_bounds_u(class_vals, T0s, acc, rexp, bitvar, 7, mant)
        if dy_cmp(ub_max, ub) < 0:
            ub = ub_max
        if dy_cmp(ub_int, ub) < 0:
            ub = ub_int
    ubc = dy_mul_ceil(ub, const_ub, mant)
    lb = _gm_lower(class_vals, E, mant)
    if lb[0]:
        lb = dy_mul_floor(lb, const_lb, mant)
        lbc = (lb[0], lb[1] + vshift)
        if dy_cmp(lbc, ubc) > 0:
            # only possible through outward rounding of a near-degenerate box
            lbc = ubc
    else:
        lbc = ZERO
    return lbc, ubc, tuple(scores)


def _clipped_lb(classes, lo_nums, depths, const_lb, mant):
    """Positive lower bound for a box touching the x=1 boundary (where JC69
    zero-probability patterns kill the geometric mean): int_B f >= int_B' f
    >= vol(B') * gm(B') for the sub-box B' with every face-touching variable
    clipped to its lower half.  Returns a volume-folded contribution."""
    lo2 = list(lo_nums)
    dep2 = list(depths)
    for i in range(7):
        if lo_nums[i] == (1 << depths[i]) - 1:
            lo2[i] = 2 * lo_nums[i]
            dep2[i] += 1
    lo2 = tuple(lo2)
    dep2 = tuple(dep2)
    if dep2 == depths:
        return ZERO                    # no x=1 face involved; genuine zero
    class_vals = []
    for dense, n in classes:
        vals, E = _vertex_values(dense, lo2, dep2)
        class_vals.append((vals, n))
    E = SCALE_BITS + sum(dep2)
    lb = _gm_lower(class_vals, E, mant)
    if not lb[0]:
        return ZERO
    lb = dy_mul_floor(lb, const_lb, mant)
    return (lb[0], lb[1] - sum(dep2)) if lb[0] else ZERO


def _eval_single(classes, const_lb, const_ub, lo_nums, depths, mant):
    """Certified contribution enclosure + split scores for one box."""
    varof, rexp, shift_mask, SH, E_shift = geometry_single(lo_nums, depths)
    acc = CenteredAcc()
    class_vals = []
    T0s = []
    for dense, n in classes:
        vals, E = _vertex_values(dense, lo_nums, depths)
        class_vals.append((vals, n))
        T = taylor_single(dense, lo_nums, depths)
        T0s.append(T[0])
        ingest_class(T, n, varof, shift_mask, SH, E_shift, acc, mant)
    E = SCALE_BITS + sum(depths)
    lbc, ubc, scores = _assemble_bounds(class_vals, T0s, E, acc, rexp,
                                        _BITVAR_SINGLE, const_lb, const_ub,
                                        -sum(depths), mant)
    if not lbc[0] and classes:
        lbc = _clipped_lb(classes, lo_nums, depths, const_lb, mant)
        if dy_cmp(lbc, ubc) > 0:
            lbc = ubc
    return lbc, ubc, scores


def _eval_pair(classes_sw, classes_plain, const_lb, const_ub,
               lo_nums, depths, i, mant):
    """Certified contribution enclosures + split scores for BOTH children of
    bisecting variable i (shared butterfly and Taylor prefixes)."""
    varof, rexp, shift_mask, SH, E_shift = geometry_children(lo_nums, depths, i)
    accs = (CenteredAcc(), CenteredAcc())
    cv0 = []
    cv1 = []
    t0s = ([], [])
    for dense_sw, n in classes_sw:
        vlo, vmid, vhi, E = _children_values(dense_sw, lo_nums, depths, i)
        cv0.append((vlo + vmid, n))
        cv1.append((vmid + vhi, n))
        for child, T in enumerate(taylor_children(dense_sw, lo_nums, depths, i)):
            t0s[child].append(T[0])
            ingest_class(T, n, varof, shift_mask, SH, E_shift, accs[child], mant)
    E = SCALE_BITS + sum(depths) + 1
    vshift = -(sum(depths) + 1)
    bitvar = _BITVAR_CHILD[i]
    out = []
    for child, (cv, acc) in enumerate(((cv0, accs[0]), (cv1, accs[1]))):
        lbc, ubc, scores = _assemble_bounds(cv, t0s[child], E, acc, rexp,
                                            bitvar, const_lb, const_ub,
                                            vshift, mant)
        if not lbc[0] and classes_plain:
            nlo = lo_nums[:i] + (2 * lo_nums[i] + child,) + lo_nums[i + 1:]
            ndep = depths[:i] + (depths[i] + 1,) + depths[i + 1:]
            lbc = _clipped_lb(classes_plain, nlo, ndep, const_lb, mant)
            if dy_cmp(lbc, ubc) > 0:
                lbc = ubc
        out.append((lbc, ubc, scores))
    return out


_NOSCORE_SENTINEL = -(10 ** 9)


def _sub_clamped(a, b):
    """max(a - b, 0) exactly, as an (m, e) pair."""
    if dy_cmp(a, b) <= 0:
        return ZERO
    return acc_sub(a, b)


def _min_dy(a, b):
    return a if dy_cmp(a, b) <= 0 else b


def _max_dy(a, b):
    return a if dy_cmp(a, b) >= 0 else b


class TopoState:
    """Per-topology integration state.

    Two lazy priority queues over the same open boxes:
      * gap heap: keyed by the box's (ub - lb) contribution -- refining its
        top reduces the enclosure width (drives hi down);
      * lb heap: keyed by the box's lb contribution -- refining its top
        tightens the geometric-mean lower bound where mass is already PROVEN
        to sit (drives lo up toward I_T).  Boxes whose enclosure is already
        relatively tight (ub-lb < lb/16) are sealed out of this heap.
    The verdict loop alternates deterministically between the two modes."""
    __slots__ = ("topo", "classes", "classes_sw", "const_lb", "const_ub",
                 "heap", "lbheap", "boxes", "lo", "hi", "evals", "seq")

    def __init__(self, topo, counter, mant):
        self.topo = topo
        merged = {}
        const_lb, const_ub = ONE, ONE
        for key, n in counter.items():
            dense = get_dense(topo, key)
            if not any(dense[1:]):
                # constant class polynomial (e.g. all-gap or single-observed-
                # taxon columns): contributes the scalar (dense[0]/2^16)^n.
                base = (dense[0], -SCALE_BITS)
                const_lb = dy_mul_floor(const_lb, dy_pow_floor(dy_floor(*base, mant), n, mant), mant)
                const_ub = dy_mul_ceil(const_ub, dy_pow_ceil(dy_ceil(*base, mant), n, mant), mant)
            else:
                merged[dense] = merged.get(dense, 0) + n
        self.classes = list(merged.items())
        # bit-swapped copies for the shared-prefix child evaluation, per split var
        self.classes_sw = [
            [(tuple(dense[_BITSWAP[i][m]] for m in range(NPATTERN)), n)
             for dense, n in self.classes]
            for i in range(7)
        ]
        self.const_lb = const_lb
        self.const_ub = const_ub
        self.heap = []          # (neg_gap_key, seq)
        self.lbheap = []        # (neg_lb_key, seq)
        self.boxes = {}         # seq -> (box, lbc, ubc, scores); removed on refine
        self.lo = ZERO
        self.hi = ZERO
        self.evals = 0
        self.seq = 0

    def _push(self, box, lbc, ubc, scores):
        seq = self.seq
        self.seq += 1
        self.boxes[seq] = (box, lbc, ubc, scores)
        key = log2_key(acc_sub(ubc, lbc))
        heapq.heappush(self.heap, (-key if key is not None else _NOKEY, seq))
        if lbc[0]:
            lkey = log2_key(lbc)
            heapq.heappush(self.lbheap, (-lkey, seq))
        self.lo = acc_add(self.lo, lbc)
        self.hi = acc_add(self.hi, ubc)

    def eval_and_push(self, box, mant):
        """Evaluate a single box: gm lower + min(base, centered) upper."""
        lo_nums, depths = box
        lbc, ubc, scores = _eval_single(self.classes, self.const_lb, self.const_ub,
                                        lo_nums, depths, mant)
        self._push(box, lbc, ubc, scores)
        self.evals += 1

    def top_key(self):
        """log2-ish uncertainty of the most uncertain open box (None if zero).
        Lazily discards consumed entries."""
        h = self.heap
        while h and h[0][1] not in self.boxes:
            heapq.heappop(h)
        if not h:
            return None
        neg = h[0][0]
        return None if neg == _NOKEY else -neg

    def _pop_gap(self):
        h = self.heap
        while h:
            neg, seq = heapq.heappop(h)
            if seq in self.boxes:
                return seq
        return None

    def _pop_lb(self):
        """Max-lb open box that is not yet relatively tight; seals tight ones.
        Returns None if no useful lo-drilling target exists."""
        h = self.lbheap
        while h:
            neg, seq = heapq.heappop(h)
            entry = self.boxes.get(seq)
            if entry is None:
                continue
            _, lbc, ubc, _ = entry
            gap = log2_key(acc_sub(ubc, lbc))
            if gap is not None and gap > log2_key(lbc) - 4:
                return seq          # loose enough to be worth drilling
            # sealed: already tight relative to its own mass; leave it to the
            # gap heap (entry stays in self.boxes and self.heap)
        return None

    def refine(self, mant, mode="gap"):
        """Pop a box (by gap or by lb priority), bisect the variable with the
        largest first-order width score (fallback: least-refined variable;
        ties by lowest index), evaluate both children jointly.  2 box evals."""
        seq = self._pop_lb() if mode == "lo" else None
        if seq is None:
            seq = self._pop_gap()
            if seq is None:
                return False
        box, lbc, ubc, scores = self.boxes.pop(seq)
        self.lo = acc_sub(self.lo, lbc)
        self.hi = acc_sub(self.hi, ubc)
        lo_nums, depths = box
        best = max(scores)
        if best > _NOSCORE_SENTINEL:
            i = scores.index(best)
        else:
            i = depths.index(min(depths))
        d = depths[i]
        a = lo_nums[i]
        ndep = depths[:i] + (d + 1,) + depths[i + 1:]
        pair = _eval_pair(self.classes_sw[i], self.classes,
                          self.const_lb, self.const_ub,
                          lo_nums, depths, i, mant)
        # Inheritance clamps (keep totals monotone; both rigorous):
        #   int_child <= parent_ub - lb_sibling ; int_child >= parent_lb - ub_sibling
        (l0, u0, s0), (l1, u1, s1) = pair
        u0 = _min_dy(u0, dy_ceil(*_sub_clamped(ubc, l1), mant))
        u1 = _min_dy(u1, dy_ceil(*_sub_clamped(ubc, l0), mant))
        l0 = _max_dy(l0, dy_floor(*_sub_clamped(lbc, u1), mant))
        l1 = _max_dy(l1, dy_floor(*_sub_clamped(lbc, u0), mant))
        if dy_cmp(l0, u0) > 0:
            l0 = u0
        if dy_cmp(l1, u1) > 0:
            l1 = u1
        for child_a, clb, cub, cs in ((2 * a, l0, u0, s0), (2 * a + 1, l1, u1, s1)):
            nlo = lo_nums[:i] + (child_a,) + lo_nums[i + 1:]
            self._push((nlo, ndep), clb, cub, cs)
        self.evals += 2
        return True


# ----------------------------------------------------------------------------
# verdict-driven ranking
# ----------------------------------------------------------------------------

def rank_topologies(counter, cap=DEFAULT_CAP, mant=MANT_DEFAULT):
    """Certified ranking of the 15 topologies from a Counter of canonical
    pattern-class keys.  Returns (report_dict, states)."""
    t_start = time.perf_counter()
    cap = max(cap, 15)
    states = [TopoState(tp, counter, mant) for tp in TOPOLOGIES]
    root = ((0,) * 7, (0,) * 7)
    for s in states:
        s.eval_and_push(root, mant)
    evals = 15

    decided = False
    stalled = False
    while evals + 2 <= cap:
        leader = states[0]
        for s in states[1:]:
            if dy_cmp(s.lo, leader.lo) > 0:
                leader = s
        blockers = [s for s in states
                    if s is not leader and dy_cmp(s.hi, leader.lo) >= 0]
        if not blockers:
            decided = True
            break
        # Allocation: every 8th refinement goes to the leader (it must RAISE
        # its lo, which no rival-driven criterion would ever schedule);
        # otherwise refine the blocker whose top box is most uncertain.
        # Deterministic tie-break by topology index.
        best = None
        if ((evals >> 1) & 7) == 0 and leader.top_key() is not None:
            best = leader
        else:
            best_key = None
            for s in sorted(blockers, key=lambda s: s.topo.index):
                k = s.top_key()
                if k is not None and (best_key is None or k > best_key):
                    best, best_key = s, k
            if best is None and leader.top_key() is not None:
                best = leader
        if best is None:
            stalled = True   # every candidate's boxes have zero width: exact tie
            break
        # the leader alternates between raising its lo (drilling proven mass)
        # and shrinking its width; rivals only need their hi driven down
        if best is leader and ((best.evals >> 1) & 1) == 0:
            mode = "lo"
        else:
            mode = "gap"
        if not best.refine(mant, mode):
            stalled = True
            break
        evals += 2

    if not decided and not stalled:
        # cap hit; recompute final blockers for the verdict below
        pass
    wall = time.perf_counter() - t_start
    report = _report(states, cap, mant, evals, wall)
    return report, states


def _post_float(fr, side):
    """Fraction in [0,1] -> float nudged outward (side=-1 down, +1 up)."""
    f = float(fr)
    target = 0.0 if side < 0 else 1.0
    return math.nextafter(f, target)


def _report(states, cap, mant, evals, wall):
    leader = states[0]
    for s in states[1:]:
        if dy_cmp(s.lo, leader.lo) > 0:
            leader = s
    surviving = [s for s in states if dy_cmp(s.hi, leader.lo) >= 0]
    certified = (len(surviving) == 1 and surviving[0] is leader)
    # posterior enclosures under the uniform prior on the 15 topologies
    fr_lo = [to_fraction(s.lo) for s in states]
    fr_hi = [to_fraction(s.hi) for s in states]
    tot_lo = sum(fr_lo)
    tot_hi = sum(fr_hi)
    topo_rows = []
    for i, s in enumerate(states):
        den_lo = fr_lo[i] + (tot_hi - fr_hi[i])
        p_lo = fr_lo[i] / den_lo if den_lo > 0 else Fraction(0)
        den_hi = fr_hi[i] + (tot_lo - fr_lo[i])
        p_hi = fr_hi[i] / den_hi if den_hi > 0 else Fraction(1)
        l10_lo = log10_of(s.lo)
        l10_hi = log10_of(s.hi)
        topo_rows.append({
            "id": s.topo.tid,
            "newick": s.topo.newick,
            "I_lo": fmt(dy_floor(*s.lo, mant)),
            "I_hi": fmt(dy_ceil(*s.hi, mant)),
            "log10_I_lo": None if l10_lo is None else l10_lo - 1e-9,
            "log10_I_hi": None if l10_hi is None else l10_hi + 1e-9,
            "posterior_lo": _post_float(p_lo, -1),
            "posterior_hi": _post_float(p_hi, +1),
            "box_evals": s.evals,
            "boxes_open": len(s.boxes),
        })
    # log10 Bayes factor of best vs second (second = strongest rival by hi)
    rivals = [s for s in states if s is not leader]
    second = rivals[0]
    for s in rivals[1:]:
        if dy_cmp(s.hi, second.hi) > 0:
            second = s
    lls = [log10_of(leader.lo), log10_of(second.hi),
           log10_of(leader.hi), log10_of(second.lo)]
    bf_lo = None if lls[0] is None else lls[0] - lls[1] - 2e-9
    bf_hi = None if lls[3] is None else lls[2] - lls[3] + 2e-9   # None = +inf
    return {
        "engine": ENGINE_VERSION,
        "conventions": "JC69; x=exp(-4t/3) ~ U(0,1) per edge; root on OG pendant edge; see ENGINE.md",
        "cap": cap,
        "mant": mant,
        "box_evals_total": evals,
        "verdict": {
            "status": "CERTIFIED" if certified else "UNDECIDED",
            "winner": leader.topo.tid if certified else None,
            "leader": leader.topo.tid,
            "top_set": sorted(s.topo.tid for s in surviving),
        },
        "log10_bf_best_vs_second": {
            "best": leader.topo.tid,
            "second": second.topo.tid,
            "lo": bf_lo,           # None = -inf (leader lower bound still 0)
            "hi": bf_hi,           # None = +inf (rival lower bound still 0)
        },
        "topologies": topo_rows,
        "wall_time_s": wall,
    }


# ----------------------------------------------------------------------------
# CLI
# ----------------------------------------------------------------------------

def parse_map(spec):
    m = {}
    for part in spec.split(","):
        k, _, v = part.partition("=")
        k = k.strip()
        if k not in TAXA or not v:
            raise SystemExit(f"bad --map entry {part!r}; need H=..,OT=..,CO=..,RN=..,OG=..")
        m[k] = v.strip()
    missing = [t for t in TAXA if t not in m]
    if missing:
        raise SystemExit(f"--map missing taxa: {missing}")
    return m


def run_alignment(fasta, name_map, cap, mant, json_out=None):
    seqs, L = load_alignment(fasta, name_map)
    counter = column_counter(seqs, L)
    report, states = rank_topologies(counter, cap=cap, mant=mant)
    report["input"] = {
        "fasta": str(fasta),
        "map": name_map,
        "L": L,
        "n_pattern_classes": len(counter),
        "gap_policy": "'-','N','?','X','.' marginalize the taxon over all 4 states; "
                      "partial IUPAC codes marginalize over their state sets",
        "table_build_s": TABLE_BUILD_SECONDS,
    }
    if json_out:
        Path(json_out).write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    return report, states


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--fasta")
    ap.add_argument("--map", dest="taxmap",
                    help="H=name1,OT=name2,CO=name3,RN=name4,OG=name5")
    ap.add_argument("--cap", type=int, default=DEFAULT_CAP,
                    help=f"max box evaluations across the 15-topology set (default {DEFAULT_CAP})")
    ap.add_argument("--mant", type=int, default=MANT_DEFAULT,
                    help=f"dyadic mantissa bits for outward rounding (default {MANT_DEFAULT})")
    ap.add_argument("--json", dest="json_out", help="write full JSON report here")
    ap.add_argument("--selftest", nargs="?", const="all",
                    help="run self-tests: all or comma list of a,b,c,d,e")
    args = ap.parse_args(argv)

    if args.selftest:
        return run_selftests(args.selftest)

    if not args.fasta or not args.taxmap:
        ap.error("--fasta and --map are required (or use --selftest)")
    name_map = parse_map(args.taxmap)
    report, _ = run_alignment(args.fasta, name_map, args.cap, args.mant, args.json_out)
    v = report["verdict"]
    bf = report["log10_bf_best_vs_second"]
    print(f"L={report['input']['L']}  classes={report['input']['n_pattern_classes']}  "
          f"box_evals={report['box_evals_total']}  wall={report['wall_time_s']:.2f}s")
    if v["status"] == "CERTIFIED":
        print(f"CERTIFIED winner: {v['winner']}  "
              f"{next(t['newick'] for t in report['topologies'] if t['id'] == v['winner'])}")
    else:
        print(f"UNDECIDED; top set {v['top_set']} (leader {v['leader']})")
    lo = "-inf" if bf["lo"] is None else f"{bf['lo']:.3f}"
    hi = "+inf" if bf["hi"] is None else f"{bf['hi']:.3f}"
    print(f"log10 BF {bf['best']} vs {bf['second']}: [{lo}, {hi}]")
    return 0


# ----------------------------------------------------------------------------
# self-tests (spec items a-e); artifacts saved under selftest/
# ----------------------------------------------------------------------------

def _columns_of(seqs_by_idx, L):
    cols = []
    for j in range(L):
        cols.append(tuple(IUPAC[seqs_by_idx[i][j]] for i in range(5)))
    return cols


def _counter_of(seqs_by_idx, L):
    from collections import Counter
    c = Counter()
    for col in _columns_of(seqs_by_idx, L):
        c[canon_column(col)] += 1
    return c


def _exact_all_topologies(seqs_by_idx, L):
    """Exact I_T for all 15 topologies by full monomial expansion (tiny L)."""
    from qe_exact import exact_integral
    cols = _columns_of(seqs_by_idx, L)
    out = {}
    for tp in TOPOLOGIES:
        dense_list = [get_dense(tp, canon_column(c)) for c in cols]
        out[tp.tid] = exact_integral(dense_list)
    return out


def _rand_alignment(rng, L):
    return {i: "".join(rng.choice("ACGT") for _ in range(L)) for i in range(5)}


def st_a():
    """Tiny-L exactness: enclosures bracket the exact rational I_T, all 15
    topologies, for random toy alignments of L=3 and L=5 (one 'N' in the L=5)."""
    import random
    rng = random.Random(20260723)
    results = {}
    payload = {}
    for L in (3, 5):
        aln = _rand_alignment(rng, L)
        if L == 5:
            s = list(aln[2])
            s[2] = "N"          # exercise the gap/ambiguity path
            aln[2] = "".join(s)
        exact = _exact_all_topologies(aln, L)
        _, states = rank_topologies(_counter_of(aln, L), cap=4000)
        rows = {}
        ok_all = True
        for s in states:
            ex = exact[s.topo.tid]
            lo = to_fraction(s.lo)
            hi = to_fraction(s.hi)
            ok = lo <= ex <= hi
            ok_all = ok_all and ok
            rows[s.topo.tid] = {
                "exact": f"{ex.numerator}/{ex.denominator}",
                "exact_float": float(ex),
                "enclosure_lo": float(lo),
                "enclosure_hi": float(hi),
                "brackets_exact": ok,
            }
        payload[f"L{L}"] = {"alignment": {TAXA[i]: aln[i] for i in range(5)},
                            "rows": rows, "all_bracket": ok_all}
        results[f"L{L}"] = ok_all
    (SELFTEST_DIR / "st_a_tinyL.json").write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    assert all(results.values()), f"tiny-L exactness FAILED: {results}"
    return "PASS: enclosures bracket exact I_T for all 15 topologies at L=3 and L=5"


def st_b():
    """Symmetry: the taxon relabeling H->OT->CO->RN->H permutes the 15 exact
    I_T values (exact equality at L=3) and the engine enclosures overlap."""
    import random
    rng = random.Random(20260723)
    aln = _rand_alignment(rng, 3)
    perm = {0: 1, 1: 2, 2: 3, 3: 0, 4: 4}
    aln_p = {perm[i]: aln[i] for i in range(4)}
    aln_p[4] = aln[4]
    exact_a = _exact_all_topologies(aln, 3)
    exact_p = _exact_all_topologies(aln_p, 3)
    mapping = {tp.tid: NEWICK_TO_TID[tp.relabeled_newick(perm)] for tp in TOPOLOGIES}
    assert sorted(mapping.values()) == sorted(mapping.keys())  # a permutation
    for tid, tid_p in mapping.items():
        assert exact_a[tid] == exact_p[tid_p], \
            f"exact symmetry FAILED: {tid} -> {tid_p}"
    _, sa = rank_topologies(_counter_of(aln, 3), cap=3000)
    _, sp = rank_topologies(_counter_of(aln_p, 3), cap=3000)
    by_tid_p = {s.topo.tid: s for s in sp}
    for s in sa:
        t = by_tid_p[mapping[s.topo.tid]]
        assert dy_cmp(s.lo, t.hi) <= 0 and dy_cmp(t.lo, s.hi) <= 0, \
            f"enclosure overlap FAILED: {s.topo.tid} vs {t.topo.tid}"
    payload = {"perm": "H->OT->CO->RN->H, OG fixed",
               "tid_mapping": mapping,
               "exact_equal": True, "enclosures_overlap": True}
    (SELFTEST_DIR / "st_b_symmetry.json").write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return "PASS: relabeling permutes exact I_T (15/15 exact) and enclosures overlap"


def st_c():
    """Uninformative data: L=0 gives I_T = 1 exactly for all 15; an all-gap
    alignment likewise; 100 identical sites give overlapping enclosures and
    an UNDECIDED verdict with all 15 surviving."""
    from collections import Counter
    # L = 0
    rep0, s0 = rank_topologies(Counter(), cap=100)
    for s in s0:
        assert to_fraction(s.lo) == 1 and to_fraction(s.hi) == 1, "L=0 I_T != 1"
    assert rep0["verdict"]["status"] == "UNDECIDED"
    assert len(rep0["verdict"]["top_set"]) == 15
    # all-gap, L=10
    alng = {i: "N" * 10 for i in range(5)}
    repg, sg = rank_topologies(_counter_of(alng, 10), cap=100)
    for s in sg:
        assert to_fraction(s.lo) == 1 and to_fraction(s.hi) == 1, "all-gap I_T != 1"
    # identical sequences, L=100
    import random
    rng = random.Random(20260723)
    shared = "".join(rng.choice("ACGT") for _ in range(100))
    alni = {i: shared for i in range(5)}
    repi, si = rank_topologies(_counter_of(alni, 100), cap=4000)
    assert repi["verdict"]["status"] == "UNDECIDED", repi["verdict"]
    assert len(repi["verdict"]["top_set"]) == 15, repi["verdict"]
    for i in range(15):
        for j in range(i + 1, 15):
            a, b = si[i], si[j]
            assert dy_cmp(a.lo, b.hi) <= 0 and dy_cmp(b.lo, a.hi) <= 0, \
                f"identical-data enclosures fail to overlap: {a.topo.tid},{b.topo.tid}"
    payload = {"L0_all_one": True, "allgap_all_one": True,
               "identical100": {"verdict": repi["verdict"],
                                "pairwise_overlap": True,
                                "box_evals": repi["box_evals_total"]}}
    (SELFTEST_DIR / "st_c_uninformative.json").write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return "PASS: L=0 and all-gap give I_T=1 (15/15); identical-100bp UNDECIDED with all 15 surviving"


SIM_TREE = ((0, 1), (2, 3))                 # ((H,OT),(CO,RN)) rooted on OG edge
# internal branches t ~ 0.32 subs/site (x = 0.65); tips moderate, t ~ 0.17
# (x = 0.8); OG likewise.
SIM_EDGE_X = {0: 0.8, 1: 0.8, 2: 0.8, 3: 0.8, 4: 0.8, 5: 0.65, 6: 0.65}
SIM_SEED = 20260723
SIM_L = 2000
SIM_CAP = 250000        # signal-recovery certification budget (see ENGINE.md)
SIM_FASTA = SELFTEST_DIR / "st_d_sim2000.fasta"


def _make_sim_fasta():
    from qe_exact import simulate_jc, write_fasta
    if not SIM_FASTA.exists():
        seqs = simulate_jc(SIM_TREE, SIM_EDGE_X, SIM_L, SIM_SEED)
        write_fasta(SIM_FASTA, seqs)
    return SIM_FASTA


def st_d():
    """Signal recovery: 2000 bp simulated on ((H,OT),(CO,RN)) with internal
    x=0.65 (t ~ 0.32 subs/site) must yield that topology as CERTIFIED winner."""
    _make_sim_fasta()
    name_map = {t: t for t in TAXA}
    report, _ = run_alignment(SIM_FASTA, name_map, SIM_CAP, MANT_DEFAULT,
                              json_out=SELFTEST_DIR / "st_d_signal.json")
    truth = NEWICK_TO_TID["((H,OT),(CO,RN));"]
    v = report["verdict"]
    assert v["status"] == "CERTIFIED", f"expected CERTIFIED, got {v}"
    assert v["winner"] == truth, f"winner {v['winner']} != generating topology {truth}"
    return (f"PASS: certified winner {truth} = generating topology "
            f"(evals {report['box_evals_total']}, wall {report['wall_time_s']:.2f}s)")


_VOLATILE_KEYS = ("wall_time_s", "table_build_s")


def _strip_volatile(obj):
    if isinstance(obj, dict):
        return {k: _strip_volatile(v) for k, v in obj.items() if k not in _VOLATILE_KEYS}
    if isinstance(obj, list):
        return [_strip_volatile(v) for v in obj]
    return obj


def st_e():
    """Determinism: two CLI runs on the same input produce identical JSON
    modulo wall time."""
    import subprocess
    from qe_exact import simulate_jc, write_fasta
    fasta = SELFTEST_DIR / "st_e_sim400.fasta"
    if not fasta.exists():
        write_fasta(fasta, simulate_jc(SIM_TREE, SIM_EDGE_X, 400, SIM_SEED + 1))
    outs = []
    for k in (1, 2):
        out = SELFTEST_DIR / f"st_e_run{k}.json"
        cmd = [sys.executable, str(Path(__file__).resolve()),
               "--fasta", str(fasta),
               "--map", ",".join(f"{t}={t}" for t in TAXA),
               "--cap", "4000",
               "--json", str(out)]
        subprocess.run(cmd, check=True, capture_output=True)
        outs.append(_strip_volatile(json.loads(out.read_text())))
    assert outs[0] == outs[1], "determinism FAILED: JSON differs between runs"
    return "PASS: identical JSON (modulo wall time) across two CLI runs"


def run_selftests(which):
    SELFTEST_DIR.mkdir(exist_ok=True)
    tests = {"a": st_a, "b": st_b, "c": st_c, "d": st_d, "e": st_e}
    names = list(tests) if which == "all" else [w.strip() for w in which.split(",")]
    summary_path = SELFTEST_DIR / "summary.json"
    summary = {}
    if summary_path.exists():
        try:
            summary = json.loads(summary_path.read_text())
        except ValueError:
            summary = {}
    failed = False
    for nm in names:
        if nm not in tests:
            raise SystemExit(f"unknown selftest {nm!r}; choose from {list(tests)}")
        t0 = time.perf_counter()
        try:
            msg = tests[nm]()
        except AssertionError as exc:
            msg = f"FAIL: {exc}"
            failed = True
        dt = time.perf_counter() - t0
        summary[nm] = {"result": msg, "seconds": round(dt, 2)}
        print(f"[{nm}] ({dt:.1f}s) {msg}")
    summary_path.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
