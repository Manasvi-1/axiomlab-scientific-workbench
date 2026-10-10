"""qe_centered.py -- centered (first-order Taylor + certified remainder)
enclosure of f_T = prod_c P_c^{n_c} on a box, for the quintet engine.

WHY.  The base enclosure required by the layer-two spec bounds f on a box by
prod_c [min_B P_c]^{n_c} .. prod_c [max_B P_c]^{n_c}.  Each per-class range is
EXACT (multilinear vertex extrema), but the product discards the correlation
between classes: near the likelihood peak the gradient sum
grad log f = sum_c n_c grad log P_c vanishes, while the product bound pays
sum_c n_c |grad log P_c| -- no cancellation.  Its box-width in nats scales as
(box side) * L * kappa, so certifying realistic alignments would need ~1e8+
boxes (measured: single-topology width still ~690 orders of magnitude after
60000 evaluations at L=2000).  The centered form below preserves the
cancellation and converges quadratically near the peak.  The engine computes
BOTH enclosures per box and intersects them; each is a theorem, so the
intersection is certified.

STATEMENT (upper bound).  Let B = prod_i [lo_i, hi_i] with midpoint m and
half-widths r_i.  Every P_c is multilinear, so it has the exact finite Taylor
form
    P_c(x) = sum_S T^c_S prod_{i in S} (x_i - m_i),
with T^c_S = mixed partial of P_c at m (exact rationals; computed by an
integer shift transform).  Write T0_c = P_c(m) > 0 and, with |x_i - m_i| <= r_i,
    R_c = sum_{|S|>=2} |T^c_S| prod_{i in S} r_i,      rho_c = R_c / T0_c,
    u_c(x) = P_c(x)/P_c(m) - 1,
    l_c(x) = sum_i (T^c_i/T0_c)(x_i - m_i),   so |u_c - l_c| <= rho_c.
Let Lambda_i = sum_c n_c T^c_i / T0_c  (SIGNED sum -- the cancellation),
    S1 = sum_i r_i |Lambda_i|,   P = sum_c n_c rho_c.
Where f > 0, log(1+u) <= u gives
    log f(x) - log f(m) = sum_c n_c log(1+u_c) <= sum_c n_c (l_c + rho_c)
                        <= S1 + P =: Q+ ;
where f(x) = 0 the bound is trivial.  Hence  max_B f <= f(m) * exp(Q+).
This holds UNCONDITIONALLY (u_c > -1 wherever f > 0), for every class.

The corresponding LOWER bound needs no centered form at all: f is
coordinatewise log-concave (each P_c is affine and nonnegative in each
variable on the box, and a nonnegative affine function that vanishes at an
interior point of a segment vanishes identically on it), so the MINIMUM of f
over a box is attained at a box vertex.  The engine computes that vertex
minimum exactly from the butterfly vertex values (see quintet_engine).

Rational exp bounds (no transcendental arithmetic): for dyadic q >= 0 and
integer k >= 2*ceil(q)+2,   exp(q) <= (1 - q/k)^(-k)   and
exp(-q) >= (1 - q/k)^k,  both from e^{-x} >= 1 - x.  All arithmetic is exact
integers plus outward-rounded dyadics (qe_dyadic); no floats anywhere.
"""

from qe_dyadic import ONE, dy_ceil, dy_mul_ceil, dy_pow_ceil
from qe_model import SCALE_BITS, NPATTERN

_K = 96                       # fixed-point bits for the Lambda accumulators
_NOSCORE = -(10 ** 9)


def _swapbits(m, i):
    if i == 0:
        return m
    b0 = m & 1
    bi = (m >> i) & 1
    m &= ~(1 | (1 << i))
    return m | (bi | (b0 << i))


BITSWAP = [[_swapbits(m, i) for m in range(NPATTERN)] for i in range(7)]

# original variable sitting at swapped bit b when the split variable is i
VAR_OF_BIT = []
for _i in range(7):
    row = list(range(7))
    row[0], row[_i] = row[_i], row[0]
    VAR_OF_BIT.append(tuple(row))

_MASKS_NO_BIT = [[m for m in range(NPATTERN) if not (m >> b) & 1] for b in range(7)]
_SINGLE = [1 << b for b in range(7)]
_HIGHER = [m for m in range(NPATTERN) if bin(m).count("1") >= 2]
_LOWBIT_INDEX = [0] * NPATTERN
for _m in range(1, NPATTERN):
    _LOWBIT_INDEX[_m] = (_m & -_m).bit_length() - 1


def _shift_of_mask(rexp_bit):
    """shift_of_mask[m] = SH - sum_{b in m} rexp_bit[b], SH = sum rexp_bit."""
    SH = sum(rexp_bit)
    out = [0] * NPATTERN
    out[0] = SH
    for m in range(1, NPATTERN):
        b = _LOWBIT_INDEX[m]
        out[m] = out[m & (m - 1)] - rexp_bit[b]
    return SH, out


class CenteredAcc:
    """Per-box accumulator: f(m) upper bound, signed Lambda gradient interval
    (fixed-point, 2^-_K), and per-variable |gradient| totals for split scores."""
    __slots__ = ("fm_hi", "lam_lo", "lam_hi", "a1")

    def __init__(self):
        self.fm_hi = ONE
        self.lam_lo = [0] * 7
        self.lam_hi = [0] * 7
        self.a1 = [0] * 7


def ingest_class(T, n, varof, shift_mask, SH, E_shift, acc, mant):
    """Fold one class's Taylor array T (ints, denominator 2^E_shift):
    Lambda_v += n * dP/dx_v(m) / P(m) (directed fixed-point interval),
    a1_v += |same| (for split scores), f(m) upper product."""
    T0 = T[0]
    assert T0 > 0, "P_c(midpoint) not positive -- transform bug"
    for b in range(7):
        Tb = T[_SINGLE[b]]
        if Tb:
            num = n * Tb
            v = varof[b]
            acc.lam_lo[v] += (num << _K) // T0
            acc.lam_hi[v] += -(((-num) << _K) // T0)
            a = num if num > 0 else -num
            acc.a1[v] += -(((-a) << _K) // T0)
    acc.fm_hi = dy_mul_ceil(acc.fm_hi,
                            dy_pow_ceil(dy_ceil(T0, -E_shift, mant), n, mant), mant)


def split_scores(acc, rexp):
    """Per-variable split scores: ~log2 of each variable's first-order width
    contribution (deterministic ints)."""
    scores = []
    for v in range(7):
        a1v = acc.a1[v]
        scores.append(a1v.bit_length() - _K - rexp[v] if a1v else _NOSCORE)
    return tuple(scores)


LAM_K = _K


def geometry_single(lo_nums, depths):
    """(varof, rexp, rexp_bit->shift tables, SH, E_shift) for a single box in
    plain layout (bit b = variable b)."""
    rexp = [depths[v] + 1 for v in range(7)]
    varof = tuple(range(7))
    SH, shift_mask = _shift_of_mask(rexp)
    E_shift = SCALE_BITS + sum(rexp)
    return varof, rexp, shift_mask, SH, E_shift


def taylor_single(dense, lo_nums, depths):
    """Integer Taylor array of one class at the box midpoint (plain layout)."""
    T = list(dense)
    for b in range(7):
        d1 = depths[b] + 1
        t = 2 * lo_nums[b] + 1
        bit = 1 << b
        for m in _MASKS_NO_BIT[b]:
            A = T[m]
            Bc = T[m | bit]
            T[m] = (A << d1) + t * Bc
            T[m | bit] = Bc << d1
    return T


def geometry_children(lo_nums, depths, i):
    """Geometry tables for the two children of bisecting variable i, in the
    bit-swapped layout (bit 0 <-> variable i).  Both children share them."""
    varof = VAR_OF_BIT[i]
    rexp = [depths[v] + 1 for v in range(7)]
    rexp[i] = depths[i] + 2
    rexp_bit = [rexp[varof[b]] for b in range(7)]
    SH, shift_mask = _shift_of_mask(rexp_bit)
    d1i = depths[i] + 2
    E_shift = SCALE_BITS + sum(depths[varof[b]] + 1 for b in range(1, 7)) + d1i
    return varof, rexp, shift_mask, SH, E_shift


def taylor_children(dense_sw, lo_nums, depths, i):
    """Integer Taylor arrays of one class at BOTH child midpoints (shared
    prefix over the six non-split variables)."""
    varof = VAR_OF_BIT[i]
    pre = list(dense_sw)
    for b in range(6, 0, -1):
        v = varof[b]
        d1 = depths[v] + 1
        t = 2 * lo_nums[v] + 1
        bit = 1 << b
        for m in _MASKS_NO_BIT[b]:
            A = pre[m]
            Bc = pre[m | bit]
            pre[m] = (A << d1) + t * Bc
            pre[m | bit] = Bc << d1
    d1i = depths[i] + 2
    out = []
    for t_mid in (4 * lo_nums[i] + 1, 4 * lo_nums[i] + 3):
        T = [0] * NPATTERN
        for m in _MASKS_NO_BIT[0]:
            A = pre[m]
            Bc = pre[m | 1]
            T[m] = (A << d1i) + t_mid * Bc
            T[m | 1] = Bc << d1i
        out.append(T)
    return out
