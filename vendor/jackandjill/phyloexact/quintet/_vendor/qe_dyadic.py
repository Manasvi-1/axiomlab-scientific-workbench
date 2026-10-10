"""qe_dyadic.py -- exact outward-rounded dyadic-rational arithmetic for the quintet engine.

A nonnegative value is represented as a pair (m, e) of Python ints meaning m * 2**e,
m >= 0.  The canonical zero is (0, 0).

Two usage regimes share the representation:
  * "dyadic bounds": mantissa m kept to <= mant bits by OUTWARD rounding
    (floor for lower bounds, ceil for upper bounds).  Used for per-box
    likelihood bounds, powers and products.
  * "accumulators": exact sums/differences of dyadic bounds; the mantissa is
    allowed to grow (exact, no rounding).  Used for per-topology integral totals
    so that adding and removing box contributions never loses certification.

All rounding here is directional and exact-integer; no floating point enters
any certified quantity.  Floats appear only in `log10_of` (reporting), whose
callers must add outward slack.
"""

import math
from fractions import Fraction

MANT_DEFAULT = 96
ZERO = (0, 0)
ONE = (1, 0)

LOG10_2 = math.log10(2.0)


def dy_floor(m, e, mant=MANT_DEFAULT):
    """Round m*2**e DOWN to a mantissa of <= mant bits. m >= 0."""
    if m == 0:
        return ZERO
    b = m.bit_length()
    if b > mant:
        s = b - mant
        m >>= s
        e += s
    if m == 0:
        return ZERO
    return (m, e)


def dy_ceil(m, e, mant=MANT_DEFAULT):
    """Round m*2**e UP to a mantissa of <= mant bits. m >= 0."""
    if m == 0:
        return ZERO
    b = m.bit_length()
    if b > mant:
        s = b - mant
        m = (m + (1 << s) - 1) >> s
        e += s
        if m.bit_length() > mant:
            # ceil overflowed to 2**mant exactly; renormalize (exact shift).
            assert m & 1 == 0
            m >>= 1
            e += 1
    return (m, e)


def dy_mul_floor(a, b, mant=MANT_DEFAULT):
    return dy_floor(a[0] * b[0], a[1] + b[1], mant)


def dy_mul_ceil(a, b, mant=MANT_DEFAULT):
    return dy_ceil(a[0] * b[0], a[1] + b[1], mant)


def dy_pow_floor(x, n, mant=MANT_DEFAULT):
    """Lower bound of x**n, x >= 0, integer n >= 0. Square-and-multiply,
    flooring after every product (valid: all factors nonnegative, product
    monotone in each factor)."""
    if n == 0:
        return ONE
    r = ONE
    base = x
    while True:
        if n & 1:
            r = dy_mul_floor(r, base, mant)
        n >>= 1
        if not n:
            return r
        base = dy_mul_floor(base, base, mant)


def dy_pow_ceil(x, n, mant=MANT_DEFAULT):
    if n == 0:
        return ONE
    r = ONE
    base = x
    while True:
        if n & 1:
            r = dy_mul_ceil(r, base, mant)
        n >>= 1
        if not n:
            return r
        base = dy_mul_ceil(base, base, mant)


def dy_cmp(a, b):
    """Compare two nonnegative (m,e) values exactly: -1, 0, +1.
    Fast path on the position of the leading bit; exact shift-compare only
    when leading-bit positions coincide (then shifts are small)."""
    ma, ea = a
    mb, eb = b
    if ma == 0:
        return -1 if mb else 0
    if mb == 0:
        return 1
    la = ea + ma.bit_length()
    lb = eb + mb.bit_length()
    if la != lb:
        return -1 if la < lb else 1
    e = ea if ea < eb else eb
    x = ma << (ea - e)
    y = mb << (eb - e)
    if x < y:
        return -1
    if x > y:
        return 1
    return 0


def acc_add(a, b):
    """Exact sum of two (m,e) values."""
    ma, ea = a
    mb, eb = b
    if ma == 0:
        return b
    if mb == 0:
        return a
    e = ea if ea < eb else eb
    return ((ma << (ea - e)) + (mb << (eb - e)), e)


def acc_sub(a, b):
    """Exact difference a - b, asserting a >= b."""
    ma, ea = a
    mb, eb = b
    if mb == 0:
        return a
    e = ea if ea < eb else eb
    m = (ma << (ea - e)) - (mb << (eb - e))
    assert m >= 0, "accumulator went negative -- bookkeeping bug"
    return (m, e) if m else ZERO


def dy_add_ceil(a, b, mant=MANT_DEFAULT):
    """Upper bound of a + b (both nonnegative)."""
    m, e = acc_add(a, b)
    return dy_ceil(m, e, mant)


def dy_div_int_ceil(a, k, mant=MANT_DEFAULT):
    """Upper bound of a / k for nonnegative dyadic a and positive int k."""
    m, e = a
    if m == 0:
        return ZERO
    q = -((-(m << mant)) // k)         # ceil division
    return dy_ceil(q, e - mant, mant)


def dy_recip_ceil(a, mant=MANT_DEFAULT):
    """Upper bound of 1 / a for positive dyadic a."""
    m, e = a
    assert m > 0
    K = m.bit_length() + mant
    q = -((-(1 << K)) // m)            # ceil(2^K / m)
    return dy_ceil(q, -K - e, mant)


def dy_one_minus_floor(q, mant=MANT_DEFAULT):
    """Lower bound of 1 - q for dyadic q in [0, 1]; exact subtraction then
    floor.  Returns ZERO if the result is not positive."""
    m, e = q
    if m == 0:
        return ONE
    if e >= 0:
        # q >= 1 unless m == 0
        return ZERO
    diff = (1 << (-e)) - m
    if diff <= 0:
        return ZERO
    return dy_floor(diff, e, mant)


def ceil_int(a):
    """Smallest integer >= m * 2**e for nonnegative dyadic a."""
    m, e = a
    if m == 0:
        return 0
    if e >= 0:
        return m << e
    return -((-m) >> (-e))


def exp_upper(q, mant=MANT_DEFAULT):
    """Certified upper bound of exp(q) for nonnegative dyadic q:
    exp(q) <= (1 - q/k)^(-k) for any integer k > q  [from e^{-x} >= 1-x].
    k = 2*ceil(q) + 2 keeps the base >= ~1/2."""
    if q[0] == 0:
        return ONE
    k = 2 * ceil_int(q) + 2
    base = dy_one_minus_floor(dy_div_int_ceil(q, k, mant), mant)
    assert base[0] > 0, "exp_upper base collapsed (k too small?)"
    return dy_recip_ceil(dy_pow_floor(base, k, mant), mant)


def exp_lower(q, mant=MANT_DEFAULT):
    """Certified lower bound of exp(-q) for nonnegative dyadic q:
    exp(-q) >= (1 - q/k)^k for any integer k >= q  [same inequality].
    Returns ZERO when the bound degenerates."""
    if q[0] == 0:
        return ONE
    k = 2 * ceil_int(q) + 2
    base = dy_one_minus_floor(dy_div_int_ceil(q, k, mant), mant)
    if base[0] == 0:
        return ZERO
    return dy_pow_floor(base, k, mant)


def log2_key(a):
    """Integer key ~ ceil(log2(value)): e + bitlength(m).  For heap priorities
    and fast width comparisons only (never certification)."""
    m, e = a
    if m == 0:
        return None
    return e + m.bit_length()


def log10_of(a):
    """float ~ log10(m * 2**e), relative error ~1e-15; callers add outward
    slack before reporting.  None for zero (log10 = -inf)."""
    m, e = a
    if m == 0:
        return None
    b = m.bit_length()
    if b > 53:
        s = b - 53
        return math.log10(m >> s) + (s + e) * LOG10_2
    return math.log10(m) + e * LOG10_2


def to_fraction(a):
    m, e = a
    if e >= 0:
        return Fraction(m << e, 1)
    return Fraction(m, 1 << (-e))


def fmt(a):
    """Exact compact string 'm*2^e'."""
    return f"{a[0]}*2^{a[1]}"
