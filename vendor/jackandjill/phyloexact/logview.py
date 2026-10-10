"""Directed-rounded float views of exact logarithms (stdlib only).

An exact register's endpoints are rationals p/q; a document reader wants
floats.  The libm view ``math.log(p) - math.log(q)`` is two roundings of
numbers hundreds of nats in magnitude and lands several ulps off the true
ln(p/q) on either side, so a pair of such views need not enclose the value
they display.  The views here are DIRECTED: ``ln_down(p, q) <= ln(p/q) <=
ln_up(p, q)`` ALWAYS, each at most two ulps from the true logarithm; the
POINT view ``ln_nearest(p, q)`` is the double nearest the true logarithm
and always lies inside that directed pair.

Method: ln(p/q) in ``decimal`` at DIGITS significant digits -- as ln p -
ln q (each logarithm correctly rounded at that precision) or, when p/q is
within 5e-4 of 1, as the series 2 atanh((p-q)/(p+q)) on the exactly formed
quotient (so the value keeps full RELATIVE precision where the difference
of two logarithms would cancel) -- with an ABSOLUTE rounding allowance
derived from the magnitudes that entered (10^-(DIGITS-3) x (|ln p| + |ln q|
+ |ln p/q|): above the two roundings whatever the cancellation).  A
directed view is the nearest double of the value widened by the allowance,
compared EXACTLY (Decimal(float) is exact) and moved one ulp outward
(math.nextafter) while it is not on the wanted side of the widened value;
the point view is CPython's correctly rounded float() of the decimal value.
No mpmath, no flint: the exact registers' float views must render on the
stdlib host.
"""
import decimal
import math
from fractions import Fraction

DIGITS = 60                       # working precision of the decimal logarithms
_CTX = decimal.Context(prec=DIGITS, Emax=decimal.MAX_EMAX, Emin=decimal.MIN_EMIN)
_REL = decimal.Decimal(10) ** -(DIGITS - 3)        # allowance per unit magnitude of the operands
_SERIES_BELOW = Fraction(1, 2000)                  # |p-q|/(p+q) below this: the atanh series


def _ln(p, q):
    """(d, slack): ln(p/q) for positive integers p, q as a Decimal at DIGITS
    digits, and an absolute allowance >= its total rounding error."""
    p, q = int(p), int(q)
    if p == q:
        return decimal.Decimal(0), decimal.Decimal(0)
    if Fraction(abs(p - q), p + q) < _SERIES_BELOW:
        # 2 atanh(x), x = (p-q)/(p+q): x formed by ONE correctly rounded
        # division of exact integers (full relative precision), the odd
        # series summed until its terms pass below the working precision
        x = _CTX.divide(decimal.Decimal(p - q), decimal.Decimal(p + q))
        x2 = _CTX.multiply(x, x)
        term, total, k = x, x, 1
        while True:
            term = _CTX.multiply(term, x2)
            k += 2
            inc = _CTX.divide(term, decimal.Decimal(k))
            new = _CTX.add(total, inc)
            if new == total:
                break
            total = new
        d = _CTX.multiply(total, decimal.Decimal(2))
        # |x| < 5e-4: under 12 terms, each operation correctly rounded to
        # DIGITS digits -- the relative error is a small multiple of
        # 10^-DIGITS; the allowance below is three orders above it
        return d, _CTX.multiply(_CTX.abs(d), _REL)
    lp, lq = _CTX.ln(decimal.Decimal(p)), _CTX.ln(decimal.Decimal(q))
    d = _CTX.subtract(lp, lq)
    # two correctly rounded logarithms (half an ulp of THEIR magnitude each)
    # and one subtraction: the allowance scales with what entered, not with
    # what is left after cancellation
    slack = _CTX.multiply(_CTX.add(_CTX.add(_CTX.abs(lp), _CTX.abs(lq)), _CTX.abs(d)), _REL)
    return d, slack


def _ln_decimal(p, q):
    """ln(p/q) for positive integers p, q as a Decimal at DIGITS digits."""
    return _ln(p, q)[0]


def _directed(d, direction, slack):
    """The double on the ``direction`` side (-1 below, +1 above) of the
    Decimal ``d`` widened by ``slack``."""
    target = _CTX.subtract(d, slack) if direction < 0 else _CTX.add(d, slack)
    f = float(target)                              # nearest double of the widened value
    if math.isinf(f):
        return f
    exact = decimal.Decimal(f)                     # exact binary -> decimal
    if direction < 0:
        while exact > target:
            f = math.nextafter(f, -math.inf); exact = decimal.Decimal(f)
    else:
        while exact < target:
            f = math.nextafter(f, math.inf); exact = decimal.Decimal(f)
    return f


def _positive(p, q, name):
    p, q = int(p), int(q)
    if p <= 0 or q <= 0:
        raise ValueError(f"{name} needs a positive rational")
    return p, q


def ln_down(p, q=1):
    """A double <= ln(p/q) (p, q positive integers), at most two ulps below it."""
    p, q = _positive(p, q, "ln_down")
    if p == q:
        return 0.0
    d, slack = _ln(p, q)
    return _directed(d, -1, slack)


def ln_up(p, q=1):
    """A double >= ln(p/q) (p, q positive integers), at most two ulps above it."""
    p, q = _positive(p, q, "ln_up")
    if p == q:
        return 0.0
    d, slack = _ln(p, q)
    return _directed(d, +1, slack)


def ln_nearest(p, q=1):
    """The double NEAREST to ln(p/q) (p, q positive integers): CPython's
    correctly rounded float() of the DIGITS-digit decimal logarithm, which
    is the correctly rounded logarithm itself except within the allowance
    of a rounding midpoint (relative 10^-(DIGITS-3) of the operand
    magnitudes), and which ALWAYS lies inside the directed pair
    [ln_down(p, q), ln_up(p, q)] (the pair encloses the widened decimal
    value, so its nearest double cannot fall outside it; the clamp is a
    guard, not a correction).  The POINT view an exact register prints (an
    R1 ln Z, an exact Bayes factor's logarithm); never a bound."""
    p, q = _positive(p, q, "ln_nearest")
    if p == q:
        return 0.0
    d, slack = _ln(p, q)
    f = float(d)
    return min(max(f, _directed(d, -1, slack)), _directed(d, +1, slack))


def encloses(lo_float, hi_float, lo, hi):
    """True iff the float pair encloses the exact pair: lo_float <= ln(lo)
    and ln(hi) <= hi_float, decided EXACTLY (the doubles as exact decimals
    against the DIGITS-digit logarithms widened by their allowance -- a
    double nearer than the allowance to the true logarithm on the wrong side
    cannot occur for the directed views, which sit outside the widened
    value by construction)."""
    lo, hi = _frac(lo), _frac(hi)
    if lo > 0:
        dl, sl = _ln(lo.numerator, lo.denominator)
    okl = (lo <= 0 and lo_float == -math.inf) or (lo > 0 and math.isfinite(lo_float) and
                                                  decimal.Decimal(lo_float) <= _CTX.add(dl, sl))
    okh = False
    if hi > 0 and math.isfinite(hi_float):
        dh, sh = _ln(hi.numerator, hi.denominator)
        okh = decimal.Decimal(hi_float) >= _CTX.subtract(dh, sh)
    return bool(okl and okh)


def ln_interval(lo, hi):
    """(ln_down(lo), ln_up(hi)) for exact positive rationals lo <= hi (any
    of Fraction / 'num/den' string / int): a float pair that ENCLOSES
    [ln lo, ln hi].  lo <= 0 gives -inf for the lower view."""
    lo, hi = _frac(lo), _frac(hi)
    l = ln_down(lo.numerator, lo.denominator) if lo > 0 else -math.inf
    h = ln_up(hi.numerator, hi.denominator) if hi > 0 else -math.inf
    return l, h


def _frac(x):
    if isinstance(x, Fraction):
        return x
    if isinstance(x, str):
        return Fraction(x.strip())
    return Fraction(x)
