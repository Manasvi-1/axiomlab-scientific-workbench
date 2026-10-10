"""
phyloexact.bigint -- exact integers of any size, written and built in
sub-quadratic time (stdlib only).

The saturated references (the sup ceiling prod (n_k/N)^{n_k}, the
Dirichlet-multinomial evidences) are exact rationals whose integers carry
about N log10 N decimal digits: 1.2 million at 2.5x10^5 sites, 6 million at
10^6.  Two costs once made them impractical at that scale and are removed
here, for the package's lanes (lanes/saturated.py) and the large-scale rung
(hill/ceiling.py) alike -- ONE implementation both import (the rung loads
this file by path when it runs standalone; nothing here imports phyloexact):

  int_str(x)             the decimal string of an int by divide and conquer
                         on the bit length (x = hi * 2^w + lo, the halves
                         combined in exact decimal arithmetic, whose
                         multiplication is a number-theoretic transform):
                         seconds for millions of digits on every supported
                         interpreter, where the schoolbook conversion is
                         quadratic.  The interpreter's int-to-str digit LIMIT
                         (a parser guard, sys.set_int_max_str_digits) never
                         applies: no str() of a large int is taken.
  power_product(pairs)   prod p^e over (p, e) pairs by a balanced product
                         tree.
  reduced_power_ratio(num_terms, den_terms)
                         the fraction prod a^m / prod b^n in LOWEST TERMS
                         without one gcd of million-digit integers: every
                         base is factorised (trial division -- the bases are
                         site counts, small integers), the prime exponents
                         are cancelled, and numerator and denominator are
                         built coprime by construction.
  factorial_ratio_exponents(...)  prime exponents of rising factorials of
                         integers (Legendre's formula), for the Dirichlet-
                         multinomial normaliser (K a)(K a + 1)...(K a + N - 1).

Every function is exact; int_str is checked against str() below the
schoolbook threshold and by round trip in gate V20.
"""
import decimal
import sys
from fractions import Fraction

__all__ = ["int_str", "power_product", "factorize", "reduced_power_ratio",
           "rising_factorial_exponents", "fraction_from_coprime", "DC_THRESHOLD_BITS"]

DC_THRESHOLD_BITS = 1 << 15        # below this many bits str() is used directly (fast, exact)
_LEAF_BITS = 1024                  # divide-and-conquer leaf: an int this small converts directly


def int_str(x):
    """Decimal string of the exact integer ``x`` (any size, either sign).
    Small values: str().  Large values: divide and conquer on the bit length
    in exact decimal arithmetic (decimal.Inexact trapped, so any rounding
    would raise instead of printing a wrong digit)."""
    if isinstance(x, bool) or not isinstance(x, int):
        raise TypeError(f"int_str: an int is required, not {type(x).__name__}")
    if x < 0:
        return "-" + int_str(-x)
    if x.bit_length() < DC_THRESHOLD_BITS:
        try:
            return str(x)
        except ValueError:          # an interpreter digit limit set below ~9800 digits: take the exact D&C path
            pass
    D = decimal.Decimal
    pow2 = {}

    def w2pow(w):
        r = pow2.get(w)
        if r is None:
            r = D(1 << w) if w <= _LEAF_BITS else w2pow(w >> 1) * w2pow(w - (w >> 1))
            pow2[w] = r
        return r

    def inner(v, w):
        if w <= _LEAF_BITS:
            return D(v)
        w2 = w >> 1
        return inner(v & ((1 << w2) - 1), w2) + inner(v >> w2, w - w2) * w2pow(w2)

    with decimal.localcontext() as ctx:
        ctx.prec = decimal.MAX_PREC
        ctx.Emax = decimal.MAX_EMAX
        ctx.Emin = decimal.MIN_EMIN
        ctx.traps[decimal.Inexact] = True
        ctx.traps[decimal.Rounded] = True
        r = inner(x, x.bit_length())
    s = str(r)
    if not s.isdigit():             # an exponent form can never arise for an exact integer; refuse rather than emit one
        raise ArithmeticError("int_str: the exact decimal conversion did not produce a digit string")
    return s


def digit_count(x):
    """Number of decimal digits of |x| (exact)."""
    return len(int_str(abs(x))) if x else 1


def power_product(pairs):
    """prod base^exp over (base, exp) pairs (exp >= 0), by a balanced
    product tree (the operands of each multiplication kept the same size:
    the sub-quadratic multiplication then dominates, not a long chain of
    lopsided products)."""
    xs = [pow(int(b), int(e)) for b, e in pairs if e]
    if not xs:
        return 1
    while len(xs) > 1:
        ys = [xs[i] * xs[i + 1] for i in range(0, len(xs) - 1, 2)]
        if len(xs) % 2:
            ys.append(xs[-1])
        xs = ys
    return xs[0]


_FACTOR_CACHE = {}


def factorize(n):
    """{prime: exponent} of the positive int n by trial division (n is a
    site or pattern count: trial division to sqrt(n) is a few thousand
    steps at most for any alignment)."""
    n = int(n)
    if n < 1:
        raise ValueError("factorize: a positive integer is required")
    f = _FACTOR_CACHE.get(n)
    if f is not None:
        return f
    out, m, p = {}, n, 2
    while p * p <= m:
        while m % p == 0:
            out[p] = out.get(p, 0) + 1
            m //= p
        p += 1 if p == 2 else 2
    if m > 1:
        out[m] = out.get(m, 0) + 1
    if len(_FACTOR_CACHE) < 65536:
        _FACTOR_CACHE[n] = out
    return out


def _add_power_exponents(acc, base, times, sign):
    """acc[p] += sign * times * v_p(base) for every prime p of base."""
    if times and base > 1:
        for p, k in factorize(base).items():
            acc[p] = acc.get(p, 0) + sign * times * k


def rising_factorial_exponents(acc, a, m, sign):
    """acc[p] += sign * v_p( a (a+1) ... (a+m-1) ) for integer a >= 1, m >= 0:
    the rising factorial is (a+m-1)! / (a-1)!, so Legendre's formula gives
    each prime's exponent without forming the product."""
    a, m = int(a), int(m)
    if m <= 0:
        return
    hi, lo = a + m - 1, a - 1

    def legendre(nf, p):
        e, q = 0, p
        while q <= nf:
            e += nf // q
            q *= p
        return e
    for p in _primes_up_to(hi):
        e = legendre(hi, p) - legendre(lo, p)
        if e:
            acc[p] = acc.get(p, 0) + sign * e


_PRIME_CACHE = {"limit": 1, "primes": []}


def _primes_up_to(n):
    """The primes <= n (sieve, cached and extended on demand)."""
    if n <= _PRIME_CACHE["limit"]:
        ps = _PRIME_CACHE["primes"]
        # bisect without importing bisect: the list is short relative to the work it feeds
        lo, hi = 0, len(ps)
        while lo < hi:
            mid = (lo + hi) // 2
            if ps[mid] <= n:
                lo = mid + 1
            else:
                hi = mid
        return ps[:lo]
    sieve = bytearray([1]) * (n + 1)
    sieve[0:2] = b"\x00\x00"
    i = 2
    while i * i <= n:
        if sieve[i]:
            sieve[i * i::i] = bytearray(len(range(i * i, n + 1, i)))
        i += 1
    ps = [i for i in range(2, n + 1) if sieve[i]]
    _PRIME_CACHE["limit"], _PRIME_CACHE["primes"] = n, ps
    return ps


def fraction_from_coprime(num, den):
    """A Fraction from a numerator and denominator KNOWN coprime (den > 0),
    without the gcd Fraction() would take (quadratic on million-digit
    integers)."""
    if den <= 0:
        raise ValueError("fraction_from_coprime: the denominator must be positive")
    if hasattr(Fraction, "_from_coprime_ints"):           # CPython 3.12+
        return Fraction._from_coprime_ints(num, den)
    try:
        return Fraction(num, den, _normalize=False)         # CPython <= 3.11
    except TypeError:                                       # pragma: no cover - an implementation without either door
        return Fraction(num, den)


def fraction_from_exponents(acc):
    """The reduced Fraction prod p^acc[p] (exponents of either sign)."""
    num = power_product((p, e) for p, e in acc.items() if e > 0)
    den = power_product((p, -e) for p, e in acc.items() if e < 0)
    return fraction_from_coprime(num, den)


def reduced_power_ratio(num_terms, den_terms):
    """prod a^m over num_terms (a, m) divided by prod b^n over den_terms
    (b, n), as a Fraction in lowest terms, built coprime by construction
    (prime exponents cancelled before any big integer is formed).  The sup
    ceiling prod n_k^{n_k} / N^N is reduced_power_ratio([(n_k, n_k)...], [(N, N)])."""
    acc = {}
    for a, m in num_terms:
        _add_power_exponents(acc, int(a), int(m), +1)
    for b, n in den_terms:
        _add_power_exponents(acc, int(b), int(n), -1)
    return fraction_from_exponents(acc)
