"""Free-parameter R2 enclosure -- HKY85 with kappa FREE under its declared
prior (the certified integral over kappa AND the five branch lengths), the
base frequencies pinned at an exact rational point (1/4 each, or the
rationalized maximum-likelihood point).  RIGOR_FREE_KAPPA.md beside this
file carries the bound chain; this docstring is the map.

    Z = int_0^inf Z(kappa) p(kappa) dkappa,
    Z(kappa) = int_{[0,1]^5} prod_sites P(col | u, kappa) du,
    p = LogNormal(mu = 1.0, sigma = 1.25) density (the zoo's declared
        kappa prior; lanes/zoo.py), branch prior t_e ~ iid Exp(4/3)
        absorbed exactly by u_e = exp(-4 t_e / 3) (package standard).

The enclosure is assembled from three certified pieces:

  (i)   a partition of [0, inf) into kappa-boxes with EXACT rational
        endpoints (placement of the endpoints is a float heuristic --
        prior quantiles -- but the endpoints themselves are exact and the
        tiling is checked as a Fraction identity at assembly);
  (ii)  on each kappa-box, an enclosure of Z(kappa) UNIFORM over the box:
        the v3 per-box bound chain of the pinned engine
        (pins/phylo_r2_enclosure/enclosure_v3.py: second-order centered
        forms integrated exactly per axis, log-u charts, corner-monotone
        positivity, the exact-Fraction u-partition identity) is driven
        with transition-matrix and derivative balls that contain the true
        values for EVERY (u, kappa) in (u-box) x (kappa-box).  Those balls
        come from the HKY85 closed form, P = A + B u^{e1} + C u^{e2_j},
        whose coefficients A, B, C are exact rationals in pi (no kappa in
        them) and whose exponents e1(kappa), e2_j(kappa) are Moebius
        functions of kappa -- monotone on a box, so the endpoint values
        enclose them exactly -- and u^e is monotone in u and in e
        separately, so the four corner balls enclose its range;
  (iii) the prior mass of each kappa-box as a certified arb ball
        (LogNormal CDF differences through arb's erf), bounded outward to
        exact rationals; the tails [0, kappa_1] and [kappa_n, inf) are
        boxes like the others (their exponent intervals take the exact
        Moebius limits at 0 and at infinity).

Every bound is an arb ball or an exact fmpq/Fraction; floats appear only
in scheduling (which box to split next, when to stop) and never in a
bound.  The label follows the measured lower endpoint (SPEC rule 3): 'R2'
iff the certified lower endpoint of the assembled total is positive.

The pinned engine files are never modified: the per-box forms are called
on their loaded module graph with the transition-matrix layer supplied at
runtime (v1._pmats / v3._dmats overrides inside the worker initializer),
exactly as lanes.r2v3 overrides the pinned point.  The per-box bound
chain does not depend on HOW its P / D1 / D2 balls were produced, only
on the balls containing the true values over the box; the RIGOR note
states this dependence explicitly.

Refusal ORDER at this lane's entry, free_kappa_enclosure (gate V34
asserts it with python-flint present and masked): the cheap argument
preflights come FIRST -- a malformed n_kappa (check_n_kappa: ValueError
naming n_kappa), a malformed pi (ValueError naming pi), a kappa partition
that does not tile [0, inf) (ValueError), a malformed clock or leaves
budget (ValueError naming minutes / max_leaves) -- so a caller learns
about a bad argument regardless of python-flint; the pin shas come next
(every pin the certificate will carry, preflighted BEFORE the flint
import so an edited lane refuses at the pin layer on every host), then
the capability refusal for a WELL-FORMED request (RegisterUnavailable
naming python-flint and the install), then the fork start method.

The front door evidence() shares the argument preflights (check_n_kappa;
in the 'ml' pi mode check_ml_pi_bases, so an unusable dataset is named
regardless of python-flint) but NOT the pin-before-capability order: its
router refuses a well-formed R2 request naming python-flint BEFORE this
lane is entered, so on a host without python-flint the front door never
reaches this lane's pin layer (an edited lane is refused there only once
python-flint is installed).  The pin-before-capability order is a
property of the lane entry, and that is what gate V34 asserts.

Refinement budgets.  The driver refines until its clock (``minutes``) or
its leaves budget (``max_leaves``: u-leaves summed over the kappa-boxes)
is spent, whichever comes first; either may be None (no clock / no
leaves budget) but not both.  The refinement order is deterministic
(a radius heap with a fixed batch, exact arb arithmetic at a fixed
precision), so the partition a leaves budget reaches is a property of
the box and the budget, not of the host or the clock -- the gates use a
leaves budget where a verdict must not depend on the host's speed.
"""
import hashlib
import math
import multiprocessing
import os
import time
from fractions import Fraction

from ._pins import load_pinned, engine_id, pin_path, pin_sha256, scratch_dir
from ._pool import bounded_width as _bounded_width
from ..dataset import TOPO_PERM, file_sha256

# the declared kappa prior (lanes/zoo.py: the BEAST2 BEAUti default)
KAPPA_MU = Fraction(1)
KAPPA_SIGMA = Fraction(5, 4)
KAPPA_PRIOR = "kappa ~ LogNormal(mu=1.0, sigma=1.25) in ln-space (BEAST2 BEAUti default; the zoo's declared prior)"
Z_CUT = 6                 # default kappa-grid span in prior standard scores
N_KAPPA_DEFAULT = 16      # interior kappa-boxes (plus two tails)
N_KAPPA_MAX = 1024        # the ceiling the driver honours: every interior box is
#                           built (its endpoints rationalized, its _KBox) BEFORE
#                           the deadline is read, so a count above it is refused
#                           BY NAME at check_n_kappa (never an unbounded
#                           partition; gate V34)
MAX_LEAVES_CAP = 10 ** 7  # the largest leaves budget the driver accepts (a budget
#                           above it is refused by name at check_budgets: never an
#                           unbounded refinement from a caller's integer)
MASS_PREC = 256           # arb precision of the prior-mass balls

_B = {"A": 0, "C": 1, "G": 2, "T": 3}
_PUR = (True, False, True, False)      # A, C, G, T
_REQUIRES = ("python-flint is required for R2 (arb ball arithmetic)",
             "pip install python-flint", "flint")     # (reason, unlock, the capability class)

HERE = os.path.dirname(os.path.abspath(__file__))
RIGOR_NOTE = os.path.join(HERE, "RIGOR_FREE_KAPPA.md")


def lane_file_id():
    """This lane's own file identity (path + content hash) -- the bytes
    that ran; the certificate's identity is the PIN of this file
    (free_r2_lane, lane_id), so an edited lane refuses at the pin layer."""
    return {"path": os.path.abspath(__file__), "sha256": file_sha256(__file__)}


def rigor_doc():
    """The lane's rigor note, resolved through its pin (free_r2_rigor:
    sha-verified against the table before it is recorded)."""
    return {"path": pin_path("free_r2_rigor"), "sha256": pin_sha256("free_r2_rigor")}


# ---------------------------------------------------------------------
# (ii-a) the HKY85 closed form: exact coefficients, exponent intervals
# ---------------------------------------------------------------------

def hky_coefficients(pi):
    """Exact rational coefficient matrices (A, B, C) of the HKY85 closed
    form  P_ij(t) = A_ij + B_ij e^{-beta t} + C_ij e^{-beta(1 + Pi_j(kappa-1)) t}
    with Pi_j = pi_R (j purine) or pi_Y (j pyrimidine):
      i == j              : A = pi_j, B = pi_j (1/Pi_j - 1), C = (Pi_j - pi_j)/Pi_j
      i != j, transition  : A = pi_j, B = pi_j (1/Pi_j - 1), C = -pi_j/Pi_j
      transversion        : A = pi_j, B = -pi_j,             C = 0
    pi: four Fractions summing to 1, all positive.  (Verified against
    expm and symbolically, gate V34(a).)"""
    pi = [Fraction(x) for x in pi]
    assert sum(pi) == 1 and all(x > 0 for x in pi), pi
    piR, piY = pi[0] + pi[2], pi[1] + pi[3]
    A = [[Fraction(0)] * 4 for _ in range(4)]
    Bm = [[Fraction(0)] * 4 for _ in range(4)]
    C = [[Fraction(0)] * 4 for _ in range(4)]
    for i in range(4):
        for j in range(4):
            Pj = piR if _PUR[j] else piY
            A[i][j] = pi[j]
            if i == j:
                Bm[i][j] = pi[j] * (1 / Pj - 1)
                C[i][j] = (Pj - pi[j]) / Pj
            elif _PUR[i] == _PUR[j]:
                Bm[i][j] = pi[j] * (1 / Pj - 1)
                C[i][j] = -pi[j] / Pj
            else:
                Bm[i][j] = -pi[j]
                C[i][j] = Fraction(0)
    return A, Bm, C


def hky_rates(pi, kappa):
    """Exact (beta, [lambda2_j]) at a rational kappa (kappa = None means the
    limit kappa -> inf, kappa = 0 the lower limit): beta = 1/(2(kappa c1 +
    c2)), lambda2_j = beta (1 + Pi_j (kappa - 1)), with c1 = pi_A pi_G +
    pi_C pi_T, c2 = pi_R pi_Y.  Both are Moebius in kappa (a ratio of
    affine functions with a positive denominator on [0, inf)), hence
    monotone on every box: the endpoint values enclose the range."""
    pi = [Fraction(x) for x in pi]
    piR, piY = pi[0] + pi[2], pi[1] + pi[3]
    c1 = pi[0] * pi[2] + pi[1] * pi[3]
    c2 = piR * piY
    if kappa is None:                       # kappa -> inf limits
        beta = Fraction(0)
        lam2 = [(piR if _PUR[j] else piY) / (2 * c1) for j in range(4)]
        return beta, lam2
    kappa = Fraction(kappa)
    beta = 1 / (2 * (kappa * c1 + c2))
    lam2 = [beta * (1 + (piR if _PUR[j] else piY) * (kappa - 1)) for j in range(4)]
    return beta, lam2


def hky_exponent_intervals(pi, ka, kb):
    """Exact interval endpoints of the branch-time rates over the kappa-box
    [ka, kb] (kb None = inf):  lam1 = beta in [lo, hi], lam2_j in [lo, hi]
    for each column j.  Exponents in u = exp(-4t/3) are e = 3 lam / 4.
    Returns dict(lam1=(lo, hi), lam2=[(lo, hi)]*4) of Fractions."""
    ka = Fraction(ka)
    assert ka >= 0 and (kb is None or Fraction(kb) >= ka), (ka, kb)
    b_a, l_a = hky_rates(pi, ka)
    b_b, l_b = hky_rates(pi, kb)
    lam1 = (min(b_a, b_b), max(b_a, b_b))
    lam2 = [(min(l_a[j], l_b[j]), max(l_a[j], l_b[j])) for j in range(4)]
    return {"lam1": lam1, "lam2": lam2}


# ---------------------------------------------------------------------
# (iii) prior masses of kappa-boxes (certified arb balls -> exact bounds)
# ---------------------------------------------------------------------

def _ball_pairs(x):
    """arb ball -> (lo, hi) exact Fractions (outward)."""
    mm, me = x.mid().man_exp()
    rm, re = x.rad().man_exp()
    m = Fraction(int(mm)) * Fraction(2) ** int(me)
    r = Fraction(int(rm)) * Fraction(2) ** int(re)
    return m - r, m + r


def kappa_cdf_ball(kappa, prec=MASS_PREC):
    """Phi((ln kappa - mu)/sigma) as an arb ball; exact 0 at kappa = 0 and
    exact 1 at kappa = None (inf)."""
    from flint import arb, ctx, fmpq
    old = ctx.prec
    ctx.prec = prec
    try:
        if kappa is None:
            return arb(1)
        k = Fraction(kappa)
        if k == 0:
            return arb(0)
        z = (arb(fmpq(k.numerator, k.denominator)).log()
             - arb(fmpq(KAPPA_MU.numerator, KAPPA_MU.denominator))) \
            / arb(fmpq(KAPPA_SIGMA.numerator, KAPPA_SIGMA.denominator))
        return ((z / arb(2).sqrt()).erf() + 1) / 2
    finally:
        ctx.prec = old


def kappa_box_mass(ka, kb, prec=MASS_PREC):
    """Certified prior mass of [ka, kb]: (lo, hi) exact Fractions with
    lo >= 0, hi <= 1, and the arb ball itself."""
    from flint import ctx
    old = ctx.prec
    ctx.prec = prec
    try:
        ball = kappa_cdf_ball(kb, prec) - kappa_cdf_ball(ka, prec)
    finally:
        ctx.prec = old
    lo, hi = _ball_pairs(ball)
    return max(lo, Fraction(0)), min(hi, Fraction(1)), ball


PIN_KEYS = ("r2_enclosure_v3", "r2_enclosure_v2", "r2_enclosure", "r2_rigor_v3",
            "free_r2_lane", "free_r2_rigor")


def preflight_pins():
    """Preflight every pin a free-kappa certificate will carry (the four
    engine pins the driver loads and the lane's own two) -- PinIntegrityError
    by name from the pin layer, BEFORE any compute.  Called by the lane
    entry (free_kappa_enclosure) and by the front door's 'ml' pi route
    BEFORE its ML fit (evidence._run_r2_free), so an edited lane refuses at
    the pin layer on every route before a single evaluation is spent."""
    for key in PIN_KEYS:
        pin_path(key)


def check_n_kappa(n_kappa):
    """The interior kappa-box count the front door and the driver accept: a
    positive integer (any numbers.Integral -- numpy integers included; bool
    excluded) or a real number that IS a finite integer value (a numpy
    float included).  inf, -inf, nan, a non-integer value, a non-number
    and anything else are a ValueError naming the value and the unlock
    (never an OverflowError, never a bare assertion); a count above
    N_KAPPA_MAX is refused by name (the ceiling the driver honours)."""
    import numbers
    is_int = isinstance(n_kappa, numbers.Integral) and not isinstance(n_kappa, bool)
    is_real = isinstance(n_kappa, numbers.Real) and not isinstance(n_kappa, bool) and not is_int
    if is_real and isinstance(n_kappa, numbers.Rational):
        # an exact rational (Fraction) is integer-valued iff its denominator
        # is 1 -- decided exactly, never through a float cast (Fraction(10**400)
        # once escaped as an OverflowError from float())
        is_real = n_kappa.denominator == 1
    elif is_real:
        try:
            fv = float(n_kappa)
        except OverflowError:
            fv = float("inf")
        is_real = math.isfinite(fv) and fv == int(fv)
    if not (is_int or is_real):
        raise ValueError(f"n_kappa must be a positive integer (the interior kappa-box count of the "
                         f"free-kappa partition); got {n_kappa!r} -- pass an int >= 1 "
                         f"(default {N_KAPPA_DEFAULT})")
    n = int(n_kappa)
    if n < 1:
        raise ValueError(f"n_kappa must be >= 1 (at least one interior kappa-box between the two "
                         f"tails); got {n_kappa!r} -- pass an int >= 1 (default {N_KAPPA_DEFAULT})")
    if n > N_KAPPA_MAX:
        raise ValueError(f"n_kappa must be <= N_KAPPA_MAX = {N_KAPPA_MAX} (the interior kappa-box "
                         f"count the driver honours: every box is built before the deadline is "
                         f"read); got {n_kappa!r} -- pass an int in 1..{N_KAPPA_MAX} "
                         f"(default {N_KAPPA_DEFAULT})")
    return n


def check_budgets(minutes, max_leaves):
    """The driver's two budgets, preflighted by name: ``minutes`` a finite
    non-negative real or None (no clock); ``max_leaves`` a positive integer
    (numbers.Integral, bool excluded) at most MAX_LEAVES_CAP, or None (no
    leaves budget); at least one of the two given.  Returns (minutes as
    float or None, max_leaves as int or None); ValueError naming the
    argument otherwise -- never a bare assertion, never an unbounded run."""
    import numbers
    if minutes is not None:
        if isinstance(minutes, bool) or not isinstance(minutes, numbers.Real):
            raise ValueError(f"minutes must be a finite non-negative real or None (no clock); got {minutes!r}")
        mf = float(minutes)
        if not (math.isfinite(mf) and mf >= 0):
            raise ValueError(f"minutes must be a finite non-negative real or None (no clock); got {minutes!r}")
        minutes = mf
    if max_leaves is not None:
        if isinstance(max_leaves, bool) or not isinstance(max_leaves, numbers.Integral):
            raise ValueError(f"max_leaves must be a positive integer (the refinement budget in u-leaves "
                             f"summed over the kappa-boxes) or None; got {max_leaves!r}")
        max_leaves = int(max_leaves)
        if max_leaves < 1:
            raise ValueError(f"max_leaves must be >= 1; got {max_leaves!r}")
        if max_leaves > MAX_LEAVES_CAP:
            raise ValueError(f"max_leaves must be <= MAX_LEAVES_CAP = {MAX_LEAVES_CAP} (the largest leaves "
                             f"budget the driver accepts); got {max_leaves!r}")
    if minutes is None and max_leaves is None:
        raise ValueError("no refinement budget: pass minutes (a clock), max_leaves (a leaves budget) or both; "
                         "both None would be an unbounded run")
    return minutes, max_leaves


def kappa_partition(n_kappa=N_KAPPA_DEFAULT, z_cut=Z_CUT, max_den=10 ** 6):
    """The kappa-boxes: exact rational endpoints placed at the prior's
    standard-score grid z = -z_cut .. z_cut (float placement, then
    rationalized with limit_denominator; strictly increasing is asserted),
    plus the two tails [0, kappa_1] and [kappa_n, inf).  Returns a list of
    (ka, kb) with kb None for inf."""
    n_kappa = check_n_kappa(n_kappa)
    zs = [-z_cut + 2.0 * z_cut * k / n_kappa for k in range(n_kappa + 1)]
    edges = []
    for z in zs:
        kf = math.exp(float(KAPPA_MU) + float(KAPPA_SIGMA) * z)
        q = Fraction(kf).limit_denominator(max_den)
        if q <= 0:
            q = Fraction(1, max_den)
        edges.append(q)
    for a, b in zip(edges, edges[1:]):
        assert b > a, "kappa grid must be strictly increasing"
    boxes = [(Fraction(0), edges[0])]
    boxes += list(zip(edges, edges[1:]))
    boxes.append((edges[-1], None))
    return boxes


def tiling_identity(boxes):
    """The exact Fraction check that the kappa-boxes tile [0, inf):
    first endpoint 0, last endpoint inf, consecutive endpoints shared, every
    box non-degenerate or a point box (ka <= kb)."""
    if not boxes:
        return False
    if boxes[0][0] != 0 or boxes[-1][1] is not None:
        return False
    for (a, b), (c, _d) in zip(boxes, boxes[1:]):
        if b is None or Fraction(b) != Fraction(c) or Fraction(a) > Fraction(b):
            return False
    return True


# ---------------------------------------------------------------------
# the exact oracle: Z(kappa) in closed form at a rational kappa (tiny N)
# ---------------------------------------------------------------------

EXACT_Z_N_MAX = 5


def exact_Z_at_kappa(pats, pi, kappa):
    """EXACT rational Z(kappa) = int_{[0,1]^5} prod_sites P(col | u, kappa) du
    at an exact rational kappa > 0 and exact rational pi, by termwise
    integration of the closed form: every transition entry is
    A + B u^{e1} + C u^{e2_j} with rational exponents at a rational kappa,
    so each edge's integral over its u_e of a product of N such entries is
    a finite sum of int_0^1 u^E du = 1/(E + 1), and the quartet likelihood
    is the sum over the two internal nodes' states per site.  An oracle
    independent of the interval layer (no ball, no sign test, no corner
    scheme); cost 16^N internal-state assignments, so N <= EXACT_Z_N_MAX
    (ValueError beyond).  pats: [((a, b, c, d) base indices, count)] with
    leaves (a, b) on one internal node and (c, d) on the other."""
    from itertools import product as iproduct
    pi = [Fraction(x) for x in pi]
    kappa = Fraction(kappa)
    if kappa <= 0:
        raise ValueError(f"exact_Z_at_kappa needs kappa > 0; got {kappa}")
    sites = [tuple(col) for col, n in pats for _ in range(int(n))]
    N = len(sites)
    if N > EXACT_Z_N_MAX:
        raise ValueError(f"exact_Z_at_kappa expands 16^N internal-state assignments; N = {N} > {EXACT_Z_N_MAX}")
    A, Bm, C = hky_coefficients(pi)
    beta, lam2 = hky_rates(pi, kappa)
    e1 = Fraction(3, 4) * beta
    e2 = [Fraction(3, 4) * x for x in lam2]
    memo = {}

    def edge_integral(pairs):
        v = memo.get(pairs)
        if v is not None:
            return v
        poly = {Fraction(0): Fraction(1)}
        for (r, c) in pairs:
            terms = [(Fraction(0), A[r][c]), (e1, Bm[r][c]), (e2[c], C[r][c])]
            nxt = {}
            for E, coef in poly.items():
                for ex, cf in terms:
                    if cf == 0:
                        continue
                    k = E + ex
                    nxt[k] = nxt.get(k, Fraction(0)) + coef * cf
            poly = nxt
        v = sum((coef / (E + 1) for E, coef in poly.items()), Fraction(0))
        memo[pairs] = v
        return v
    Z = Fraction(0)
    for xs in iproduct(range(4), repeat=N):
        wx = Fraction(1)
        for x in xs:
            wx *= pi[x]
        I1 = edge_integral(tuple((x, s[0]) for x, s in zip(xs, sites)))
        I2 = edge_integral(tuple((x, s[1]) for x, s in zip(xs, sites)))
        if I1 == 0 or I2 == 0:
            continue
        for ys in iproduct(range(4), repeat=N):
            I5 = edge_integral(tuple(zip(xs, ys)))
            I3 = edge_integral(tuple((y, s[2]) for y, s in zip(ys, sites)))
            I4 = edge_integral(tuple((y, s[3]) for y, s in zip(ys, sites)))
            Z += wx * I1 * I2 * I5 * I3 * I4
    return Z


# ---------------------------------------------------------------------
# (ii-b) the worker: kappa-interval P / D1 / D2 balls for the v3 forms
# ---------------------------------------------------------------------

_F = {}


def _v3mod():
    return load_pinned("r2_enclosure_v3")


def _upow_range(ua, ub, E, point=False):
    """Ball containing u^e for every u in [ua, ub] (0 < ua <= ub <= 1, arb
    balls of exact rationals) and every e in the ball E: u^e is monotone in
    u for fixed e and monotone in e for fixed u, so the hull of the corner
    images contains the range (RIGOR_FREE_KAPPA.md, lemma 3a).  point=True
    means ua == ub (two corners)."""
    lo, hi = _F["Elo"](E), _F["Ehi"](E)
    r = (ua ** lo).union(ua ** hi)
    if not point:
        r = r.union(ub ** lo).union(ub ** hi)
    return r


def kl_entry(pi, ka, kb):
    """The hashable per-kappa-box exponent data the workers key on:
    ((lam1_lo, lam1_hi), ((lam2_lo, lam2_hi),)*4) as (num, den) pairs."""
    ex = hky_exponent_intervals(pi, ka, kb)

    def pr(x):
        return (x.numerator, x.denominator)
    return ((pr(ex["lam1"][0]), pr(ex["lam1"][1])),
            tuple((pr(lo), pr(hi)) for (lo, hi) in ex["lam2"]))


def _build_base(pi_pairs, prec):
    """This module's own state (no pinned module touched): exact
    coefficient balls of the closed form."""
    from flint import arb, ctx, fmpq
    ctx.prec = prec
    pi = [Fraction(p, q) for (p, q) in pi_pairs]
    A, Bm, C = hky_coefficients(pi)

    def ab(x):
        return arb(fmpq(x.numerator, x.denominator))

    def Elo(E):
        return arb(E.mid()) - arb(E.rad())

    def Ehi(E):
        return arb(E.mid()) + arb(E.rad())
    return dict(arb=arb, fmpq=fmpq, ab=ab,
                A=[[ab(A[i][j]) for j in range(4)] for i in range(4)],
                B=[[ab(Bm[i][j]) for j in range(4)] for i in range(4)],
                C=[[ab(C[i][j]) for j in range(4)] for i in range(4)],
                boxes={}, cur=None, Elo=Elo, Ehi=Ehi,
                unit=arb(0).union(arb(1)), one=arb(1), zero=arb(0))


def _box_state(kl):
    """Per-kappa-box balls (rates L1, L2_j; exponents E1, E2_j and their
    exact endpoint balls) plus the box's own memo tables; cached by kl."""
    st = _F["boxes"].get(kl)
    if st is not None:
        return st
    arb, ab = _F["arb"], _F["ab"]
    (l1lo, l1hi), l2 = kl
    c34 = arb(3) / 4
    L1 = ab(Fraction(*l1lo)).union(ab(Fraction(*l1hi)))
    L2 = [ab(Fraction(*lo)).union(ab(Fraction(*hi))) for (lo, hi) in l2]
    e1c = sorted({Fraction(3, 4) * Fraction(*l1lo), Fraction(3, 4) * Fraction(*l1hi)})
    e2c = [sorted({Fraction(3, 4) * Fraction(*lo), Fraction(3, 4) * Fraction(*hi)}) for (lo, hi) in l2]
    # the exact exponent corners are carried as Fractions (E1q, E2q): every
    # power u^e the corner scheme takes is keyed by the exact exponent VALUE
    # (never by an object identity, which CPython recycles)
    st = {"L1": L1, "L2": L2, "E1": c34 * L1, "E2": [c34 * x for x in L2],
          "E1c": [ab(x) for x in e1c], "E2c": [[ab(x) for x in row] for row in e2c],
          "E1q": list(e1c), "E2q": [list(row) for row in e2c],
          "memo": {}, "dmemo": {}}
    if len(_F["boxes"]) > 64:
        _F["boxes"].clear()
    _F["boxes"][kl] = st
    return st


def _init_free(patterns, pi_pairs, prec):
    """WORKER init (never called in the parent: it rewires the loaded
    pinned module graph of THIS process).  Builds v1's tables (patterns,
    pi, clamps) with NCAT = 1 and installs the kappa-interval transition
    layer (v1._pmats, v3._dmats) and v3's per-box globals."""
    from flint import arb, fmpq
    v3 = _v3mod()
    v1 = v3.v1
    _F.clear()
    _F.update(_build_base(pi_pairs, prec))
    v1.NCAT = 1
    # v1's Q / CQ tables are consumed only by v1's own _pmats (overridden
    # below) and by v3's t-chart _dmats (overridden below): the JC point is
    # passed so the tables are well-formed; no bound reads them.
    v1.GTR_S, v1.GTR_PI = [(1, 1)] * 6, list(pi_pairs)
    _piq, Qq, CQ = v1.gtr_Q()
    Q_pairs = [[(int(x.p), int(x.q)) for x in row] for row in Qq]
    v1._g_init(patterns, list(pi_pairs), Q_pairs, (int(CQ.p), int(CQ.q)),
               [(1, 1, 1, 1)], prec)
    v1._pmats = _pmats_free
    v3._dmats = _dmats_free
    v3._G3.update(arb=arb, fmpq=fmpq, model="hky-free-kappa", ncat=1,
                  Qb=None, spec=None, dmemo={}, zero4=[arb(0)] * 4)


def _powers(iv):
    """(W1, [W2_j]) naive hull balls of u^{E1}, u^{E2_j} over the u-interval
    iv and the current kappa-box (each factor's corner hull; used by the
    derivative matrices), memoized per box and iv."""
    box = _F["cur"]
    key = (iv[0], iv[1], iv[2], iv[3])
    memo = box["memo"]
    if key in memo:
        return memo[key]
    arb, fmpq = _F["arb"], _F["fmpq"]
    ua, ub = arb(fmpq(iv[0], iv[1])), arb(fmpq(iv[2], iv[3]))
    pt = (iv[0] * iv[3] == iv[2] * iv[1])
    W1 = _upow_range(ua, ub, box["E1"], pt)
    W2 = [_upow_range(ua, ub, box["E2"][j], pt) for j in range(4)]
    if len(memo) > 40000:
        memo.clear()
    memo[key] = (W1, W2)
    return memo[key]


def _two_term_u_range(a, e1q, b, e2q, pw, pt):
    """Range over u in [ua, ub] of  f(u) = a u^{e1} + b u^{e2}  at EXACT
    rational exponents e1q, e2q (the corners of the kappa-box's exponent
    rectangle): if the sign of f'(u) = a e1 u^{e1-1} + b e2 u^{e2-1} is
    certified over the interval (its enclosure -- the endpoint hull of each
    monotone power times the exact coefficients -- excludes 0), f is
    monotone and the hull of the two endpoint values contains the range;
    otherwise the hull of the per-term ranges (valid, looser) union the
    endpoint values.  pw(eq, which) is the ball of (endpoint which)^eq for
    an exact rational eq (which 0 = ua, 1 = ub), memoized BY THE EXPONENT
    VALUE.  pt: the interval is a point (ua == ub).  (lemma 3c)"""
    ab = _F["ab"]
    fa = a * pw(e1q, 0) + b * pw(e2q, 0)
    if pt:
        return fa
    fb = a * pw(e1q, 1) + b * pw(e2q, 1)
    d = (a * ab(e1q)) * (pw(e1q - 1, 0).union(pw(e1q - 1, 1))) \
        + (b * ab(e2q)) * (pw(e2q - 1, 0).union(pw(e2q - 1, 1)))
    if (d > 0) or (d < 0):
        return fa.union(fb)
    r1 = pw(e1q, 0).union(pw(e1q, 1))
    r2 = pw(e2q, 0).union(pw(e2q, 1))
    return (a * r1 + b * r2).union(fa).union(fb)


def _power_cache(ua, ub):
    """The per-call memo of endpoint powers: (exact exponent Fraction,
    endpoint index) -> ball of endpoint^exponent.  Keyed by the exponent's
    VALUE: two calls with equal exponents share the ball, two calls with
    different exponents never do (an id()-keyed cache would, once CPython
    recycled a freed temporary's id -- by allocator luck; gate V34(b)
    plants that defect's class deterministically, a cache that conflates
    distinct exponents by construction, and must see it)."""
    ab = _F["ab"]
    ends = (ua, ub)
    cache = {}

    def pw(eq, which):
        ck = (eq, which)
        v = cache.get(ck)
        if v is None:
            v = ends[which] ** ab(eq)
            cache[ck] = v
        return v
    return pw


def _pmats_free(iv, k):
    """Certified (P, QP) over u in iv and kappa in the current kappa-box.
    P_ij = A + B u^{e1} + C_j u^{e2_j}: for fixed u the entry is monotone in
    e1 and in e2_j separately (u^e is monotone in e), so its range over the
    exponent RECTANGLE containing the kappa-box's (e1, e2_j) curve is the
    hull of the values at the rectangle's corners (lemma 3b); at each
    corner the exponents are exact rationals and the range over u is
    enclosed by _two_term_u_range.  Clamped to [0,1] (P is stochastic).
    QP = dP/dt = -lam1 B W1 - lam2_j C_j W2_j (naive hull; valid)."""
    box = _F["cur"]
    key = ("P", iv[0], iv[1], iv[2], iv[3])
    memo = box["memo"]
    if key in memo:
        return memo[key]
    arb, fmpq = _F["arb"], _F["fmpq"]
    A, Bm, C = _F["A"], _F["B"], _F["C"]
    ua, ub = arb(fmpq(iv[0], iv[1])), arb(fmpq(iv[2], iv[3]))
    pt = (iv[0] * iv[3] == iv[2] * iv[1])
    pw = _power_cache(ua, ub)
    unit = _F["unit"]
    P = [[None] * 4 for _ in range(4)]
    for j in range(4):
        e2s = box["E2q"][j]
        for i in range(4):
            a, b = Bm[i][j], C[i][j]
            r = None
            for e1q in box["E1q"]:
                for e2q in (e2s if not b.is_zero() else e2s[:1]):
                    v = _two_term_u_range(a, e1q, b, e2q, pw, pt)
                    r = v if r is None else r.union(v)
            P[i][j] = (A[i][j] + r).intersection(unit)
    W1, W2 = _powers(iv)
    L1, L2 = box["L1"], box["L2"]
    QP = [[-(L1 * Bm[i][j] * W1) - L2[j] * C[i][j] * W2[j] for j in range(4)]
          for i in range(4)]
    if len(memo) > 40000:
        memo.clear()
    memo[key] = (P, QP)
    return memo[key]


def _dmats_free(iv, k, chart):
    """Certified (D1, D2) derivative matrices of P in the chart variable
    over u in iv and kappa in the current kappa-box (lemma 3a termwise).
      t-chart: dP/dt = -lam1 B W1 - lam2_j C W2_j,  d2P/dt2 = lam1^2 B W1 + lam2_j^2 C W2_j
      u-chart: dP/du = B e1 u^{e1-1} + C e2_j u^{e2_j-1},
               d2P/du2 = B e1(e1-1) u^{e1-2} + C e2_j(e2_j-1) u^{e2_j-2}
    (u^{e-1}, u^{e-2} enclosed by the corner hull -- valid for exponent
    balls of either sign)."""
    box = _F["cur"]
    key = (iv[0], iv[1], iv[2], iv[3], chart)
    memo = box["dmemo"]
    if key in memo:
        return memo[key]
    arb, fmpq = _F["arb"], _F["fmpq"]
    A, Bm, C = _F["A"], _F["B"], _F["C"]
    if chart == "t":
        W1, W2 = _powers(iv)
        L1, L2 = box["L1"], box["L2"]
        D1 = [[-(L1 * Bm[i][j] * W1) - L2[j] * C[i][j] * W2[j] for j in range(4)]
              for i in range(4)]
        D2 = [[(L1 * L1) * Bm[i][j] * W1 + (L2[j] * L2[j]) * C[i][j] * W2[j]
               for j in range(4)] for i in range(4)]
    else:
        ua, ub = arb(fmpq(iv[0], iv[1])), arb(fmpq(iv[2], iv[3]))
        pt = (iv[0] * iv[3] == iv[2] * iv[1])
        E1, E2 = box["E1"], box["E2"]
        one = arb(1)
        V1a = _upow_range(ua, ub, E1 - one, pt)
        V1b = _upow_range(ua, ub, E1 - 2, pt)
        c1a, c1b = E1 * V1a, (E1 * (E1 - one)) * V1b
        c2a, c2b = [], []
        for j in range(4):
            V2a = _upow_range(ua, ub, E2[j] - one, pt)
            V2b = _upow_range(ua, ub, E2[j] - 2, pt)
            c2a.append(E2[j] * V2a)
            c2b.append((E2[j] * (E2[j] - one)) * V2b)
        D1 = [[Bm[i][j] * c1a + C[i][j] * c2a[j] for j in range(4)] for i in range(4)]
        D2 = [[Bm[i][j] * c1b + C[i][j] * c2b[j] for j in range(4)] for i in range(4)]
    if len(memo) > 40000:
        memo.clear()
    memo[key] = (D1, D2)
    return memo[key]


def _box_task(task):
    """One u-box of one kappa-box through v3's per-box form.
    task = (kl, bid, ivs) -> (bid, mm, me, rm, re, scores)."""
    kl, bid, ivs = task
    _F["cur"] = _box_state(kl)
    return _v3mod()._g_box3((bid, ivs))


def _point_layer(pi, ka, kb, prec=128):
    """Install ONLY this module's own state for the kappa-box [ka, kb] in
    the current process (no pinned-module override) -- the gate entry
    point (V34): afterwards _pmats_free / _dmats_free evaluate serially."""
    pi_pairs = [(Fraction(x).numerator, Fraction(x).denominator) for x in pi]
    _F.clear()
    _F.update(_build_base(pi_pairs, prec))
    _F["cur"] = _box_state(kl_entry(pi, ka, kb))


def partition_sha256(leaf_boxes):
    """The identity of a kappa-box's u-partition: sha256 over its leaf boxes
    SORTED, each leaf's five exact integer endpoint 4-tuples (an, ad, bn, bd)
    streamed as their repr.  Reported per kappa-box by the driver
    (kappa_boxes[i]['partition_sha256']) so a caller recomputes the digest
    from the returned leaves and compares it to the report -- and compares
    the partition reached at a leaves budget between two hosts."""
    h = hashlib.sha256()
    for ivs in sorted(tuple(tuple(int(t) for t in iv) for iv in ivs_) for ivs_ in leaf_boxes):
        h.update(repr(ivs).encode())
    return h.hexdigest()


class LeafEvaluator:
    """RE-EVALUATION of listed leaves through the pinned per-box form: a
    fork-inherited worker pool initialised exactly as the driver's
    (_init_free: v1's tables at the exact pi, the kappa-interval transition
    layer installed) running the driver's own task function (_box_task ->
    v3._g_box3) on (kappa-box, u-box) pairs -- so the contribution
    (mm, me, rm, re) it returns for a leaf is the one the driver's run
    computed for that leaf, bit for bit (exact arb arithmetic at the fixed
    precision; the memo tables cache pure values).  A caller holding a
    result's u_leaves compares every listed contribution to this
    recomputation EXACTLY: a contribution the per-box form did not produce
    (typed, halved, zeroed, copied from another box) differs.

    The same refusals as the driver, in the same order: the pins first
    (preflight_pins), then python-flint by name, then the 'fork' start
    method.  Use as a context manager; ``cache`` maps (kl, ivs) to the
    recomputed contribution, so a leaf asked twice costs one evaluation."""

    def __init__(self, ds, topology, pi, procs=None, prec=128):
        self.pi = [Fraction(x) for x in list(pi)]
        if len(self.pi) != 4 or sum(self.pi) != 1 or any(x <= 0 for x in self.pi):
            raise ValueError(f"pi must be four positive rationals summing to 1; got {[str(p) for p in self.pi]}")
        preflight_pins()
        try:
            import flint  # noqa: F401
        except ImportError:
            from ..registers import RegisterUnavailable
            raise RegisterUnavailable(*_REQUIRES)
        from ..registers import RegisterUnavailable
        from ..capability import start_method, unlock
        start = start_method()          # read WITHOUT fixing the multiprocessing context
        if start != "fork":
            raise RegisterUnavailable(
                "leaf re-evaluation runs the pinned v3 per-box forms on a fork-inherited worker pool; "
                f"the start method here is {start!r}",
                unlock("fork"), capability="fork")
        self.pi_pairs = [(x.numerator, x.denominator) for x in self.pi]
        self.pats = _patterns(ds, topology)
        # the evaluator's OWN pool is never wider than the shared pool's ONE
        # width ceiling (lanes._pool.POOL_WIDTH_MAX: the admitted core count)
        self.procs = _bounded_width(procs)
        self.prec = int(prec)
        self.cache = {}
        self.evaluated = 0            # pool tasks run (cache hits excluded)
        self._pool = None

    def __enter__(self):
        ctx_ = multiprocessing.get_context("fork")
        self._pool = ctx_.Pool(self.procs, initializer=_init_free, initargs=(self.pats, self.pi_pairs, self.prec))
        return self

    def __exit__(self, *exc):
        if self._pool is not None:
            self._pool.close()
            self._pool.join()
            self._pool = None
        return False

    @staticmethod
    def kl_of(pi, box):
        """The worker key of a kappa-box given as a driver result row
        (kappa_lo / kappa_hi strings, 'inf' for the upper tail) or as a
        (ka, kb) pair (kb None for the tail)."""
        if isinstance(box, dict):
            ka = Fraction(box["kappa_lo"])
            kb = None if str(box["kappa_hi"]) == "inf" else Fraction(box["kappa_hi"])
        else:
            ka, kb = box
            ka = Fraction(ka)
            kb = None if kb is None else Fraction(kb)
        return kl_entry([Fraction(x) for x in pi], ka, kb)

    def evaluate(self, kl, boxes):
        """The recomputed (mm, me, rm, re) for every u-box in ``boxes`` (each a
        5-tuple of (an, ad, bn, bd)) under the kappa-box ``kl``, in order;
        exact integers, through the worker pool (cache hits answered without a
        task)."""
        if self._pool is None:
            raise RuntimeError("LeafEvaluator.evaluate outside its context (no worker pool)")
        boxes = [tuple(tuple(int(t) for t in iv) for iv in ivs) for ivs in boxes]
        todo = [ivs for ivs in dict.fromkeys(boxes) if (kl, ivs) not in self.cache]
        if todo:
            tasks = [(kl, i, ivs) for i, ivs in enumerate(todo)]
            out = self._pool.map(_box_task, tasks, chunksize=max(1, len(tasks) // (self.procs * 4)))
            for (kl_, _i, ivs), r in zip(tasks, out):
                self.cache[(kl_, ivs)] = tuple(int(x) for x in r[1:5])
            self.evaluated += len(tasks)
        return [self.cache[(kl, ivs)] for ivs in boxes]

    def reevaluate(self, kappa_boxes, u_leaves):
        """Per kappa-box (aligned with ``u_leaves``): the list, aligned with the
        box's leaves, of the recomputed contribution for every leaf that lists
        one (None where the leaf lists none: nothing to compare)."""
        out = []
        for box, leaves in zip(kappa_boxes, u_leaves):
            kl = self.kl_of(self.pi, box)
            idx = [i for i, l_ in enumerate(leaves)
                   if isinstance(l_, (tuple, list)) and len(l_) == 2 and l_[1] is not None]
            got = self.evaluate(kl, [leaves[i][0] for i in idx]) if idx else []
            row = [None] * len(leaves)
            for i, c_ in zip(idx, got):
                row[i] = c_
            out.append(row)
        return out


# ---------------------------------------------------------------------
# the driver: adaptive kappa-boxes x adaptive u-subdivision, exact assembly
# ---------------------------------------------------------------------

def _patterns(ds, topology):
    perm = TOPO_PERM[topology]
    return sorted(((tuple(_B[c] for c in pat), int(n))
                   for pat, n in ds.raw_pattern_counts(perm).items()))


def _initial_boxes(v1, init_cells):
    from itertools import product as iproduct
    cells = [(1, 1 << v1.B0_EXP, 1, init_cells)]
    for j in range(1, init_cells):
        cells.append((j, init_cells, j + 1, init_cells))
    return [tuple(cells[c] for c in combo)
            for combo in iproduct(range(len(cells)), repeat=5)]


def _float_placement(pats, pi, kappa, seed=7):
    """FLOAT register, placement only (no bound depends on this): the MAP
    of log L(u) at a representative kappa of the box and the diagonal of
    its numeric Hessian, used to presplit the initial u-box that contains
    the MAP (v2._presplit_frac), exactly as the pinned engine's
    float_stage does for the pinned point."""
    import numpy as np
    from scipy.optimize import minimize
    from scipy.stats import qmc
    from . import zoo
    cols = np.array([c for c, _w in pats])
    wts = np.array([w for _c, w in pats], dtype=float)
    pif = np.array([[float(x) for x in pi]])
    s = zoo._kappa_to_s(float(kappa))
    ones = np.ones((1, 1))

    def ll(u):
        t = -0.75 * np.log(np.clip(np.asarray(u, dtype=float), 1e-300, 1.0))[None, :]
        return float(zoo._loglik_batch(cols, wts, s, pif, t, ones)[0])
    sob = qmc.Sobol(5, scramble=True, seed=seed)
    U = np.clip(sob.random(1024), 1e-6, 1 - 1e-6)
    vals = np.array([ll(u) for u in U])
    u0 = U[int(np.argmax(vals))]
    res = minimize(lambda u: -ll(u), u0, method="L-BFGS-B", bounds=[(1e-9, 1 - 1e-9)] * 5)
    us = np.clip(res.x, 1e-9, 1 - 1e-9)
    f0 = ll(us)
    h = 1e-4
    Hd = []
    for i in range(5):
        ei = np.eye(5)[i] * h
        Hd.append(-(ll(us + ei) - 2 * f0 + ll(us - ei)) / h ** 2)
    return [float(x) for x in us], [float(x) for x in Hd]


def _presplit(v1, v2, init, u_star, H_diag, presplit_rho=0.15):
    """The star box (containing the float MAP) presplit to the Hessian's
    scale; the children tile it exactly (v2._presplit_frac), so the
    u-partition identity is untouched."""
    h_tgt = [min(math.sqrt(2 * presplit_rho / (5 * max(h, 1.0))), 0.5) for h in H_diag]
    ustar_q = [Fraction(x).limit_denominator(1 << 40) for x in u_star]
    star = None
    for i, ivs in enumerate(init):
        if all(Fraction(iv[0], iv[1]) <= uq <= Fraction(iv[2], iv[3]) for iv, uq in zip(ivs, ustar_q)):
            star = i
            break
    if star is None:
        return list(init)
    fine = v2._presplit_frac(init[star], ustar_q, h_tgt)
    return init[:star] + init[star + 1:] + fine


def _kappa_rep(a, b):
    """A representative kappa of the box for float placement: the
    geometric mean of finite positive endpoints, else the finite one."""
    a = Fraction(a)
    if b is None:
        return float(a) if a > 0 else 1.0
    b = Fraction(b)
    if a > 0:
        return math.sqrt(float(a) * float(b))
    return float(b) if b > 0 else 1.0


def _kappa_split_point(a, b, max_den=10 ** 6):
    """Where a kappa-box is split (placement register): the geometric mean
    of finite positive endpoints, rationalized; on a box so narrow that
    the rationalized mean lands on an endpoint the exact arithmetic
    midpoint (a + b) / 2 is used instead (always strictly inside a box of
    positive width); a tail [0, b] at b/4, a tail [a, inf) at 4a.  Exact
    rational, strictly inside the box; a box of no width (a >= b, or a
    tail at a <= 0) is refused BY NAME (ValueError), never a bare
    assertion."""
    a = Fraction(a)
    if b is None:
        if a <= 0:
            raise ValueError(f"kappa-box split: the upper tail [{a}, inf) has no positive lower "
                             f"endpoint to split at (4a); a > 0 is required")
        return 4 * a
    b = Fraction(b)
    if not a < b:
        raise ValueError(f"kappa-box split: the box [{a}, {b}] has no width to split "
                         f"(a < b is required); the driver never splits a point box")
    if a == 0:
        return b / 4
    m = Fraction(math.sqrt(float(a) * float(b))).limit_denominator(max_den)
    if not a < m < b:
        m = (a + b) / 2          # exact midpoint: strictly inside for a < b
    return m


class _KBox:
    """Driver state of one kappa-box (scheduling register except the exact
    fields ka, kb, mass, kl)."""

    def __init__(self, ka, kb, pi):
        self.ka, self.kb = Fraction(ka), (None if kb is None else Fraction(kb))
        self.mass_lo, self.mass_hi, _ball = kappa_box_mass(self.ka, self.kb)
        self.kl = kl_entry(pi, self.ka, self.kb)
        self.boxes, self.results, self.heap = {}, {}, []
        self.next_id = 0
        self.rad_hist = []          # float rad sums after each u-round
        self.urounds = 0

    @property
    def point(self):
        return self.kb is not None and self.ka == self.kb


def free_kappa_enclosure(ds, topology, pi, minutes=5.0, procs=None, prec=128,
                         n_kappa=N_KAPPA_DEFAULT, z_cut=Z_CUT, boxes=None,
                         init_cells=6, batch=2048, target_nats=0.05,
                         sched_weights=None, kappa_split=True, stall=0.5,
                         min_urounds=3, max_leaves=None):
    """Certified enclosure of Z = int Z(kappa) p(kappa) dkappa for HKY85 at
    the exact rational base frequencies ``pi`` (four Fractions).

    minutes: the clock (None = no clock); max_leaves: the refinement
    budget in u-leaves summed over the kappa-boxes (None = none; at most
    MAX_LEAVES_CAP) -- refinement stops when either is spent (check_budgets
    refuses by name when both are None).  The result carries, per
    kappa-box, the u-partition itself (``u_partition``: the list of leaf
    u-boxes, aligned with ``kappa_boxes``) and the leaves with their
    evaluated contributions (``u_leaves``: aligned with ``kappa_boxes``,
    one ``(ivs, (mm, me, rm, re))`` per leaf -- the leaf's exact ball
    mid = mm 2^me, rad = rm 2^re as the per-box form returned it), so a
    caller can COUNT the leaves, re-run the partition identity on the
    returned boxes and re-assemble the box's endpoints from the leaves'
    own contributions rather than read a reported field; each kappa-box row
    also reports partition_sha256, the digest of its leaf boxes
    (partition_sha256 above), which a caller recomputes from the returned
    leaves and compares, and LeafEvaluator re-runs the per-box form on the
    returned leaves so every listed contribution can be compared exactly.

    boxes: an explicit initial kappa partition [(ka, kb)] (Fractions, kb
    None = inf) overriding the quantile grid -- it must tile [0, inf)
    (checked as a Fraction identity; a point box ka == kb is allowed and
    carries mass 0, used by the gates).  sched_weights: per-initial-box
    floats steering WHICH kappa-box is refined next (scheduling register
    only; default: the mass upper bounds); kappa_split: when the chosen
    box's u-refinement stalls (its rad sum did not fall below ``stall``
    times its value ``min_urounds`` u-rounds earlier) the box is split in
    kappa instead (children tile it exactly; their masses and exponent
    intervals are computed afresh) -- the kappa-width floor of a box's
    enclosure is the variation of Z(kappa) across it, which no
    u-refinement lowers.  Returns dict(mid, rad
    (fmpq), kappa_boxes [...], leaves, wall_s, prec, procs,
    partition_gate, ...)."""
    # argument preflights FIRST (exact Fractions only; no flint): a malformed
    # pi, n_kappa or kappa partition refuses by name regardless of the host's
    # capabilities -- the python-flint refusal is for a well-formed request
    pi = [Fraction(x) for x in list(pi)]
    if len(pi) != 4 or sum(pi) != 1 or any(x <= 0 for x in pi):
        raise ValueError(f"pi must be four positive rationals summing to 1; got {[str(p) for p in pi]}")
    if boxes is None:
        n_kappa = check_n_kappa(n_kappa)
    minutes, max_leaves = check_budgets(minutes, max_leaves)
    pi_pairs = [(x.numerator, x.denominator) for x in pi]
    kb0 = list(boxes) if boxes is not None else kappa_partition(n_kappa, z_cut)
    kb0 = [(Fraction(a), None if b is None else Fraction(b)) for (a, b) in kb0]
    if not tiling_identity(kb0):
        raise ValueError("the kappa-boxes must tile [0, inf) exactly (first endpoint 0, "
                         "last endpoint inf, consecutive endpoints shared)")
    # the pins FIRST, then the capability refusal (by name), then the start
    # method.  Every pin the certificate will carry is preflighted here,
    # BEFORE the flint import, BEFORE any compute and BEFORE the start-method
    # guard (so an edited lane refuses at the pin layer on EVERY host: one
    # without python-flint and a 'spawn' host alike): the four engine pins the
    # driver loads and the lane's own two (free_r2_lane -- this file -- and
    # free_r2_rigor); PinIntegrityError rather than a refusal after the
    # enclosure has run, and never masked by the capability refusal (the
    # front door's 'ml' pi route calls preflight_pins() BEFORE its ML fit)
    preflight_pins()
    try:
        import flint  # noqa: F401
    except ImportError:
        from ..registers import RegisterUnavailable
        raise RegisterUnavailable(*_REQUIRES)
    from flint import fmpq, arb, ctx
    from ..registers import RegisterUnavailable
    from ..capability import start_method, unlock
    import heapq
    start = start_method()              # read WITHOUT fixing the multiprocessing context
    if start != "fork":
        raise RegisterUnavailable(
            "the free-kappa stage-2 driver runs the pinned v3 per-box forms on a "
            f"fork-inherited worker pool; the start method here is {start!r}",
            unlock("fork") + " (this lane has no box_path unlock)",
            capability="fork")
    v3 = _v3mod()
    v2, v1 = v3.v2, v3.v1
    t0 = time.time()
    pats = _patterns(ds, topology)
    # the driver's OWN pool is never wider than the shared pool's ONE width
    # ceiling (lanes._pool.POOL_WIDTH_MAX: the admitted core count)
    procs = _bounded_width(procs)
    init0 = _initial_boxes(v1, init_cells)
    deadline = (t0 + minutes * 60.0) if minutes is not None else float("inf")
    stop_rel = math.tanh(target_nats / 2.0) * 0.9
    kboxes = [_KBox(a, b, pi) for (a, b) in kb0]
    weights = {id(k): (float(w) if sched_weights is not None else None)
               for k, w in zip(kboxes, (sched_weights if sched_weights is not None else kboxes))}
    n_ksplits = 0

    def wt(k):
        w = weights.get(id(k))
        return float(k.mass_hi) if w is None else w

    def init_tasks(k):
        """The initial u-grid of a kappa-box with the float presplit."""
        try:
            u_star, H_diag = _float_placement(pats, pi, _kappa_rep(k.ka, k.kb))
            init = _presplit(v1, v2, init0, u_star, H_diag)
        except Exception:                                 # placement is optional
            init = list(init0)
        tasks = []
        for ivs in init:
            bid = k.next_id; k.next_id += 1
            k.boxes[bid] = ivs
            tasks.append((k.kl, bid, ivs))
        return tasks

    def absorb(k, out):
        for r in out:
            k.results[r[0]] = r[1:]
            heapq.heappush(k.heap, (-v1._radf(r[3], r[4]), r[0]))

    def sums(k):
        m = math.fsum(v1._radf(v[0], v[1]) for v in k.results.values())
        r = math.fsum(v1._radf(v[2], v[3]) for v in k.results.values())
        return m, r
    ctx_ = multiprocessing.get_context("fork")
    with ctx_.Pool(procs, initializer=_init_free, initargs=(pats, pi_pairs, prec)) as pool:
        tasks = []
        for k in kboxes:
            tasks.extend(init_tasks(k))
        out = pool.map(_box_task, tasks, chunksize=max(1, len(tasks) // (procs * 4)))
        by_k = {}
        for (kl, _bid, _ivs), r in zip(tasks, out):
            by_k.setdefault(kl, []).append(r)
        for k in kboxes:
            absorb(k, by_k.get(k.kl, []))
            k.rad_hist.append(sums(k)[1])
        stats = {id(k): sums(k) for k in kboxes}

        def n_leaves():
            return sum(len(k.results) for k in kboxes)
        while time.time() < deadline and (max_leaves is None or n_leaves() < max_leaves):
            tm = sum(wt(k) * stats[id(k)][0] for k in kboxes)
            tr = sum(wt(k) * stats[id(k)][1] for k in kboxes)
            if 0 < tr <= stop_rel * tm:
                break
            k = max(kboxes, key=lambda q: wt(q) * stats[id(q)][1])
            if wt(k) * stats[id(k)][1] <= 0:
                break
            stalled = (k.urounds >= min_urounds and len(k.rad_hist) > min_urounds
                       and k.rad_hist[-1] > stall * k.rad_hist[-1 - min_urounds])
            if kappa_split and stalled and not k.point:
                # split the kappa-box; the children tile it exactly and start
                # from their own initial grids (their masses are fresh balls)
                m = _kappa_split_point(k.ka, k.kb)
                w = weights.get(id(k))
                ca, cb = _KBox(k.ka, m, pi), _KBox(m, k.kb, pi)
                weights[id(ca)] = weights[id(cb)] = w
                i = kboxes.index(k)
                kboxes[i:i + 1] = [ca, cb]
                stats.pop(id(k), None); weights.pop(id(k), None)
                tasks = init_tasks(ca) + init_tasks(cb)
                out = pool.map(_box_task, tasks, chunksize=max(1, len(tasks) // (procs * 4)))
                absorb(ca, [r for (kl, _b, _i), r in zip(tasks, out) if kl == ca.kl])
                absorb(cb, [r for (kl, _b, _i), r in zip(tasks, out) if kl == cb.kl])
                for c in (ca, cb):
                    stats[id(c)] = sums(c)
                    c.rad_hist.append(stats[id(c)][1])
                n_ksplits += 1
                continue
            ids = []
            while k.heap and len(ids) < batch:
                _negr, bid = heapq.heappop(k.heap)
                if bid in k.results:
                    ids.append(bid)
            if not ids:
                stats[id(k)] = (stats[id(k)][0], 0.0)
                continue
            newtasks = []
            for bid in ids:
                ivs = k.boxes.pop(bid)
                sc = k.results.pop(bid)[4]
                dim = v2.pick_split_dim(ivs, sc)
                for child in v2.split_children(ivs, dim):
                    cid = k.next_id; k.next_id += 1
                    k.boxes[cid] = child
                    newtasks.append((k.kl, cid, child))
            out = pool.map(_box_task, newtasks, chunksize=max(1, len(newtasks) // (procs * 2)))
            absorb(k, out)
            stats[id(k)] = sums(k)
            k.urounds += 1
            k.rad_hist.append(stats[id(k)][1])
    # exact assembly per kappa-box (u-partition identity MANDATORY), then the
    # mass-weighted total in exact rationals; the kappa tiling re-checked
    kboxes.sort(key=lambda q: (q.ka, q.kb if q.kb is not None else Fraction(10 ** 30)))
    kb_final = [(k.ka, k.kb) for k in kboxes]
    tiling = tiling_identity(kb_final)
    if not tiling:
        raise RuntimeError("kappa tiling identity FAILED at assembly; no bound is emitted")
    ctx.prec = MASS_PREC
    msum = arb(0)
    for k in kboxes:
        msum += kappa_box_mass(k.ka, k.kb)[2]
    mass_sum_contains_one = bool(msum.contains(arb(1)))
    ctx.prec = prec
    B0 = fmpq(1, 1 << v1.B0_EXP)
    strip_hi = 1 - (1 - B0) ** 5
    kb_out = []
    u_partition = []
    u_leaves = []
    lo_tot, hi_tot = Fraction(0), Fraction(0)
    leaves = 0
    all_gates = True
    for k in kboxes:
        gate = v3.partition_gate(k.boxes.values())
        u_partition.append(list(k.boxes.values()))
        # every leaf box with the contribution the per-box form evaluated on
        # it (the same (mm, me, rm, re) the assembly below sums): a caller
        # re-assembles the box's endpoints from these and counts only leaves
        # that carry one
        u_leaves.append([(ivs, tuple(k.results[bid][:4])) for bid, ivs in k.boxes.items()])
        all_gates &= bool(gate["passed"])
        mid, rad = v2._assemble(k.results.values())
        mid += strip_hi / 2
        rad += strip_hi / 2
        zlo = Fraction(int((mid - rad).p), int((mid - rad).q))
        zhi = Fraction(int((mid + rad).p), int((mid + rad).q))
        zlo, zhi = max(zlo, Fraction(0)), min(zhi, Fraction(1))
        kb_out.append({"kappa_lo": str(k.ka), "kappa_hi": ("inf" if k.kb is None else str(k.kb)),
                       "mass_lo": str(k.mass_lo), "mass_hi": str(k.mass_hi),
                       "Z_lo": str(zlo), "Z_hi": str(zhi),
                       "logZ_hi_float": (math.log(zhi.numerator) - math.log(zhi.denominator) if zhi > 0 else float("-inf")),
                       "logZ_lo_float": (math.log(zlo.numerator) - math.log(zlo.denominator) if zlo > 0 else float("-inf")),
                       "leaves": len(k.results), "u_rounds": k.urounds, "partition_gate": gate,
                       "partition_sha256": partition_sha256(k.boxes.values())})
        lo_tot += k.mass_lo * zlo
        hi_tot += k.mass_hi * zhi
        leaves += len(k.results)
    if not all_gates:
        raise RuntimeError("u-partition identity FAILED on a kappa-box; no bound is emitted: "
                           + str([b["partition_gate"] for b in kb_out]))
    mid = fmpq((lo_tot + hi_tot).numerator, (lo_tot + hi_tot).denominator) / 2
    rad = fmpq((hi_tot - lo_tot).numerator, (hi_tot - lo_tot).denominator) / 2
    return dict(mid=mid, rad=rad, kappa_boxes=kb_out, u_partition=u_partition, u_leaves=u_leaves, leaves=leaves,
                max_leaves=max_leaves, minutes=minutes,
                wall_s=time.time() - t0, prec=prec, procs=procs, kappa_splits=n_ksplits,
                n_kappa_boxes=len(kboxes), pi=[str(x) for x in pi],
                partition_gate={"passed": True, "deficit": "0",
                                "note": "every kappa-box's u-partition identity PASSED (deficit 0); "
                                        "the kappa tiling is a Fraction identity"},
                theta_tiling=tiling, mass_sum_contains_one=mass_sum_contains_one,
                mass_prec_bits=MASS_PREC, kappa_prior=KAPPA_PRIOR,
                total_from_boxes={"Z_lo": str(lo_tot), "Z_hi": str(hi_tot)})


PI_MODES = ("quarter", "ml")


def pi_desc_of(pi, mode):
    """The pi description a free-kappa certificate carries, recomputed from
    the pinned pi and the model's pi mode (so the verifier rebuilds the
    SAME string from the certificate's pinned_point block): 'quarter' is
    exactly 1/4 each (anything else refuses), 'ml' the rationalized ML
    point.  ValueError on any other mode or a malformed pi."""
    pi = [Fraction(x) for x in list(pi)]
    if len(pi) != 4 or sum(pi) != 1 or any(p <= 0 for p in pi):
        raise ValueError(f"pi must be four positive rationals summing to 1; got {[str(p) for p in pi]}")
    if mode == "quarter":
        if any(p != Fraction(1, 4) for p in pi):
            raise ValueError("pi mode 'quarter' names pi = 1/4 exactly")
        return "pi = (1/4, 1/4, 1/4, 1/4) exact"
    if mode == "ml":
        return f"pi = {[str(x) for x in pi]} (rationalized ML point, /1000 simplex)"
    raise ValueError(f"unknown pi mode {mode!r} (one of {PI_MODES})")


def check_ml_pi_bases(ds, topology):
    """The 'ml' pi mode's dataset preflight (no fit, no flint): every base
    must occur in the usable columns of the quartet data, else the ML
    frequency of the absent base is 0, which is not a positive point of the
    simplex.  RegisterUnavailable naming the absent base(s) and the unlock;
    returns the set of bases present.  Called by pinned_pi and by the front
    door BEFORE the router's capability refusal (module docstring: refusal
    order)."""
    from ..registers import RegisterUnavailable
    perm = TOPO_PERM[topology]
    present = set("".join(ds.raw_pattern_counts(perm)))
    missing = [b for b in "ACGT" if b not in present]
    if missing:
        raise RegisterUnavailable(
            f"pi mode 'ml' names the rationalized maximum-likelihood base frequencies, and "
            f"base{'s' if len(missing) > 1 else ''} {', '.join(missing)} never occur"
            f"{'' if len(missing) > 1 else 's'} in the usable columns of this data: the ML "
            f"frequency of an absent base is 0, which is not a positive point of the simplex "
            f"(the closed form needs pi > 0)",
            "use model 'HKY85-free-kappa' (pi = 1/4 exact) or data in which every base occurs")
    return present


def pinned_pi(ds, topology, mode, seed=0):
    """The exact rational base frequencies for the free-kappa lane:
    'quarter' -> 1/4 each; 'ml' -> the rationalized (/1000 simplex) ML
    point of the zoo's HKY85 fit (lanes.zoo_r2).  Returns (pi Fractions,
    description, fit-or-None)."""
    if mode == "quarter":
        pi = [Fraction(1, 4)] * 4
        return pi, pi_desc_of(pi, mode), None
    if mode != "ml":
        raise ValueError(f"unknown pi mode {mode!r} (one of {PI_MODES})")
    from ..registers import RegisterUnavailable
    from . import zoo_r2
    check_ml_pi_bases(ds, topology)
    fit = zoo_r2.fit_point(ds, topology, "HKY", seed=seed)
    pi_f = list(fit["pi"])
    scaled = [Fraction(round(p * 1000), 1000) for p in pi_f]
    scaled[max(range(4), key=lambda k: pi_f[k])] += 1 - sum(scaled)
    if any(p <= 0 for p in scaled):
        zero = [b for b, p in zip("ACGT", scaled) if p <= 0]
        raise RegisterUnavailable(
            f"pi mode 'ml': the rationalized (/1000 simplex) ML base frequencies of this data "
            f"put base{'s' if len(zero) > 1 else ''} {', '.join(zero)} at 0 (the fitted "
            f"frequency is below 1/2000); the closed form needs pi > 0",
            "use model 'HKY85-free-kappa' (pi = 1/4 exact)")
    pt = zoo_r2.rationalize_point(fit, "HKY")
    pi = [Fraction(x) for x in pt["pi"]]
    return pi, pi_desc_of(pi, mode), fit


def model_desc(pi_desc):
    return (f"HKY85 with kappa FREE under {KAPPA_PRIOR}; {pi_desc}; no rate "
            f"heterogeneity -- the R2 register certifies the integral over kappa and the five "
            f"branch lengths")


BRANCH_PRIOR = "t_e = -(3/4) ln u_e, u_e ~ U(0,1) iid on the 5 edges (the R2 engine's cube)"


def prior_desc(pi_desc):
    """The prior block of a free-kappa R2 certificate (the branch cube, the
    declared kappa prior, pi pinned by the model name)."""
    return {"branch_lengths": BRANCH_PRIOR, "kappa": KAPPA_PRIOR,
            "substitution_parameters": f"pi pinned ({pi_desc})"}


R3_CUBE_D = 6          # the plug-in's unit cube: (t1..t5, kappa)


def r3_model_desc(name, pi_desc):
    """The exact model label of the R3 plug-in of the free-kappa model
    (engine r3-hky-free-kappa); ``name`` is the model name the router
    parsed ('HKY85-free-kappa' | 'HKY85-free-kappa-mlpi')."""
    return (f"{name} (R3 plug-in of the free-kappa model: kappa free, {pi_desc}; "
            f"float-class cross-check of the free-kappa R2 enclosure)")


def r3_prior_desc(pi_desc):
    """The prior string of the R3 plug-in of the free-kappa model."""
    return (f"branch t_e ~ iid Exp(4/3) via u=exp(-4t/3); {KAPPA_PRIOR}; "
            f"{pi_desc}; cube order (t1..t5, kappa), d=6")


def lane_id():
    """The certificate's engine block: ONE sha-bound identity, this lane's
    own module pin (free_r2_lane in lanes/_pins.py -- the code that built
    the transition balls, the kappa tiling, the masses and the assembly),
    with the pinned v3 per-box engine it drives recorded beside it
    (v3_engine: pin key + sha, the v2 / v1 modules it imports) -- the
    verifier resolves the identity from the shipped pin table by sha and
    binds every recorded engine sha to its pin."""
    return dict(engine_id("free_r2_lane"),
                lane="phyloexact/lanes/free_r2.py",
                stage="stage-2 free-kappa: v3 per-box forms under kappa-interval HKY85 closed-form transition balls",
                v3_engine=engine_id("r2_enclosure_v3"),
                v2_sha256=pin_sha256("r2_enclosure_v2"), v1_sha256=pin_sha256("r2_enclosure"))


def hky_free_kappa_cube_loglik(ds, topology, pi):
    """fn: (n,6) unit cube -> (n,) lnL of the free-kappa model (t1..t5 under
    the branch transform, kappa under its LogNormal transform; pi pinned)
    -- the R3 plug-in of the SAME model the enclosure certifies (a
    float-class cross-check, never a bound)."""
    import numpy as np
    from . import zoo
    cols, wts = zoo.site_data(ds, topology)
    pif = np.array([[float(Fraction(x)) for x in pi]])

    def loglik(U):
        U = np.atleast_2d(np.asarray(U, dtype=float))
        if U.shape[1] != 6:
            raise ValueError(f"the free-kappa cube is 6-dimensional, got {U.shape[1]}")
        out = np.empty(U.shape[0])
        for i in range(0, U.shape[0], 4096):
            Ub = U[i:i + 4096]
            t = zoo.branch_from_u(Ub[:, 0:5])
            kappa = zoo.kappa_from_u(Ub[:, 5])
            ones = np.ones((t.shape[0], 1))
            out[i:i + 4096] = zoo._loglik_batch(cols, wts, zoo._kappa_to_s(kappa),
                                                np.repeat(pif, t.shape[0], axis=0), t, ones)
        return out
    return loglik
