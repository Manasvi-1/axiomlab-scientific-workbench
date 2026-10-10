"""K3ST lane: exact rational quartet evidence under the Kimura
three-substitution-type model (the Abelian group model on Z2 x Z2).

Wraps (READ-ONLY, path-pinned) pins/phylo_k3st_engine/engine.py.  Three
rates alpha, beta, gamma for the three substitution types (transitions
A<->G, C<->T; transversions A<->C, G<->T; transversions A<->T, G<->C); K2P is
beta = gamma.  Two pinned per-edge prior domains, both proven rational:

  'phys'  Lebesgue on the PHYSICAL image of the rate-time orthant in the
          spectral variables (the K3ST analogue of the K2P mech domain).
          Default for model='K3ST' (alias 'K3ST-phys').  Volume 1/4 per
          edge (unnormalized, like the K2P mech prior's 2/3).
  'rect'  Lebesgue on (0,1)^3 per edge -- the certification rectangle,
          unphysical in part (explicit opt-in as model='K3ST-rect'; the
          evidence there may legitimately be negative, as on K2P-rect).

THE K3ST RATIONALITY LEMMA (proved here; executable in the pinned engine)
=======================================================================
Setting.  Unrooted quartet 12|34 (pendant edges e1..e4, internal edge
e5), uniform root, states identified with the Klein group K = Z2 x Z2 as
A=(0,0), G=(1,0), C=(0,1), T=(1,1).  The K3ST generator is a function of
the difference j - i in K: Q(u) = alpha, Q(v) = beta, Q(w) = gamma for
u=(1,0), v=(0,1), w=(1,1), Q(0) = -(alpha+beta+gamma).

Lemma 1 (Hadamard conjugation; Kimura 1981, Hendy-Penny 1993).  The
characters chi_a(g) = (-1)^{a.g}, a in K, diagonalize every function of
the difference on K, so P_t = exp(tQ) has entries P_t(j - i) with

    4 P_t(g) = sum_a chi_a(g) exp(t lambda_a),
    lambda_0 = 0, lambda_u = -2(alpha+gamma), lambda_v = -2(beta+gamma),
    lambda_w = -2(alpha+beta).

With the per-edge spectral variables p_e = exp(t_e lambda_v),
q_e = exp(t_e lambda_u), r_e = exp(t_e lambda_w):
4P(0) = 1+p+q+r, 4P(u) = 1+p-q-r, 4P(v) = 1-p+q-r, 4P(w) = 1-p-q+r.
(Proof: lambda_a = sum_g Q(g) chi_a(g), and the inverse transform of a
function on an Abelian group is (1/|K|) sum_a chi_a(g) f-hat(a).)

Lemma 2 (integer Fourier atoms).  For a leaf pattern s in K^4 the pattern
probability is
    256 p_s = sum_{chi even} chi(s) prod_e var_e(chi_e),
where chi = (chi_1..chi_4) runs over the 64 characters of K^4 with
chi_1 chi_2 chi_3 chi_4 = 1, chi_e is the product of the leaf characters on
one side of edge e (chi_{e5} = chi_1 chi_2), and var(1) = 1, var(v) = p_e,
var(u) = q_e, var(w) = r_e.  Distinct chi give distinct monomials (the edge
character on each of e1, e2, e3 is read off its variable), so 256 p_s is a
polynomial with exactly 64 terms of coefficient +-1, of degree at most one
in each variable, with at most one of (p_e, q_e, r_e) per edge per site.
p_s depends on s only through its translation class s + K: the 256
patterns fall into 64 classes of size 4, and the 64-class count vector is
the sufficient statistic (the K2P D4-orbit fold to 36 classes merges the
v- and w-types and is NOT sufficient for K3ST; the JC 15-class fold is
not either).
(Proof: with the uniform root, p_s = (1/4) sum_{a,b in K} prod_e P_e(edge
difference); expanding each P_e by Lemma 1 and summing the internal states
a, b over K kills every character product that is not constant on the
internal nodes, which is exactly the condition prod chi_i = 1 with the
edge characters as stated; the normalization follows from sum_s p_s = 1.)

Lemma 3 (rational moments).  Let the prior be a product of per-edge
measures pi_e on the spectral variables.  Then
    Z(T; u) = 256^{-N} sum_m W_u(m) prod_e M_e(a_e, b_e, c_e),
    M_e(a,b,c) = int p^a q^b r^c dpi_e(p,q,r),    a+b+c <= N,
where W_u is the integer convolution of the site atoms of Lemma 2 and the
monomials m range over per-edge exponent triples with a+b+c <= N.  Hence Z
is rational as soon as every moment on that lattice is rational, and
den(Z) divides 256^N times the lcm of the moment denominators over the
five edges.
  (a) D-rect, Lebesgue on (0,1)^3:  M(a,b,c) = 1/((a+1)(b+1)(c+1)), so
      den(Z) | 256^N lcm(1..N+1)^15.
  (b) D-phys, Lebesgue on the physical image.  The map (a',b',c') =
      (alpha t, beta t, gamma t) in (0,inf)^3 -> (p,q,r) =
      (e^{-2(b'+c')}, e^{-2(a'+c')}, e^{-2(a'+b')}) is a bijection onto
      D_phys = {0<p,q,r<1 : p > qr, q > pr, r > pq} (inverse a' =
      (1/4) ln(p/(qr)) etc.; positivity of a',b',c' IS the three quadric
      inequalities) with Jacobian |d(p,q,r)/d(a',b',c')| = 16 pqr.  Hence
      M(a,b,c) = 16 int_{(0,inf)^3} exp(-2[(b'+c')(a+1) + (a'+c')(b+1)
               + (a'+b')(c+1)]) da' db' dc'
               = 2 / ((a+b+2)(a+c+2)(b+c+2)),
      every factor at most N+2, so den(Z) | 256^N lcm(1..N+2)^15.  The
      measure has mass 1/4 per edge and equals the pushforward of
      rate-times iid Exponential(rate 4) scaled by 1/4.
Both bounds are a-priori and are what the certificate checks.

What is NOT rational (the wall, stated precisely).  A K3ST edge at FIXED
rate ratios traces the curve (p, p^s, p^{s'}) with s = (alpha+gamma)/
(beta+gamma), s' = (alpha+beta)/(beta+gamma) -- the K3ST analogue of the
K2P relation y = x^rho.  Lebesgue in p along that curve has moments
1/(a + s b + s' c + 1): rational iff s and s' are rational (then Z is
rational with denominators from the linear forms a + s b + s' c + 1 on the
lattice), and NOT rational for irrational ratios.  Marginalizing the ratio
pair over any continuous prior turns those moments into logarithms of
rational functions of the exponents (int ds/(a + s b + ...) is a log), so
the evidence is transcendental in general; a bounded-uniform prior on the
rate-times gives moments carrying exp(-kT); a Gamma prior of non-integer
shape gives algebraic-irrational moments ((rate/(rate+k))^shape).  None of
these is a register of this package: only D-rect and D-phys are served,
and every other prior is refused by name.

Reduction laws (validation-battery gates, all against DIFFERENT engines):
  * on the K2P sub-manifold q = r the atoms specialize to the K2P atoms,
    so the K3ST count-basis contraction evaluated with the K2P engine's
    moment functionals must equal the shipped K2P engine's exact value
    byte for byte (both K2P domains) -- the beta = gamma positive control;
  * on p = q = r (all rates equal) it must equal the JC69 exact value;
  * the count-basis route and the Fourier monomial route agree exactly;
  * a direct symbolic integration of the model definition (sympy over the
    fifteen spectral variables for D-rect; over the rate-time orthant for
    D-phys) reproduces the engine value byte for byte on a tiny fixture.

Admission is register-honest: the SAME measured feasibility envelope as
the router (router.k3st_feasible) preflights every call, so the two can
never disagree; walled inputs raise RegisterUnavailable naming N and the
limit.  The engine is written for any N and is exact at any N; the
envelope is a measured cost wall of this micro engine (the packed-key
support grows like the number of distinct per-edge type histograms
reachable by N sites), not a missing proof.  The measurement is the
shipped receipt pins/frontier_measure/K3ST_MEASURE_n6.json
(scripts/k3st_measure.py; sha-pinned, read by gate V36): supports and
walls per composition and domain live there, never in the code or the
documents.
"""
from fractions import Fraction

from ._pins import load_pinned, engine_id
from ..registers import RegisterUnavailable

DOMAINS = ("phys", "rect")


def _eng():
    return load_pinned("k3st_engine")


def lane_id(mode):
    return dict(engine_id("k3st_engine"), lane="phylo_k3st_engine/engine.py",
                mode=mode)


def model_label(domain):
    """The exact model label a K3ST R1 certificate carries (the verifier
    binds it to the engine identity and the recorded domain)."""
    return (f"K3ST ({domain} domain; three substitution types "
            f"alpha/beta/gamma, 64 translation classes)")


def mode_string(domain):
    """The exact engine.mode string the lane emits; the verifier binds a
    certificate's mode to it byte for byte (the domain token in the mode,
    engine.stats.domain and the model label must all agree)."""
    return f"k3st-micro (count-basis site convolution), domain {domain}"


# ---------------- dataset -> engine inputs ----------------

def u64_from_raw_counts(counts):
    """{'ACGT'-pattern: n} -> 64-class count vector keyed by translation
    class representatives (4-tuples of state indices A=0,G=1,C=2,T=3)."""
    return _eng().u64_from_raw_counts(counts)


def sufficient_stats(ds, topology="12|34"):
    """The K3ST sufficient statistic: the 64 translation-class counts
    (compression declared 'k3st-64-class', raw counts required).  NOT yet
    wired into px.check_adequacy / px.prior_predictive, which refuse K3ST
    by name (lanes.adequacy._exact_adequacy_refusal); this is the class
    system that unlock would use (multiplicity 4 per class)."""
    from ..dataset import TOPO_PERM
    e = _eng()
    u = u64_from_raw_counts(ds.raw_pattern_counts(TOPO_PERM[topology]))
    return {"compression": "k3st-64-class (translation orbits)",
            "class_counts": {e.pat_name(r): n for r, n in sorted(u.items())}}


# ---------------- evidence ----------------

def k3st_evidence(u64, domain, preflight=True):
    """Exact K3ST quartet evidence on 'phys' or 'rect'.  Returns the
    engine result dict: Z (Fraction) + support/wall statistics.
    Preflight: the SAME feasibility envelope as the router
    (router.k3st_feasible) on the actual count vector."""
    e = _eng()
    if domain not in DOMAINS:
        raise ValueError(f"K3ST domain must be one of {DOMAINS}, got "
                         f"{domain!r}")
    N = sum(int(n) for n in u64.values())
    if preflight:
        from ..router import k3st_feasible
        ok, why = k3st_feasible(N)
        if not ok:
            raise RegisterUnavailable(
                f"K3ST exact micro engine walled: {why}",
                "truncate to the measured envelope, or supply a plug-in "
                "loglik for R3")
    return e.evidence_k3st(u64, domain)


# ---------------- certified-register denominator bound ----------------

def denominator_bound(N, domain):
    return _eng().denominator_bound(N, domain)


def bound_check(Z, N, domain):
    """(description, divides) for the certificate."""
    return _eng().bound_check(Z, N, domain)


# The prior-volume rule (the unnormalized per-edge mass, 1/4 on D-phys and
# 1 on D-rect, (1/4)^5 per quartet) lives in ONE table only:
# evidence.PRIOR_VOLUME_OF_PRIOR, read by the producer and the verifier
# through evidence.prior_volume_of_prior.  This module carries no copy.


def as_fraction(Z):
    return Fraction(Z)
