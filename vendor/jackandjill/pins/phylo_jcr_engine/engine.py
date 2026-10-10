"""JC+R micro-engine: exact quartet evidence under integer-rate JC mixtures.

Built from the proven JC+R rationality lemma.  Everything exact:
Fraction / int.  No mod-p, no floats anywhere on a value path.

Model (pinned)
--------------
Unrooted quartet 12|34 (pendant edges e1..e4, internal edge e5), uniform
root, JC69 per rate class in the x-parameterization: per edge e the
spectral variable x_e = exp(-4 beta_e t_e), edge transition probabilities

    P_same(x_e) = (1 + 3 x_e)/4,     P_diff(x_e) = (1 - x_e)/4,

branch prior x_e ~ Lebesgue on (0,1), i.i.d. over the 5 edges.  R integer
rate classes on the pinned ladder rho = (1, 2, ..., R); a class-r site
evolves with all rates multiplied by rho_r, which exponentiates the
spectral variable, x_e -> x_e^{rho_r} — exact for any real multiplier, but
POLYNOMIAL in x_e only for integer multipliers, which is why the lemma
pins integer rates.  Mixture weights (w_1..w_R) ~ Dirichlet(1,..,1)
(uniform on the simplex); each site draws its class i.i.d.  Per-site
likelihood for leaf pattern s:

    p_s^mix(x, w) = sum_r w_r * p_s^JC(x_1^{rho_r}, ..., x_5^{rho_r}).

This is the exact-register analog of discrete rate heterogeneity — it is
NOT the discrete-Gamma (+Gamma4) model, whose quantile-mean rates are
irrational and destroy exact rationality.  JC relabeling symmetry (full S4
on the states) survives the mixture, so the sufficient statistic is the
15-class fold count vector u (set partitions of the 4 leaves).

The rationality lemma (proven; made executable here)
----------------------------------------------------
For every count vector u, every R >= 1: the evidence

    Z(T; u) = int_simplex int_cube prod_c (p_c^mix(x,w))^{u_c} dx dDir(w)

is an exact rational with the a-priori denominator bound

    den(Z) | 256^N * lcm(1..R*N+1)^5 * (N+R-1)!/(R-1)!,       N = |u|.

The constructive route is the atom/lattice factorization: with the
integer atoms A_c(x, w) = 256 p_c^mix (per-edge exponent support
{0, rho_1..rho_R}, w-degree exactly 1, all five edges of a site sharing
one r), the N-fold convolution W_u = *_c A_c^{* u_c} gives

    Z = 256^{-N} sum_{(m,k)} W_u(m,k) * prod_e M(m_e) * M_w(k),
    M(m) = 1/(m+1),   M_w(k) = prod_r k_r! * (R-1)! / (N+R-1)!,

where m ranges over per-edge exponents and k over the class-count simplex
(k_r sums to N).  `evidence_jcr` implements exactly this, with the inner
contraction in all-integer arithmetic after clearing the moment table's
common denominator.  `evidence_split_route` is an independent second
factorization (integrate the weights analytically per rate-class split,
then contract each split's x-lattice separately); both routes must agree
byte-identically — the split-independence certificate used by the
validation battery.

What scales, what doesn't (general-R story)
-------------------------------------------
The engine is written for general R and is correct for any R, but the
convolution support grows steeply with both N and R (the stretched
lattice reaches (R*N+1)^5 per-edge points times an (R-1)-dimensional
class-count simplex, and the measured mixture-core density tracks the
dense cap — there is no recompression collapse like the plain-JC or K2P
base cones).  Exact JC+R evidence is therefore a MICRO-scale register:
calls complete in seconds only for small N, with the reach shrinking as R
grows, and locus-scale exact evaluation is closed by measurement (the
mixture-core cost grows ~ n^{8.2} at four rate classes, putting a
tRNA-scale locus around 1e19 multiply-adds).  The shipped admission
envelope (enforced by the router and the lane preflight, measured on the
validation host) covers R <= 2; calls beyond the envelope are refused by
name with the measured boundary.

Reduction gates (all mandatory, checked by the battery):
  * R = 1 reduces to plain JC69 byte-identically (same prior, same values).
  * The degenerate corner w = e_1 reduces to plain JC for any R.
  * At N = 1 the evidence is the E[w_r]-mix of stretched-JC evidences,
    Z = (1/R) sum_r Z_JC(rho_r); this decomposition holds ONLY at N = 1.

States A=0, G=1, C=2, T=3; fold labels are first-occurrence 'xxyz'-style
strings over 'xyzw' (15 classes).
"""
import time
from collections import defaultdict
from fractions import Fraction
from math import comb, factorial, lcm

# ---------------------------------------------------------------------------
# fold classes and the integer JC atoms (first principles)
# ---------------------------------------------------------------------------
S2I = {"A": 0, "G": 1, "C": 2, "T": 3, "U": 3}
_FOLD_CHARS = "xyzw"


def fold_label(pattern):
    """First-occurrence fold of a length-4 string/tuple -> 'xxyz'-style."""
    m, out = {}, []
    for c in pattern:
        if c not in m:
            m[c] = _FOLD_CHARS[len(m)]
        out.append(m[c])
    return "".join(out)


def _build_atoms15():
    """Integer monomial atoms 256*p_c^JC as {(d1..d5): int}, d_e in {0,1},
    one per JC fold class.  Built from first principles: sum over the 16
    internal-state pairs (a,b) of the product of edge factors, each factor
    f1 = 1+3x (equal endpoints) or f0 = 1-x (different endpoints); edge
    order (e1, e2, e3, e4, e5) with e1,e2 pendant to the (1,2) cherry,
    e3,e4 to the (3,4) cherry, e5 internal.  p = 4^{-6} * sum, so
    256*p = sum/16 — exact integer division, asserted."""
    atoms = {}
    for s0 in range(4):
        for s1 in range(4):
            for s2 in range(4):
                for s3 in range(4):
                    lab = fold_label((s0, s1, s2, s3))
                    if lab in atoms:
                        continue
                    poly = defaultdict(int)
                    for a in range(4):
                        for b in range(4):
                            eq = (a == s0, a == s1, b == s2, b == s3, a == b)
                            for mask in range(32):
                                coeff = 1
                                key = []
                                for e in range(5):
                                    d = (mask >> e) & 1
                                    key.append(d)
                                    if d:
                                        coeff *= 3 if eq[e] else -1
                                poly[tuple(key)] += coeff
                    out = {}
                    for kk, v in poly.items():
                        if v:
                            assert v % 16 == 0, (lab, kk, v)
                            out[kk] = v // 16
                    atoms[lab] = out
    assert len(atoms) == 15
    return atoms


ATOMS15 = _build_atoms15()
FOLD_LABELS = tuple(sorted(ATOMS15))


def _plain_jc_value(lab, rho=1):
    """Single-site stretched-JC evidence Z_JC(rho; lab) =
    256^-1 sum_d atom[d] prod_e 1/(rho*d_e + 1)."""
    Z = Fraction(0)
    for kk, v in ATOMS15[lab].items():
        term = Fraction(v, 256)
        for d in kk:
            term /= (rho * d + 1)
        Z += term
    return Z


# import-time self-check: the three classical single-site JC values.
# A wrong atom table must fail here, before any evidence is served.
assert _plain_jc_value("xxxx") == Fraction(103, 4096)
assert _plain_jc_value("xyzw") == Fraction(7, 4096)
assert _plain_jc_value("xxyz") == Fraction(15, 4096)


# ---------------------------------------------------------------------------
# count-vector helpers
# ---------------------------------------------------------------------------
def u15_from_fold_counts(counts):
    """{'xxyz'-style fold label: n} -> validated u15 dict."""
    u = {}
    for lab, n in counts.items():
        lab = str(lab).lower()
        if lab not in ATOMS15:
            raise ValueError(f"unknown fold label {lab!r} "
                             f"(15 classes: {FOLD_LABELS})")
        if int(n) < 0:
            raise ValueError("counts must be nonnegative")
        if int(n):
            u[lab] = u.get(lab, 0) + int(n)
    return u


def u15_from_raw_counts(counts):
    """{'ACGT'-pattern: n} -> u15 (folds the raw patterns)."""
    u = {}
    for pat, n in counts.items():
        lab = fold_label(str(pat).upper().replace("U", "T"))
        if int(n):
            u[lab] = u.get(lab, 0) + int(n)
    return u


# ---------------------------------------------------------------------------
# convolution over the joint (m, k) lattice
# ---------------------------------------------------------------------------
def _atom_lifted(lab, R):
    """Mixture atom of fold class lab on the joint lattice:
    {(m1..m5, k1..kR): int} — the r-class copy carries per-edge exponents
    stretched by rho_r = r and the k-basis vector e_r."""
    out = {}
    for r in range(1, R + 1):
        k = tuple(1 if j == r else 0 for j in range(1, R + 1))
        for kk, v in ATOMS15[lab].items():
            key = tuple(d * r for d in kk) + k
            out[key] = out.get(key, 0) + v
    return out


def _conv_sites(atoms_with_counts, width, maxfield):
    """Sequential convolution of (atom, count) site factors.

    Lattice keys (length ``width``, every field bounded by ``maxfield``
    throughout the whole product) are packed into single integers with a
    per-field bit width sized so fieldwise addition can never carry across
    fields; one site-convolution step then costs |W| * |atom| single
    integer additions.  The atom is small (<= 13R terms), so the
    sequential product beats repeated squaring of near-final-support
    arrays on every micro-scale input.  Returns (W, bits) with W keyed by
    packed integers.
    """
    bits = max(int(maxfield), 1).bit_length() + 1   # strict headroom
    shifts = [bits * i for i in range(width)]

    def pack(t):
        key = 0
        for x, s in zip(t, shifts):
            assert 0 <= x <= maxfield
            key |= x << s
        return key

    W = {0: 1}
    for atom, n in atoms_with_counts:
        packed = [(pack(k), v) for k, v in atom.items()]
        for _ in range(n):
            out = defaultdict(int)
            for kw, vw in W.items():
                for ka, va in packed:
                    out[kw + ka] += vw * va
            W = dict(out)
    return W, bits


def _unpack(key, width, bits):
    mask = (1 << bits) - 1
    return tuple((key >> (bits * i)) & mask for i in range(width))


# ---------------------------------------------------------------------------
# the evidence (the lemma's factorization, executable)
# ---------------------------------------------------------------------------
def evidence_jcr(u15, R):
    """Exact Z(T; u) for R integer rate classes on the ladder (1..R).

    u15 : {fold label: count} (validated; use u15_from_fold_counts).
    Returns a dict with Z (Fraction), N, R, support/ops statistics and
    walls.  NO envelope is enforced here — admission control lives with
    the router and the lane preflight (shared feasibility test), so the
    engine itself stays a pure function of the lemma.
    """
    t00 = time.time()
    R = int(R)
    if R < 1:
        raise ValueError(f"R must be a positive integer (got {R})")
    u15 = u15_from_fold_counts(u15)
    N = sum(u15.values())
    if N == 0:
        raise ValueError("empty count vector")

    # ---- W_u by sequential site convolution (packed keys) ----
    t0 = time.time()
    W, bits = _conv_sites([(_atom_lifted(lab, R), u15[lab])
                           for lab in sorted(u15)], 5 + R, R * N)
    t_build = time.time() - t0

    # ---- contraction: all-int inner sum, single closing Fraction ----
    # Z = 256^-N sum W(m,k) prod_e 1/(m_e+1) * prod_r k_r! (R-1)!/(N+R-1)!
    t0 = time.time()
    D = lcm(*range(1, R * N + 2))
    Ki = [D // (m + 1) for m in range(R * N + 1)]
    kfact = [factorial(j) for j in range(N + 1)]
    Zint = 0
    ops = 0
    for key, v in W.items():
        fields = _unpack(key, 5 + R, bits)
        t = v
        for me in fields[:5]:
            t *= Ki[me]
        for kr in fields[5:]:
            t *= kfact[kr]
        Zint += t
        ops += 1
    Z = Fraction(Zint * factorial(R - 1),
                 256 ** N * D ** 5 * factorial(N + R - 1))
    t_contract = time.time() - t0

    return {
        "Z": Z, "N": N, "R": R, "support": len(W), "ops": ops,
        "walls": {"build": t_build, "contract": t_contract,
                  "total": time.time() - t00},
    }


# ---------------------------------------------------------------------------
# independent second route (split-independence certificate)
# ---------------------------------------------------------------------------
def _compositions(n, parts):
    if parts == 1:
        yield (n,)
        return
    for first in range(n + 1):
        for rest in _compositions(n - first, parts - 1):
            yield (first,) + rest


def evidence_split_route(u15, R):
    """The same Z through a DIFFERENT factorization: integrate the weights
    analytically per rate-class split, then contract each split's pure-x
    lattice separately.

        Z = sum_{splits {n_{c,r}}} [prod_c multinomial(u_c; n_{c,.})]
            * M_w(k) * Z_x(split),
        Z_x = 256^-N sum_m W_split(m) prod_e 1/(m_e+1),

    where k_r = sum_c n_{c,r} and W_split convolves each class's atom at
    its assigned stretch only (5-D lattice, no w dimension).  Independent
    intermediates from evidence_jcr; byte-identical results required
    (the battery's split-independence leg).  Cost grows with the number
    of splits — use at micro scale only.
    """
    R = int(R)
    if R < 1:
        raise ValueError(f"R must be a positive integer (got {R})")
    u15 = u15_from_fold_counts(u15)
    N = sum(u15.values())
    if N == 0:
        raise ValueError("empty count vector")
    labs = sorted(u15)

    def stretched_atom(lab, rho):
        return {tuple(d * rho for d in kk): v
                for kk, v in ATOMS15[lab].items()}

    Z = Fraction(0)
    Mw_den = factorial(N + R - 1)

    def rec(i, mult, k, parts):
        nonlocal Z
        if i == len(labs):
            # x-contraction of this split
            W, bits = _conv_sites([(stretched_atom(lab, rho), n)
                                   for lab, rho, n in parts if n], 5, R * N)
            Zx = Fraction(0)
            for key, v in W.items():
                term = Fraction(v)
                for me in _unpack(key, 5, bits):
                    term /= (me + 1)
                Zx += term
            Mw = Fraction(1, Mw_den)
            for kr in k:
                Mw *= factorial(kr)
            Mw *= factorial(R - 1)
            Z += mult * Mw * Zx / 256 ** N
            return
        lab = labs[i]
        for split in _compositions(u15[lab], R):
            # multinomial(u_c; split)
            mc = factorial(u15[lab])
            for n in split:
                mc //= factorial(n)
            rec(i + 1, mult * mc,
                tuple(a + b for a, b in zip(k, split)),
                parts + [(lab, r + 1, split[r]) for r in range(R)])

    rec(0, 1, (0,) * R, [])
    return Z


# ---------------------------------------------------------------------------
# a-priori denominator bound (the lemma's L-a bound)
# ---------------------------------------------------------------------------
def denominator_bound(N, R):
    """den(Z) | 256^N * lcm(1..R*N+1)^5 * (N+R-1)!/(R-1)!  (exact int)."""
    return (256 ** N * lcm(*range(1, R * N + 2)) ** 5
            * factorial(N + R - 1) // factorial(R - 1))


def bound_check(Z, N, R):
    """(description, divides) for the certificate."""
    desc = (f"den(Z) | 256^{N} * lcm(1..{R * N + 1})^5 * "
            f"({N + R - 1})!/({R - 1})! (JC+R rationality lemma bound)")
    return desc, denominator_bound(N, R) % Z.denominator == 0


# ---------------------------------------------------------------------------
# reduction helpers (gates)
# ---------------------------------------------------------------------------
def stretched_jc_value(u15, rho):
    """Plain stretched-JC evidence Z_JC(rho; u) — the degenerate corner
    w = e_r of the mixture (all weight on the class with multiplier rho).
    At rho = 1 this is the plain JC69 evidence."""
    u15 = u15_from_fold_counts(u15)
    N = sum(u15.values())
    W, bits = _conv_sites([({tuple(d * rho for d in kk): v
                             for kk, v in ATOMS15[lab].items()}, u15[lab])
                           for lab in sorted(u15)], 5, rho * N)
    Z = Fraction(0)
    for key, v in W.items():
        term = Fraction(v)
        for me in _unpack(key, 5, bits):
            term /= (me + 1)
        Z += term
    return Z / 256 ** N


def n1_decomposition(lab, R):
    """The N=1 identity: Z_mix({lab: 1}, R) == (1/R) sum_r Z_JC(rho_r; lab).
    Returns (mixture value, decomposition value) — equal iff correct.
    Holds ONLY at N = 1 (shared w and shared x couple sites at N >= 2)."""
    mix = evidence_jcr({lab: 1}, R)["Z"]
    dec = sum(( _plain_jc_value(lab, rho) for rho in range(1, R + 1)),
              Fraction(0)) / R
    return mix, dec
