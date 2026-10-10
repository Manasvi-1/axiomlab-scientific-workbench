"""K3ST micro-engine: exact quartet evidence under the Kimura
three-substitution-type model (the Abelian group model on Z2 x Z2).

Everything exact: Fraction / int.  No mod-p, no floats anywhere on a value
path.  The phyloexact package wraps this file read-only as its R1 (exact)
lane for the model strings 'K3ST' / 'K3ST-phys' / 'K3ST-rect'.

Model (pinned)
--------------
States A=(0,0), G=(1,0), C=(0,1), T=(1,1) in the Klein four-group K.  A
substitution from i to j is of type j-i in K: type u=(1,0) at rate alpha
(the transitions A<->G, C<->T), type v=(0,1) at rate beta (A<->C, G<->T),
type w=(1,1) at rate gamma (A<->T, G<->C).  K2P is beta = gamma.

The kernel is a function of the difference, so its Fourier transform
diagonalizes it (Hadamard conjugation): with the characters
chi_a(g) = (-1)^{a.g} the eigenvalues are lambda_u = -2(alpha+gamma),
lambda_v = -2(beta+gamma), lambda_w = -2(alpha+beta), and with the
per-edge SPECTRAL VARIABLES

    p_e = exp(lambda_v t_e),  q_e = exp(lambda_u t_e),  r_e = exp(lambda_w t_e)

the transition probabilities are the four Hadamard rows

    4 P(0) = 1 + p + q + r,     4 P(u) = 1 + p - q - r,
    4 P(v) = 1 - p + q - r,     4 P(w) = 1 - p - q + r.

At q = r = y, p = x these are the K2P factors (1+x+2y)/4, (1+x-2y)/4,
(1-x)/4, (1-x)/4 of the pinned K2P engine, whose conventions (tree 12|34,
pendant edges e1..e4, internal edge e5, uniform root) this engine shares.

The rationality lemma (proved in the module docstring of
phyloexact/lanes/k3st.py and in MODELS.md; executable here)
-------------------------------------------------------------------------
(i) For every leaf pattern s, 256 p_s(p,q,r) = sum over the 64 even
    characters chi = (chi_1..chi_4), prod chi_i = 1, of chi(s) times the
    monomial prod_e var_e(chi_e), var(1)=1, var(v)=p_e, var(u)=q_e,
    var(w)=r_e, where chi_e is the product of the leaf characters on one
    side of edge e.  Distinct chi give distinct monomials, so 256 p_s is an
    integer polynomial with exactly 64 terms of coefficient +-1, degree at
    most one in each of the fifteen variables, and at most one of
    (p_e, q_e, r_e) per edge per site.  p_s depends on s only through its
    translation class s + K (64 classes of size 4).
(ii) The evidence of a count vector u (N = |u|) under any prior that is a
    product of per-edge measures pi_e is
        Z = 256^{-N} sum_m W_u(m) prod_e M_e(a_e, b_e, c_e),
        M_e(a,b,c) = int p^a q^b r^c dpi_e,   a+b+c <= N,
    with W_u the integer convolution of the site atoms.  Z is rational
    whenever every moment M_e on that lattice is rational.
(iii) Two per-edge priors with rational moments:
    D-rect  Lebesgue on (0,1)^3:   M(a,b,c) = 1/((a+1)(b+1)(c+1)),
            den(Z) | 256^N lcm(1..N+1)^15.
    D-phys  Lebesgue on the PHYSICAL image {0<p,q,r<1: p>qr, q>pr, r>pq}
            of the rate-time orthant (alpha t, beta t, gamma t) in (0,inf)^3
            (the K3ST analogue of the K2P mech domain {y < sqrt x}):
            the substitution (a,b,c) = (alpha t, beta t, gamma t) has
            Jacobian |d(p,q,r)/d(a,b,c)| = 16 pqr, so
            M(a,b,c) = 16 int exp(-2[(b+c)(a'+1)+(a+c)(b'+1)+(a+b)(c'+1)])
                     = 2 / ((a'+b'+2)(a'+c'+2)(b'+c'+2)),
            den(Z) | 256^N lcm(1..N+2)^15.  Volume 1/4 per edge;
            equivalently the rate-times are iid Exponential(rate 4).
    What is NOT rational: a fixed rate ratio traces the curve
    (p, p^s, p^s') with s = (alpha+gamma)/(beta+gamma),
    s' = (alpha+beta)/(beta+gamma), and Lebesgue in p along it has moments
    1/(a + s b + s' c + 1) -- rational iff s, s' are rational;
    marginalizing the ratios over a continuous prior turns those moments
    into logarithms; a bounded-uniform prior on the rate-times gives
    moments carrying exp(-kT); a Gamma prior of non-integer shape gives
    algebraic-irrational moments.  None of these is served by this engine.

Engine routes
-------------
`evidence_k3st(u64, dom)` is the COUNT-BASIS route: the site atom is the
sum over the 16 internal-state histories of the per-edge substitution
TYPES (as in the K2P engine's G_atom), W_u is the packed-key sequential
site convolution, and the kernel table K_N(n_0,n_u,n_v,n_w) =
int F_0^{n_0} F_u^{n_u} F_v^{n_v} F_w^{n_w} dpi is filled by exact
expansion against the moment functional.  `evidence_monomial(u64, M)` is
the FOURIER route of (i)-(ii) (pattern polynomials multiplied out,
moments applied monomial by monomial; no internal-state sum, no kernel
table) -- an independent cross-route used by the validation battery.
The collapse domains 'k2p-rect' / 'k2p-mech' / 'jc' evaluate the same
count-basis contraction on the K2P sub-manifold q = r (and p = q = r for
JC) against the K2P engine's moment functionals: the value must equal the
shipped K2P (resp. JC69) engine's exact value byte for byte -- the
positive control the battery runs against a DIFFERENT engine.
"""
import time
from collections import defaultdict
from fractions import Fraction
from math import lcm

# ---------------------------------------------------------------------------
# Klein group, substitution types, Hadamard rows
# ---------------------------------------------------------------------------
K4 = [(0, 0), (1, 0), (0, 1), (1, 1)]           # A, G, C, T
IDX = {0: (0, 0), 1: (1, 0), 2: (0, 1), 3: (1, 1)}
S2I = {"A": 0, "G": 1, "C": 2, "T": 3, "U": 3}
LETTERS = "AGCT"
TYPES = ((0, 0), (1, 0), (0, 1), (1, 1))        # identity, u(alpha), v(beta), w(gamma)
TYPE_INDEX = {g: i for i, g in enumerate(TYPES)}
TYPE_NAMES = ("eq", "alpha (A<->G, C<->T)", "beta (A<->C, G<->T)",
              "gamma (A<->T, G<->C)")
# 4 P(type) as coefficient rows over (1, p, q, r) -- the Hadamard rows
HROWS = ((1, 1, 1, 1), (1, 1, -1, -1), (1, -1, 1, -1), (1, -1, -1, 1))


def kadd(g, h):
    return ((g[0] + h[0]) % 2, (g[1] + h[1]) % 2)


def chi(a, g):
    """Character chi_a(g) = (-1)^{a.g}."""
    return -1 if (a[0] * g[0] + a[1] * g[1]) % 2 else 1


# ---------------------------------------------------------------------------
# translation classes (64), count vectors
# ---------------------------------------------------------------------------
def class_rep(s):
    """Representative of the translation class s + K: the lexicographic
    minimum of the four translates (as 4-tuples of state indices)."""
    best = None
    for g in K4:
        t = tuple(K4.index(kadd(IDX[c], g)) for c in s)
        if best is None or t < best:
            best = t
    return best


def all_patterns():
    return [(a, b, c, d) for a in range(4) for b in range(4)
            for c in range(4) for d in range(4)]


CLASS_REPS = sorted({class_rep(s) for s in all_patterns()})
REP_OF = {s: class_rep(s) for s in all_patterns()}
assert len(CLASS_REPS) == 64


def pat_name(s):
    return "".join(LETTERS[c] for c in s)


def read_quartet_fasta(path):
    seqs = []
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            seqs.append("")
        elif line:
            seqs[-1] += line.upper()
    assert len(seqs) == 4 and len({len(s) for s in seqs}) == 1
    sites = []
    for col in zip(*seqs):
        if all(c in S2I for c in col):
            sites.append(tuple(S2I[c] for c in col))
    return sites


def counts64(sites):
    u = defaultdict(int)
    for s in sites:
        u[REP_OF[tuple(s)]] += 1
    return dict(u)


def u64_from_raw_counts(counts):
    """{'ACGT'-pattern: n} -> 64-class count vector keyed by class reps."""
    u = {}
    for pat, n in counts.items():
        key = tuple(S2I[c] for c in str(pat).upper().replace("U", "T"))
        if len(key) != 4:
            raise ValueError(f"pattern {pat!r} is not a quartet pattern")
        if int(n) < 0:
            raise ValueError("counts must be nonnegative")
        if int(n):
            rep = REP_OF[key]
            u[rep] = u.get(rep, 0) + int(n)
    return u


# ---------------------------------------------------------------------------
# (i) Fourier-basis pattern polynomials: 256 p_s = sum_chi chi(s) prod var
# ---------------------------------------------------------------------------
def even_characters():
    out = []
    for c1 in K4:
        for c2 in K4:
            for c3 in K4:
                c4 = kadd(kadd(c1, c2), c3)       # prod chi_i = 1
                out.append((c1, c2, c3, c4, kadd(c1, c2)))   # edge chars
    assert len(out) == 64
    return out


EVEN_CHARS = even_characters()
_VAR_OF = {(0, 0): None, (0, 1): 0, (1, 0): 1, (1, 1): 2}   # p, q, r slots


def pattern_poly(s):
    """256 p_s as {15-tuple exponent key: +-1}; key slots (p_e,q_e,r_e) per
    edge e1..e5 in order."""
    sg = [IDX[c] for c in s]
    poly = defaultdict(int)
    for ch in EVEN_CHARS:
        sign = 1
        for i in range(4):
            sign *= chi(ch[i], sg[i])
        key = [0] * 15
        for e in range(5):
            slot = _VAR_OF[ch[e]]
            if slot is not None:
                key[3 * e + slot] = 1
        poly[tuple(key)] += sign
    poly = {k: v for k, v in poly.items() if v}
    assert len(poly) == 64 and all(abs(v) == 1 for v in poly.values())
    return dict(poly)


_PCACHE = {}


def all_pattern_polys():
    if not _PCACHE:
        for rep in CLASS_REPS:
            _PCACHE[rep] = pattern_poly(rep)
    return _PCACHE


def pmul(A, B):
    R = defaultdict(int)
    for e1, c1 in A.items():
        for e2, c2 in B.items():
            R[tuple(x + y for x, y in zip(e1, e2))] += c1 * c2
    return {k: v for k, v in R.items() if v}


# ---------------------------------------------------------------------------
# moment functionals (per edge) -- all rational on the lattice
# ---------------------------------------------------------------------------
def M_rect(a, b, c):
    """Lebesgue on (0,1)^3."""
    return Fraction(1, (a + 1) * (b + 1) * (c + 1))


def M_phys(a, b, c):
    """Lebesgue on the physical image {p>qr, q>pr, r>pq} of the rate-time
    orthant (Jacobian 16 pqr; rate-times iid Exp(4))."""
    return Fraction(2, (a + b + 2) * (a + c + 2) * (b + c + 2))


# K2P sub-manifold collapse functionals (q = r = y, p = x) in (m, k) = (deg
# x, deg y), and the JC collapse (p = q = r = x) in m -- the K2P engine's
# own moment functionals, restated here so this engine stays import-free.
def M2_rect(m, k):
    return Fraction(1, (m + 1) * (k + 1))


def M2_mech(m, k):
    return Fraction(2, (k + 1) * (2 * m + k + 3))


def M1_jc(m):
    return Fraction(1, m + 1)


DOMAINS = ("rect", "phys")
COLLAPSE_DOMAINS = ("k2p-rect", "k2p-mech", "jc")


def moment(dom):
    """The 3-variable moment functional for a domain string, INCLUDING the
    collapse domains (where the (p,q,r) monomial is first specialized to
    the sub-manifold)."""
    if dom == "rect":
        return M_rect
    if dom == "phys":
        return M_phys
    if dom == "k2p-rect":
        return lambda a, b, c: M2_rect(a, b + c)
    if dom == "k2p-mech":
        return lambda a, b, c: M2_mech(a, b + c)
    if dom == "jc":
        return lambda a, b, c: M1_jc(a + b + c)
    raise ValueError(f"unknown K3ST domain {dom!r}; one of {DOMAINS} or the "
                     f"collapse domains {COLLAPSE_DOMAINS}")


# ---------------------------------------------------------------------------
# count-basis kernel table K_N(n_0, n_u, n_v, n_w) by exact expansion
# ---------------------------------------------------------------------------
def _lin_pow(row, n, poly):
    """Multiply the polynomial dict {(a,b,c): int} by (row . (1,p,q,r))^n."""
    for _ in range(n):
        out = defaultdict(int)
        for (a, b, c), v in poly.items():
            out[(a, b, c)] += v * row[0]
            out[(a + 1, b, c)] += v * row[1]
            out[(a, b + 1, c)] += v * row[2]
            out[(a, b, c + 1)] += v * row[3]
        poly = {k: v for k, v in out.items() if v}
    return poly


def K_table(N, dom):
    """{(n_0,n_u,n_v,n_w) with sum N: int F_0^n_0 F_u^n_u F_v^n_v F_w^n_w
    dpi} as Fractions, by exact expansion of the linear forms against the
    moment functional.  Independent of any ladder: every entry is the
    definition, evaluated."""
    M = moment(dom)
    table = {}
    for n0 in range(N + 1):
        P0 = _lin_pow(HROWS[0], n0, {(0, 0, 0): 1})
        for nu in range(N + 1 - n0):
            Pu = _lin_pow(HROWS[1], nu, P0)
            for nv in range(N + 1 - n0 - nu):
                nw = N - n0 - nu - nv
                P = _lin_pow(HROWS[3], nw, _lin_pow(HROWS[2], nv, Pu))
                table[(n0, nu, nv, nw)] = sum(
                    (v * M(a, b, c) for (a, b, c), v in P.items()),
                    Fraction(0))
    return table


# ---------------------------------------------------------------------------
# count-basis site atoms and the packed-key convolution
# ---------------------------------------------------------------------------
def G_atom(s):
    """Count atom of pattern s: the 16 internal histories (a,b) in K^2, each
    contributing the 5-tuple of substitution TYPES (edge e1: a->s1, e2:
    a->s2, e3: b->s3, e4: b->s4, e5: a->b).  Returned as
    {15-tuple one-hot-per-edge over (n_0,n_u,n_v) [n_w implicit]: mult}."""
    sg = [IDX[c] for c in s]
    g = defaultdict(int)
    for a in K4:
        for b in K4:
            ends = [(a, sg[0]), (a, sg[1]), (b, sg[2]), (b, sg[3]), (a, b)]
            key = []
            for x, y in ends:
                t = TYPE_INDEX[kadd(x, y)]
                key += [1 if t == 0 else 0, 1 if t == 1 else 0,
                        1 if t == 2 else 0]
            g[tuple(key)] += 1
    assert sum(g.values()) == 16
    return dict(g)


def _conv_sites(atoms_with_counts, width, maxfield):
    """Sequential site convolution on packed integer keys (field width sized
    so fieldwise addition never carries).  Returns (W, bits)."""
    bits = max(int(maxfield), 1).bit_length() + 1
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
# the evidence (count-basis route)
# ---------------------------------------------------------------------------
def evidence_k3st(u64, dom):
    """Exact Z(T; u) on domain dom in DOMAINS + COLLAPSE_DOMAINS.

    u64 : {class rep (4-tuple of state indices): count}.
    Returns a dict with Z (Fraction), N, support/ops statistics and walls.
    NO envelope is enforced here -- admission control lives with the router
    and the lane preflight (one shared feasibility test)."""
    t00 = time.time()
    moment(dom)                       # validates the domain name
    u64 = {tuple(k): int(n) for k, n in u64.items() if int(n) > 0}
    N = sum(u64.values())
    if N == 0:
        raise ValueError("empty count vector")
    t0 = time.time()
    Kf = K_table(N, dom)
    D = lcm(*[f.denominator for f in Kf.values()])
    Ki = {k: int(f * D) for k, f in Kf.items()}
    t_kernel = time.time() - t0

    t0 = time.time()
    W, bits = _conv_sites([(G_atom(REP_OF[rep]), u64[rep])
                           for rep in sorted(u64)], 15, N)
    t_build = time.time() - t0

    t0 = time.time()
    Zint = 0
    ops = 0
    for key, v in W.items():
        f = _unpack(key, 15, bits)
        t = v
        for e in range(5):
            n0, nu, nv = f[3 * e], f[3 * e + 1], f[3 * e + 2]
            t *= Ki[(n0, nu, nv, N - n0 - nu - nv)]
        Zint += t
        ops += 1
    Z = Fraction(Zint, D ** 5 * 4 ** (6 * N))
    t_contract = time.time() - t0
    return {"Z": Z, "N": N, "domain": dom, "support": len(W), "ops": ops,
            "kernel_entries": len(Kf),
            "walls": {"kernel": t_kernel, "build": t_build,
                      "contract": t_contract, "total": time.time() - t00}}


# ---------------------------------------------------------------------------
# the Fourier (monomial) cross-route -- independent of the count basis
# ---------------------------------------------------------------------------
def evidence_monomial(u64, dom):
    """Z = 256^{-N} sum_m W_u(m) prod_e M(m_e) with W_u the product of the
    Fourier pattern polynomials (coefficients +-1) -- no internal-state
    sum, no kernel table.  Feasible at tiny N; used to certify the
    count-basis route."""
    M = moment(dom)
    polys = all_pattern_polys()
    P = {(0,) * 15: 1}
    N = 0
    for rep, n in u64.items():
        for _ in range(int(n)):
            P = pmul(P, polys[REP_OF[tuple(rep)]])
            N += 1
    Z = Fraction(0)
    for key, c in P.items():
        t = Fraction(c)
        for e in range(5):
            t *= M(key[3 * e], key[3 * e + 1], key[3 * e + 2])
        Z += t
    return Z / 256 ** N


# ---------------------------------------------------------------------------
# a-priori denominator bounds
# ---------------------------------------------------------------------------
def denominator_bound(N, dom):
    if dom == "rect":
        return 256 ** N * lcm(*range(1, N + 2)) ** 15
    if dom == "phys":
        return 256 ** N * lcm(*range(1, N + 3)) ** 15
    raise ValueError(f"no a-priori bound is stated for domain {dom!r} "
                     f"(collapse domains are gate cross-routes)")


def bound_check(Z, N, dom):
    """(description, divides) for the certificate."""
    hi = N + 1 if dom == "rect" else N + 2
    desc = (f"den(Z) | 256^{N} * lcm(1..{hi})^15 (K3ST rationality lemma, "
            f"domain {dom})")
    return desc, denominator_bound(N, dom) % Z.denominator == 0


# ---------------------------------------------------------------------------
# closed forms for the gates (single-site, derived by hand from (i)-(iii))
# ---------------------------------------------------------------------------
def single_site_closed_form(dom):
    """Z({AAAA: 1}) from the 64-term Fourier sum applied to the moments
    directly: every even chi contributes +1 * prod_e M(var_e).  For AAAA
    chi(s) = 1 for all chi, so Z = 256^-1 sum_chi prod_e M(one-hot chi_e)."""
    M = moment(dom)
    m1, mp, mq, mr = M(0, 0, 0), M(1, 0, 0), M(0, 1, 0), M(0, 0, 1)
    val = {(0, 0): m1, (0, 1): mp, (1, 0): mq, (1, 1): mr}
    Z = Fraction(0)
    for ch in EVEN_CHARS:
        t = Fraction(1)
        for e in range(5):
            t *= val[ch[e]]
        Z += t
    return Z / 256
