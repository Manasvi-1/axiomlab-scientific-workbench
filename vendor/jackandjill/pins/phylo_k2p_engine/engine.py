"""K2P micro-engine: exact quartet evidence under the Kimura two-parameter model.

Built from the verified-closed K2P lemma tree.
Everything exact: Fraction / int. No mod-p.

Implements, per the pinned deliverables:
  1. K_N(a,b) two-index ladder fill for BOTH prior domains
     (D-rect: Lebesgue on (0,1)^2 per edge; D-mech: {0<x<1, 0<y<sqrt(x)}),
     per PROOF.md Theorem 2.4 (L1)-(L4): Phi/Psi diagonal ladders, column
     starts, anti-diagonal sweep, N-shift. O(N^2) rational ops per domain.
  2. The 36-class atom table: D4-orbit classes and their monomial /
     count-basis atoms, REUSING the x0 adversary machinery
     (phylo_k2p_lemma/x0/common.py) and certified against
     x0/results/s0_sanity.json and x0/results/lc_orbit_members.json.
  3. Evidence evaluation via the staged 6-D collapsed contraction
     (PROOF.md Theorem 3.4): u = u_B + u_A with B = {AAAA, AAGG, AACC}
     orbits confined to the shared rank-6 sublattice S; base array
     Bse(p,q,r) on Tri(N_B)^3; mixed cone V_{u_A} with per-edge side
     |u_A|+1; K_N tables carry all N-dependence. Pinned staged cost form
     C <= T_NB^3 T_m^2 + T_NB^2 T_m^4 + T_NB T_m^5 + T_m^5.
  4. JC gate mode (PROOF.md gap-4): the M_gate route. At the value level
     M_gate(m,k) = 1/(m+k+1) (Theorem 4.3); at the ladder level
     K^gate_N(a,b) = J_N(a), b-blind (Theorem 4.3'), so the staged engine
     runs with b-marginalized atoms and the JC J-ladder.

Tree 12|34, edges e1..e4 pendant, e5 internal, uniform root; states
A=0, G=1, C=2, T=3 (transitions A<->G, C<->T) -- identical conventions to
x0/common.py, which is imported (reused, cited) for pattern polynomials and
D4 orbits.
"""
import os
import sys
import time
from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import comb, lcm

# x0 adversary machinery (common.py -- reused, cited): the vendored copy
# next to this file (x0/), a pinned module of its own imported through the
# pin layer's finder; no sibling tree and no environment override is
# consulted (a pinned engine imports through the pin layer only).
_HERE = os.path.dirname(os.path.abspath(__file__))
_X0 = os.path.join(_HERE, "x0")
if not os.path.isfile(os.path.join(_X0, "common.py")):
    raise ImportError("engine.py: the vendored x0 machinery (x0/common.py beside this file) is absent")
if _X0 not in sys.path:
    sys.path.insert(0, _X0)
import common  # noqa: E402  (x0 adversary machinery -- reused, cited)

# ---------------------------------------------------------------------------
# Klein four-group and per-site count atoms (PROOF.md Theorem 2.3)
# ---------------------------------------------------------------------------
K4 = [(0, 0), (1, 0), (0, 1), (1, 1)]
IDX = {0: (0, 0), 1: (1, 0), 2: (0, 1), 3: (1, 1)}  # A,G,C,T as Klein elts


def kadd(g, h):
    return ((g[0] + h[0]) % 2, (g[1] + h[1]) % 2)


def G_atom(s):
    """10-D count atom of pattern s: 16 internal histories (a,b) in K^2;
    per edge the K-difference type increments (a_e,b_e) by (1,0) for eq,
    (0,1) for ti, (0,0) for tv. Keys: 10-tuples (a1,b1,...,a5,b5)."""
    g = {}
    sg = [IDX[c] for c in s]
    for a in K4:
        for b in K4:
            ends = [(a, sg[0]), (a, sg[1]), (b, sg[2]), (b, sg[3]), (a, b)]
            key = []
            for u, v in ends:
                d = kadd(u, v)
                key += [1 if d == (0, 0) else 0, 1 if d == (1, 0) else 0]
            key = tuple(key)
            g[key] = g.get(key, 0) + 1
    assert sum(g.values()) == 16
    return g


def collapse6(key10):
    """Project an S-confined 10-D key to the 6-D cone (a12,b12,a34,b34,a5,b5).
    Raises if the key is off the sublattice S (Prop 3.1 guarantee for B)."""
    if key10[0:2] != key10[2:4] or key10[4:6] != key10[6:8]:
        raise ValueError(f"key off sublattice S: {key10}")
    return key10[0:2] + key10[4:6] + key10[8:10]


def marginal_a(key10):
    """Gate mode (Thm 4.3'): drop the ti-counts b_e, keep eq-counts a_e."""
    return (key10[0], key10[2], key10[4], key10[6], key10[8])


def collapse3_gate(key10):
    """Gate-mode base projection: S-confined 10-D key -> 3-D (a12, a34, a5)
    (b-marginalized collapsed cone; Prop 3.2 + Thm 4.3')."""
    if key10[0:2] != key10[2:4] or key10[4:6] != key10[6:8]:
        raise ValueError(f"key off sublattice S: {key10}")
    return (key10[0], key10[4], key10[8])


# ---------------------------------------------------------------------------
# 36-class table (D4 orbits, reused from x0)
# ---------------------------------------------------------------------------
ORBITS = common.orbits()                      # 36 x (rep, orbit)
REP_OF = {s: rep for rep, orb in ORBITS for s in orb}
CLASS_REPS = [rep for rep, _ in ORBITS]
B_REPS = ((0, 0, 0, 0), (0, 0, 1, 1), (0, 0, 2, 2))   # AAAA, AAGG, AACC


def jc_label(s):
    """JC coincidence-partition label (xxxx, xxxy, ..., xyzw)."""
    out, mp, nxt = [], {}, 0
    for c in s:
        if c not in mp:
            mp[c] = "xyzw"[nxt]
            nxt += 1
        out.append(mp[c])
    return "".join(out)


def fold_jc(u36):
    """36-class count vector -> 15-class JC count vector (Prop 4.2)."""
    out = defaultdict(int)
    for rep, n in u36.items():
        out[jc_label(rep)] += n
    return dict(out)


# ---------------------------------------------------------------------------
# (1) K_N(a,b) ladders, both domains  (PROOF.md Theorem 2.4, (L1)-(L4))
# ---------------------------------------------------------------------------
def phi_line(S):
    """Phi(s, S-s) for s = 0..S along the diagonal s+g = S, via (L1):
    Phi(s,g) = (s Phi(s-1,g+1) + 1)/(g+1), Phi(0,g) = 1/(g+1)."""
    line = [Fraction(1, S + 1)]
    for s in range(1, S + 1):
        line.append((s * line[s - 1] + 1) / Fraction(S - s + 1))
    return line


def psi_line(S):
    """Psi(a, S-a) for a = 0..S along the diagonal a+d = S, via (L1):
    Psi(a,d) = (a Psi(a-1,d+1) + 3^a)/(d+1), Psi(0,d) = 1/(d+1)."""
    line = [Fraction(1, S + 1)]
    for a in range(1, S + 1):
        line.append((a * line[a - 1] + 3 ** a) / Fraction(S - a + 1))
    return line


def K_table(N, dom):
    """Ladder fill of the full triangle {a,b >= 0, a+b <= N} of
    K_N(a,b) = int F_eq^a F_ti^b F_tv^{N-a-b} dpi_e on domain 'rect'/'mech',
    using ONLY the proven first-order ladders (L1)-(L3). O(N^2) rational ops.
    All Phi/Psi arguments live on the diagonals s+g in {N+1, 2N+2, 2N+3}."""
    phiN1 = phi_line(N + 1)
    if dom == "rect":
        psiN1 = psi_line(N + 1)
    else:
        phi2N2 = phi_line(2 * N + 2)
        phi2N3 = phi_line(2 * N + 3)
    K = {}
    # (L2) column starts K_N(d, 0)
    for d in range(N + 1):
        g = N - d
        if dom == "rect":
            rhs = psiN1[d + 1] - phiN1[d + 1]
        else:
            rhs = 2 * phi2N3[2 * d + g + 3] - 2 * phi2N2[2 * d + g + 2] - phiN1[d + 1]
        K[(d, 0)] = rhs / Fraction(2 * (d + 1))
    # (L3) anti-diagonal sweep: produce K(a, b+1) from K(a+1, b)
    for D in range(1, N + 1):
        for b in range(D):
            a = D - 1 - b
            g = N - 1 - a - b
            if dom == "rect":
                rhs = (-1) ** (b + 1) * psiN1[a + 1] - phiN1[a + b + 2]
            else:
                rhs = (2 * phi2N3[2 * a + g + 3] - 2 * phi2N2[2 * a + g + 2]
                       - phiN1[a + b + 2])
            K[(a, b + 1)] = (rhs + 2 * (b + 1) * K[(a + 1, b)]) / Fraction(2 * (a + 1))
    return K


def K_expand(N, a, b, M):
    """Independent cross-check: K_N(a,b) by multinomial expansion of
    (1+x+2y)^a (1+x-2y)^b (1-x)^{N-a-b} against the moment functional M."""
    c = N - a - b
    assert c >= 0
    tot = Fraction(0)
    for i2 in range(a + 1):
        for i3 in range(a + 1 - i2):
            ca = comb(a, i2) * comb(a - i2, i3) * 2 ** i3
            for j2 in range(b + 1):
                for j3 in range(b + 1 - j2):
                    cb = comb(b, j2) * comb(b - j2, j3) * (-2) ** j3
                    for l in range(c + 1):
                        cc = comb(c, l) * (-1) ** l
                        tot += ca * cb * cc * M(i2 + j2 + l, i3 + j3)
    return tot


def J_ladder(N):
    """JC J-integral by its proven ladder: J_N(0) = 1/(N+1),
    J_N(m) = (3m J_N(m-1) + 1)/(N-m+1). Gate kernel: K^gate_N(a,b) = J_N(a)."""
    J = [Fraction(1, N + 1)]
    for mm in range(1, N + 1):
        J.append((3 * mm * J[mm - 1] + 1) / Fraction(N - mm + 1))
    return J


MOMENTS = {"rect": common.M_rect, "mech": common.M_parab, "gate": common.M_gate}


# ---------------------------------------------------------------------------
# convolution utilities (integer coefficient arrays on exponent lattices)
# ---------------------------------------------------------------------------
def conv(A, B):
    R = defaultdict(int)
    for e1, c1 in A.items():
        for e2, c2 in B.items():
            R[tuple(x + y for x, y in zip(e1, e2))] += c1 * c2
    return dict(R)


def conv_sites(atom_list, dim):
    """Site-sequential convolution of a list of atoms (dicts on Z^dim)."""
    V = {(0,) * dim: 1}
    for a in atom_list:
        V = conv(V, a)
    return V


def site_atoms(counts, project=None):
    """Per-site count atoms for a count dict {class rep: n}, optionally
    projected (collapse6 / collapse3_gate for B classes, marginal_a for
    gate-mode mixed classes; None = full 10-D)."""
    out = []
    for rep, n in sorted(counts.items()):
        a10 = G_atom(rep)
        if project is None:
            a = dict(a10)
        else:
            ad = defaultdict(int)
            for k, c in a10.items():
                ad[project(k)] += c
            a = dict(ad)
        out += [a] * n
    return out


def build_arrays(u36, mode):
    """Prebuild (base, VA) for evidence_staged(prebuilt=...). mode: 'pair'
    (rect/mech) or 'gate'."""
    gate = (mode == "gate")
    uB, uA, _, _ = split_counts({r: n for r, n in u36.items() if n > 0})
    base = conv_sites(site_atoms(uB, collapse3_gate if gate else collapse6),
                      3 if gate else 6)
    VA = conv_sites(site_atoms(uA, marginal_a if gate else None),
                    5 if gate else 10)
    return base, VA


# ---------------------------------------------------------------------------
# (3)+(4) staged collapsed contraction  (PROOF.md Theorem 3.4 / Thm 4.3')
# ---------------------------------------------------------------------------
def split_counts(u36, b_subset=None):
    """u = u_B + u_A. Returns (uB dict, uA dict, N_B, m). b_subset (default:
    all of B_REPS) restricts which B classes go into the base; any B class
    left out is handled in the mixed cone -- Thm 3.4 is valid for ANY split
    with u_B supported on B, so all choices must give identical Z (used as a
    split-independence certificate)."""
    bs = B_REPS if b_subset is None else tuple(b_subset)
    uB = {r: n for r, n in u36.items() if r in bs and n > 0}
    uA = {r: n for r, n in u36.items() if r not in bs and n > 0}
    return uB, uA, sum(uB.values()), sum(uA.values())


class StagedResult(dict):
    pass


def evidence_staged(u36, dom, prebuilt=None, b_subset=None):
    """Exact Z(T; u) by the pinned staged contraction.

    dom in {'rect', 'mech'}: pair mode -- 6-D base cone Bse(p,q,r) with
      p,q,r in Tri(N_B) index PAIRS, kernel K_N(a,b) from the ladder fill.
    dom == 'gate': the M_gate route at the ladder level (Thm 4.3'):
      b-marginalized atoms (3-D base, scalar p,q,r), kernel J_N(a).
      Result equals Z_JC(fold(u)) at alpha = 1 (Theorem 4.3).

    Returns StagedResult with Z (Fraction) and stage statistics/walls.
    """
    t00 = time.time()
    gate = (dom == "gate")
    u36 = {r: n for r, n in u36.items() if n > 0}
    N = sum(u36.values())
    uB, uA, NB, m = split_counts(u36, b_subset)

    # ---- kernel table (all N-dependence lives here) ----
    t0 = time.time()
    if gate:
        J = J_ladder(N)
        Kfrac = {a: J[a] for a in range(N + 1)}
    else:
        Kfrac = K_table(N, dom)
    D = lcm(*[f.denominator for f in Kfrac.values()])
    Ki = {k: int(f * D) for k, f in Kfrac.items()}
    t_kernel = time.time() - t0

    # ---- base array Bse (Prop 3.2) and mixed cone V_{u_A} ----
    t0 = time.time()
    if prebuilt is not None:
        base, VA = prebuilt
        t_base = t_mixed = 0.0
    else:
        base = conv_sites(site_atoms(uB, collapse3_gate if gate else collapse6),
                          3 if gate else 6)
        t_base = time.time() - t0
        t0 = time.time()
        VA = conv_sites(site_atoms(uA, marginal_a if gate else None),
                        5 if gate else 10)
        t_mixed = time.time() - t0
    assert sum(base.values()) == 16 ** NB
    assert sum(VA.values()) == 16 ** m

    # ---- index helpers ----
    if gate:
        def wparts(w):   # w: 5-tuple of scalars
            return (w[0], w[1]), (w[2], w[3]), w[4]

        def bparts(k):   # base key: 3-tuple
            return k[0], k[1], k[2]

        def kern(i, w):  # scalar index + scalar shift
            return Ki[i + w]
    else:
        def wparts(w):   # w: 10-tuple -> pairs
            return ((w[0], w[1]), (w[2], w[3])), ((w[4], w[5]), (w[6], w[7])), (w[8], w[9])

        def bparts(k):   # base key: 6-tuple -> pairs
            return (k[0], k[1]), (k[2], k[3]), (k[4], k[5])

        def kern(i, w):  # pair index + pair shift
            return Ki[(i[0] + w[0], i[1] + w[1])]

    # group V_A by (w12 -> w34 -> [(w5, coeff)])
    tree = defaultdict(lambda: defaultdict(list))
    for w, cw in VA.items():
        w12, w34, w5 = wparts(w)
        tree[w12][w34].append((w5, cw))

    # group base by p / (q,r)
    p_vals, q_vals, r_vals = set(), set(), set()
    rows = defaultdict(list)                    # (q,r) -> [(p, cnt)]
    for k, c in base.items():
        p, q, r = bparts(k)
        rows[(q, r)].append((p, c))
        p_vals.add(p)
        q_vals.add(q)
        r_vals.add(r)
    p_vals, q_vals, r_vals = sorted(p_vals), sorted(q_vals), sorted(r_vals)

    # ---- stages 1-4, streaming over w12 groups; all-int arithmetic ----
    t0 = time.time()
    ops1 = ops2 = ops3 = 0
    n_base_entries = sum(len(pl) for pl in rows.values())
    Zint = 0
    kr_cache = {}
    for w12, sub in tree.items():
        wa, wb = w12
        Kp = {p: kern(p, wa) * kern(p, wb) for p in p_vals}
        S1 = {}                                 # (q,r) -> int
        for qr, plist in rows.items():
            s = 0
            for p, c in plist:
                s += c * Kp[p]
            S1[qr] = s
        ops1 += n_base_entries
        for w34, w5list in sub.items():
            wc, wd = w34
            Kq = {q: kern(q, wc) * kern(q, wd) for q in q_vals}
            acc = defaultdict(int)              # r -> int
            for (q, r), v in S1.items():
                acc[r] += v * Kq[q]
            ops2 += len(S1)
            for w5, cw in w5list:
                if w5 not in kr_cache:
                    kr_cache[w5] = {r: kern(r, w5) for r in r_vals}
                Kr = kr_cache[w5]
                s = 0
                for r, v in acc.items():
                    s += v * Kr[r]
                Zint += cw * s
                ops3 += len(acc)
    t_contract = time.time() - t0

    Z = Fraction(Zint, D ** 5 * 4 ** (6 * N))
    return StagedResult(
        Z=Z, N=N, N_B=NB, m=m, mode=dom,
        base_support=len(base), mixed_support=len(VA),
        n_w12=len(tree), n_w1234=sum(len(s) for s in tree.values()),
        ops={"stage1": ops1, "stage2": ops2, "stage3": ops3},
        walls={"kernel": t_kernel, "base": t_base, "mixed": t_mixed,
               "contract": t_contract, "total": time.time() - t00},
    )


# ---------------------------------------------------------------------------
# reference routes (for gating only; independent of the staged code path)
# ---------------------------------------------------------------------------
def evidence_monomial(u36, M):
    """Theorem 2.1 route: Z = 256^{-N} sum W_u(m,k) prod_e M(m_e,k_e), with
    W_u built by direct polynomial multiplication of the x0 pattern polys.
    Feasible only at small N; used to certify the staged engine."""
    polys = common.all_pattern_polys()
    P = {(0,) * 10: Fraction(1)}
    for rep, n in u36.items():
        for _ in range(n):
            P = common.pmul(P, polys[rep])
    return common.Z_via_moments(P, M)


def cost_pinned(NB, m):
    """The pinned staged cost form (upper bound by cone sizes)."""
    def T(n):
        return (n + 1) * (n + 2) // 2
    return (T(NB) ** 3 * T(m) ** 2 + T(NB) ** 2 * T(m) ** 4
            + T(NB) * T(m) ** 5 + T(m) ** 5)


# ---------------------------------------------------------------------------
# dataset helpers
# ---------------------------------------------------------------------------
S2I = {"A": 0, "G": 1, "C": 2, "T": 3, "U": 3}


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


def counts36(sites):
    u = defaultdict(int)
    for s in sites:
        u[REP_OF[s]] += 1
    return dict(u)
