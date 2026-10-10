"""Worked R3 plug-in: a multispecies-coalescent (MSC) quartet likelihood,
integrated over the gene tree by quadrature.

The model (declared here; the declaration IS the model)
-------------------------------------------------------
Species tree: the rooted balanced quartet ((1,2):T, (3,4):T) with root at
height T + D (heights in expected substitutions per site, tips at 0), one
population-size parameter theta (pairwise coalescence rate 2/theta per
unit height, the standard theta = 4 N mu convention).  A gene tree is drawn
by the multispecies coalescent: in each cherry population (heights T to
T + D) the two lineages coalesce at rate 2/theta, truncated at T + D; the
lineages that survive enter the root population, where k lineages
coalesce at rate k(k-1)/theta, each pair equally likely.  Sequences evolve
on the gene tree under JC69.  The likelihood is the sum over the
coalescent histories of the history's density integrated over its
coalescence heights times the JC69 quartet likelihood of the data on the
resulting gene tree -- a 3-dimensional integral per history.

Quadrature (part of the model declaration): every bounded coalescence
height uses NQ-point Gauss-Legendre on its interval and every unbounded
one NQ-point Gauss-Laguerre on the exponential waiting time (weight
e^{-x}), NQ = 6 by default; the 25 coalescent histories of the balanced
quartet (1 with both cherries coalescing in place, 3 + 3 with one, 18
with neither) each carry a 1-, 2- or 3-dimensional grid.  The declared
model IS this discretized integral; the plug-in evaluates it exactly (to
floating point), and the JC likelihood on each gene tree is read off the
fold-class counts of the data in that gene tree's split.

Unit-cube parameterization (d = 8):
    u_1..u_5 -> the five JC69 branch lengths of the SPECIES tree are not
                free -- the species tree has two heights (T, D) and one
                theta; to keep the package's standard branch prior for the
                data-facing branches the cube is
    u_1      -> T     = -(3/4) ln u_1          (Exp(4/3))
    u_2      -> D     = -(3/4) ln u_2          (Exp(4/3))
    u_3      -> theta = -ln(1 - u_3)           (Exp(mean 1))
  d = 3.  (The gene tree's own branch lengths are integrated out by the
  coalescent, not drawn from the cube.)

Identities the battery checks (gate V35):
    * no-ILS limit theta -> 0: every coalescence happens at the population
      entry, the gene tree IS the species tree, and the likelihood equals
      the JC69 quartet likelihood at pendant lengths T and internal length
      2D -- checked pointwise against the built-in JC69 likelihood;
    * gene-tree topology probabilities with no data (likelihood 1) equal
      the closed form P(12|34) = 1 - (2/3) e^{-2 tau},
      P(13|24) = P(14|23) = (1/3) e^{-2 tau}, tau = 2D/theta (each cherry
      branch has coalescent length tau) -- checked against the quadrature
      to 1e-8.

Why no exact register: the coalescent density is a product of
exponentials of the coalescence heights, and the JC69 likelihood on the
gene tree is a polynomial in exp(-4 h/3) of those SAME heights, so each
history's integral over a height h is int e^{-c h} P(e^{-4h/3}) dh -- a
rational function of theta (rational when theta is rational) -- but the
bounded intervals contribute e^{-(c + 4k/3) D} factors and the species-tree
heights T, D enter through e^{-4T/3}, e^{-4D/3}; integrating (T, D,
theta) over any continuous prior leaves an integrand whose exponents are
rational functions of theta (e^{-2D/theta}): no polynomial structure, no
rationality lemma.  At PINNED rational (T, D, theta) the evidence is a
rational number of JC type in the remaining gene-tree heights (a pinned-
point exact register of JC+R cost, not built); an R2 enclosure would be
the v3 box path over (T, D, theta) with the quadrature nodes replaced by
certified Gauss rules -- not built.

    python3 examples/msc_quartet_plugin.py    # runs the R3 pilot and prints its wall
"""
import os
import sys
import time
from itertools import combinations

import numpy as np

_PKG = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _PKG not in sys.path:
    sys.path.insert(0, _PKG)

from phyloexact.dataset import TOPO_PERM, fold_label  # noqa: E402

NQ = 6
MSC_PRIOR = ("species-tree cherry height T ~ Exp(4/3) via u=exp(-4T/3); root "
             "height increment D ~ Exp(4/3); population size theta ~ "
             "Exp(mean 1); gene tree integrated out by the multispecies "
             "coalescent (NQ=6 Gauss-Legendre on the inverse-CDF-substituted "
             "truncated cherry waiting times / Gauss-Laguerre on the root "
             "waiting times, per coalescence); cube order (T, D, theta), d=3")
_KEYS = ("12|34", "13|24", "14|23")

# ---------------------------------------------------------------------
# JC69 fold-class atoms (first principles): 4096 p_class = sum_d A[d]
# prod_e x_e^{d_e}; the 32 subsets d of the five edges index the monomials
# ---------------------------------------------------------------------
_FOLD = sorted({fold_label(f"{a}{b}{c}{d}") for a in "ACGT" for b in "ACGT"
                for c in "ACGT" for d in "ACGT"})
_FIDX = {lab: i for i, lab in enumerate(_FOLD)}


def _jc_atoms():
    A = np.zeros((32, 15))
    seen = set()
    for s0 in range(4):
        for s1 in range(4):
            for s2 in range(4):
                for s3 in range(4):
                    lab = fold_label((s0, s1, s2, s3))
                    if lab in seen:
                        continue
                    seen.add(lab)
                    for a in range(4):
                        for b in range(4):
                            eq = (a == s0, a == s1, b == s2, b == s3, a == b)
                            for mask in range(32):
                                coeff = 1
                                for e in range(5):
                                    if (mask >> e) & 1:
                                        coeff *= 3 if eq[e] else -1
                                A[mask, _FIDX[lab]] += coeff
    return A / 4096.0


_ATOMS = _jc_atoms()
_MASKS = np.array([[(m >> e) & 1 for e in range(5)] for m in range(32)], float)


def site_data(ds, topology):
    """Fold-class count vectors of the data under each unrooted gene-tree
    split (the JC likelihood on a gene tree only sees the fold class of
    each pattern read in the split's leaf order; fold classes are
    invariant under swaps within and between cherries)."""
    perm = TOPO_PERM[topology]
    raw = ds.raw_pattern_counts(perm)
    counts = {}
    for key, order in (("12|34", (0, 1, 2, 3)), ("13|24", (0, 2, 1, 3)),
                       ("14|23", (0, 3, 1, 2))):
        v = np.zeros(15)
        for pat, n in raw.items():
            v[_FIDX[fold_label("".join(pat[i] for i in order))]] += n
        counts[key] = v
    return counts


_LOWBIT = [0] + [(m & -m).bit_length() - 1 for m in range(1, 32)]
_PREV = [0] + [m & (m - 1) for m in range(1, 32)]


def jc_log_class_probs(t5):
    """(M,5) branch lengths -> (M,15) log fold-class probabilities under
    JC69: the 32 edge-subset monomials of x_e = exp(-4 t_e/3) built by one
    column multiply each, one (M,32)x(32,15) product, one log."""
    x = np.exp(-4.0 * t5.T / 3.0)                 # (5,M) contiguous rows
    M = x.shape[1]
    X = np.empty((32, M))
    X[0] = 1.0
    for m in range(1, 32):
        np.multiply(X[_PREV[m]], x[_LOWBIT[m]], out=X[m])
    P = X.T @ _ATOMS
    np.maximum(P, 1e-300, out=P)
    return np.log(P, out=P)


def jc_loglik_on_gene_trees(t5, counts):
    """t5 (M,5) unrooted quartet branch lengths (a,b,c,d,internal) ->
    (M,) JC69 log-likelihoods of the fold-count vector counts (15,)."""
    return jc_log_class_probs(np.atleast_2d(t5)) @ counts


# ---------------------------------------------------------------------
# coalescent histories of the balanced quartet species tree
# ---------------------------------------------------------------------
def _leaves(x):
    return frozenset([x]) if isinstance(x, str) else frozenset().union(
        *(_leaves(y) for y in x))


def _root_sequences(lineages):
    if len(lineages) == 1:
        return [[]]
    out = []
    for i, j in combinations(range(len(lineages)), 2):
        pair = (lineages[i], lineages[j])
        rest = [l for k, l in enumerate(lineages) if k not in (i, j)] + [pair]
        for seq in _root_sequences(rest):
            out.append([pair] + seq)
    return out


def coalescent_histories():
    """(c12, c34, root_merges): whether each cherry coalesces inside its
    population and the ordered pairs merged in the root population."""
    hist = []
    for c12 in (True, False):
        for c34 in (True, False):
            entering = ([("1", "2")] if c12 else ["1", "2"]) + \
                       ([("3", "4")] if c34 else ["3", "4"])
            for seq in _root_sequences(entering):
                hist.append((c12, c34, seq))
    return hist


def unrooted_quartet(merges):
    """merges: [(pair, height)] in time order (heights: numbers or arrays)
    -> (split key, leaf order (a,b,c,d), t5 (...,5)) of the induced
    unrooted quartet: pendant a,b,c,d then the internal edge."""
    heights = {pair: h for pair, h in merges}
    first = next(p for p, _ in merges if all(isinstance(x, str) for x in p))
    a, b = sorted(first)
    c, d = sorted({"1", "2", "3", "4"} - {a, b})
    h_ab = heights[first]
    key = {("1", "2"): "12|34", ("3", "4"): "12|34", ("1", "3"): "13|24",
           ("2", "4"): "13|24", ("1", "4"): "14|23", ("2", "3"): "14|23"}[(a, b)]
    h_root = merges[-1][1]
    cd = next((p for p in heights if set(p) == {c, d}), None)
    if cd is not None:                                   # balanced
        h_cd = heights[cd]
        t5 = np.stack([h_ab, h_ab, h_cd, h_cd,
                       (h_root - h_ab) + (h_root - h_cd)], axis=-1)
        return key, (a, b, c, d), t5
    second = next(p for p, _ in merges                   # caterpillar
                  if _leaves(p) in (frozenset({a, b, c}), frozenset({a, b, d})))
    joined = c if _leaves(second) == frozenset({a, b, c}) else d
    other = d if joined == c else c
    h2 = heights[second]
    # unrooted: node(ab)--node(abc) is the internal edge (h2 - h_ab); the
    # 'other' leaf hangs from node(abc) through the root: 2 h_root - h2
    t5 = np.stack([h_ab, h_ab, h2, 2 * h_root - h2, h2 - h_ab], axis=-1)
    return key, (a, b, joined, other), t5


# ---------------------------------------------------------------------
# the quadrature, compiled once into index / coefficient tables
# ---------------------------------------------------------------------
_VARS = ("T", "D", "s12", "s34", "r4", "r3", "r2")   # r_k: root waiting time with k lineages


class MSCQuadrature:
    """All 25 histories on one concatenated node grid.  Per row the only
    inputs are T, D, theta; every node's branch lengths are a fixed
    integer combination (coef) of (T, D, s12, s34, r4, r3, r2) where the
    s and r values are the row's quadrature nodes:
        s12, s34 : truncated-exponential waiting times in the cherry
                   populations, inverse-CDF substituted so Gauss-Legendre
                   integrates the density exactly (mass 1 - e^{-2D/theta});
        r_k      : Exp(k(k-1)/theta) waiting times, Gauss-Laguerre nodes
                   x/lambda with weight 2/(k(k-1)) w_L (the pair factor).
    """

    def __init__(self, nq=NQ):
        self.nq = nq
        xg, wg = np.polynomial.legendre.leggauss(nq)
        self.vg, self.wg = (xg + 1) / 2, wg / 2
        self.xl, self.wl = np.polynomial.laguerre.laggauss(nq)
        idx = {v: [] for v in ("s12", "s34", "r4", "r3", "r2")}
        coef, wstat, c12f, c34f, keyi = [], [], [], [], []
        for c12, c34, seq in coalescent_histories():
            axes = (["s12"] if c12 else []) + (["s34"] if c34 else [])
            k = len(seq) + 1
            root_axes = [f"r{k - m}" for m in range(len(seq))]
            axes += root_axes
            grid = np.indices((nq,) * len(axes)).reshape(len(axes), -1)
            G = grid.shape[1]
            # heights as symbolic integer combinations: dict var -> coef
            def H(terms):
                return terms
            merges = []
            if c12:
                merges.append((("1", "2"), {"T": 1, "s12": 1}))
            if c34:
                merges.append((("3", "4"), {"T": 1, "s34": 1}))
            acc = {"T": 1, "D": 1}
            for pair, ax in zip(seq, root_axes):
                acc = dict(acc)
                acc[ax] = 1
                merges.append((pair, acc))
            key, order, t5c = unrooted_quartet(
                [(p, _Lin(h)) for p, h in merges])
            keyi += [_KEYS.index(key)] * G
            C = np.zeros((5, len(_VARS)))
            for e in range(5):
                for v, c in t5c[e].d.items():
                    C[e, _VARS.index(v)] = c
            coef.append(np.broadcast_to(C, (G, 5, len(_VARS))))
            ws = np.ones(G)
            for ai, ax in enumerate(axes):
                if ax in ("s12", "s34"):
                    ws = ws * self.wg[grid[ai]]
                else:
                    kk = int(ax[1])
                    ws = ws * self.wl[grid[ai]] * 2.0 / (kk * (kk - 1))
            wstat.append(ws)
            for v in idx:
                if v in axes:
                    idx[v].append(grid[axes.index(v)])
                else:
                    idx[v].append(np.zeros(G, int))
            c12f += [1 if c12 else 0] * G
            c34f += [1 if c34 else 0] * G
        self.coef = np.concatenate(coef)                    # (Gtot,5,7)
        self.wstat = np.concatenate(wstat)                  # (Gtot,)
        self.idx = {v: np.concatenate(a) for v, a in idx.items()}
        self.c12f = np.array(c12f)
        self.c34f = np.array(c34f)
        self.keyi = np.array(keyi)
        self.Gtot = self.wstat.shape[0]

    def nodes(self, T, D, theta):
        """(W (n,G), t5 (n,G,5)) for rows (T, D, theta)."""
        n = T.shape[0]
        q = np.exp(-2.0 * D / theta)                        # cherry survival
        mass = 1.0 - q
        # inverse-CDF nodes of the truncated exponential on (0, D)
        s = -(theta / 2.0)[:, None] * np.log1p(-mass[:, None] * self.vg[None, :])
        r = {k: (theta / (k * (k - 1)))[:, None] * self.xl[None, :] for k in (4, 3, 2)}
        V = np.empty((n, self.Gtot, len(_VARS)))
        V[:, :, 0] = T[:, None]
        V[:, :, 1] = D[:, None]
        V[:, :, 2] = s[:, self.idx["s12"]]
        V[:, :, 3] = s[:, self.idx["s34"]]
        V[:, :, 4] = r[4][:, self.idx["r4"]]
        V[:, :, 5] = r[3][:, self.idx["r3"]]
        V[:, :, 6] = r[2][:, self.idx["r2"]]
        t5 = np.einsum("ngv,gev->nge", V, self.coef)
        W = self.wstat[None, :] * np.where(self.c12f[None, :] == 1, mass[:, None], q[:, None]) \
            * np.where(self.c34f[None, :] == 1, mass[:, None], q[:, None])
        return W, t5

    def topology_probabilities(self, T, D, theta):
        W, _ = self.nodes(T, D, theta)
        return {k: W[:, self.keyi == i].sum(axis=1) for i, k in enumerate(_KEYS)}

    def loglik(self, counts, T, D, theta):
        W, t5 = self.nodes(T, D, theta)
        n = T.shape[0]
        logp = jc_log_class_probs(t5.reshape(-1, 5))              # (nG,15)
        Cc = np.stack([counts[k] for k in _KEYS], axis=1)          # (15,3)
        ll3 = (logp @ Cc).reshape(n, self.Gtot, 3)
        ll = np.take_along_axis(ll3, np.broadcast_to(self.keyi[None, :, None], (n, self.Gtot, 1)), axis=2)[:, :, 0]
        ll = ll + np.log(np.maximum(W, 1e-300))
        m = ll.max(axis=1)
        return m + np.log(np.exp(ll - m[:, None]).sum(axis=1))


class _Lin:
    """Tiny linear form over _VARS for compiling branch lengths."""

    def __init__(self, d):
        self.d = dict(d)

    def __sub__(self, o):
        d = dict(self.d)
        for k, v in o.d.items():
            d[k] = d.get(k, 0) - v
        return _Lin(d)

    def __add__(self, o):
        d = dict(self.d)
        for k, v in o.d.items():
            d[k] = d.get(k, 0) + v
        return _Lin(d)

    def __rmul__(self, c):
        return _Lin({k: c * v for k, v in self.d.items()})


_Q = {}


def quadrature(nq=NQ):
    if nq not in _Q:
        _Q[nq] = MSCQuadrature(nq)
    return _Q[nq]


def topology_probabilities(T, D, theta, nq=NQ):
    return quadrature(nq).topology_probabilities(T, D, theta)


def msc_loglik_batch(counts, T, D, theta, nq=NQ):
    """Batched MSC quartet log-likelihood; counts from site_data; T, D,
    theta (n,)."""
    return quadrature(nq).loglik(counts, T, D, theta)


def msc_cube_loglik(ds, topology="12|34", nq=NQ):
    """The plug-in: fn(U) on [0,1]^3 -> (n,) MSC quartet log-likelihoods."""
    counts = site_data(ds, topology)
    Q = quadrature(nq)

    def fn(U):
        U = np.atleast_2d(np.asarray(U, dtype=float))
        if U.shape[1] != 3:
            raise ValueError(f"MSC cube is 3-dimensional, got {U.shape[1]}")
        T = -0.75 * np.log(np.clip(U[:, 0], 1e-300, 1.0))
        D = -0.75 * np.log(np.clip(U[:, 1], 1e-300, 1.0))
        theta = -np.log1p(-np.clip(U[:, 2], 0.0, 1 - 1e-15))
        out = np.empty(U.shape[0])
        CH = 64
        for i in range(0, U.shape[0], CH):
            out[i:i + CH] = Q.loglik(counts, T[i:i + CH], D[i:i + CH],
                                     theta[i:i + CH])
        return out

    fn.d = 3
    return fn


def main(budget=2000):
    import phyloexact as px
    ds = px.Dataset.from_fasta(os.path.join(
        _PKG, "pins", "phylo_gkz", "realdata", "trnaq_quartet.fasta"))
    fn = msc_cube_loglik(ds, "12|34")
    t0 = time.time()
    rep = px.evidence(ds, "12|34", px.PlugIn(fn, fn.d, name="MSC-quartet-JC69"),
                      register="R3", budget=budget, seed=0)
    wall = time.time() - t0
    print(f"MSC quartet plug-in R3 on the tRNA-Gln quartet (N={ds.N}, d=3, "
          f"NQ={NQ}, {len(coalescent_histories())} coalescent histories, "
          f"{quadrature().Gtot} gene-tree nodes per draw): "
          f"logZ = {rep.value:.4f}, register {rep.register}, budget {budget}, "
          f"wall {wall:.2f} s")
    return rep, wall


if __name__ == "__main__":
    main()
