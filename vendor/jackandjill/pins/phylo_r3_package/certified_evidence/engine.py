"""Core JC69 tree-likelihood engine and the v1/v2 RQMC-IS estimator cores.

The estimator cores are MULTI-START DEFENSIVE MIXTURES: several pilot chains
from dispersed starts, every mode found AND its images under the tree's
automorphisms (quartet_symmetries) turned into proposal components, the
importance stage a deterministic mixture over them (rqmc_is_mixture) -- a
branch-length integrand with symmetric modes (identical or near-identical
row pairs scored on a losing topology) is covered whole, where a single
chain and a single product-Beta proposal covered one mode and read ln 2
low.  Numerics are deterministic given (data, tree, budget, seed): op
order, RNG call order and clipping constants are load-bearing, so a seeded
run reproduces to the last bit on one build.  Any change to this file is an
estimator change: the package's seed-sweep record is re-measured on the new
bytes and re-pinned before a tolerance is printed from it, and the
regression gate (``python -m certified_evidence.gate``) re-passes its
accuracy checks.

Model (x-parameterization): per-edge x_e ~ U[0,1] iid — equivalent to an
Exp(4/3) prior on branch length t via x = exp(-4t/3); JC transition
P(same) = (1+3x)/4, P(diff) = (1-x)/4; uniform root frequencies.
Z = E_{x~U}[ P(data|x) ]; dimension = number of edges (5 quartet, 7 quintet).
"""
import warnings

import numpy as np
from scipy.stats import qmc
from scipy.special import logsumexp, betaln

# Compiled fast path (numba) for the fold-likelihood kernel.  Import-guarded:
# numba is NEVER a hard dependency — without it (or with CE_NO_NUMBA=1) the
# pure-numpy path below runs unchanged.  The compiled kernel follows the
# numpy path op-for-op (see fastlik.py); the regression gate re-passed after
# this change (REPRO <= banked 1e-6 per run).
try:
    from . import fastlik as _fastlik
    _HAVE_FASTLIK = _fastlik.HAVE_NUMBA
except Exception:                                        # pragma: no cover
    _fastlik = None
    _HAVE_FASTLIK = False

BASE = {'A': 0, 'C': 1, 'G': 2, 'T': 3}


def _sobol_random(sob, m):
    """sob.random(m) minus scipy's power-of-2 UserWarning (chunked draws are
    the banked spec; the scramble makes the estimator unbiased regardless)."""
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', UserWarning)
        return sob.random(m)


# ---------- newick / patterns ----------

def parse_newick(s):
    s = s.strip().rstrip(';')
    pos = [0]

    def clade():
        if s[pos[0]] == '(':
            pos[0] += 1
            ch = [clade()]
            while s[pos[0]] == ',':
                pos[0] += 1
                ch.append(clade())
            assert s[pos[0]] == ')'
            pos[0] += 1
            return ('node', ch)
        j = pos[0]
        while pos[0] < len(s) and s[pos[0]] not in ',()':
            pos[0] += 1
        return ('leaf', s[j:pos[0]].strip())
    return clade()


def fold_patterns(rows, taxa):
    """JC fold: a column's likelihood depends only on its equality pattern
    (first-occurrence relabel), so group by fold class — per-eval cost is
    O(#classes) (<=15 for quartets, <=51 for quintets), independent of N.

    VALIDITY IS BASE-SYMMETRY-SPECIFIC (equal rates + uniform root, i.e. JC /
    Neyman-k); the fold shortcut is gated at the Model layer.
    """
    from collections import Counter
    seqs = [rows[t] for t in taxa]
    cnt = Counter()
    for i in range(len(seqs[0])):
        col = tuple(BASE[s[i]] for s in seqs)
        m, fold = {}, []
        for c in col:
            if c not in m:
                m[c] = len(m)
            fold.append(m[c])
        cnt[tuple(fold)] += 1
    pats = np.array(list(cnt.keys()), dtype=np.int64)      # (P, ntax)
    w = np.array(list(cnt.values()), dtype=np.float64)     # (P,)
    return pats, w


class TreeLik:
    """Vectorized JC pruning over draws.  Edges indexed in a fixed DFS order:
    each leaf edge + each internal edge (root = first internal node; the
    unrooted tree has 2n-3 edges; the root carries no edge of its own).

    Construct from a newick STRING plus either sequence ``rows`` (fold
    patterns are computed) or explicit ``(pats, w)`` fold-pattern arrays
    (columns of ``pats`` in ``self.taxa`` DFS order).
    """

    def __init__(self, newick, rows=None, pats=None, w=None):
        tree = parse_newick(newick)
        self.taxa, self.edges = [], []
        self.tree = tree

        def walk(node):
            kind = node[0]
            if kind == 'leaf':
                self.taxa.append(node[1])
                eid = len(self.edges)
                self.edges.append(('leaf', node[1]))
                return ('leaf', node[1], eid)
            ch = [walk(c) for c in node[1]]
            eid = len(self.edges)
            self.edges.append(('internal', None))
            return ('node', ch, eid)
        ch = [walk(c) for c in tree[1]]
        self.root = ('root', ch, None)
        self.nedge = len(self.edges)      # root has no edge slot of its own
        if rows is not None:
            self.pats, self.w = fold_patterns(rows, self.taxa)
        else:
            self.pats = np.asarray(pats, dtype=np.int64)
            self.w = np.asarray(w, dtype=np.float64)
        self.leaf_idx = {t: i for i, t in enumerate(self.taxa)}
        self.nsites = int(self.w.sum())
        # compiled fast-path program (post-order arrays); None => numpy path
        self._prog = (_fastlik.build_program(self.root, self.leaf_idx)
                      if _HAVE_FASTLIK else None)

    def loglik(self, X):
        """X: (n, nedge) in [0,1].  Returns (n,) log P(data|x).

        Dispatches to the compiled (numba) kernel when available; the numpy
        implementation in ``_loglik_py`` is the automatic fallback and the
        reference the compiled path is gated against."""
        if self._prog is not None:
            return _fastlik.loglik(np.asarray(X, dtype=np.float64),
                                   self.pats, self.w, self._prog)
        return self._loglik_py(X)

    def _loglik_py(self, X):
        """Pure-numpy reference path (the graded original)."""
        n = X.shape[0]
        P = self.pats.shape[0]

        def msg(node):
            kind = node[0]
            if kind == 'leaf':
                name, eid = node[1], node[2]
                b = self.pats[:, self.leaf_idx[name]]        # (P,)
                x = X[:, eid][:, None, None]                 # (n,1,1)
                same = (1.0 + 3.0 * x) / 4.0
                diff = (1.0 - x) / 4.0
                M = np.broadcast_to(diff, (n, P, 4)).copy()
                idx = np.broadcast_to(b[None, :], (n, P))
                np.put_along_axis(M, idx[:, :, None], np.broadcast_to(
                    same, (n, P, 1)), axis=2)
                return M                                     # (n,P,4)
            ch, eid = node[1], node[2]
            M = np.ones((n, P, 4))
            for c in ch:
                M *= msg(c)
            if eid is None:
                return M
            x = X[:, eid][:, None, None]
            same = (1.0 + 3.0 * x) / 4.0
            diff = (1.0 - x) / 4.0
            tot = M.sum(axis=2, keepdims=True)
            M2 = diff * tot + (same - diff) * M
            return M2

        Mroot = np.ones((n, P, 4))
        for c in self.root[1]:
            Mroot *= msg(c)
        site = Mroot.sum(axis=2) / 4.0                       # (n,P)
        return (np.log(site) * self.w[None, :]).sum(axis=1)


# ---------- pilot MH on the unit cube ----------

def pilot_mh(loglik_fn, d, n_evals, seed, step=0.12, rng=None, x0=None):
    """Single-site random-walk MH targeting exp(loglik_fn) on [0,1]^d from
    the start ``x0`` (default 0.7 in every coordinate), driven by ``rng``
    (default: a fresh generator on ``seed``).  Returns (samples, logliks,
    evals) after a 25 % burn-in of the thinned chain."""
    if rng is None:
        rng = np.random.default_rng(seed)
    x = np.full(d, 0.7) if x0 is None else np.clip(np.asarray(x0, dtype=float), 1e-9, 1 - 1e-9)
    ll = loglik_fn(x[None, :])[0]
    keep, evals = [], 0
    while evals < n_evals:
        prop = x.copy()
        j = rng.integers(0, d)
        prop[j] = np.clip(x[j] + step * rng.standard_normal(), 1e-9, 1 - 1e-9)
        llp = loglik_fn(prop[None, :])[0]
        evals += 1
        if np.log(rng.random()) < llp - ll:
            x, ll = prop, llp
        if evals % 10 == 0:
            keep.append((x.copy(), ll))
    X = np.array([k[0] for k in keep])
    L = np.array([k[1] for k in keep])
    burn = len(X) // 4
    return X[burn:], L[burn:], evals


# ---------- product-Beta proposal ----------

def fit_beta(Xs, temper=0.7):
    m, v = Xs.mean(0), Xs.var(0) + 1e-12
    k = m * (1 - m) / v - 1.0
    a = np.maximum(m * k, 1e-2)
    b = np.maximum((1 - m) * k, 1e-2)
    # temper toward uniform for tail coverage
    a = 1.0 + temper * (a - 1.0)
    b = 1.0 + temper * (b - 1.0)
    return a, b


def logq_beta(X, a, b):
    return ((a - 1) * np.log(X) + (b - 1) * np.log1p(-X)
            - betaln(a, b)).sum(axis=1)


def _beta_ppf(U, a, b):
    from scipy.stats import beta as _beta
    if _fastlik is not None:
        # elementwise => bit-identical; threaded only when
        # CE_FASTLIK_THREADS > 1 (default 1 = the original single call)
        return _fastlik.elementwise_threaded(
            lambda B: _beta.ppf(B, a[None, :], b[None, :]), U)
    return _beta.ppf(U, a[None, :], b[None, :])


# ---------- tree automorphisms: the symmetric images of a mode ----------

def quartet_symmetries(edges):
    """The coordinate permutations (over edge ids, DFS order) of the unrooted
    QUARTET tree's automorphism group less the identity (7 elements): the
    swap inside each cherry and the exchange of the two cherries, the
    internal edge fixed.  A quartet whose two row pairs are identical or
    near-identical (a with c and b with d scored on ab|cd, say) has a
    branch-length integrand with TWO symmetric modes -- one image of the
    other under such a permutation -- and a single pilot chain finds one of
    them: the importance stage then misses half the mass (ln 2).  The
    estimator proposes from every image of every mode it finds, so no image
    is missed.  [] for any other tree (no images are added)."""
    leaf = [i for i, (k, _n) in enumerate(edges) if k == 'leaf']
    internal = [i for i, (k, _n) in enumerate(edges) if k != 'leaf']
    if len(leaf) != 4 or len(internal) != 1:
        return []
    ie = internal[0]
    c1 = [i for i in leaf if i < ie][-2:]          # the cherry under the internal node precedes it in DFS order
    if len(c1) != 2:
        return []
    c2 = [i for i in leaf if i not in c1]
    n = len(edges)
    perms = set()
    for s1 in (False, True):
        for s2 in (False, True):
            for sw in (False, True):
                p = list(range(n))
                a, b = (c1[1], c1[0]) if s1 else (c1[0], c1[1])
                c, dd = (c2[1], c2[0]) if s2 else (c2[0], c2[1])
                if sw:
                    a, b, c, dd = c, dd, a, b
                p[c1[0]], p[c1[1]], p[c2[0]], p[c2[1]] = a, b, c, dd
                perms.add(tuple(p))
    perms.discard(tuple(range(n)))
    return sorted(perms)


def stacked_symmetries(perms, blocks):
    """The permutations of a cube whose coordinates are ``blocks`` stacked
    copies of the edge vector (the K2P mech cube: u_x per edge then u_y per
    edge): each edge permutation applied inside every block."""
    out = []
    for p in perms:
        n = len(p)
        out.append(tuple(k * n + p[i] for k in range(blocks) for i in range(n)))
    return out


# ---------- the multi-start defensive-mixture pilot ----------

PILOT_CHAINS = 4          # independent pilot chains from dispersed starts
PILOT_TOP = 16            # best points per chain whose symmetric images are scored
MODE_MERGE_TOL = 0.08     # sup-norm distance of component means below which two candidates are one mode
MODE_DROP_NATS = 25.0     # a candidate whose best log-likelihood lies this far below the best is dropped
MIX_FLOOR = 0.05          # total mixture weight guaranteed to the retained components (defensive)


def mixture_pilot(loglik_fn, d, n_pilot, seed, symmetries=()):
    """PILOT_CHAINS random-walk chains from dispersed starts (the first at
    0.7, the rest uniform draws of the seeded generator), each n_pilot /
    PILOT_CHAINS evaluations; every chain's sample AND its image under every
    supplied coordinate permutation (the tree's automorphisms) is a candidate
    mode, scored by the best log-likelihood among the chain's PILOT_TOP points
    (the images are evaluated: PILOT_TOP calls per image); candidates more
    than MODE_DROP_NATS below the best are dropped, candidates whose means lie
    within MODE_MERGE_TOL are one mode; each retained mode gets a product-Beta
    component (fit_beta on its sample) with weight proportional to
    exp(score), floored so the retained components share at least MIX_FLOOR.
    Returns (components, evals): components = [{'a','b','w','Xs','score'}]."""
    rng = np.random.default_rng(seed)
    starts = [np.full(d, 0.7)] + [rng.uniform(0.08, 0.92, size=d) for _ in range(PILOT_CHAINS - 1)]
    per = max(50, n_pilot // PILOT_CHAINS)
    chains, evals = [], 0
    for x0 in starts:
        X, L, ev = pilot_mh(loglik_fn, d, per, seed, rng=rng, x0=x0)
        evals += ev
        chains.append((X, L))
    cands = []
    for X, L in chains:
        best = X[np.argsort(L)[::-1][:PILOT_TOP]]
        cands.append((float(L.max()), X))
        for p in symmetries:
            p = np.asarray(p)
            li = loglik_fn(best[:, p])
            evals += len(best)
            cands.append((float(li.max()), X[:, p]))
    cands.sort(key=lambda c: -c[0])
    smax = cands[0][0]
    comps = []
    for sc, Xs in cands:
        if sc < smax - MODE_DROP_NATS:
            continue
        m = Xs.mean(0)
        if any(np.max(np.abs(m - c['mean'])) < MODE_MERGE_TOL for c in comps):
            continue
        a, b = fit_beta(Xs)
        comps.append({'score': sc, 'mean': m, 'a': a, 'b': b, 'Xs': Xs})
    w = np.array([np.exp(c['score'] - smax) for c in comps])
    w = np.maximum(w / w.sum(), MIX_FLOOR / len(comps))
    w = w / w.sum()
    for c, wi in zip(comps, w):
        c['w'] = float(wi)
    return comps, evals


def _copula_fit(c, d):
    """Gaussian-copula correlation of a component's pilot sample in z-space
    (shrunk toward independence), stored on the component."""
    from scipy.stats import norm, beta as _beta
    Xp = c['Xs']
    U = np.clip(_beta.cdf(Xp, c['a'][None, :], c['b'][None, :]), 1e-12, 1 - 1e-12)
    Zp = norm.ppf(U)
    R = np.eye(d)
    if Xp.shape[0] > d + 2:
        Zc = Zp - Zp.mean(0)
        sd = np.sqrt((Zc * Zc).mean(0))
        if np.all(sd > 1e-9):
            C = (Zc.T @ Zc) / Zp.shape[0] / np.outer(sd, sd)
            if C.shape == (d, d) and np.all(np.isfinite(C)):
                R = np.clip(C, -1.0, 1.0)
                np.fill_diagonal(R, 1.0)
    R = 0.9 * R + 0.1 * np.eye(d)          # shrink for stability/tails
    c['L'] = np.linalg.cholesky(R)
    c['Rinv'] = np.linalg.inv(R)
    c['logdetR'] = float(np.linalg.slogdet(R)[1])


def rqmc_is_mixture(loglik_fn, comps, n, seed, chunk=20000, log_prior_fn=None,
                    uniform_eps=0.0, copula=False):
    """Deterministic-mixture (balance-heuristic) RQMC importance sampling
    from the components of mixture_pilot: the n draws are ALLOCATED to the
    components in proportion to their weights (the realised proportions are
    the mixture weights the density uses, so the estimator (1/n) sum
    L(x) pi(x) / q_mix(x) is unbiased), each component's draws a scrambled
    Sobol stream of its own (seeded from ``seed`` and the component index)
    through its product-Beta (v1) or Beta-marginal Gaussian-copula (v2,
    ``copula``) transform; ``uniform_eps`` adds a uniform stratum of that
    weight (the K2P lane's defensive component: every log-weight bounded by
    loglik + log(1/eps)).  Returns (logZ, draws)."""
    from scipy.stats import norm
    d = len(comps[0]['a'])
    ws = np.array([c['w'] for c in comps]) * (1.0 - uniform_eps)
    counts = np.floor(ws * n).astype(int)
    n_u = int(round(uniform_eps * n)) if uniform_eps > 0 else 0
    rem = int(n - n_u - counts.sum())
    if rem > 0:
        for i in np.argsort(-(ws * n - counts), kind='stable')[:rem]:
            counts[i] += 1
    elif rem < 0:
        n_u += rem          # rounding took one draw too many: the uniform stratum gives it back
    omega = counts / n
    om_u = n_u / n
    logom = np.log(np.maximum(omega, 1e-300))
    if copula:
        for c in comps:
            if 'L' not in c:
                _copula_fit(c, d)

    def logq_comp(c, X):
        lq = logq_beta(X, c['a'], c['b'])
        if copula:
            from scipy.stats import beta as _beta
            u = np.clip(_beta.cdf(X, c['a'][None, :], c['b'][None, :]), 1e-12, 1 - 1e-12)
            z = norm.ppf(u)
            lq = lq + (-0.5 * np.einsum('ni,ij,nj->n', z, c['Rinv'] - np.eye(d), z)
                       - 0.5 * c['logdetR'])
        return lq

    def logq_mix(X):
        parts = [logom[j] + logq_comp(c, X) for j, c in enumerate(comps) if counts[j] > 0]
        if n_u > 0:
            parts.append(np.full(X.shape[0], np.log(om_u)))
        return logsumexp(np.stack(parts, axis=0), axis=0)

    lws = []
    for j, c in enumerate(comps):
        nj = int(counts[j])
        if nj <= 0:
            continue
        sob = qmc.Sobol(d=d, scramble=True, seed=int(seed) + 1000003 * (j + 1))
        done = 0
        while done < nj:
            m = min(chunk, nj - done)
            U0 = np.clip(_sobol_random(sob, m), 1e-12, 1 - 1e-12)
            if copula:
                z = norm.ppf(U0) @ c['L'].T
                u = np.clip(norm.cdf(z), 1e-12, 1 - 1e-12)
                X = np.clip(_beta_ppf(u, c['a'], c['b']), 1e-12, 1 - 1e-12)
            else:
                X = np.clip(_beta_ppf(U0, c['a'], c['b']), 1e-12, 1 - 1e-12)
            ll = loglik_fn(X)
            if log_prior_fn is not None:
                ll = ll + log_prior_fn(X)
            lws.append(ll - logq_mix(X))
            done += m
    if n_u > 0:
        sob = qmc.Sobol(d=d, scramble=True, seed=int(seed) + 7)
        done = 0
        while done < n_u:
            m = min(chunk, n_u - done)
            X = np.clip(_sobol_random(sob, m), 1e-12, 1 - 1e-12)
            ll = loglik_fn(X)
            if log_prior_fn is not None:
                ll = ll + log_prior_fn(X)
            lws.append(ll - logq_mix(X))
            done += m
    lw = np.concatenate(lws)
    return logsumexp(lw) - np.log(len(lw)), len(lw)


# ---------- replicates: independent scramblings of the importance stage ----------

def replicate_seeds(seed, R):
    """The R disjoint scrambling seeds of a run seeded ``seed`` (distinct
    across runs: run s replicate r -> s*R + r)."""
    return [int(seed) * int(R) + r for r in range(int(R))]


def replicated_is(loglik_fn, comps, n_est, seed, replicates, **kw):
    """The importance stage as ``replicates`` INDEPENDENT scrambled-Sobol
    replicates from the one fitted mixture (n_est split between them, each
    its own scrambling seeds): returns (logZ, draws, [replicate logZ]) with
    logZ the draw-weighted mean of the replicates' evidence estimates (the
    pooled estimator) -- each replicate is an unbiased estimate of Z, and
    their SPREAD is what the result reports beside the number."""
    R = max(1, int(replicates))
    q, rem = divmod(int(n_est), R)
    ns = [q + (1 if r < rem else 0) for r in range(R)]
    lzs, used = [], []
    for sr, nr in zip(replicate_seeds(seed, R), ns):
        if nr <= 0:
            continue
        lz, nu = rqmc_is_mixture(loglik_fn, comps, nr, sr, **kw)
        lzs.append(float(lz)); used.append(nu)
    lw = np.array(lzs) + np.log(np.array(used, dtype=float))
    return float(logsumexp(lw) - np.log(float(sum(used)))), int(sum(used)), lzs


# ---------- v1 core: multi-start product-Beta mixture RQMC-IS ----------

def estimate_v1(loglik_fn, d, budget, seed, defensive=0.0, symmetries=(), replicates=1):
    """v1: pilot = min(50000, budget//5) spent on PILOT_CHAINS dispersed chains,
    a product-Beta component per distinct mode (the symmetric images under
    ``symmetries`` included), deterministic-mixture scrambled-Sobol IS in
    ``replicates`` independent scramblings.  Uniform prior only.
    ``defensive`` (the K2P lane: a uniform stratum of that weight; 0.0 for
    JC).  Returns (logZ, evals, number of components, [replicate logZ])."""
    n_pilot = min(50000, budget // 5)
    comps, ev_pilot = mixture_pilot(loglik_fn, d, n_pilot, seed, symmetries=symmetries)
    n_est = budget - ev_pilot
    if n_est < max(1, int(replicates)):
        raise ValueError(f'budget {budget} too small (pilot used {ev_pilot})')
    lz, n_used, lzs = replicated_is(loglik_fn, comps, n_est, seed, replicates,
                                    uniform_eps=defensive)
    return lz, ev_pilot + n_used, len(comps), lzs


# ---------- v2 core: mixture of Beta marginals + Gaussian copula ----------

def estimate_v2(loglik_fn, d, budget, seed, chunk=20000, log_prior_fn=None, symmetries=(),
                replicates=1):
    """v2: pilot scales with budget (20 %, cap 400k) over PILOT_CHAINS
    dispersed chains targeting likelihood x prior; a Beta-marginal
    Gaussian-copula component per distinct mode (symmetric images included);
    deterministic-mixture scrambled-Sobol IS in ``replicates`` independent
    scramblings.  ``log_prior_fn`` (a normalised log-density on [0,1]^d,
    None = uniform) enters the pilot target and the weights.  Returns
    (logZ, evals, number of components, [replicate logZ])."""
    if log_prior_fn is None:
        target = loglik_fn
    else:
        def target(X):
            return loglik_fn(X) + log_prior_fn(X)
    n_pilot = int(min(0.2 * budget, 400000))
    comps, ev_pilot = mixture_pilot(target, d, n_pilot, seed, symmetries=symmetries)
    for c in comps:
        _copula_fit(c, d)
    n = budget - ev_pilot
    if n < max(1, int(replicates)):
        raise ValueError(f'budget {budget} too small (pilot used {ev_pilot})')
    lz, n_used, lzs = replicated_is(loglik_fn, comps, n, seed, replicates, chunk=chunk,
                                    log_prior_fn=log_prior_fn, copula=True)
    return lz, ev_pilot + n_used, len(comps), lzs
