"""Batched lockstep quartet-survey engine (mode='survey').

Numerics are the survey spec of the same estimator family as the per-case
v1 estimator (multi-start pilot, symmetric images, deterministic mixture of
product-Beta components), gated against it on the calibration anchors.

Key structure: under JC every 4-taxon column folds to one of 15 classes, so
a WINDOW is a 15-vector of counts and ALL windows run in lockstep:
  - one fold-class likelihood table per topology (15 universal patterns)
  - batched MH pilot: nw x PILOT_CHAINS independent 5-d chains advanced
    simultaneously from dispersed starts
  - per window, every chain's sample and its images under the quartet
    tree's automorphisms are proposal components (product-Beta), weighted
    by their best log-likelihood; batched scrambled-Sobol RQMC-IS from the
    deterministic mixture

JC-ONLY: the fold compression is valid only for base-symmetric models
(see models.py); the Estimator enforces this.
"""
import numpy as np
from itertools import permutations
from scipy.stats import qmc, beta as _beta
from scipy.special import logsumexp, betaln

from .engine import (TreeLik, _sobol_random, quartet_symmetries, PILOT_CHAINS,
                     MODE_DROP_NATS, MIX_FLOOR)
from .dataset import CLASSES, CIDX, NC, _fold

TOPOS = ('12|34', '13|24', '14|23')
_TAXA = ('t1', 't2', 't3', 't4')
_NEWICK = {'12|34': '((t1,t2),t3,t4);', '13|24': '((t1,t3),t2,t4);',
           '14|23': '((t1,t4),t2,t3);'}


class ClassLik:
    """Per-class log site-likelihood matrix for one topology:
    logS(X) -> (n, 15).  One pruning pass computes all 15 classes."""

    def __init__(self, topo):
        rows = {t: ''.join('ACGT'[c[i]] for c in CLASSES)
                for i, t in enumerate(_TAXA)}
        self.TL = TreeLik(_NEWICK[topo], rows=rows)
        TL = self.TL
        assert TL.pats.shape[0] == NC
        # column c of logS corresponds to CLASSES[c]: build permutation
        order = [TL.leaf_idx[t] for t in _TAXA]
        self.perm = np.zeros(NC, dtype=int)
        for j in range(NC):
            tup = _fold(tuple(int(TL.pats[j, oi]) for oi in order))
            self.perm[CIDX[tup]] = j

    def logS(self, X):
        # compiled fast path (numba; import-guarded in engine.py) — the
        # numpy implementation below is the automatic fallback + reference
        TL = self.TL
        if TL._prog is not None:
            from .engine import _fastlik
            return _fastlik.logS(np.asarray(X, dtype=np.float64), TL.pats,
                                 TL._prog)[:, self.perm]
        return self._logS_py(X)

    def _logS_py(self, X):
        TL = self.TL
        n = X.shape[0]
        P = NC

        def msg(node):
            kind = node[0]
            if kind == 'leaf':
                name, eid = node[1], node[2]
                bcol = TL.pats[:, TL.leaf_idx[name]]
                x = X[:, eid][:, None, None]
                same = (1.0 + 3.0 * x) / 4.0
                diff = (1.0 - x) / 4.0
                M = np.broadcast_to(diff, (n, P, 4)).copy()
                idx = np.broadcast_to(bcol[None, :], (n, P))
                np.put_along_axis(M, idx[:, :, None],
                                  np.broadcast_to(same, (n, P, 1)), axis=2)
                return M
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
            return diff * tot + (same - diff) * M

        Mroot = np.ones((n, P, 4))
        for c in self.TL.root[1]:
            Mroot *= msg(c)
        site = Mroot.sum(axis=2) / 4.0
        return np.log(site)[:, self.perm]


class SurveyEngine:
    PILOT_TOP = 8             # best points per chain whose symmetric images are scored

    def __init__(self, seed=0, replicates=1):
        self.CL = {t: ClassLik(t) for t in TOPOS}
        self.seed = seed
        self.replicates = max(1, int(replicates))

    def run(self, W, budget=20000, topos=TOPOS):
        """W: (nw, 15) class-count matrix.  Returns {topo: (nw,) logZ}."""
        return self.run_replicated(W, budget, topos)[0]

    def run_replicated(self, W, budget=20000, topos=TOPOS):
        """W: (nw, 15).  Returns ({topo: (nw,) pooled logZ},
        {topo: (R, nw) replicate logZ}) -- the importance stage run as R =
        self.replicates independent scrambled blocks from one fitted mixture."""
        W = np.atleast_2d(np.asarray(W, dtype=np.float64))
        res, rep = {}, {}
        for topo in topos:
            res[topo], rep[topo] = self._one_topo(self.CL[topo], W, budget)
        return res, rep

    def _one_topo(self, CL, W, budget):
        nw = W.shape[0]
        d = 5
        K = PILOT_CHAINS
        rng = np.random.default_rng(self.seed)
        n_pilot = max(1000, budget // 5)
        perms = [np.asarray(p) for p in quartet_symmetries(CL.TL.edges)]
        top = self.PILOT_TOP
        n_img = len(perms) * K * top                 # image-scoring evaluations per window
        n_steps = max(50, (n_pilot - n_img) // K)    # lockstep MH steps per chain
        n_is = budget - K * n_steps - n_img
        if n_is <= 0:
            raise ValueError(f'budget {budget} too small for the survey pilot')
        WK = np.repeat(W, K, axis=0)                 # (nw*K, 15): window w chain k -> row w*K + k
        # ---- lockstep MH across windows x chains, dispersed starts ----
        X = rng.uniform(0.08, 0.92, size=(nw, K, d))
        X[:, 0, :] = 0.8
        X = X.reshape(nw * K, d)
        ll = (WK * CL.logS(X)).sum(1)
        keepX, keepL = [], []
        step = 0.15
        for it in range(n_steps):
            j = it % d
            Xp = X.copy()
            Xp[:, j] = np.clip(X[:, j] + step * rng.standard_normal(nw * K),
                               1e-9, 1 - 1e-9)
            llp = (WK * CL.logS(Xp)).sum(1)
            acc = np.log(rng.random(nw * K)) < (llp - ll)
            X[acc] = Xp[acc]
            ll[acc] = llp[acc]
            if it >= n_steps // 4 and it % 5 == 0:
                keepX.append(X.copy()); keepL.append(ll.copy())
        Xs = np.stack(keepX, axis=1)                 # (nw*K, k, 5)
        Ls = np.stack(keepL, axis=1)                 # (nw*K, k)
        # ---- candidates: each chain and its symmetric images ----
        order = np.argsort(-Ls, axis=1)[:, :top]     # (nw*K, top)
        best = np.take_along_axis(Xs, order[:, :, None], axis=1)   # (nw*K, top, 5)
        cand_X = [Xs]                                # list over candidate kinds, each (nw*K, k, 5)
        cand_S = [Ls.max(axis=1)]                    # (nw*K,)
        for p in perms:
            img = best[:, :, p]                      # (nw*K, top, 5)
            li = (WK[:, None, :] * CL.logS(img.reshape(-1, d)).reshape(nw * K, top, NC)).sum(2)
            cand_X.append(Xs[:, :, p]); cand_S.append(li.max(axis=1))
        C = len(cand_X)                              # components per chain (1 + images)
        S = np.stack(cand_S, axis=1).reshape(nw, K * C)           # (nw, K*C) chain-major
        XsC = np.stack(cand_X, axis=1).reshape(nw, K * C, Xs.shape[1], d)
        m_, v_ = XsC.mean(2), XsC.var(2) + 1e-12                  # (nw, K*C, 5)
        kk = m_ * (1 - m_) / v_ - 1
        a = np.maximum(1 + 0.7 * (np.maximum(m_ * kk, 1e-2) - 1), 1e-2)
        b = np.maximum(1 + 0.7 * (np.maximum((1 - m_) * kk, 1e-2) - 1), 1e-2)
        # weights: exp(score - best), candidates MODE_DROP_NATS below the best dropped,
        # the rest floored so they share MIX_FLOOR; allocation deterministic
        smax = S.max(axis=1, keepdims=True)
        keep = S >= smax - MODE_DROP_NATS
        w = np.where(keep, np.exp(S - smax), 0.0)
        w = w / w.sum(axis=1, keepdims=True)
        nkeep = keep.sum(axis=1, keepdims=True)
        w = np.where(keep, np.maximum(w, MIX_FLOOR / nkeep), 0.0)
        w = w / w.sum(axis=1, keepdims=True)
        counts = np.floor(w * n_is).astype(int)
        rem = n_is - counts.sum(axis=1)
        frac = w * n_is - counts
        for wi in range(nw):
            if rem[wi] > 0:
                idx = np.argsort(-frac[wi], kind='stable')[:rem[wi]]
                counts[wi, idx] += 1
        comp0 = np.zeros((nw, n_is), dtype=int)                   # component of draw t in window w (component-sorted)
        for wi in range(nw):
            comp0[wi] = np.repeat(np.arange(K * C), counts[wi])
        lbeta = betaln(a, b).sum(2)                               # (nw, K*C)
        # ---- batched RQMC-IS from the deterministic mixture, in R independent
        # scrambled blocks (replicates): the draws of each component are dealt to
        # the blocks round-robin so every block samples the whole mixture, and
        # each block's mixture density uses ITS OWN realised proportions (each
        # block an unbiased estimate; the pooled number their draw-weighted mean) ----
        R = self.replicates
        order = np.concatenate([np.arange(r, n_is, R) for r in range(R)])
        comp = comp0[:, order]                                    # (nw, n_is) in block order
        bounds = [0]
        for r in range(R):
            bounds.append(bounds[-1] + len(range(r, n_is, R)))
        logom_blk = []
        for r in range(R):
            cb = comp[:, bounds[r]:bounds[r + 1]]
            cnt = np.stack([np.bincount(cb[wi], minlength=K * C) for wi in range(nw)], axis=0)
            with np.errstate(divide='ignore'):
                logom_blk.append(np.log(cnt / max(1, bounds[r + 1] - bounds[r])))   # -inf where a component draws nothing
        lw_all = np.full((nw, n_is), -np.inf)
        rows = np.arange(nw)
        done = 0
        blk = 0
        sob = qmc.Sobol(d=d, scramble=True, seed=int(self.seed) * R + blk)
        logom = logom_blk[0]
        while done < n_is:
            if done >= bounds[blk + 1]:
                blk += 1
                sob = qmc.Sobol(d=d, scramble=True, seed=int(self.seed) * R + blk)
                logom = logom_blk[blk]
            mdr = min(2048, bounds[blk + 1] - done)
            U = np.clip(_sobol_random(sob, mdr), 1e-12, 1 - 1e-12)  # (mdr, 5)
            cj = comp[:, done:done + mdr]                            # (nw, mdr)
            A = a[rows[:, None], cj]                                 # (nw, mdr, 5)
            B = b[rows[:, None], cj]
            # same Sobol points for every window; per-window per-draw component transform
            Xd = np.clip(_beta.ppf(U[None, :, :], A, B), 1e-12, 1 - 1e-12)
            for t in range(mdr):
                Xt = Xd[:, t, :]                                     # (nw, 5)
                llt = (W * CL.logS(Xt)).sum(1)
                lx, l1x = np.log(Xt)[:, None, :], np.log1p(-Xt)[:, None, :]
                lqc = ((a - 1) * lx + (b - 1) * l1x).sum(2) - lbeta  # (nw, K*C)
                lq = logsumexp(logom + lqc, axis=1)
                lw_all[:, done + t] = llt - lq
            done += mdr
        reps = np.stack([logsumexp(lw_all[:, bounds[r]:bounds[r + 1]], axis=1)
                         - np.log(bounds[r + 1] - bounds[r]) for r in range(R)], axis=0)   # (R, nw)
        sizes = np.array([bounds[r + 1] - bounds[r] for r in range(R)], dtype=float)
        pooled = logsumexp(reps + np.log(sizes)[:, None], axis=0) - np.log(n_is)
        return pooled, reps


# ---------- utilities ----------

def stabilizer_order(W):
    """Order of the count-vector stabilizer subgroup of S4 — the R0 handle:
    topology pairs forced tied by symmetry of the counts alone."""
    W = np.asarray(W, dtype=np.float64)
    u = {CLASSES[i]: int(W[i]) for i in range(NC) if W[i]}

    def act(sig):
        out = {}
        for lab, c in u.items():
            f = _fold(tuple(lab[sig[i]] for i in range(4)))
            out[f] = out.get(f, 0) + c
        return out
    return len([s for s in permutations(range(4)) if act(s) == u])


def quartet_topology(newick, taxa_order):
    """Which of the 3 unrooted quartet topologies a newick represents,
    labeled relative to taxa_order (t1..t4 = taxa_order[0..3])."""
    from .engine import parse_newick
    tree = parse_newick(newick)
    idx = {t: i + 1 for i, t in enumerate(taxa_order)}

    def leaves(node):
        if node[0] == 'leaf':
            return [node[1]]
        return [x for c in node[1] for x in leaves(c)]

    if tree[0] != 'node':
        raise ValueError('not a quartet newick')
    for child in tree[1]:
        lv = leaves(child)
        if len(lv) == 2:
            pair = sorted(idx[t] for t in lv)
            rest = sorted(i for i in (1, 2, 3, 4) if i not in pair)
            label = f'{pair[0]}{pair[1]}|{rest[0]}{rest[1]}'
            return {'12|34': '12|34', '34|12': '12|34',
                    '13|24': '13|24', '24|13': '13|24',
                    '14|23': '14|23', '23|14': '14|23'}[label]
    raise ValueError(f'could not read a cherry from {newick!r}')
