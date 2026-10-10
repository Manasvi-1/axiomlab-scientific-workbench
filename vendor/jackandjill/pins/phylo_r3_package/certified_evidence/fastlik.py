"""Compiled (numba) fast path for the JC fold-likelihood kernel.

FLOAT-LANE ONLY.  This module accelerates the R3 estimator's hot loop
(``TreeLik.loglik`` / the survey ``ClassLik.logS``) with numba-jitted
kernels that follow the numpy reference op-for-op:

    same = (1+3x)/4, diff = (1-x)/4 per edge; post-order message passing;
    site = sum_state(M_root)/4; loglik = sum_p w_p log(site_p).

The compiled kernel produces the per-pattern SITE likelihood matrix with
the reference op order; the log and the weighted pattern-axis reduction
are then done by the SAME numpy expression as the reference path, so the
compiled result is bit-identical to the pure-numpy path (verified on the
calibration cases; the banked REPRO tolerance is 1e-6).
The pure-numpy path in engine.py remains the automatic fallback:
numba is NEVER a hard dependency, and setting CE_NO_NUMBA=1 disables this
module entirely (that is also how the fallback path is regression-tested).

Threading: the kernels default to SERIAL execution so that the package's
own process-level parallelism (gate/validate worker pools) is never
oversubscribed.  Set CE_FASTLIK_THREADS=<k> to enable the prange kernel
with k threads for large batches; per-draw results are computed
independently, so the parallel kernel is numerically identical to the
serial one.
"""
import os

import numpy as np

HAVE_NUMBA = False
if os.environ.get('CE_NO_NUMBA', '') != '1':
    try:
        from numba import njit, prange, set_num_threads
        HAVE_NUMBA = True
    except Exception:                                    # pragma: no cover
        HAVE_NUMBA = False


def _fastlik_threads():
    try:
        return max(1, int(os.environ.get('CE_FASTLIK_THREADS', '1')))
    except ValueError:
        return 1


_PAR_MIN_N = 2048          # below this, threading overhead beats the gain


# ---------------------------------------------------------------------
# post-order program builder (pure python, runs once per TreeLik)
# ---------------------------------------------------------------------

def build_program(root, leaf_idx):
    """Flatten a TreeLik node-tuple tree into post-order arrays.

    Nodes are ('leaf', name, eid) / ('node', ch, eid) / ('root', ch, None).
    Returns (kind, leafcol, edge, cptr, cidx) int64 arrays; the root is the
    LAST node and carries edge = -1.  Children of node k are
    cidx[cptr[k]:cptr[k+1]] in DFS order (the numpy path's product order).
    """
    kind, leafcol, edge, cidx = [], [], [], []
    cptr = [0]

    def rec(node):
        if node[0] == 'leaf':
            k = len(kind)
            kind.append(0)
            leafcol.append(leaf_idx[node[1]])
            edge.append(node[2])
            cptr.append(cptr[-1])
            return k
        ch = [rec(c) for c in node[1]]
        k = len(kind)
        kind.append(1)
        leafcol.append(-1)
        edge.append(-1 if node[2] is None else node[2])
        cidx.extend(ch)
        cptr.append(len(cidx))
        return k

    rec(root)
    return (np.asarray(kind, dtype=np.int64),
            np.asarray(leafcol, dtype=np.int64),
            np.asarray(edge, dtype=np.int64),
            np.asarray(cptr, dtype=np.int64),
            np.asarray(cidx, dtype=np.int64))


# ---------------------------------------------------------------------
# jitted kernels
# ---------------------------------------------------------------------

if HAVE_NUMBA:

    @njit(cache=True)
    def _site_draw(Xi, pats, kind, leafcol, edge, cptr, cidx,
                   same, diff, M, outrow):
        """One draw: outrow[p] = site likelihood of fold class p (the
        quantity the numpy path takes np.log of).  Pure mul/add — the
        log + weighted pattern reduction happen in numpy (dispatchers
        below), so the compiled path reproduces the reference bitwise."""
        P = pats.shape[0]
        K = kind.shape[0]
        E = Xi.shape[0]
        for e in range(E):
            x = Xi[e]
            same[e] = (1.0 + 3.0 * x) / 4.0
            diff[e] = (1.0 - x) / 4.0
        for p in range(P):
            for k in range(K):
                if kind[k] == 0:
                    e = edge[k]
                    d = diff[e]
                    M[k, 0] = d
                    M[k, 1] = d
                    M[k, 2] = d
                    M[k, 3] = d
                    M[k, pats[p, leafcol[k]]] = same[e]
                else:
                    m0 = 1.0
                    m1 = 1.0
                    m2 = 1.0
                    m3 = 1.0
                    for ci in range(cptr[k], cptr[k + 1]):
                        c = cidx[ci]
                        m0 *= M[c, 0]
                        m1 *= M[c, 1]
                        m2 *= M[c, 2]
                        m3 *= M[c, 3]
                    e = edge[k]
                    if e >= 0:
                        d = diff[e]
                        sd = same[e] - d
                        tot = m0 + m1 + m2 + m3
                        M[k, 0] = d * tot + sd * m0
                        M[k, 1] = d * tot + sd * m1
                        M[k, 2] = d * tot + sd * m2
                        M[k, 3] = d * tot + sd * m3
                    else:
                        M[k, 0] = m0
                        M[k, 1] = m1
                        M[k, 2] = m2
                        M[k, 3] = m3
            r = K - 1
            outrow[p] = (M[r, 0] + M[r, 1] + M[r, 2] + M[r, 3]) / 4.0

    @njit(cache=True)
    def _site_serial(X, pats, kind, leafcol, edge, cptr, cidx, out):
        n = X.shape[0]
        E = X.shape[1]
        K = kind.shape[0]
        same = np.empty(E)
        diff = np.empty(E)
        M = np.empty((K, 4))
        for i in range(n):
            _site_draw(X[i], pats, kind, leafcol, edge, cptr, cidx,
                       same, diff, M, out[i])

    @njit(cache=True, parallel=True)
    def _site_parallel(X, pats, kind, leafcol, edge, cptr, cidx, out):
        n = X.shape[0]
        E = X.shape[1]
        K = kind.shape[0]
        for i in prange(n):
            same = np.empty(E)
            diff = np.empty(E)
            M = np.empty((K, 4))
            _site_draw(X[i], pats, kind, leafcol, edge, cptr, cidx,
                       same, diff, M, out[i])


# ---------------------------------------------------------------------
# dispatchers (called from engine.TreeLik / survey.ClassLik)
# ---------------------------------------------------------------------

_threads_set = False


def _maybe_parallel(n):
    """True when the parallel kernel should run (opt-in via env)."""
    global _threads_set
    k = _fastlik_threads()
    if k <= 1 or n < _PAR_MIN_N:
        return False
    if not _threads_set:
        from numba import config as _nbconfig
        set_num_threads(min(k, _nbconfig.NUMBA_NUM_THREADS))
        _threads_set = True
    return True


def elementwise_threaded(fn, A, min_rows=4096):
    """Row-block a purely ELEMENTWISE array function across threads.

    Bit-identical to fn(A): each element's value is computed by the same
    code independent of its neighbours (scipy ufuncs release the GIL, so
    plain threads scale).  Used for the RQMC-IS proposal-transform stage
    (beta ppf), which dominates the chunk wall once the fold kernel is
    compiled.  No numba involved; opt-in via CE_FASTLIK_THREADS like the
    parallel kernel (default 1 = exactly the original single call).
    """
    k = _fastlik_threads()
    n = A.shape[0]
    if k <= 1 or n < min_rows:
        return fn(A)
    from concurrent.futures import ThreadPoolExecutor
    bounds = [(n * j) // k for j in range(k + 1)]
    with ThreadPoolExecutor(max_workers=k) as ex:
        parts = list(ex.map(lambda j: fn(A[bounds[j]:bounds[j + 1]]),
                            range(k)))
    return np.concatenate(parts, axis=0)


def _site_matrix(X, pats, prog):
    X = np.ascontiguousarray(X, dtype=np.float64)
    kind, leafcol, edge, cptr, cidx = prog
    out = np.empty((X.shape[0], pats.shape[0]))
    if _maybe_parallel(X.shape[0]):
        _site_parallel(X, pats, kind, leafcol, edge, cptr, cidx, out)
    else:
        _site_serial(X, pats, kind, leafcol, edge, cptr, cidx, out)
    return out


def loglik(X, pats, w, prog):
    """Compiled TreeLik.loglik: X (n, nedge) -> (n,).  Caller guarantees
    HAVE_NUMBA (engine.py import-guards).  The final line is the SAME
    numpy expression as the reference path's, applied to bit-identical
    site values — so the result is bit-identical to the numpy path."""
    site = _site_matrix(X, pats, prog)
    return (np.log(site) * w[None, :]).sum(axis=1)


def logS(X, pats, prog):
    """Compiled survey ClassLik.logS core: X (n, nedge) -> (n, P) log site
    likelihoods in TreeLik pattern order (caller applies its class perm)."""
    return np.log(_site_matrix(X, pats, prog))
