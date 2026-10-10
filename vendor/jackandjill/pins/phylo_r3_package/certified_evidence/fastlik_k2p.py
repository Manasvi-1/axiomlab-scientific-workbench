"""Compiled (numba) fast path for the K2P D4-orbit fold-likelihood kernel.

FLOAT-LANE ONLY.  Mirrors ``fastlik.py`` (the JC compiled kernel) structure
op-for-op, with the K2P per-edge transition entries in the (x, y) spectral
parameterization (states A=0, G=1, C=2, T=3; transitions A<->G, C<->T):

    eq = (1 + x + 2y)/4,  ti = (1 + x - 2y)/4,  tv = (1 - x)/4  per edge;
    post-order message passing over RAW base patterns (the D4-orbit class
    representatives); site = sum_state(M_root)/4;
    loglik = sum_p w_p log(site_p).

JC reduction: at y = x the entries degenerate to eq = (1+3x)/4,
ti = tv = (1-x)/4 — the JC kernel (the V16 reduction gate).

As in fastlik.py, the compiled kernel produces the per-pattern SITE
likelihood matrix with the reference op order; the log and the weighted
pattern-axis reduction are done by the SAME numpy expression as the
reference path (k2p.py), so the compiled result is bit-identical to the
pure-numpy path.  numba is NEVER a hard dependency; CE_NO_NUMBA=1 disables
this module (that is how the fallback path is regression-tested).  Threading
follows fastlik.py: serial by default, CE_FASTLIK_THREADS=<k> opt-in.
"""
import numpy as np

from .fastlik import HAVE_NUMBA, build_program, _maybe_parallel  # noqa: F401

if HAVE_NUMBA:
    from numba import njit, prange

    @njit(cache=True)
    def _site_draw_k2p(Xi, Yi, pats, kind, leafcol, edge, cptr, cidx,
                       eq, ti, tv, M, outrow):
        """One draw: outrow[p] = site likelihood of D4-orbit class rep p.
        Pure mul/add — log + weighted reduction happen in numpy so the
        compiled path reproduces the reference bitwise.  Partner map
        (transition target) is 0<->1, 2<->3 (A<->G, C<->T)."""
        P = pats.shape[0]
        K = kind.shape[0]
        E = Xi.shape[0]
        for e in range(E):
            x = Xi[e]
            y = Yi[e]
            eq[e] = (1.0 + x + 2.0 * y) / 4.0
            ti[e] = (1.0 + x - 2.0 * y) / 4.0
            tv[e] = (1.0 - x) / 4.0
        for p in range(P):
            for k in range(K):
                if kind[k] == 0:
                    e = edge[k]
                    b = pats[p, leafcol[k]]
                    t = tv[e]
                    M[k, 0] = t
                    M[k, 1] = t
                    M[k, 2] = t
                    M[k, 3] = t
                    M[k, b] = eq[e]
                    M[k, b ^ 1] = ti[e]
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
                        t = tv[e]
                        se = eq[e] - t
                        st = ti[e] - t
                        tot = m0 + m1 + m2 + m3
                        M[k, 0] = t * tot + se * m0 + st * m1
                        M[k, 1] = t * tot + se * m1 + st * m0
                        M[k, 2] = t * tot + se * m2 + st * m3
                        M[k, 3] = t * tot + se * m3 + st * m2
                    else:
                        M[k, 0] = m0
                        M[k, 1] = m1
                        M[k, 2] = m2
                        M[k, 3] = m3
            r = K - 1
            outrow[p] = (M[r, 0] + M[r, 1] + M[r, 2] + M[r, 3]) / 4.0

    @njit(cache=True)
    def _site_serial_k2p(X, Y, pats, kind, leafcol, edge, cptr, cidx, out):
        n = X.shape[0]
        E = X.shape[1]
        K = kind.shape[0]
        eq = np.empty(E)
        ti = np.empty(E)
        tv = np.empty(E)
        M = np.empty((K, 4))
        for i in range(n):
            _site_draw_k2p(X[i], Y[i], pats, kind, leafcol, edge, cptr,
                           cidx, eq, ti, tv, M, out[i])

    @njit(cache=True, parallel=True)
    def _site_parallel_k2p(X, Y, pats, kind, leafcol, edge, cptr, cidx, out):
        n = X.shape[0]
        E = X.shape[1]
        K = kind.shape[0]
        for i in prange(n):
            eq = np.empty(E)
            ti = np.empty(E)
            tv = np.empty(E)
            M = np.empty((K, 4))
            _site_draw_k2p(X[i], Y[i], pats, kind, leafcol, edge, cptr,
                           cidx, eq, ti, tv, M, out[i])


def _site_matrix_k2p(X, Y, pats, prog):
    X = np.ascontiguousarray(X, dtype=np.float64)
    Y = np.ascontiguousarray(Y, dtype=np.float64)
    kind, leafcol, edge, cptr, cidx = prog
    out = np.empty((X.shape[0], pats.shape[0]))
    if _maybe_parallel(X.shape[0]):
        _site_parallel_k2p(X, Y, pats, kind, leafcol, edge, cptr, cidx, out)
    else:
        _site_serial_k2p(X, Y, pats, kind, leafcol, edge, cptr, cidx, out)
    return out


def loglik(X, Y, pats, w, prog):
    """Compiled K2PTreeLik.loglik: X, Y (n, nedge) -> (n,).  Caller
    guarantees HAVE_NUMBA (k2p.py import-guards).  Final line is the SAME
    numpy expression as the reference path's."""
    site = _site_matrix_k2p(X, Y, pats, prog)
    return (np.log(site) * w[None, :]).sum(axis=1)
