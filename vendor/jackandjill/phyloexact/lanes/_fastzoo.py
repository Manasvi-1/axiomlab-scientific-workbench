"""Compiled (numba) fast path for the zoo lane's batched quartet loglik
(``zoo._loglik_batch`` inner loop: per-draw P-matrix exponentials + site
pattern accumulation).

FLOAT-LANE ONLY (R3/zoo).  Import-guarded: numba is NEVER a hard
dependency — without it (or with CE_NO_NUMBA=1) zoo.py's pure-numpy
implementation runs unchanged.  The eigendecomposition stays in numpy
(batched LAPACK); this kernel takes (lam, Vl, Vr) and fuses the
category/edge/site loops that the numpy path materializes as large
temporaries.  Gated by V10 (Yang discretization, JC reduction) and a
direct numpy-vs-compiled agreement check; threading follows the same
CE_FASTLIK_THREADS opt-in convention as certified_evidence.fastlik
(serial by default, so process-pool callers are never oversubscribed).
"""
import os

import numpy as np

HAVE_NUMBA = False
if os.environ.get("CE_NO_NUMBA", "") != "1":
    try:
        from numba import njit, prange, set_num_threads
        HAVE_NUMBA = True
    except Exception:                                    # pragma: no cover
        HAVE_NUMBA = False


_PAR_MIN_N = 512
_threads_set = False


def _maybe_parallel(n):
    global _threads_set
    try:
        k = max(1, int(os.environ.get("CE_FASTLIK_THREADS", "1")))
    except ValueError:
        k = 1
    if k <= 1 or n < _PAR_MIN_N:
        return False
    if not _threads_set:
        from numba import config as _nbconfig
        set_num_threads(min(k, _nbconfig.NUMBA_NUM_THREADS))
        _threads_set = True
    return True


if HAVE_NUMBA:

    @njit(cache=True)
    def _site_ll_draw(cols, wts, pi_i, lam_i, Vl_i, Vr_i, t_i, rates_i,
                      P5, site, ee):
        """One draw: accumulate the ncat-averaged site likelihoods and
        return sum_s wts[s] * log(max(site_s, 1e-300))."""
        S = cols.shape[0]
        ncat = rates_i.shape[0]
        for s in range(S):
            site[s] = 0.0
        for k in range(ncat):
            r = rates_i[k]
            for e in range(5):
                tr = t_i[e] * r
                for c in range(4):
                    ee[c] = np.exp(lam_i[c] * tr)
                for a in range(4):
                    for b in range(4):
                        acc = 0.0
                        for c in range(4):
                            acc += Vl_i[a, c] * ee[c] * Vr_i[c, b]
                        P5[e, a, b] = acc
            for s in range(S):
                c0 = cols[s, 0]
                c1 = cols[s, 1]
                c2 = cols[s, 2]
                c3 = cols[s, 3]
                acc = 0.0
                for a in range(4):
                    bt = 0.0
                    for b in range(4):
                        bt += P5[4, a, b] * P5[2, b, c2] * P5[3, b, c3]
                    acc += pi_i[a] * P5[0, a, c0] * P5[1, a, c1] * bt
                site[s] += acc
        ll = 0.0
        for s in range(S):
            v = site[s] / ncat
            if v < 1e-300:
                v = 1e-300
            ll += wts[s] * np.log(v)
        return ll

    @njit(cache=True)
    def _ll_serial(cols, wts, pi, lam, Vl, Vr, t, rates, out):
        n = t.shape[0]
        S = cols.shape[0]
        P5 = np.empty((5, 4, 4))
        site = np.empty(S)
        ee = np.empty(4)
        for i in range(n):
            out[i] = _site_ll_draw(cols, wts, pi[i], lam[i], Vl[i], Vr[i],
                                   t[i], rates[i], P5, site, ee)

    @njit(cache=True, parallel=True)
    def _ll_parallel(cols, wts, pi, lam, Vl, Vr, t, rates, out):
        n = t.shape[0]
        S = cols.shape[0]
        for i in prange(n):
            P5 = np.empty((5, 4, 4))
            site = np.empty(S)
            ee = np.empty(4)
            out[i] = _site_ll_draw(cols, wts, pi[i], lam[i], Vl[i], Vr[i],
                                   t[i], rates[i], P5, site, ee)


def loglik_batch(cols, wts, pi, lam, Vl, Vr, t, rates):
    """Compiled zoo loglik: (n,) lnL given the numpy eigendecomposition.
    Caller guarantees HAVE_NUMBA (zoo.py import-guards)."""
    cols = np.ascontiguousarray(cols, dtype=np.int64)
    wts = np.ascontiguousarray(wts, dtype=np.float64)
    pi = np.ascontiguousarray(pi, dtype=np.float64)
    lam = np.ascontiguousarray(lam, dtype=np.float64)
    Vl = np.ascontiguousarray(Vl, dtype=np.float64)
    Vr = np.ascontiguousarray(Vr, dtype=np.float64)
    t = np.ascontiguousarray(t, dtype=np.float64)
    rates = np.ascontiguousarray(rates, dtype=np.float64)
    out = np.empty(t.shape[0])
    if _maybe_parallel(t.shape[0]):
        _ll_parallel(cols, wts, pi, lam, Vl, Vr, t, rates, out)
    else:
        _ll_serial(cols, wts, pi, lam, Vl, Vr, t, rates, out)
    return out
