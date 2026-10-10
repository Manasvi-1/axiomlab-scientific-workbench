"""Bench-local accelerated arithmetic backend for consA core.Z_mod.

Same Construction A code path (core.Z_mod untouched); only the two mod-p
arithmetic primitives are swapped via patch():
  - mm_mod   -> mm_mod_f64 : 16-bit x 16-bit 4-way split, float64 BLAS dgemm,
                exact (partial sums < 2^48 << 2^53), K <= 2^16.
  - conv5d_mod -> conv5d_fast : lazy hi/lo accumulation, 2 modulos/cell per
                conv step instead of 32 (c0<2^16: 32 terms < 2^52; c1<2^15:
                32 terms < 2^51 — int64-safe).
Gated by gate_fast.py: equality vs original Z_mod on real-row count frames
and randoms, multiple primes. End-to-end: disjoint-CRT byte-identity.
"""
import itertools
import numpy as np


def mm_mod_f64(A, B, p, blk=16_000_000):
    """Exact (A@B) mod p via 16-bit 4-way split + float64 BLAS dgemm.
    Partial sums < 2^48 << 2^53. B's columns chunked to cap float copies."""
    assert A.shape[-1] == B.shape[0] and A.shape[-1] <= (1 << 16)
    a1 = (A >> 16).astype(np.float64); a0 = (A & 0xFFFF).astype(np.float64)
    out = np.empty((A.shape[0], B.shape[1]), dtype=np.int64)
    step = max(1, blk // max(1, B.shape[0]))
    for j in range(0, B.shape[1], step):
        Bj = B[:, j:j + step]
        b1 = (Bj >> 16).astype(np.float64); b0 = (Bj & 0xFFFF).astype(np.float64)
        h11 = np.dot(a1, b1).astype(np.int64) % p
        h10 = (np.dot(a1, b0) + np.dot(a0, b1)).astype(np.int64) % p
        h00 = np.dot(a0, b0).astype(np.int64) % p
        out[:, j:j + step] = \
            (h11 * ((1 << 32) % p) + h10 * ((1 << 16) % p) + h00) % p
    return out


def conv5d_fast(Q, K, p):
    s = tuple(d + 1 for d in Q.shape)
    lo = np.zeros(s, dtype=np.int64)
    hi = np.zeros(s, dtype=np.int64)
    buf = np.empty(Q.shape, dtype=np.int64)
    for eps in itertools.product((0, 1), repeat=5):
        c = int(K[eps]) % p
        if c == 0:
            continue
        sl = tuple(slice(e, e + Q.shape[i]) for i, e in enumerate(eps))
        c1, c0 = c >> 16, c & 0xFFFF
        if c0:
            np.multiply(Q, c0, out=buf); lo[sl] += buf
        if c1:
            np.multiply(Q, c1, out=buf); hi[sl] += buf
    lo %= p; hi %= p
    return (lo + hi * ((1 << 16) % p)) % p


from numba import njit


@njit(cache=True)
def _gather5(Qp, offs, cs, out, p):
    """out[i] = (sum_t cs[t] * Qp[i - offs[t] + 1]) mod p, int32 arrays.
    Qp zero-padded by 1 per axis. Single int64 accumulator: <=13 terms,
    |c|<=12, q<2^31 -> |acc| < 2^39. One mod/cell; numba int64 % follows
    Python semantics -> non-negative."""
    n0, n1, n2, n3, n4 = out.shape
    T = cs.shape[0]
    acc = np.empty(n4, dtype=np.int64)
    for i0 in range(n0):
        for i1 in range(n1):
            for i2 in range(n2):
                for i3 in range(n3):
                    acc[:] = 0
                    for t in range(T):
                        row = Qp[i0 - offs[t, 0] + 1, i1 - offs[t, 1] + 1,
                                 i2 - offs[t, 2] + 1, i3 - offs[t, 3] + 1]
                        c = cs[t]
                        o = 1 - offs[t, 4]
                        for i4 in range(n4):
                            acc[i4] += c * np.int64(row[i4 + o])
                    for i4 in range(n4):
                        out[i0, i1, i2, i3, i4] = np.int32(acc[i4] % p)


def _sparse(K):
    A = np.asarray(K, dtype=np.int64)
    idx = np.argwhere(A != 0)
    return np.ascontiguousarray(idx.astype(np.int64)), \
        np.ascontiguousarray(A[tuple(idx.T)])


def dense_QA_nb(uA, p):
    """numba fused sparse-gather replacement for core.dense_QA."""
    from b3_recurrence import KERNEL
    Q = np.ones((1,) * 5, dtype=np.int32)
    for lab, e in uA.items():
        offs, cs = _sparse(KERNEL[lab])
        assert np.abs(cs).max() <= 12 and cs.shape[0] <= 16
        for _ in range(e):
            Qp = np.zeros(tuple(d + 2 for d in Q.shape), dtype=np.int32)
            Qp[(slice(1, -1),) * 5] = Q
            out = np.empty(tuple(d + 1 for d in Q.shape), dtype=np.int32)
            _gather5(Qp, offs, cs, out, p)
            del Q, Qp
            Q = out
    return Q  # int32 (< p < 2^31); mm_mod_f64 handles int32 input


def patch():
    import core
    core.mm_mod = mm_mod_f64
    core.conv5d_mod = conv5d_fast
    core.dense_QA = dense_QA_nb
