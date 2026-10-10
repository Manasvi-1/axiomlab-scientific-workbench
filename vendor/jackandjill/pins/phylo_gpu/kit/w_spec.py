"""Spectral-route builders: collapsed 4-D cone factors + mod-p DFT tables.
W1 (B1, s1=s2) -> W1r[q,a3,a4,a5]; W2 (B2, s3=s4) -> W2r[b1,b2,r,b5];
W3 (B3) full 5-D.  DFT eval: T[..w..] = sum_a W[a] w^{a.omega} via (K x M)
DFT-matrix GEMMs on the gated mm_mod_f64 primitive (exact mod p)."""
import itertools
import numpy as np
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)      # the kit directory ships fast_core; no sibling tree is consulted
from fast_core import mm_mod_f64                     # noqa: E402


def conv_nd(Q, K, p):
    """Q * K (linear conv, kernel side 2 per axis), any ndim, int64 mod p."""
    nd = Q.ndim
    out = np.zeros(tuple(d + 1 for d in Q.shape), dtype=np.int64)
    for e in itertools.product((0, 1), repeat=nd):
        c = int(K[e]) % p
        if c == 0:
            continue
        sl = tuple(slice(ei, ei + Q.shape[i]) for i, ei in enumerate(e))
        out[sl] = (out[sl] + c * Q) % p
    return out


def collapse_kernel(K5, pair):
    """Collapse tied axes of a 2^5 site kernel. pair=(0,1) for B1 (e1=e2),
    pair=(2,3) for B2 (e3=e4). Returns 2^4 kernel; asserts diagonality."""
    i, j = pair
    K = np.moveaxis(K5, (i, j), (0, 1))
    assert K[0, 1].sum() == 0 and K[1, 0].sum() == 0, "kernel not collapsible"
    K4 = np.stack([K[0, 0], K[1, 1]])       # tied axis first
    if pair == (0, 1):
        return K4                            # [q, e3, e4, e5]
    return np.moveaxis(K4, 0, 2)             # [e1, e2, r, e5]


def build_W4(labels_counts, p, pair, g_kernel):
    """Collapsed 4-D cone factor prod_k g_k^{c_k} mod p."""
    W = np.ones((1,) * 4, dtype=np.int64)
    for lab, c in labels_counts:
        K4 = collapse_kernel(g_kernel(lab), pair)
        for _ in range(c):
            W = conv_nd(W, K4, p)
    return W


def build_W5(labels_counts, p, g_kernel):
    W = np.ones((1,) * 5, dtype=np.int64)
    for lab, c in labels_counts:
        K = g_kernel(lab)
        for _ in range(c):
            W = conv_nd(W, K, p)
    return W


def dft_mat(K, M, w, p, sign=+1):
    """D[a, omega] = w^{sign*a*omega mod M} mod p, shape (K, M), int64."""
    pw = np.empty(M, dtype=np.int64)
    pw[0] = 1
    for j in range(1, M):
        pw[j] = pw[j - 1] * w % p
    E = (sign * np.outer(np.arange(K, dtype=np.int64),
                         np.arange(M, dtype=np.int64))) % M
    return pw[E]


def mm_k(A, B, p):
    """Exact (A@B) mod p, 2-dgemm fast path for SMALL inner dim K:
    A left unsplit (< p < 2^31 exact in f64), B split 16-bit.
    Valid iff K*(p-1)*65535 < 2^53  (i.e. K <= 64 for 31-bit p)."""
    K = A.shape[-1]
    assert K * (p - 1) * 65535 < (1 << 53), "mm_k: K too large"
    Af = A.astype(np.float64)
    h1 = np.dot(Af, (B >> 16).astype(np.float64)).astype(np.int64) % p
    h0 = np.dot(Af, (B & 0xFFFF).astype(np.float64)).astype(np.int64) % p
    return (h1 * ((1 << 16) % p) + h0) % p


def apow(A, e, p):
    """Elementwise A**e mod p (binary exp; A*A < 2^62 int64-safe)."""
    R = np.ones_like(A)
    B = A % p
    while e:
        if e & 1:
            R = R * B % p
        B = B * B % p
        e >>= 1
    return R


def spec_table4(labels_counts, M, w, p, pair, g_kernel):
    """prod_k ghat_k(omega)^{c_k} on the (M,)*4 grid — the DFT of the
    collapsed cone factor, built pointwise (convolution theorem), no conv."""
    T = np.ones((M,) * 4, dtype=np.int64)
    for lab, c in labels_counts:
        Gh = dft_all_axes(collapse_kernel(g_kernel(lab), pair), M, w, p)
        T = T * apow(Gh, c, p) % p
    return T


def dft_all_axes(W, M, w, p):
    """Forward DFT (sign +1) along every axis of W -> shape (M,)*ndim.
    Contract-LAST-axis ordering: each stage is a fat (rest x K)@(K x M) GEMM
    with the output omega-axis rotated to the front; after ndim stages the
    axes are back in original order.  K<=64 stages use the 2-dgemm mm_k."""
    T = np.ascontiguousarray(W % p)
    nd = T.ndim
    for _ in range(nd):
        K = T.shape[-1]
        D = dft_mat(K, M, w, p, +1)                    # (K, M)
        A = T.reshape(-1, K)
        out = mm_k(A, D, p) if K * (p - 1) * 65535 < (1 << 53) \
            else mm_mod_f64(A, D, p)
        T = out.reshape(T.shape[:-1] + (M,))
        T = np.ascontiguousarray(np.moveaxis(T, -1, 0))
    return T
