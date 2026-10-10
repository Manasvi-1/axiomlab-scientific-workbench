"""GPU port of the SPECTRAL folded multi-cone engine (core_spec.Z_spec)
for large-memory CUDA data-center cards.

EXACT mod-p int64 throughout; the only float stage is the 16-bit 4-way-split
f64 GEMM (cublas dgemm), the SAME split as the gated CPU fast_core.mm_mod_f64:
entries < p < 2^31 -> hi < 2^15, lo < 2^16; partial sums < K*2^32 <= 2^42
<< 2^53, so every dgemm is exact integer arithmetic and summation order is
irrelevant.  No tf32/f16 anywhere (f64 matmul is untouched by allow_tf32).
Validation bar: BYTE-IDENTITY vs the CPU engine (no error thresholds).

Two deliberate deviations from core_spec.py, both value-preserving:
 1. FULL-X GEMM instead of the SYRK column-triangle.  X = MMf^T C5j MMf is
    exactly symmetric mod p (C5j symmetric because W0[Y,Z,V]=W0[Z,Y,V]), so
    sum_{i<=j} X[i,j]*(WC[i,j] + [i<j]*WC[j,i]) == sum_{i,j} X[i,j]*WC[i,j].
    The dot below uses the right-hand form; the orbit bookkeeping (ne masks,
    uidx/uswx gathers, WC assembly) is copied VERBATIM from core_spec.
 2. WC is assembled in row blocks (never a full (P,P) x8 temporary set);
    each block term is the same expression as core_spec restricted to rows.

CPU reference path for gating: core_spec.Z_spec (import in the same dir).
Checkpoint format identical to core_spec ({'p','w','acc','j5_next'}).
"""
import os, sys, time, json
os.environ.setdefault('PYTORCH_CUDA_ALLOC_CONF', 'expandable_segments:True')
import numpy as np
import torch

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

from b3_5d_smart import g_kernel, I_edge_mod              # noqa: E402
from latent import atom3d                                  # noqa: E402
from core_mc import _counts_by_group                       # noqa: E402
from w_spec import dft_mat, collapse_kernel                # noqa: E402

DEV = 'cuda' if torch.cuda.is_available() else 'cpu'
I64 = torch.int64


def _t(a, dev=None):
    return torch.from_numpy(np.ascontiguousarray(a)).to(dev or DEV)


def mm_mod_t(A, B, p):
    """Exact (A@B) mod p, int64 CUDA tensors, 16-bit 4-way split f64 dgemm.
    Same arithmetic as fast_core.mm_mod_f64 (partial sums < 2^42 << 2^53)."""
    K = A.shape[-1]
    assert K == B.shape[0] and K <= (1 << 16)
    a1 = (A >> 16).double()
    a0 = (A & 0xFFFF).double()
    m, n = A.shape[0], B.shape[1]
    out = torch.empty((m, n), dtype=I64, device=A.device)
    step = max(64, int(1.5e8) // max(1, m))
    c32, c16 = (1 << 32) % p, (1 << 16) % p
    for j in range(0, n, step):
        Bj = B[:, j:j + step]
        b1 = (Bj >> 16).double()
        b0 = (Bj & 0xFFFF).double()
        h11 = (a1 @ b1).long()
        h11 %= p
        h10 = (a1 @ b0 + a0 @ b1).long()
        h10 %= p
        h00 = (a0 @ b0).long()
        h00 %= p
        h11 *= c32
        h10 *= c16
        h11 += h10
        h11 += h00
        h11 %= p
        out[:, j:j + step] = h11
    return out


def dft_all_axes_t(W, M, w, p):
    """torch mirror of w_spec.dft_all_axes: forward DFT along every axis,
    contract-last-axis ordering with the omega axis rotated to the front."""
    T = W.contiguous()
    nd = T.dim()
    for _ in range(nd):
        K = T.shape[-1]
        D = _t(dft_mat(K, M, w, p, +1), T.device)
        out = mm_mod_t(T.reshape(-1, K), D, p)
        T = out.reshape(T.shape[:-1] + (M,))
        T = torch.movedim(T, -1, 0).contiguous()
    return T


def apow_t(A, e, p):
    """Elementwise A**e mod p (binary exp).  CONSUMES A (in-place squaring,
    x.mul_(x) is elementwise-safe; A*A < 2^62).  Memory: A + one result."""
    assert e >= 1
    B = A
    B %= p
    R = None
    while e:
        if e & 1:
            if R is None:
                R = B.clone()
            else:
                R *= B
                R %= p
        e >>= 1
        if e:
            B *= B
            B %= p
    return R


def spec_table4_t(labels_counts, M, w, p, pair, dev):
    """torch mirror of w_spec.spec_table4 (built on GPU; peak = 2 grids
    + the DFT transient, never 5 — an 80 GB card fits two M^4 tables plus
    this)."""
    T = None
    for lab, c in labels_counts:
        K4 = _t(collapse_kernel(g_kernel(lab), pair) % p, dev)
        Gh = dft_all_axes_t(K4, M, w, p)
        Pw = apow_t(Gh, c, p)          # consumes Gh
        del Gh
        if T is None:
            T = Pw
        else:
            T *= Pw
            T %= p
            del Pw
    if T is None:
        T = torch.ones((M,) * 4, dtype=I64, device=dev)
    return T


def V_array_t(c_xxxx, c_xxyy, p, dev):
    """torch mirror of latent.V_array (values <= 8*7*(p-1) < 2^37)."""
    V = torch.ones((1, 1, 1), dtype=I64, device=dev)
    for lab, c in (('xxxx', c_xxxx), ('xxyy', c_xxyy)):
        A = np.asarray(atom3d(lab), dtype=np.int64)
        nz = [(tuple(e), int(A[tuple(e)])) for e in np.argwhere(A != 0)]
        for _ in range(c):
            out = torch.zeros(tuple(d + 1 for d in V.shape), dtype=I64,
                              device=dev)
            for e, c8 in nz:
                sl = tuple(slice(ei, ei + V.shape[i]) for i, ei in enumerate(e))
                out[sl].add_(V, alpha=c8)
            out %= p
            V = out
    return V


def build_W5_t(labels_counts, p, dev):
    """torch mirror of w_spec.build_W5 (per-corner mod like conv_nd)."""
    W = torch.ones((1,) * 5, dtype=I64, device=dev)
    for lab, c in labels_counts:
        K = np.asarray(g_kernel(lab), dtype=np.int64)
        nz = [(tuple(e), int(K[tuple(e)]) % p) for e in np.argwhere(K % p != 0)]
        for _ in range(c):
            out = torch.zeros(tuple(d + 1 for d in W.shape), dtype=I64,
                              device=dev)
            for e, cc in nz:
                sl = tuple(slice(ei, ei + W.shape[i]) for i, ei in enumerate(e))
                out[sl] = (out[sl] + cc * W) % p
            W = out
    return W


def Z_spec_gpu(u, p, w, corrupt=None, timers=None, log_every=0,
               ck=None, ck_every=10, dev=DEV, row_blk=2048):
    """GPU Z_spec: same math, same checkpoint format as core_spec.Z_spec."""
    g = _counts_by_group(u)
    n0 = sum(c for _, c in g['B0'])
    nenv = sum(c for G in ('B1', 'B2', 'B3') for _, c in g[G])
    N, Le, L0 = n0 + nenv, nenv + 1, n0 + 1
    M = max(Le, 2)
    assert (p - 1) % M == 0 and pow(w, M, p) == 1 \
        and (M == 1 or pow(w, M // 2, p) != 1), "w must be a primitive root"
    sync = (lambda: torch.cuda.synchronize()) if dev == 'cuda' else (lambda: 0)
    I = np.array(I_edge_mod(N, p), dtype=np.int64)
    t0 = time.time()
    W0 = V_array_t(dict(g['B0']).get('xxxx', 0), dict(g['B0']).get('xxyy', 0),
                   p, dev) if n0 else torch.ones((1, 1, 1), dtype=I64, device=dev)
    W3 = build_W5_t(g['B3'], p, dev) if g['B3'] \
        else torch.ones((1,) * 5, dtype=I64, device=dev)
    if corrupt is not None:
        idx, delta = corrupt
        W3[idx] = (int(W3[idx]) + delta) % p
    sync(); t1 = time.time()
    T1 = spec_table4_t(g['B1'], M, w, p, (0, 1), dev)   # [m, w3, w4, w5]
    T2 = spec_table4_t(g['B2'], M, w, p, (2, 3), dev)   # [w1, w2, mr, w5]
    D5 = _t(dft_mat(W3.shape[4], M, w, p, +1), dev)
    W3t = mm_mod_t(W3.reshape(-1, W3.shape[4]), D5, p) \
        .reshape(W3.shape[:4] + (M,))                   # [c1..c4, w5]
    del W3
    Tw = np.empty((L0, Le), dtype=np.int64)              # Toeplitz I-window
    for k in range(L0):
        Tw[k] = I[k:k + Le]
    F = mm_mod_t(_t(Tw, dev), _t(dft_mat(Le, M, w, p, -1), dev), p)  # (L0, M)
    C5 = mm_mod_t(W0.reshape(L0 * L0, L0), F, p).reshape(L0, L0, M)
    del W0
    an, bn = np.triu_indices(M)
    a = _t(an.astype(np.int64), dev)
    b = _t(bn.astype(np.int64), dev)
    P = a.shape[0]
    MMf = (F[:, a] * F[:, b]) % p                        # (L0, P)
    MMf1 = (MMf >> 16).double()                          # split once per prime
    MMf0 = (MMf & 0xFFFF).double()
    ne = (a != b)
    m_ab = (a + b) % M
    uidx, uswx = a * M + b, b * M + a          # flat (w1,w2) / swapped
    nec = ne[None, :]
    c32, c16 = (1 << 32) % p, (1 << 16) % p
    sync(); t2 = time.time()
    acc, j5_start = 0, 0
    if ck is not None and os.path.exists(ck):
        d = json.load(open(ck))
        assert d['p'] == p and d['w'] == w, "checkpoint prime mismatch"
        acc, j5_start = d['acc'], d['j5_next']
        print(f"  [ck] resuming at slab {j5_start} acc={acc}", flush=True)
    tg = tt = tw_ = td = 0.0
    bed = list(range(0, P, row_blk)) + [P]
    for j5 in range(j5_start, M):
        s = time.time()
        C5j = C5[:, :, j5].contiguous()
        Ds = mm_mod_t(C5j.T.contiguous(), MMf, p)        # (L0, P)
        DsT = Ds.T.contiguous()                          # (P, L0)
        # FULL X (both triangles; exactly symmetric — see header note 1)
        A1 = (DsT >> 16).double()
        A0 = (DsT & 0xFFFF).double()
        X = torch.empty((P, P), dtype=I64, device=dev)
        step = max(64, int(1.5e8) // P)
        for j in range(0, P, step):
            h11 = (A1 @ MMf1[:, j:j + step]).long()
            h11 %= p
            h10 = (A1 @ MMf0[:, j:j + step] + A0 @ MMf1[:, j:j + step]).long()
            h10 %= p
            h00 = (A0 @ MMf0[:, j:j + step]).long()
            h00 %= p
            h11 *= c32
            h10 *= c16
            h11 += h10
            h11 += h00
            h11 %= p
            X[:, j:j + step] = h11
        del A1, A0, h11, h10, h00, Ds, DsT
        sync(); tg += time.time() - s; s = time.time()
        T3s = dft_all_axes_t(W3t[..., j5].contiguous(), M, w, p)
        T1m = T1[:, :, :, j5].contiguous().view(M, M * M)
        T2m = T2[:, :, :, j5].contiguous().view(M * M, M)
        T3m = T3s.view(M * M, M * M)
        sync(); tt += time.time() - s; s = time.time()
        slab_acc = torch.zeros((), dtype=I64, device=dev)
        for i0, i1 in zip(bed[:-1], bed[1:]):
            ui, us, mb = uidx[i0:i1], uswx[i0:i1], m_ab[i0:i1]
            ner = ne[i0:i1][:, None]
            T1i = T1m[mb[:, None], uidx[None, :]]
            T1w = T1m[mb[:, None], uswx[None, :]]
            T2i = T2m[ui[:, None], m_ab[None, :]]
            T2w = T2m[us[:, None], m_ab[None, :]]
            WC = T1i * T2i % p * T3m[ui[:, None], uidx[None, :]] % p
            WC += torch.where(ner, T1i * T2w % p
                              * T3m[us[:, None], uidx[None, :]] % p, 0)
            WC %= p
            WC += torch.where(nec, T1w * T2i % p
                              * T3m[ui[:, None], uswx[None, :]] % p, 0)
            WC %= p
            WC += torch.where(ner & nec, T1w * T2w % p
                              * T3m[us[:, None], uswx[None, :]] % p, 0)
            WC %= p
            del T1i, T1w, T2i, T2w
            WC *= X[i0:i1]
            WC %= p
            slab_acc = (slab_acc + WC.sum()) % p
            del WC
        acc = (acc + int(slab_acc.item())) % p
        del T3s, T3m, X
        sync(); td += time.time() - s
        if ck is not None and (j5 + 1) % ck_every == 0:
            json.dump({'p': p, 'w': w, 'acc': acc, 'j5_next': j5 + 1},
                      open(ck + '.tmp', 'w'))
            os.replace(ck + '.tmp', ck)
        if log_every and (j5 + 1) % log_every == 0:
            print(f"  slab {j5+1}/{M}: gemm={tg:.0f}s t3={tt:.0f}s "
                  f"wc+dot={td:.0f}s", flush=True)
    if timers is not None:
        timers.update(build=t1 - t0, tables=t2 - t1, gemm=tg, t3=tt,
                      wc=tw_, dot=td, N=N, Le=Le, M=M, P=P, L0=L0)
    invM = pow(M % p, p - 2, p)
    inv4 = pow(4, p - 2, p)
    return acc * pow(invM, 5, p) % p * pow(inv4, N, p) % p


if __name__ == '__main__':
    # smoke selftest: GPU path vs the CPU reference engine (byte-identity)
    # on a small synthetic shape, two primes
    from core_spec import Z_spec
    from parseval_engine import find_parseval_primes
    u = dict(xxxx=9, xxyy=2, xxxy=3, xyxx=2, xyyz=1, xyzw=1)
    M = max(sum(v for k, v in u.items() if k not in ('xxxx', 'xxyy')) + 1, 2)
    ok = True
    for pp, w in find_parseval_primes(M, 2):
        zc = int(Z_spec(u, pp, w))
        zg = int(Z_spec_gpu(u, pp, w))
        good = (zc == zg)
        ok &= good
        print(f"[smoke] N={sum(u.values())} p={pp} cpu={zc} gpu={zg} "
              f"{'OK' if good else 'FAIL'}", flush=True)
    print('SELFTEST', 'PASS' if ok else 'FAIL', f'(dev={DEV})')
    sys.exit(0 if ok else 1)
