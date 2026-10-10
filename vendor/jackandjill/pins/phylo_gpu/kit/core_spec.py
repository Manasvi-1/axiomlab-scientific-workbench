"""SPECTRAL folded multi-cone engine: sigma-lattice Parseval at M=Le.
Never materializes Wenv.  Exact mod p for primes with M | p-1 (w = primitive
M-th root):
  sum_sigma Wenv(s)G(s) = M^-5 sum_w W1^(w)W2^(w)W3^(w) * Ghat(-w),
W1^ = T1[(w1+w2)%M, w3,w4,w5] (B1 cherry-diagonal), W2^ = T2[w1,w2,(w3+w4)%M,w5],
W3^ streamed per w5-slab; Ghat(-w) via the SAME folded (PxL0)@(L0xP) GEMM with
the DFT-window table F[k,w] = sum_s I[k+s] w^{-sw} in place of the Toeplitz M.
Order-8 dihedral fold carries over verbatim (Ghat H-invariant in omega).
"""
import os, sys, time
os.environ.setdefault('OPENBLAS_NUM_THREADS', '8')
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
# the kit directory (HERE) ships every module imported below; no sibling
# tree and no environment override is consulted (the pin layer's finder
# governs the kit)
if HERE not in sys.path:
    sys.path.insert(0, HERE)
from b3_5d_smart import g_kernel, I_edge_mod                 # noqa: E402
from latent import V_array                                    # noqa: E402
from core_mc import _counts_by_group                          # noqa: E402
from fast_core import mm_mod_f64                               # noqa: E402
from w_spec import (build_W5, dft_mat, dft_all_axes,           # noqa: E402
                    spec_table4)


def Z_spec(u, p, w, mm=mm_mod_f64, corrupt=None, timers=None, log_every=0,
           ck=None, ck_every=10):
    """ck: checkpoint json path — resumes acc at the saved slab (tables are
    deterministically rebuilt); atomic write every ck_every slabs."""
    g = _counts_by_group(u)
    n0 = sum(c for _, c in g['B0'])
    nenv = sum(c for G in ('B1', 'B2', 'B3') for _, c in g[G])
    N, Le, L0 = n0 + nenv, nenv + 1, n0 + 1
    M = max(Le, 2)
    assert (p - 1) % M == 0 and pow(w, M, p) == 1 and pow(w, M // 2, p) != 1 \
        if M > 1 else True, "w must be a primitive M-th root mod p"
    I = np.array(I_edge_mod(N, p), dtype=np.int64)
    t0 = time.time()
    c4 = dict(g['B0'])
    W0 = V_array(c4.get('xxxx', 0), c4.get('xxyy', 0), p) if n0 \
        else np.ones((1, 1, 1), np.int64)
    W3 = build_W5(g['B3'], p, g_kernel) if g['B3'] \
        else np.ones((1,) * 5, np.int64)
    if corrupt is not None:
        idx, delta = corrupt
        W3[idx] = (int(W3[idx]) + delta) % p
    t1 = time.time()
    T1 = spec_table4(g['B1'], M, w, p, (0, 1), g_kernel)  # [m, w3, w4, w5]
    T2 = spec_table4(g['B2'], M, w, p, (2, 3), g_kernel)  # [w1, w2, mr, w5]
    D5 = dft_mat(W3.shape[4], M, w, p, +1)
    W3t = mm(np.ascontiguousarray(W3.reshape(-1, W3.shape[4])), D5, p) \
        .reshape(W3.shape[:4] + (M,))                    # [c1..c4, w5]
    Tw = np.empty((L0, Le), dtype=np.int64)              # Toeplitz I-window
    for k in range(L0):
        Tw[k] = I[k:k + Le]
    F = mm(Tw, dft_mat(Le, M, w, p, -1), p)              # [k, omega]  (L0 x M)
    C5 = mm(W0.reshape(L0 * L0, L0), F, p).reshape(L0, L0, M)
    a, b = np.triu_indices(M)
    a = a.astype(np.int64); b = b.astype(np.int64)
    P = a.size
    MMf = (F[:, a] * F[:, b]) % p                        # (L0, P)
    ne = (a != b)
    m_ab = (a + b) % M
    tu = np.triu_indices(P)
    offd = tu[0] != tu[1]
    nbX = 8 if P > 4096 else 1                 # SYRK-triangle column blocks
    bed = [round(i * P / nbX) for i in range(nbX + 1)]
    t2 = time.time()
    acc, j5_start = 0, 0
    if ck is not None and os.path.exists(ck):
        import json
        d = json.load(open(ck))
        assert d['p'] == p and d['w'] == w, "checkpoint prime mismatch"
        acc, j5_start = d['acc'], d['j5_next']
        print(f"  [ck] resuming at slab {j5_start} acc={acc}", flush=True)
    tg = tt = tw_ = td = 0.0
    uidx, uswx = a * M + b, b * M + a           # flat (w1,w2) / swapped
    ner, nec = ne[:, None], ne[None, :]
    for j5 in range(j5_start, M):
        s = time.time()
        C5j = np.ascontiguousarray(C5[:, :, j5])
        Ds = mm(np.ascontiguousarray(C5j.T), MMf, p)
        DsT = np.ascontiguousarray(Ds.T)
        X = np.empty((P, P), dtype=np.int64)             # upper triangle only
        for jb in range(nbX):
            j0, j1 = bed[jb], bed[jb + 1]
            X[:j1, j0:j1] = mm(DsT[:j1], MMf[:, j0:j1], p)
        tg += time.time() - s; s = time.time()
        T3s = dft_all_axes(np.ascontiguousarray(W3t[..., j5]), M, w, p)
        T1s = np.ascontiguousarray(T1[:, :, :, j5])
        T2s = np.ascontiguousarray(T2[:, :, :, j5])
        tt += time.time() - s; s = time.time()
        T1m = T1s.reshape(M, M * M)              # [m, (w3 w4)]
        T2m = T2s.reshape(M * M, M)              # [(w1 w2), mr]
        T3m = T3s.reshape(M * M, M * M)
        T1i, T1w = T1m[:, uidx][m_ab], T1m[:, uswx][m_ab]     # (P,P)
        T2i, T2w = T2m[uidx][:, m_ab], T2m[uswx][:, m_ab]     # (P,P)
        R0, R1 = T3m[uidx], T3m[uswx]                          # (P, M^2)
        WC = T1i * T2i % p * R0[:, uidx] % p
        WC += np.where(ner, T1i * T2w % p * R1[:, uidx] % p, 0)
        WC %= p
        WC += np.where(nec, T1w * T2i % p * R0[:, uswx] % p, 0)
        WC %= p
        WC += np.where(ner & nec, T1w * T2w % p * R1[:, uswx] % p, 0)
        WC %= p
        del T1i, T1w, T2i, T2w, R0, R1
        tw_ += time.time() - s; s = time.time()
        wc = (WC[tu] + np.where(offd, WC[tu[1], tu[0]], 0)) % p
        acc = (acc + int((X[tu] * wc % p).sum() % p)) % p
        td += time.time() - s
        if ck is not None and (j5 + 1) % ck_every == 0:
            import json
            json.dump({'p': p, 'w': w, 'acc': acc, 'j5_next': j5 + 1},
                      open(ck + '.tmp', 'w'))
            os.replace(ck + '.tmp', ck)
        if log_every and (j5 + 1) % log_every == 0:
            print(f"  slab {j5+1}/{M}: gemm={tg:.0f}s t3={tt:.0f}s "
                  f"wc={tw_:.0f}s dot={td:.0f}s", flush=True)
    if timers is not None:
        timers.update(build=t1 - t0, tables=t2 - t1, gemm=tg, t3=tt,
                      wc=tw_, dot=td, N=N, Le=Le, M=M, P=P, L0=L0)
    invM = pow(M % p, p - 2, p)
    inv4 = pow(4, p - 2, p)
    return acc * pow(invM, 5, p) % p * pow(inv4, N, p) % p


if __name__ == '__main__':
    from parseval_engine import find_parseval_primes
    from core_mc import Z_mc
    u = {'xxxx': 6, 'xxyy': 2, 'xxxy': 2, 'xxyx': 1, 'xxyz': 1,
         'xyxx': 2, 'xyyy': 1, 'xyyx': 1, 'xyxy': 1, 'xyxz': 1, 'xyyz': 1}
    M = sum(v for k, v in u.items() if k not in ('xxxx', 'xxyy')) + 1
    for p, w in find_parseval_primes(max(M, 2), 2):
        zs, zm = Z_spec(u, p, w), Z_mc(u, p)
        print(f"p={p} Z_spec={zs} Z_mc={zm} {'OK' if zs == zm else 'FAIL'}")
