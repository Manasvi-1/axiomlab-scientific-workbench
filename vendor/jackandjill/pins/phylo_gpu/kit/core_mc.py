"""Construction B (multi-cone): pull the fully-collapsing base B0={xxxx,xxyy}
out via shifted per-edge integral transforms; the remaining THREE cones
B1,B2,B3 form a coupled core  Wenv = W1 * W2 * W3  (5-D convolution over the
match-count lattice).  Exact identity:

  Z = 4^{-N} sum_{sigma in [0,nenv]^5} Wenv(sigma) * G(sigma),
  G(sigma) = sum_{Y,Z,V} W0[Y,Z,V] I[Y+s1] I[Y+s2] I[Z+s3] I[Z+s4] I[V+s5],

with W0 the collapsed 3-D base array (Y=m1=m2, Z=m3=m4, V=m5), nenv=n1+n2+n3,
I = I_edge_mod(N,p) the modified per-edge integral vector (length N+1).

Group map (which cherry collapses): see GROUPS below.  The core Wenv is the
BINDING intermediate: side (nenv+1), 5-D -> (nenv+1)^5.
"""
import os, sys
os.environ.setdefault('OPENBLAS_NUM_THREADS', '4')
import numpy as np

# the kit directory (inserted below) ships every module imported here; no
# sibling tree and no environment override is consulted (the pin layer's
# finder governs the kit)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from b3_5d_smart import g_kernel, I_edge_mod, conv5   # noqa: E402
from latent import V_array                            # noqa: E402

GROUPS = {
    'B0': ['xxxx', 'xxyy'],                 # both cherries collapse -> 3-D base
    'B1': ['xxxy', 'xxyx', 'xxyz'],         # s1=s2 only (collapse Y=m1=m2)
    'B2': ['xyxx', 'xyyy'],                 # s3=s4 only (collapse Z=m3=m4)
    'B3': ['xyyx', 'xyxy', 'xyxz', 'xyyz'], # neither -> full 5-D (breaks all)
}


def build_W(labels_counts, p):
    """Full 5-D match-count array of prod over given (label,count) via conv5."""
    W = np.ones((1,) * 5, dtype=np.int64)
    for lab, c in labels_counts:
        K = g_kernel(lab)
        for _ in range(c):
            W = conv5(W, K, p)
    return W


def mm_mod(A, B, p):
    """(A@B) mod p, 16-bit split, int64-safe for inner dim <= 2^16."""
    hi = np.dot(A >> 16, B) % p
    lo = np.dot(A & 0xFFFF, B) % p
    return ((hi << 16) + lo) % p


def _counts_by_group(u):
    g = {G: [(lab, u.get(lab, 0)) for lab in labs if u.get(lab, 0) > 0]
         for G, labs in GROUPS.items()}
    return g


def Z_mc(u, p, timers=None, stream=False):
    import time
    g = _counts_by_group(u)
    n0 = sum(c for _, c in g['B0'])
    nenv = sum(c for G in ('B1', 'B2', 'B3') for _, c in g[G])
    N = n0 + nenv
    inv4 = pow(4, p - 2, p)
    I = np.array(I_edge_mod(N, p), dtype=np.int64)          # length N+1
    t0 = time.time()
    # collapsed 3-D base W0[Y,Z,V]; V_array handles xxxx,xxyy exactly
    c_xxxx = dict(g['B0']).get('xxxx', 0); c_xxyy = dict(g['B0']).get('xxyy', 0)
    W0 = V_array(c_xxxx, c_xxyy, p) if n0 else np.ones((1, 1, 1), np.int64)
    L0 = n0 + 1
    t1 = time.time()
    # coupled core Wenv = W1 * W2 * W3   (full 5-D)  -- BINDING INTERMEDIATE
    Wenv = build_W(g['B1'] + g['B2'] + g['B3'], p)          # side (nenv+1)^5
    Le = Wenv.shape[0]
    t2 = time.time()
    # shifted-integral Toeplitz  M[k,s] = I[k+s]   (L0 x Le)
    M = np.empty((L0, Le), dtype=np.int64)
    for k in range(L0):
        M[k] = I[k:k + Le]
    # G-transform of W0:  V -> s5,  Y -> (s1,s2),  Z -> (s3,s4)
    C5 = mm_mod(W0.reshape(L0 * L0, L0), M, p).reshape(L0, L0, Le)   # [Y,Z,s5]
    MM = (M[:, :, None] * M[:, None, :] % p).reshape(L0, Le * Le)    # [Y,(s1 s2)]
    # D[Z,s5,s1,s2] = sum_Y C5[Y,Z,s5] MM[Y,s1s2]
    D = mm_mod(np.ascontiguousarray(C5.transpose(1, 2, 0).reshape(L0 * Le, L0)),
               MM, p).reshape(L0, Le, Le, Le)                        # [Z,s5,s1,s2]
    t3 = time.time()
    # G[s3,s4,(Z-contracted)] : contract Z with MM -> (s3,s4); combine with D
    # Z = 4^{-N} sum_s Wenv[s1..s5] G[s1..s5];  build G streamed over s5 if asked.
    acc = 0
    Dt = np.ascontiguousarray(D.transpose(1, 2, 3, 0))              # [s5,s1,s2,Z]
    for j5 in range(Le):
        # G_j5[s1,s2,s3,s4] = sum_Z Dt[j5,s1,s2,Z] I[Z+s3] I[Z+s4]
        Gz = mm_mod(Dt[j5].reshape(Le * Le, L0), MM, p)            # [(s1 s2),(s3 s4)]
        Gj = Gz.reshape(Le, Le, Le, Le)                            # [s1,s2,s3,s4]
        acc = (acc + int((Wenv[:, :, :, :, j5] * Gj % p).sum() % p)) % p
    t4 = time.time()
    if timers is not None:
        timers.update(I=t1 - t0, W0=t1 - t0, Wenv=t2 - t1, Gtr=t3 - t2,
                      dot=t4 - t3, nenv=nenv, N=N, Le=Le)
    return acc * pow(inv4, N, p) % p


if __name__ == '__main__':
    p = 2_147_483_629
    u = {'xxxx': 6, 'xxyy': 2, 'xxxy': 2, 'xxyx': 1, 'xxyz': 1,
         'xyxx': 2, 'xyyy': 1, 'xyyx': 1, 'xyxy': 1, 'xyxz': 1, 'xyyz': 1}
    print('N =', sum(u.values()), 'Z_mc =', Z_mc(u, p))
