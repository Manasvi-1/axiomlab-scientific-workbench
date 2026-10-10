"""P0 — dense moment oracle: M~(β;u) = ∫ x^β ∏_k (256 p_k)^{u_k} dx  mod p,
for ALL β in a box window 0<=β_e<=bmax, at small N=Σu (<=~28).

Method: dense 5-D coefficient array Q of ∏(256p_k)^{u_k} (b3_recurrence
conv5d_mod), then the FULL window in one separable Tucker contraction:
  M~(β) = Σ_i Q[i] ∏_e inv(i_e+β_e+1),
contract axis-by-axis against the shifted inverse table (cost ~(N+1)^5·(bmax+1)).

Z(u) mod p = M~(0;u) * inv(256)^N.  Selftest: banked N=20 dataset vs
b4_bayes_factors.json exact fraction, all 3 topologies, 2 primes.
"""
import os, sys, json
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
import numpy as np

# module resolution: the kit directory itself ships every module imported
# below; no environment override is consulted for CODE.  The b4 reference
# bank the __main__ selftest reads is DATA named by $PHYLOEXACT_GKZ_DIR
# (the selftest refuses by name without it; nothing is imported from there).
_HERE = os.path.dirname(os.path.abspath(__file__))
GKZ = os.environ.get('PHYLOEXACT_GKZ_DIR')
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)
from b3_recurrence import KERNEL, conv5d_mod, modinv

PRIMES = [2_147_483_629, 2_147_483_587]


def dense_Q(u, p):
    """Dense coeff array of ∏ (256 p_k)^{u_k} mod p."""
    Q = np.ones((1,) * 5, dtype=np.int64)
    for lab, e in u.items():
        K = KERNEL[lab]
        for _ in range(e):
            Q = conv5d_mod(Q, K, p)
    return Q


def _mod_tensordot0(T, W, p):
    """tensordot(T, W, axes=([0],[0])) mod p, int64-overflow-safe:
    split T into hi/lo 16-bit halves so each partial sum stays < 2^63."""
    T = T % p
    Thi, Tlo = T >> 16, T & 0xFFFF
    # sums over axis length n: products < 2^15*2^31 = 2^46 (hi), 2^16*2^31=2^47 (lo);
    # safe for n up to ~2^15 terms.
    hi = np.tensordot(Thi, W, axes=([0], [0])) % p
    lo = np.tensordot(Tlo, W, axes=([0], [0])) % p
    return ((hi << 16) + lo) % p


def window_moments(Q, bmax, p):
    """All M~(β) for β in [0,bmax]^5 from dense Q: returns (bmax+1,)*5 array.
    M~(β) = Σ_i Q[i] ∏_e 1/(i_e+β_e+1)."""
    n = Q.shape[0]
    inv = np.array([0] + [pow(j, p - 2, p) for j in range(1, n + bmax + 1)],
                   dtype=np.int64)
    # weight matrix W[i, b] = inv[i+b+1] (n x bmax+1)
    idx = np.arange(n)[:, None] + np.arange(bmax + 1)[None, :] + 1
    W = inv[idx]                                  # (n, bmax+1)
    T = Q
    for ax in range(5):
        # contract current axis 0 against W -> result axis goes LAST
        T = _mod_tensordot0(T, W, p)
    return T                                      # (bmax+1,)*5, β-indexed


def moment_window(u, bmax, p):
    return window_moments(dense_Q(u, p), bmax, p)


def Z_mod(u, p):
    N = sum(u.values())
    M0 = int(moment_window(u, 0, p).ravel()[0])
    return M0 * pow(modinv(256, p), N, p) % p


if __name__ == '__main__':
    from fractions import Fraction
    if not GKZ:
        sys.exit("P0 selftest needs the phylo-gkz reference bank "
                 "(b4_bayes_factors.json + realdata/quad_eval.py); set "
                 "PHYLOEXACT_GKZ_DIR to that tree.")
    from quad_eval import permute_counts
    ref = json.load(open(f'{GKZ}/b4_bayes_factors.json'))
    u20 = {'xxxx': 10, 'xxyy': 4, 'xyxy': 2, 'xyyx': 2, 'xxxy': 1, 'xyzw': 1}
    ORDERS = {'12|34': (0, 1, 2, 3), '13|24': (0, 2, 1, 3),
              '14|23': (0, 3, 2, 1)}
    ok = True
    for p in PRIMES:
        for T, od in ORDERS.items():
            u = {k: v for k, v in permute_counts(u20, od).items() if v > 0}
            zm = Z_mod(u, p)
            fr = Fraction(int(ref[T]['num']), int(ref[T]['den']))
            zr = fr.numerator % p * pow(fr.denominator % p, p - 2, p) % p
            match = (zm == zr)
            ok &= match
            print(f"p={p} {T}: dense-oracle == banked b4 exact: {match}")
    # window consistency: M~(0) from bmax=3 window equals bmax=0 value
    p = PRIMES[0]
    u = {k: v for k, v in u20.items()}
    w3 = moment_window(u, 3, p)
    w0 = moment_window(u, 0, p)
    same = int(w3[0, 0, 0, 0, 0]) == int(w0.ravel()[0])
    print(f"window β=0 consistency: {same}")
    ok &= same
    print("P0 SELFTEST", "PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)
