"""
B3 5D smart: full 4-taxon recurrence order via latent-state generating function.

Key identity (Felsenstein expansion over internal-node states a,b ∈ {0,1,2,3}^N):

  Z(u) = (1/4)^N Σ_{m∈[0,N]^5} W_u(m) · ∏_{e=1}^5 I_N(m_e)

where I_N(m) = ∫_0^1 P_same(x)^m P_diff(x)^{N-m} dx
             = 4^{-N} ∫_0^1 (1+3x)^m (1-x)^{N-m} dx
and W_u(m) = #{(a⃗,b⃗) : match-counts = m} = [∏_e y_e^{m_e}] ∏_k g_k(y)^{u_k},
with per-site generating polynomial
  g_k(y) = Σ_{a,b=0}^3 y1^[a=s1] y2^[a=s2] y3^[b=s3] y4^[b=s4] y5^[a=b]
(s1..s4 = the representative for class k).

For varying u_xxxx with all others zero, g_xxxx depends only on (y1y2, y3y4, y5)
→ W is supported on {m1=m2, m3=m4} → effective 3D convolution.
This lets us reach n ≳ 300 cheaply and find the full 5D recurrence order.
"""
import os, sys, time, itertools
import numpy as np
# module resolution: the kit directory itself ships every module imported
# below; no environment override is consulted.
_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)
from jc4_patterns import PATTERNS
from b3_recurrence import modinv, PRIMES
from nullspace_fast import find_recurrence_fast

REP = {lab: rep for (lab, _, rep, _, _) in PATTERNS}


def g_kernel(lab):
    """Per-site 5D generating poly g_k as a 2^5 int array."""
    s = REP[lab]
    K = np.zeros((2,)*5, dtype=np.int64)
    for a in range(4):
        for b in range(4):
            e = (int(a==s[0]), int(a==s[1]), int(b==s[2]), int(b==s[3]), int(a==b))
            K[e] += 1
    return K


_INV_CACHE = {}
def _inv_table(K, p):
    key = (K, p)
    if key not in _INV_CACHE:
        _INV_CACHE[key] = np.array([0]+[pow(j, p-2, p) for j in range(1, K+1)],
                                   dtype=np.int64)
    return _INV_CACHE[key]


def I_edge_mod(N, p):
    """I_N(m) mod p for m=0..N, vectorized.
    I_N(m) = 4^{-N} ∫_0^1 (1+3x)^m (1-x)^{N-m} dx
           = 4^{-N} Σ_{j=0}^{m} C(m,j) 4^{m-j} (-3)^j / (N-m+j+1).
    Compute via 2-term recurrence in m using IBP:
      let J(m)=∫(1+3x)^m(1-x)^{N-m}dx on [0,1]. IBP w.r.t. x:
      d/dx[(1+3x)^m(1-x)^{N-m+1}] = 3m(1+3x)^{m-1}(1-x)^{N-m+1}
                                    -(N-m+1)(1+3x)^m(1-x)^{N-m}
      Integrate 0→1: 0 - 1 = 3m·K - (N-m+1)·J(m)  where
        K = ∫(1+3x)^{m-1}(1-x)^{N-m+1} = ∫(1+3x)^{m-1}(1-x)^{N-(m-1)} = J(m-1)
      ⇒ J(m) = (3m·J(m-1) + 1) / (N-m+1),  J(0)=∫(1-x)^N=1/(N+1).
    Then I_N(m)=4^{-N}·J(m). O(N) per N."""
    inv = _inv_table(N + 2, p)
    inv4N = pow(modinv(4, p), N, p)
    J = np.zeros(N + 1, dtype=np.int64)
    J[0] = inv[N + 1]
    for m in range(1, N + 1):
        J[m] = ((3 * m % p) * J[m - 1] + 1) % p * inv[N - m + 1] % p
    return (J * inv4N % p)


def Zseq_5d_xxxx(nmax, p, log=False):
    """Z(n) = ∫_{[0,1]^5} p_xxxx^n dx for n=0..nmax, mod p, via 3D-effective conv."""
    # g_xxxx in (Y=y1y2, Z=y3y4, y5):  Y Z y5 + 3Y + 3Z + 3 y5 + 6
    K = np.zeros((2, 2, 2), dtype=np.int64)
    K[1, 1, 1] = 1; K[1, 0, 0] = 3; K[0, 1, 0] = 3; K[0, 0, 1] = 3; K[0, 0, 0] = 6
    Q = np.ones((1, 1, 1), dtype=np.int64)
    Zs = []
    inv4 = modinv(4, p)
    t0 = time.time()
    for n in range(nmax + 1):
        N = n
        # W(m1,m1,m3,m3,m5) = Q[m1,m3,m5]
        Ie = I_edge_mod(N, p)  # length N+1
        Ie = np.array(Ie, dtype=np.int64)
        # Z = (1/4)^N Σ Q[m1,m3,m5] Ie[m1]^2 Ie[m3]^2 Ie[m5]
        Ie2 = (Ie * Ie) % p
        s = (Q * Ie2[:N+1].reshape(-1,1,1)) % p
        s = (s * Ie2[:N+1].reshape(1,-1,1)) % p
        s = (s * Ie[:N+1].reshape(1,1,-1)) % p
        Zn = int(s.sum() % p) * pow(inv4, N, p) % p
        Zs.append(Zn)
        if log and n % 50 == 0:
            print(f"  n={n} t={time.time()-t0:.1f}s", flush=True)
        if n < nmax:
            # convolve Q with K (3D, 2^3 kernel)
            ns = tuple(d + 1 for d in Q.shape)
            out = np.zeros(ns, dtype=np.int64)
            for e in itertools.product((0, 1), repeat=3):
                c = int(K[e]) % p
                if c == 0: continue
                sl = tuple(slice(ei, ei + Q.shape[i]) for i, ei in enumerate(e))
                out[sl] = (out[sl] + c * Q) % p
            Q = out
    return Zs


# Generic (any pattern varying, others fixed) — full 5D W-conv
def Zseq_5d_generic(varying, fixed, nmax, p, log=False):
    Kv = g_kernel(varying)
    R = np.ones((1,)*5, dtype=np.int64); nfix = 0
    for lab, e in fixed.items():
        Kf = g_kernel(lab)
        for _ in range(e):
            R = conv5(R, Kf, p); nfix += 1
    Q = R.copy(); inv4 = modinv(4, p); Zs = []
    t0 = time.time()
    for n in range(nmax + 1):
        N = n + nfix
        Ie = np.array(I_edge_mod(N, p), dtype=np.int64)
        s = Q.copy()
        for d in range(5):
            sh = [1]*5; sh[d] = N + 1
            s = (s * Ie.reshape(sh)) % p
        Zn = int(s.sum() % p) * pow(inv4, N, p) % p
        Zs.append(Zn)
        if log and n % 20 == 0:
            print(f"  n={n} N={N} shape={Q.shape} t={time.time()-t0:.1f}s", flush=True)
        if n < nmax:
            Q = conv5(Q, Kv, p)
    return Zs


def conv5(Q, K, p):
    ns = tuple(d + 1 for d in Q.shape)
    out = np.zeros(ns, dtype=np.int64)
    for e in itertools.product((0, 1), repeat=5):
        c = int(K[e]) % p
        if c == 0: continue
        sl = tuple(slice(ei, ei + Q.shape[i]) for i, ei in enumerate(e))
        out[sl] = (out[sl] + c * Q) % p
    return out


if __name__ == "__main__":
    # Cross-check vs direct 5D conv (b3_recurrence.Z_sequence_mod) at small n
    from b3_recurrence import Z_sequence_mod
    p = PRIMES[0]
    Zref = Z_sequence_mod('xxxx', {}, 8, p)
    Zsm = Zseq_5d_xxxx(8, p)
    print("cross-check xxxx (smart vs direct 5D conv):")
    for n in range(9):
        ok = "OK" if Zref[n] == Zsm[n] else "FAIL"
        print(f"  n={n}: direct={Zref[n]} smart={Zsm[n]} {ok}")
        assert Zref[n] == Zsm[n]
    # Also generic path
    Zg = Zseq_5d_generic('xxxx', {}, 8, p)
    assert Zg == Zref, "generic mismatch"
    print("[OK] both smart paths match direct 5D conv\n")

    # Now push to high nmax via 3D-effective and find recurrence
    import sys as _sys
    _nmax = int(_sys.argv[1]) if len(_sys.argv) > 1 else 300
    for nmax in (_nmax,):
        print(f"=== 5D full p_xxxx: nmax={nmax} ===", flush=True)
        res = {}
        for ip, prime in enumerate(PRIMES):
            t0 = time.time()
            Zs = Zseq_5d_xxxx(nmax, prime, log=(ip==0))
            t1 = time.time()
            rec = find_recurrence_fast(Zs, prime, rmax=50, dmax=30)
            t2 = time.time()
            if rec:
                r, d, _ = rec
                print(f"  [p={prime}] r={r} d={d} (Zseq {t1-t0:.1f}s rec {t2-t1:.1f}s)",
                      flush=True)
                res[prime] = (r, d)
            else:
                print(f"  [p={prime}] no rec (Zseq {t1-t0:.1f}s rec {t2-t1:.1f}s)",
                      flush=True)
                res[prime] = None
        if len(set(res.values())) == 1 and list(res.values())[0]:
            r, d = list(res.values())[0]
            v = "GO" if r <= 4 else "CONDITIONAL" if r <= 8 else "NO-GO(closed-form)"
            print(f"  >>> 5D FULL p_xxxx STABLE: order={r}, deg={d} -> {v}")
