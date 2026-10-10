"""Parseval (DFT-dual) evaluator for the 4-taxon JC partition function.

Z(T;u,alpha=1) = 4096^{-N} * S,
S = sum_{m in [0,N]^5} W_u(m) * prod_e J_N(m_e),
J_N(m) = int_0^1 (1+3x)^m (1-x)^{N-m} dx,
W_u = coeff array of prod_k g_k(y)^{u_k}, g_k the {0,1}^5 count atoms.

(Equivalent to b4's 256^{-N} * int (256 p)^N since sum_{a,b} prod(1+/-3x)
 = 16*(256 p); validated exactly vs banked N=20 fraction.)

Parseval: with omega a primitive L-th root mod p (L >= N+1, L | p-1),
S = L^{-5} sum_{jvec in [0,L)^5} prod_k ghat_k(jvec)^{u_k} prod_e Jhat[j_e],
ghat_k(jvec) = g_k(omega^{j1},...,omega^{j5}),  Jhat = DFT of J.
O(L) memory, no 5D array.
"""
import os, sys, math
import numpy as np
import sympy as sp
# module resolution: the kit directory itself ships every module imported
# below; no environment override is consulted.
_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)
from b3_5d_smart import g_kernel

U64 = np.uint64


def find_parseval_primes(L, count, pmax=2**31 - 1):
    """31-bit primes p = c*L+1 with a verified primitive L-th root."""
    out = []
    fac = list(sp.factorint(L).keys())
    c = (pmax - 1) // L
    while len(out) < count and c > 0:
        p = c * L + 1
        if sp.isprime(p):
            for h in range(2, 200):
                w = pow(h, (p - 1) // L, p)
                if w != 1 and pow(w, L, p) == 1 and \
                   all(pow(w, L // q, p) != 1 for q in fac):
                    out.append((p, w))
                    break
        c -= 1
    if len(out) < count:
        raise RuntimeError(f"only {len(out)} primes for L={L}")
    return out


def J_raw_mod(N, p):
    """J(m) = int_0^1 (1+3x)^m (1-x)^{N-m} dx mod p, m=0..N.
    J(m) = (3m*J(m-1)+1)/(N-m+1), J(0)=1/(N+1)."""
    inv = [0] + [pow(j, p - 2, p) for j in range(1, N + 2)]
    J = np.zeros(N + 1, dtype=np.int64)
    J[0] = inv[N + 1]
    for m in range(1, N + 1):
        J[m] = (3 * m % p) * int(J[m - 1]) % p
        J[m] = (int(J[m]) + 1) * inv[N - m + 1] % p
    return J


def omega_powers(omega, L, p):
    pw = np.zeros(L, dtype=U64)
    pw[0] = 1
    for j in range(1, L):
        pw[j] = int(pw[j - 1]) * omega % p
    return pw


def Jhat_mod(J, pw, L, p):
    """Jhat[j] = sum_m J[m] omega^{-j m} mod p; direct O(L^2) via table.
    (Inverse root: the Parseval pairing needs sum_j w^{j(m-m')} = L delta.)"""
    N = len(J) - 1
    Jh = np.zeros(L, dtype=U64)
    Ju = J.astype(U64)
    pp = U64(p)
    for j in range(L):
        idx = (-j * np.arange(N + 1)) % L
        Jh[j] = int((Ju * pw[idx] % pp).sum() % pp)
    return Jh


def _support(lab):
    K = g_kernel(lab)
    return [(e, int(K[e])) for e in np.ndindex(*K.shape) if K[e]]


def _powmod_grid(base, expo, p):
    """Vectorized binary powering of uint64 grid mod p (31-bit p)."""
    pp = U64(p)
    r = None
    b = base.copy()
    while expo:
        if expo & 1:
            r = b.copy() if r is None else (r * b % pp)
        expo >>= 1
        if expo:
            b = b * b % pp
    return r if r is not None else np.ones_like(base)


def S_parseval_general(u, N, L, p, omega, jrows=None, log=None):
    """S mod p, streaming over (j1,j2) with (j3,j4,j5) as uint64 grids.
    jrows: optional subset of j1 values (for rate probes); returns partial."""
    pw = omega_powers(omega, L, p)
    J = J_raw_mod(N, p)
    Jh = Jhat_mod(J, pw, L, p)
    pp = U64(p)
    a3 = pw.reshape(-1, 1, 1)
    a4 = pw.reshape(1, -1, 1)
    a5 = pw.reshape(1, 1, -1)
    T = [None] * 8   # T[t], t = e3*4 + e4*2 + e5
    T[0] = np.ones((L, L, L), dtype=U64)
    T[1] = np.broadcast_to(a5, (L, L, L)).copy()
    T[2] = np.broadcast_to(a4, (L, L, L)).copy()
    T[3] = a4 * a5 % pp
    T[4] = np.broadcast_to(a3, (L, L, L)).copy()
    T[5] = a3 * a5 % pp
    T[6] = a3 * a4 % pp
    T[7] = T[6] * a5 % pp
    W3 = Jh.reshape(-1, 1, 1) * Jh.reshape(1, -1, 1) % pp
    W3 = W3 * Jh.reshape(1, 1, -1) % pp
    pats = [( _support(lab), e) for lab, e in u.items() if e > 0]
    total = 0
    rows = range(L) if jrows is None else jrows
    for j1 in rows:
        z1 = int(pw[j1])
        for j2 in range(L):
            z2 = int(pw[j2])
            prod = None
            for sup, ek in pats:
                D = [0] * 8
                for e, c in sup:
                    v = c
                    if e[0]: v = v * z1 % p
                    if e[1]: v = v * z2 % p
                    D[e[2] * 4 + e[3] * 2 + e[4]] += v
                g = None
                for t in range(8):
                    d = D[t] % p
                    if d == 0: continue
                    term = U64(d) * T[t] % pp
                    g = term if g is None else (g + term) % pp
                if g is None:
                    g = np.zeros((L, L, L), dtype=U64)
                gp = _powmod_grid(g, ek, p)
                prod = gp if prod is None else (prod * gp % pp)
            w12 = int(Jh[j1]) * int(Jh[j2]) % p
            s3 = int((prod * W3 % pp).sum() % pp)
            total = (total + w12 * s3) % p
        if log:
            print(f"  [{log}] j1={j1} done", flush=True)
    invL5 = pow(pow(L, 5, p), p - 2, p)
    return total * invL5 % p


def S_parseval_xxxx(n, L, p, omega):
    """Collapsed O(L^3) path for u = {'xxxx': n}: g depends on
    (y1y2, y3y4, y5) only -> fold Jhat self-convolution per paired axis."""
    pw = omega_powers(omega, L, p)
    J = J_raw_mod(n, p)
    Jh = Jhat_mod(J, pw, L, p)
    pp = U64(p)
    C = np.zeros(L, dtype=U64)   # C[t] = sum_{j1+j2=t mod L} Jh[j1] Jh[j2]
    for j1 in range(L):
        idx = (j1 + np.arange(L)) % L   # bijection: safe fancy assignment
        C[idx] = (C[idx] + U64(int(Jh[j1])) * Jh % pp) % pp
    Y = pw.reshape(-1, 1, 1); Zv = pw.reshape(1, -1, 1); y5 = pw.reshape(1, 1, -1)
    # g_xxxx = Y*Z*y5 + 3Y + 3Z + 3 y5 + 6
    g = (Y * Zv % pp) * y5 % pp
    g = (g + U64(3) * Y) % pp
    g = (g + U64(3) * Zv) % pp
    g = (g + U64(3) * y5) % pp
    g = (g + U64(6)) % pp
    gp = _powmod_grid(g, n, p)
    W = (C.reshape(-1, 1, 1) * C.reshape(1, -1, 1) % pp) * Jh.reshape(1, 1, -1) % pp
    total = int((gp * W % pp).sum() % pp)
    invL5 = pow(pow(L, 5, p), p - 2, p)
    return total * invL5 % p


def Z_mod_from_S(S, N, p):
    return S * pow(pow(4096, N, p), p - 2, p) % p


def crt_list(rems, mods):
    R, M = rems[0], mods[0]
    for r, m in zip(rems[1:], mods[1:]):
        s, t, g = sp.gcdex(M, m)
        assert g == 1
        R, M = int((R * t * m + r * s * M) % (M * m)), M * m
    return R, M


def Z_exact_parseval(u, nprimes_extra=2, nproc=None, log=False):
    """Exact Fraction via multi-prime Parseval + CRT, divide by D."""
    from fractions import Fraction
    N = sum(u.values())
    L = N + 1
    Lc = 1
    for k in range(2, N + 2):
        Lc = Lc * k // math.gcd(Lc, k)
    D = (256 ** N) * (Lc ** 5)
    nprimes = (D.bit_length() + 8) // 30 + nprimes_extra
    primes = find_parseval_primes(L, nprimes)
    rems, mods = [], []
    args = [(u, N, L, p, w) for p, w in primes]
    import multiprocessing as mp_
    nproc = nproc or min(len(args), 48)
    with mp_.Pool(nproc) as pool:
        Ss = pool.starmap(_S_worker, args)
    for (p, w), S in zip(primes, Ss):
        Zp = Z_mod_from_S(S, N, p)
        rems.append(Zp * (D % p) % p)
        mods.append(p)
    R, M = crt_list(rems, mods)
    if R > M // 2:
        R -= M
    return Fraction(R, D)


def _S_worker(u, N, L, p, w):
    return S_parseval_general(u, N, L, p, w)
