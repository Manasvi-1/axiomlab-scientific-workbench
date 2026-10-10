"""Construction A latent pieces: collapsed 3-D g-kernel atoms, V-array,
and the b-shifted modified-I tables  Itil_n(m;b) = int_0^1 x^b (1+3x)^m (1-x)^{n-m} dx.

Ladder derivation (IBP, done carefully):
  d/dx[ x^b (1+3x)^m (1-x)^{n-m+1} ]
    = b x^{b-1}(1+3x)^m(1-x)^{n-m+1} + 3m x^b(1+3x)^{m-1}(1-x)^{n-m+1}
      - (n-m+1) x^b(1+3x)^m(1-x)^{n-m}
Integrate over [0,1]: boundary = 0 for b>=1 (x^b kills x=0, (1-x)^{n-m+1} kills x=1),
= -1 for b=0, m<=n.  Split x^{b-1}(1-x)^{n-m+1} = x^{b-1}(1-x)^{n-m} - x^b(1-x)^{n-m}:
  b>=1:  Itil(m;b) = ( b*Itil(m;b-1) + 3m*Itil(m-1;b) ) / (n-m+1+b)
  b=0 :  Itil(m;0) = ( 3m*Itil(m-1;0) + 1 ) / (n-m+1)          [banked J-ladder]
  m=0 :  Itil(0;b) = b/(n+b+1) * Itil(0;b-1),  Itil(0;0) = 1/(n+1)  [Beta]
Validated below vs direct Fraction integration (binomial double sum).
"""
import os, sys
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
import numpy as np
from fractions import Fraction
from math import comb

# module resolution: the kit directory itself ships every module imported
# below; no environment override is consulted.
_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)
from b3_5d_smart import g_kernel  # noqa: E402

COLLAPSED = ('xxxx', 'xxyy')  # classes whose g-kernel lives on (Y=y1y2, Z=y3y4, y5)


def atom3d(lab):
    """Collapsed 2x2x2 atom of g_lab in (Y,Z,y5); asserts collapsibility."""
    K5 = g_kernel(lab)
    A = np.zeros((2, 2, 2), dtype=np.int64)
    for idx in np.ndindex(*K5.shape):
        c = int(K5[idx])
        if c == 0:
            continue
        e1, e2, e3, e4, e5 = idx
        assert e1 == e2 and e3 == e4, f"{lab} not collapsible at {idx}"
        A[e1, e3, e5] += c
    assert int(A.sum()) == 16
    return A


def V_array(c_xxxx, c_xxyy, p):
    """3-D coeff array of g~_xxxx^c1 * g~_xxyy^c2 mod p, shape (n+1,)^3."""
    V = np.ones((1, 1, 1), dtype=np.int64)
    for lab, c in (('xxxx', c_xxxx), ('xxyy', c_xxyy)):
        A = atom3d(lab)
        for _ in range(c):
            ns = tuple(d + 1 for d in V.shape)
            out = np.zeros(ns, dtype=np.int64)
            for e in np.ndindex(2, 2, 2):
                c8 = int(A[e])
                if c8 == 0:
                    continue
                sl = tuple(slice(ei, ei + V.shape[i]) for i, ei in enumerate(e))
                out[sl] += c8 * V          # <= 8*7*(p-1) < 2^37, int64-safe
            V = out % p
    return V


def Itable(n, bmax, p):
    """Itil_n(m;b) mod p, shape (n+1, bmax+1), by the b-shifted ladder."""
    inv = np.zeros(n + bmax + 2, dtype=np.int64)
    for j in range(1, n + bmax + 2):
        inv[j] = pow(j, p - 2, p)
    T = np.zeros((n + 1, bmax + 1), dtype=np.int64)
    T[0, 0] = inv[n + 1]
    for b in range(1, bmax + 1):
        T[0, b] = b * T[0, b - 1] % p * inv[n + b + 1] % p
    for m in range(1, n + 1):
        T[m, 0] = (3 * m * T[m - 1, 0] + 1) % p * inv[n - m + 1] % p
        for b in range(1, bmax + 1):
            T[m, b] = (b * T[m, b - 1] + 3 * m * T[m - 1, b]) % p \
                * inv[n - m + 1 + b] % p
    return T


def Itil_exact(n, m, b):
    """Direct Fraction integration: int x^b (1+3x)^m (1-x)^{n-m} dx."""
    s = Fraction(0)
    for j in range(m + 1):
        cj = comb(m, j) * 3 ** j
        for i in range(n - m + 1):
            s += Fraction(cj * comb(n - m, i) * (-1) ** i, b + j + i + 1)
    return s


def selftest():
    PR = [2_147_483_629, 2_147_483_587]
    ok = True
    for lab in COLLAPSED:
        atom3d(lab)                      # asserts collapsibility + mass 16
    # V vs direct polynomial power at small exponents (via Fractions of atoms)
    for p in PR:
        for n, bmax in ((0, 3), (1, 2), (4, 5), (7, 4)):
            T = Itable(n, bmax, p)
            for m in range(n + 1):
                for b in range(bmax + 1):
                    fr = Itil_exact(n, m, b)
                    want = fr.numerator % p * pow(fr.denominator % p, p - 2, p) % p
                    if int(T[m, b]) != want:
                        print(f"FAIL Itable n={n} m={m} b={b} p={p}")
                        ok = False
    print("latent selftest:", "PASS" if ok else "FAIL")
    return ok


if __name__ == '__main__':
    sys.exit(0 if selftest() else 1)
