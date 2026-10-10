"""Fast mod-p nullspace via int64 numpy (p < 2^31)."""
import numpy as np


def nullspace_mod_fast(A, p):
    """A: (m,n) int64 array, entries in [0,p). Return one nullvector or None."""
    A = np.array(A, dtype=np.int64) % p
    m, n = A.shape
    piv_cols = []
    row = 0
    for col in range(n):
        # find pivot
        sel = -1
        for r in range(row, m):
            if A[r, col] != 0:
                sel = r; break
        if sel < 0:
            continue
        if sel != row:
            A[[row, sel]] = A[[sel, row]]
        inv = pow(int(A[row, col]), p - 2, p)
        A[row] = (A[row] * inv) % p
        # eliminate (vectorized)
        mask = np.ones(m, dtype=bool); mask[row] = False
        factors = A[mask, col].copy()
        nz = factors != 0
        idx = np.where(mask)[0][nz]
        if len(idx):
            A[idx] = (A[idx] - factors[nz, None] * A[row]) % p
        piv_cols.append(col)
        row += 1
        if row == m:
            break
    free = [c for c in range(n) if c not in piv_cols]
    if not free:
        return None
    f = free[-1]
    v = np.zeros(n, dtype=np.int64)
    v[f] = 1
    for i, pc in enumerate(piv_cols):
        v[pc] = (-int(A[i, f])) % p
    return v.tolist()


def find_recurrence_fast(Zs, p, rmax=40, dmax=40, overdet=5, verbose=False):
    M = len(Zs)
    Zs = np.array(Zs, dtype=np.int64)
    cands = sorted(((r, d) for r in range(1, rmax + 1) for d in range(dmax + 1)),
                   key=lambda rd: ((rd[0] + 1) * (rd[1] + 1), rd[0]))
    for r, d in cands:
        ncols = (r + 1) * (d + 1)
        nrows = M - r
        if nrows < ncols + overdet:
            continue
        # build matrix int64
        ns = np.arange(nrows, dtype=np.int64)
        npows = np.ones((nrows, d + 1), dtype=np.int64)
        for i in range(1, d + 1):
            npows[:, i] = (npows[:, i - 1] * ns) % p
        A = np.empty((nrows, ncols), dtype=np.int64)
        for j in range(r + 1):
            zj = Zs[j:j + nrows].reshape(-1, 1)
            A[:, j * (d + 1):(j + 1) * (d + 1)] = (npows * zj) % p
        v = nullspace_mod_fast(A, p)
        if v is not None:
            # verify
            ok = True
            for nn in range(nrows):
                s = 0
                for j in range(r + 1):
                    cj = sum(v[j*(d+1)+i] * pow(nn, i, p) for i in range(d + 1)) % p
                    s = (s + cj * int(Zs[nn + j])) % p
                if s != 0:
                    ok = False; break
            if ok:
                if verbose:
                    print(f"    found r={r} d={d} ncols={ncols}")
                return r, d, v
    return None
