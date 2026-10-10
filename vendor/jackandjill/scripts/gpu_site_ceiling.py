"""Derive router.GPU_N_MAX, the spectral farm's site ceiling, from the farm's own arithmetic.

The farm (lanes.gpu.evidence_jc_large_m) covers the Lemma-1 denominator
D = 256^N * lcm(1..N+1)^5 by CRT over two disjoint sets of 31-bit primes
p = c*M + 1 (M = m + 1, m the mixed-site count, in router.GPU_M_RANGE) plus a
holdout set, each set holding (bits(D) + 8) // 30 + 2 primes.  The supply of
such primes below 2^31 depends on M and is smallest at the top of the
m-envelope; the ceiling is the largest N whose cover fits that smallest
supply.  Nothing here is measured: a segmented sieve to 2^31 counts the
supply exactly for every M in the envelope, and D's bit length is exact
(lcm by prime powers).

    python3 scripts/gpu_site_ceiling.py          # prints the supply per M, the minimum and the ceiling
    python3 scripts/gpu_site_ceiling.py --check  # exit 1 unless the ceiling equals router.GPU_N_MAX
"""
import argparse
import inspect
import math
import sys

import numpy as np

PMAX = 2 ** 31 - 1


def prime_supply(Ms):
    """{M: count of primes p = c*M + 1 <= PMAX} by a segmented sieve."""
    lim = int(math.isqrt(PMAX)) + 1
    small = np.ones(lim + 1, dtype=bool)
    small[:2] = False
    for i in range(2, int(math.isqrt(lim)) + 1):
        if small[i]:
            small[i * i::i] = False
    sp = [int(p) for p in np.nonzero(small)[0]]
    counts = {M: 0 for M in Ms}
    seg = 1 << 26
    lo = 2
    while lo <= PMAX:
        hi = min(lo + seg, PMAX + 1)
        block = np.ones(hi - lo, dtype=bool)
        for p in sp:
            if p * p >= hi:
                break
            start = max(p * p, ((lo + p - 1) // p) * p)
            block[start - lo::p] = False
        primes = np.nonzero(block)[0].astype(np.int64) + lo
        for M in Ms:
            counts[M] += int(np.count_nonzero(primes % M == 1))
        lo = hi
    return counts


def lcm_upto(n):
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for i in range(2, int(math.isqrt(n)) + 1):
        if s[i]:
            s[i * i::i] = False
    out = 1
    for p in np.nonzero(s)[0]:
        p = int(p)
        q = p
        while q * p <= n:
            q *= p
        out *= q
    return out


def primes_needed(N, holdout):
    """The farm's own count: two sets of (bits(D)+8)//30 + 2 primes plus the holdout."""
    D = (256 ** N) * (lcm_upto(N + 1) ** 5)
    return 2 * ((D.bit_length() + 8) // 30 + 2) + holdout


def site_ceiling(supply_min, holdout):
    lo, hi = 1, 2 * supply_min
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if primes_needed(mid, holdout) <= supply_min:
            lo = mid
        else:
            hi = mid
    return lo


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--check", action="store_true", help="exit 1 unless the derived ceiling == router.GPU_N_MAX")
    args = ap.parse_args(argv)
    from phyloexact import router
    from phyloexact.lanes import gpu as lgpu
    holdout = inspect.signature(lgpu.evidence_jc_large_m).parameters["holdout"].default
    Ms = list(range(router.GPU_M_RANGE[0] + 1, router.GPU_M_RANGE[1] + 2))
    counts = prime_supply(Ms)
    m_min = min(counts, key=counts.get)
    s_min = counts[m_min]
    n_max = site_ceiling(s_min, holdout)
    print(f"prime supply per M (p = c*M+1 <= 2^31-1): min {s_min} at M={m_min}, max {max(counts.values())} at "
          f"M={max(counts, key=counts.get)}")
    print(f"holdout {holdout}; primes needed at N={n_max}: {primes_needed(n_max, holdout)} <= {s_min}; "
          f"at N={n_max + 1}: {primes_needed(n_max + 1, holdout)} > {s_min}")
    print(f"GPU_N_MAX derived = {n_max}; router.GPU_N_MAX = {router.GPU_N_MAX}")
    if args.check and n_max != router.GPU_N_MAX:
        print("MISMATCH")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
