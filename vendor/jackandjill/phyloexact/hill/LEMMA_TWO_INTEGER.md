# LEMMA (two-integer ceiling) — statement, proof, exact brute force

## Statement

Over compositions of N into K positive integer parts
(n_1,...,n_K), n_k >= 1, sum n_k = N:

    F(n) = sum_k n_k ln n_k     is maximized at  (N-K+1, 1, ..., 1)

(up to permutation of the parts).

**Corollary (the two-integer ceiling).** For any pattern-count vector with
N sites and K distinct patterns, the sup log-likelihood ceiling obeys

    log Z_sup = max_n sum_k n_k ln(n_k/N)
              = (N-K+1) ln(N-K+1) - N ln N            [TIGHT form]
             <= (N-K+1) ln((N-K+1)/N)                 [simple form]

(the singleton parts contribute 1*ln 1 = 0 to F; the simple form drops the
-(K-1) ln N contribution of the singletons to sum n_k ln(n_k/N), so
simple - tight = (K-1) ln N >= 0). Both forms need only the TWO INTEGERS
(N, K) — this is what lets grader.py audit a published table with zero
data. grader.py checks against the tight form (and reports the simple form
for the spec's display convention).

## One-line proof

t -> t ln t is strictly convex, so F is strictly convex on the polytope
{n in R^K : n_k >= 1, sum n_k = N}; a convex function on a compact convex
polytope attains its maximum at a vertex, and the vertices of this polytope
are exactly the permutations of (N-K+1, 1, ..., 1) (K-1 of the constraints
n_k >= 1 active). QED.

(Equivalent pairwise move: for fixed s = n_i + n_j, x -> x ln x +
(s-x) ln(s-x) is convex in x, so pushing any pair to an extreme {1, s-1}
never decreases F; iterate to the claimed point.)

Uniqueness: strict convexity makes every maximizer a vertex; all vertices
are the SAME multiset, so the maximizing composition is unique up to
permutation. (For K = N the only composition is (1,...,1) = the claimed
point with N-K+1 = 1.)

## Exact brute force — PASS for all N <= 30, 1 <= K <= N

Method (exp-free rational comparison — no logs, no floats, no mpmath
needed for the lemma itself):

    F(n) <= F(m)   <=>   prod_k n_k^{n_k} <= prod_k m_k^{m_k}

because exp is monotone and both sides are exact positive integers. For
every (N, K) with N <= 30, K <= N, gate (d) enumerates ALL partitions of N
into exactly K parts (partitions suffice: F is symmetric), computes
prod n_k^{n_k} as an exact Python int, and asserts

  1. the claimed partition (N-K+1, 1, ..., 1) attains the maximum, and
  2. STRICTLY exceeds every other partition (uniqueness).

465 (N, K) pairs, 28,628 partitions total, zero failures. The battery
re-runs the full enumeration on every validate (gate V20).

Margin note (where floats DO appear downstream): the lemma check above is
100% integer arithmetic. grader.py, which compares a *reported decimal*
lnL against ln((N-K+1)^(N-K+1)/N^N), evaluates the log of the exact
integer ratio with mpmath at 50 significant digits and escalates to 200 if
the comparison lands within 10^-(dps-20); a reported value carries <= ~10
decimals, so a genuine tie with the irrational ceiling is impossible and
the escalation path is a formality. Reported-value rounding slack
(+-0.5 * 10^-d for d printed decimals) is added before flagging.

## Convention caveats carried by any USE of this lemma

The lemma is unconditional arithmetic. Its APPLICATION to a published
(lnL, N, K) triple additionally assumes: lnL in nats, ordered-product
likelihood without multinomial coefficient, K = distinct patterns of the
same N sites in the same unit, fully observed sites (no gaps/ambiguity —
mask-marginalization breaks the pooled bound; see ceiling.py), i.i.d.
sites within the product. Those are conventions.md rows — unaudited until
pinned, and grader.py refuses to claim until they are.
