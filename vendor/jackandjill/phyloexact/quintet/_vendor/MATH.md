# Certified maximum-likelihood ranking: mathematics, measurements, feasibility

Prototype: `ml_rank.py` (this directory), run at `--cap 25000
--total 100000`, single-threaded, `OMP_NUM_THREADS=1`.  Model tables are
imported unchanged from the clean-room engine (`qe_model.py`,
`qe_trees.py`), independent of any pre-existing quartet code.

## 1. Register

For each of the 15 topologies, `M_T = sup_{x in [0,1]^7} l_T(x)` with
`l_T = sum_c n_c ln P_c^T(x)`, `P_c^T` the engine's exact multilinear
class polynomials (JC69, x = e^{-4t/3}, conventions of ENGINE.md §1–2).
Verdict:

* `CERTIFIED_ML_WINNER T*` iff a certified lower bound `lb(M_T*)`
  (exact-integer evaluation at a dyadic point + directed logs) strictly
  exceeds a certified upper bound on `M_T` for every rival
  (branch-and-bound; a rival is EXCLUDED when every box's upper bound
  falls below `lb(M_T*)`).
* `CERTIFIED_TOP_SET {k trees}`: every topology OUTSIDE the set is
  certifiedly excluded; the survivors are exact ties (`gap < 1e-6` nats) or
  near-ties of the leader.  This is itself a certified statement — "the ML
  topology is one of these k" — and on short quintets it is frequently the
  MAXIMAL true statement (see §4).
* `ABSTAIN`: some rival survived only on budget.

## 2. Where the width/cost REALLY goes (honest accounting)

The marginal-likelihood engine fails at L≈500–650 because an integral
enclosure must resolve `f = prod P_c^{n_c}` to relative accuracy
EVERYWHERE mass lives: per-box relative width scales like `exp(L·osc(box))`
and 7-dim bisection cannot buy `osc ~ 1/L` everywhere (measured:
~103 s/call, 0/20 decided at cap 20,000).

Maximization removes the volume/peak tension but keeps two distinct taxes,
which we measured separately (rival T07 of uce-7699, L=895, true gap
2.727 nats, threshold = leader's certified lb):

1. **Cross-class decorrelation on wide boxes.**  Any bound of the form
   `sum_c n_c ln(max_box P_c)` pays `sum_c n_c osc_c` — hundreds of nats on
   coarse boxes ("shell" boxes far from the summit stall at +64…+175 nats
   above threshold).  Fixes, in order of measured effect:
   * correlated tangent bound kept from the engine (§3.4a analogue),
   * **iterated tangent reweighting** (form B', §3): re-tangent `ln` at the
     ratios of the current argmax vertex; the surrogate becomes exact at
     that vertex, so a far box whose vertices are all deeply subcritical
     prunes in ONE evaluation.  T07 frontier at 20k evals: +4.59 → +1.02.
   * **certified monotonicity face-reduction** (§3): clamp variables with
     certified sign-definite `dl/dx_i` to the face; near the x=1 faces
     (where all summits of real UCE quintets live) this cuts the effective
     dimension.  T07 frontier at 20k evals: +82 → +15.
   * **split-variable choice**: max-|vertex-diff| of the surrogate is
     blind (picked a variable whose split dropped the child bound by
     22 nats when another variable would drop it 178).  The validated score
     is per-class max-vertex attribution
     `sum_c n_c [ln max_v P_c - ln P_c(vmax_c XOR bit_i)]_+` plus a
     curvature term `1/2 |H_ii(m)| r_i^2` (diag Hessian is free:
     `-sum n_c (d_iP/P)^2`).  Predicted the true best split in 3/3
     instrumented boxes; closed T07: **EXCLUDED at 21,345 box evals**.

2. **Summit curvature tax.**  Near a rival's own maximum every first-order
   bound overshoots by ~`L r^2` (r = box half-width), so exclusion needs
   `r ~ sqrt(gap/L)` there: gap 2.7 nats at L=895 → r ≈ 0.055; gap 1 nat →
   r ≈ 0.034 with cost growing like `r^{-d_eff}`.  The intended cure — a
   quadratic exclusion certificate (interval Hessian + negative-definiteness
   ⇒ `sup <= l(m) + |g|^2/2c`, one box kills the whole basin;
   `quad_certificate()` in the code) — is implemented but NEVER FIRES on the
   real loci: the interval radii of `G_i G_j / P^2` explode near the x=1
   faces before boxes are small enough to matter (measured: at half-width
   0.05 the diagonal interval is [-1.8e13, -1.2e3]).  It is kept out of the
   hot path.  Consequence: sub-nat gaps on sharp-surface loci are only
   reachable by deep subdivision.  IMPORTANT measured caveat the other way:
   on FLAT surfaces the bounds become near-exact, and a **0.0494-nat**
   separation was certified in **2,927 box evals** (uce-4847 rival T09;
   independently stress-tested with 200 random L-BFGS-B starts, best
   numeric sup = lb* − 0.0494).  Exclusion difficulty is NOT a simple
   function of the gap; it is gap vs. local curvature scale.

## 3. Certified bounds used (all theorems; float register in §6)

Per box (after up to 3 face-reduction passes), `ub = min(A, B', C)`:

* **A** `sup l <= sum_c n_c ln(max_vertex P_c)` (multilinearity ⇒ vertex
  extrema).
* **B'** for ANY fixed `r0_c > 0` (tangent of ln at r0):
  `l(x) <= l(m) + sum_c n_c[ln r0_c - 1] + sum_c (n_c/(P_c(m) r0_c)) P_c(x)`.
  The last sum is multilinear with positive weights ⇒ vertex max.  Three
  rounds: r0 = 1 (the engine's 3.4a bound), then re-tangent at the argmax
  vertex's ratios (bound approaches the best exact vertex value of l).
* **C** same inequality anchored at the rival's own numeric argmax
  `xhat` (evaluated EXACTLY in integers): near the summit the linear term
  nearly vanishes, `ub ≈ M_T + O(L r^2)`.
* **Face-reduction**: interval sign of `dl/dx_i = sum_c n_c (d_iP_c)/P_c`
  from vertex pair-differences (d_iP is multilinear in the other
  variables); certified sign-definite ⇒ sup lives on the face ⇒ clamp.
  Simultaneous clamps compose.
* Lower bounds / threshold: exact integer evaluation of all class
  polynomials at 2^-30-grid points (`p_val / 2^{226}` exactly), then
  directed logs (`ln_lo_int/ln_hi_int`, hard two-sided ln2 constants).

Selfcheck (`--selfcheck`): 3,860 randomized point-in-bound checks
(including boxes that underwent face-reduction) + exact-vs-float
bracketing at random dyadic points.  Passes.

## 4. Final measured results (10 real Zhao quintets, single-threaded)

cap 25,000/rival, 100,000/call, two budget rounds (5k then leftovers):

| locus | L | verdict | surviving | mingap (nats) | box evals | wall s |
|---|---|---|---|---|---|---|
| uce-5661 | 270 | CERTIFIED_TOP_SET | {T08,T12,T13} | 0 (exact tie) | 8,110 | 3.7 |
| uce-6601 | 541 | **CERTIFIED_ML_WINNER T01** | {T01} | 2.64 | 56,949 | 26.9 |
| uce-87 | 619 | ABSTAIN (11 excl, 3 budget) | 4 | 0.26 | 99,028 | 52.6 |
| uce-212 | 653 | CERTIFIED_TOP_SET | 5 | 0 (exact tie) | 92,456 | 39.5 |
| uce-1775 | 713 | CERTIFIED_TOP_SET | 5 | 0 (exact tie) | 20,952 | 10.2 |
| uce-3081 | 784 | CERTIFIED_TOP_SET | {T02,T05,T07} | 0 (exact tie) | 79,299 | 40.1 |
| uce-5924 | 847 | ABSTAIN (1 excl, 13 budget) | 14 | 1.07 | 100,000 | 47.9 |
| uce-7699 | 895 | ABSTAIN (3 excl, 11 budget) | 12 | 2.73 | 98,295 | 61.6 |
| uce-195 | 944 | ABSTAIN (13 excl, 1 budget) | {T04,T11} | 0.66 | 100,000 | 48.0 |
| uce-4847 | 1088 | ABSTAIN (10 excl, 1 budget) | 5 | 0 (exact tie) | 93,234 | 40.8 |

Mean 37.1 s/call, median 40.4, max 61.6.  5/10 loci give a certified
verdict (1 unique winner + 4 top-sets of 3–5 trees); 3 more (uce-195,
uce-4847, uce-87) are 1–3 rivals short of a top-set certificate and would
close with ~2–3x budget; 2 (uce-5924, uce-7699) have many ~1–2.7-nat
rivals each needing ~20k evals ⇒ need ~200–300k evals/call to finish.

**Do real 650-bp loci separate under ML?**  Half of them cannot, as a
matter of structure, not engine weakness: on 5/10 loci the ML optimum has a
collapsed internal edge, so 3–5 topologies tie EXACTLY (identical maxima);
the certified top-set is the maximal true ML statement.  Unique winners
exist when both internal edges resolve with positive length (uce-6601).
Under the marginal register those ties are broken by volume — that is
precisely what the prior integration buys, and what abstention-by-tie
honestly reports here.

## 5. Feasibility for production (4,520 loci × 25 draws = 113,000 calls)

* As-measured prototype (pure Python/numpy, ~0.45–0.55 ms/box eval,
  ~2,000 evals/s): **mean 37.1 s/call → ≈ 1,165 CPU-h** for 113k calls.
* The per-eval work is one 128×128×ncls matmul plus ~30 small numpy ops;
  Python overhead dominates.  A compiled/batched port (numba/C, or
  batch-evaluating sibling boxes through one BLAS call) at a conservative
  8–10x gives ~4 s/call at the same budget ⇒ **≈ 130–160 CPU-h**.  That
  8–10x is an engineering extrapolation, NOT measured here — flagged
  honestly as the load-bearing assumption in the production number.
* Alternative shape at fixed prototype speed: budget 25k evals/call
  (~11 s/call, ≈ 350 CPU-h) still certifies the easy half (top-sets and
  unique winners like uce-6601 at 57k would need the full budget).
* A 5 s/call budget is met only with the compiled port.

## 6. Float register (honest deviation from the engine)

Certified quantities are IEEE-754 doubles with explicit outward padding
(dot products: `K_EPS = 1e-13 ≈ 6x` the standard n·u bound at n=142; logs:
4-ulp multiplicative + 1e-8 flat per sum; ln 2 via hard two-sided
constants; exact-integer arithmetic for all point evaluations and the
threshold).  The claim is "certified modulo the IEEE-754 round-to-nearest
model" — one step weaker than the engine's pure-integer dyadics.  A
production port either keeps this register (standard in validated
numerics) or re-verifies the surviving margins in integer dyadics
(cheap: only the final frontier boxes matter).

## 7. Hybrid protocol (register disclosure)

The register changes and must be disclosed plainly:

1. Per-locus adjudication becomes **certified maximum-likelihood ranking**:
   the statistic is the maximized log-likelihood over branch lengths
   (JC69, same x-parameterization), with certified global-optimality
   bounds; NOT the marginal likelihood under the U(0,1) edge prior.  No
   prior enters the verdict.
2. Verdicts come in three certified flavors: unique ML winner; ML top-set
   (typically the 3 resolutions of a collapsed internal edge — the 5-taxon
   analogue of reporting a polytomy); abstention on budget.  Downstream
   counts are then ML gene-tree counts with polytomy-style ambiguity —
   exactly what standard summary methods (MP-EST etc.) consume, so the
   comparison to the literature becomes MORE direct, not less.
3. The exact-prior marginal-likelihood register is retained as a
   demonstration layer only where its enclosure converges (short/reduced
   loci or a subset at high cap), reported alongside — not as the
   per-locus verdict instrument.
4. Honest limitation to state: at UCE lengths, exact ML ties mean a unique
   winner per locus often does not exist; the pipeline reports certified
   candidate sets, and the aggregation layer must accept set-valued gene
   trees.
