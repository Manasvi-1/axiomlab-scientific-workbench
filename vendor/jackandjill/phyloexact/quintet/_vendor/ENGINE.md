# ENGINE.md — quintet engine contract

`quintet_engine.py` (+ helpers `qe_dyadic.py`, `qe_trees.py`, `qe_model.py`,
`qe_centered.py`, `qe_exact.py`) is the exact-arithmetic certified ranker of
the 15 rooted five-lineage trees from a 5-taxon DNA alignment.  This file is
the contract for auditors and validators: conventions, the mathematics of the
certified enclosures (with proof sketches), the rounding policy, verdict
semantics, and the CLI.  Everything the engine certifies is computed in exact
integer / outward-rounded dyadic arithmetic; no floating-point number enters
any certified quantity (floats appear only in refinement *heuristics* and in
JSON *reporting*, each flagged below).

Built clean-room, independent of any pre-existing quartet code.

## 1. Conventions

* Taxa and fixed indices: `H=0, OT=1, CO=2, RN=3, OG=4`.
* Model: JC69.  Per edge, substitution-unit length `t` is reparameterized
  `x = exp(-(4/3) t)`, `x ∈ [0,1]`.  Transition probabilities:
  `P(same) = (1+3x)/4`, `P(i→j, i≠j) = (1-x)/4`.
* Prior: each edge `x ~ Uniform(0,1)` independently — equivalent to an
  Exp(1) prior (mean one) on `(4/3) t`.  `x=1` ⇔ zero length, `x=0` ⇔ ∞.
* Topologies: the 15 unrooted binary trees on {H,OT,CO,RN,OG}, each reported
  as the rooted binary tree on {H,OT,CO,RN} obtained by rooting on OG's
  pendant edge (root = OG's attachment node).  `qe_trees.py` enumerates them,
  asserts there are exactly 15, pairwise distinct both as rooted newicks and
  as unrooted split-sets (the bijection).  IDs `T01..T15` in lexicographic
  order of the canonical newick (children of every node ordered by minimum
  taxon index; no branch lengths), e.g. `T11 = ((H,OT),(CO,RN));`.
* Edge-variable indexing (7 per topology): `x0..x3` = pendant edges of
  H,OT,CO,RN; `x4` = OG's pendant edge; `x5,x6` = the two internal edges =
  parent edges of the two non-root internal nodes, ordered by the sorted
  taxon-index tuple of their clades (lexicographically smaller clade → x5).
* Root: OG's attachment node, uniform stationary distribution 1/4.

## 2. Site-pattern polynomials (qe_model.py)

Felsenstein pruning with symbolic edge variables.  Each edge is traversed
exactly once and each JC69 transition entry is affine in that edge's `x`, so
`P(pattern | T, x1..x7)` is **multilinear** in the seven x's.  This is
enforced *by construction*: polynomials are dicts `{7-bit mask → int}` (mask
bit i ⇔ variable x_i present; degree ≤ 1 per variable is inherent to the
representation) and every polynomial product asserts disjoint variable
support.  The pruning message through an edge is
`M[s] = (S + x_e (4 L[s] − S))/4` with `S = Σ_t L[t]`.

Scaling: the deferred 1/4 factors (7 edges + root prior = 4^8 = 2^16) are
kept out of the integer coefficients; the stored polynomial `p` satisfies
`P(pattern) = p(x) / 2^16` with exact integer coefficients (asserted).

JC69 is label-symmetric, so the 4^5 = 1024 site patterns collapse into
state-partition classes.  Pure (fully resolved) columns canonicalize to a
restricted-growth string over {0..3} — exactly 51 classes on 5 taxa.  Columns
with gaps or IUPAC ambiguity canonicalize by minimizing a sorted-image tuple
over all 24 state permutations.  The 15 × 51 pure tables are built and
verified at import:

* `Σ_classes multiplicity · P_class ≡ 1` identically in x (multiplicity of a
  k-block class = 4!/(4−k)!);
* at `x = (1,..,1)`: the constant class evaluates to 1/4, all others to 0.

Gap policy: `- N ? X .` marginalize the taxon over all 4 states (the leaf's
partial-likelihood vector is the indicator of the state set); partial IUPAC
codes (`R Y S W K M B D H V`, and `U→T`) marginalize over their sets.
All-gap columns contribute the constant polynomial 1.  Columns whose class
polynomial is constant in x (e.g. all-gap, or exactly one taxon observed →
P = 1/4) are folded into a scalar factor rather than integrated.

Alignment likelihood: `f_T(x) = Π_classes P_class(x)^{n_class}`.

## 3. Marginal likelihood and the certified enclosures

`I_T = ∫_{[0,1]^7} f_T(x) dx`, enclosed by adaptive box subdivision.  Boxes
are dyadic: `Π_i [a_i/2^{d_i}, (a_i+1)/2^{d_i}]`.  On each box the engine
computes ONE lower and ONE upper bound of `∫_box f`, each the best of the
certified forms below; `I_T`'s enclosure is the exact sum over the current
partition.  Every bound is a theorem, so intersections are certified.

### 3.1 Exact vertex values (butterfly)

Each multilinear `P_c` attains its min/max over a box at the 2^7 vertices
(affine in each variable ⇒ endpoint extrema; induction).  The engine
evaluates all 128 vertex values EXACTLY in scaled integers with a butterfly
that substitutes one variable at a time (`p = A + x_i B`), sharing the
6-variable prefix between the two children of a split (and the mid/lo/hi
endpoint values of the split variable).

### 3.2 Base upper bound (per-class extrema)

`∫_box f ≤ vol · Π_c (max_vertex P_c)^{n_c}`, with outward dyadic rounding
after every power/product.  (Its lower twin `Π_c min^{n_c}` is strictly
dominated by 3.3 and therefore subsumed.)  A negative class minimum would be
clamped to 0 and
positivity of every class maximum is asserted (JC69 pattern probabilities
are strictly positive on any box with interior).

*Measured limitation (why 3.3–3.4 exist):* the product of per-class extrema
discards inter-class correlation — near the peak `Σ_c n_c ∇log P_c ≈ 0` while
this bound pays `Σ_c n_c |∇log P_c|`.  On a 2000 bp test alignment the
single-topology enclosure width was still ~690 orders of magnitude after
60,000 box evaluations with the base bound alone: certification would be
unreachable in feasible box counts.  The engine therefore also computes the
two sharper certified bounds below and uses `max` of lower forms / `min` of
upper forms per box.  Verdict semantics are unchanged.

### 3.3 Geometric-mean lower bound (coordinatewise log-concavity + Jensen)

**Theorem.** `∫_box f ≥ vol · (Π_{v=1}^{128} f(vertex_v))^{1/128}`.

*Proof sketch.*  Each `P_c` is affine and nonnegative in each variable on the
box; a nonnegative affine function vanishing at an interior point of a
segment vanishes identically on it, so on every axis-parallel segment where
f > 0, `ln f = Σ n_c ln P_c` is defined and concave.  A coordinatewise-concave
function lies above its multilinear interpolant `h` through the 2^7 vertex
values (1-D: chord below a concave graph; induction over variables).  By
Jensen, `(1/vol)∫ f ≥ (1/vol)∫ e^h ≥ exp((1/vol)∫ h)`, and the box average of
a multilinear interpolant is the arithmetic mean of its vertex values — so
the right side is the geometric mean of the vertex values of f.  ∎

Computation: per class, the integer product of its 128 scaled vertex values
(pairwise tree), floor-rounded to the dyadic mantissa, powered by `n_c`; the
128th root by seven nested floor-`isqrt` (nested floor square roots give the
exact floor of the 2^k-th root), every step rounding down.

**Face clip.**  At `x_i = 1` some patterns have probability 0, so boxes
touching an `x=1` face have a zero vertex and a degenerate geometric mean.
For those, `∫_B f ≥ ∫_{B'} f ≥ vol(B')·gm(B')` where `B'` clips every
face-touching variable to its lower half — a second butterfly evaluation on
`B'`.  (Only `x=1` faces can produce zeros: JC69 has full support for
`x ∈ [0,1)^7`.)

### 3.4 Vertex-U upper bounds (exact multilinear maximization of Σ n_c u_c)

The decisive upper bounds.  Write `u_c(x) = P_c(x)/P_c(m) − 1` for the box
midpoint m, `y = x − m`, half-widths `r_i`.  The key structural facts:

* `U(x) = Σ_c n_c u_c(x)` is MULTILINEAR in x (each `P_c` is; the `P_c(m)`
  are constants), so the max of U — and of `U` minus ANY linear form — over
  the box is attained at a VERTEX, computable from the exact butterfly
  vertex values with the cross-class SIGNED sum formed *before* maximizing
  (full correlation retained; U averages 0 over the vertices since
  `U(m) = 0`, so `max_v U ≥ 0`);
* `ln(1+u) ≤ u` pointwise gives `ln f(x) ≤ ln f(m) + U(x)` wherever f > 0
  (trivial where f = 0).

**(a) max-form:**  `∫_box f ≤ vol · f(m) · exp(max_v U(v))`.

**(b) integral-form:**  for ANY fixed rational vector `λ̂` (the engine uses
the midpoint of the accumulated per-variable gradient interval
`Λ_i = Σ_c n_c ∂_i P_c(m)/P_c(m)`; the CHOICE affects only tightness, never
validity), `U(y) = Σ_i λ̂_i y_i + G(y)` is an exact identity with G
multilinear, so

```
∫_box f ≤ f(m) · exp(max_v G(v)) · Π_i ∫_{−r_i}^{r_i} e^{λ̂_i y} dy ,
```

and each 1-D factor `(e^{Lr}−e^{−Lr})/L ≤ min(2r·e^{Lr}, e^{Lr}/L)`,
`L = |λ̂_i|`, is evaluated with outward dyadic rounding.  The Laplace-tail
factor `e^{Lr}/L` removes the volume penalty where the gradient is genuinely
large, so tail boxes get near-exact contributions without deep refinement.

Certified computation of the vertex maxima: a float pass over the 128
vertices shortlists argmax candidates within a certified error radius `eps`
(`(Σ_c n_c max_v ratio_c + Σ_p |λ̂·r|)·5e−13 + 1e−6`, several hundred times
the true float error); shortlisted vertices are re-evaluated exactly by
directed integer division (the linear part exactly in fixed-point integers),
and `2·eps` is added.  The result is rigorous regardless of float behavior.

The gradient interval Λ comes from an integer Taylor (shift) transform of
each class polynomial at the box midpoint, at 96 fixed-point bits.  The
transcendental `e^q` is bounded rationally: for integer `k ≥ 2⌈q⌉+2`,
`e^q ≤ (1 − q/k)^{−k}` and `e^{−q} ≥ (1 − q/k)^k` (both from
`e^{−x} ≥ 1−x`), evaluated with dyadic outward rounding
(`qe_dyadic.exp_upper/exp_lower`).

These bounds remove the "decorrelation plateau" that blocks the base bound
(measured: a rival topology's `hi` that needed ~10^5–10^6 evaluations to
fall 400 orders under 3.2 alone does so in a few thousand with 3.4).

Per box: `upper = min(3.2, 3.4a, 3.4b)`, `lower = 3.3 (with face clip)`.
`lower ≤ upper` (up to a benign outward-rounding collision on
near-degenerate boxes, where lower is clipped to upper).

### 3.5 Inheritance clamps

When a box is split, each child's bounds are clamped with the parent's:
`∫_child ≤ parent_ub − lb_sibling` and `∫_child ≥ parent_lb − ub_sibling`
(exact accumulator arithmetic, outward-rounded).  Both follow from
`∫_parent = ∫_child + ∫_sibling`; they make the per-topology totals
monotone under refinement.

## 4. Rounding policy (qe_dyadic.py)

* Nonnegative dyadic bounds `(m, e) = m·2^e` with mantissa `m` kept to
  `--mant` bits (default 96) by OUTWARD rounding: floor (toward 0) for lower
  bounds, ceil for upper bounds, after *every* product/power — keeps
  certification exact while keeping bignums small.
* Powers by square-and-multiply with outward rounding at each step (valid:
  all factors nonnegative, products monotone).
* Per-topology totals `I_lo, I_hi` are EXACT sums of the per-box
  outward-rounded contributions (accumulators never round), so adding and
  removing boxes during refinement never loses certification.
* All comparisons (verdict, leader, surviving set) are exact integer
  comparisons on `(m, e)` pairs.

## 5. Adaptive refinement and allocation

* A refinement step pops one box, bisects ONE variable, and evaluates both
  children jointly (shared butterfly/Taylor prefix): 2 box evaluations.
* Split variable: the one with the largest first-order width score
  `~log2(Σ_c n_c |∂_v P_c|/P_c(m) · r_v)` (deterministic integer keys,
  computed during the box's evaluation; fallback: least-refined variable,
  ties to the lowest index).  This automatically over-refines the
  near-singular variables (relative gradients ~1/(1−x) near x=1).
* Two priority queues per topology (lazy deletion over the same open boxes):
  - gap heap, keyed by the box's `(ub−lb)` contribution: drives `hi` down;
  - lb heap, keyed by the box's `lb` contribution: drills boxes with PROVEN
    mass until relatively tight (sealed at `ub−lb < lb/16`), driving `lo` up
    toward `I_T` itself.  (Heap keys are integer log2 surrogates — heuristic
    only, never certification.)
* Verdict-driven allocation: every 8th refinement goes to the current leader
  (alternating its two queues); otherwise the blocker (rival with
  `hi ≥ leader.lo`) with the most uncertain top box is refined.
* Termination: verdict decided, or the box-evaluation cap (`--cap`, default
  20000 across the 15-topology set) is reached, or every candidate's boxes
  have zero width (exact ties, e.g. uninformative data).

## 6. Verdict semantics

Compute enclosures `[lo_T, hi_T]` for all 15.  With `L*` the leader
(largest `lo`, exact comparison):

* `CERTIFIED` winner `T* = L*` iff `lo_{T*} > hi_T` for EVERY rival
  (strict, exact).
* otherwise `UNDECIDED` with surviving top set `{T : hi_T ≥ max_T lo_T}`.

Also reported (floats, reporting only, nudged outward):

* posterior-weight enclosures under the uniform prior on the 15 topologies:
  `w_T ∈ [lo_T/(lo_T + Σ_{S≠T} hi_S), hi_T/(hi_T + Σ_{S≠T} lo_S)]`, computed
  as exact Fractions, converted to float with one-ulp outward nudges;
* `log10` Bayes-factor enclosure of best (leader) vs second (rival with the
  largest `hi`): `[log10(lo_best/hi_second) − 2e−9, log10(hi_best/lo_second)
  + 2e−9]`; `null` bounds encode ±∞ (a still-zero lower bound);
* per-topology `I` enclosures both as exact dyadic strings `m*2^e`
  (outward-rounded to the mantissa) and as `log10` floats with ±1e−9 slack.

UNDECIDED at 500 bp coalescent-scale loci is the expected, designed outcome
(the calling pipeline counts abstentions).  Certification is
achieved when the Bayes-factor gaps are large relative to the reachable
enclosure widths at the given cap.

## 7. CLI

```
quintet_engine.py --fasta FILE --map H=n1,OT=n2,CO=n3,RN=n4,OG=n5
                  [--cap N] [--mant BITS] [--json OUT]
quintet_engine.py --selftest [all | comma list of a,b,c,d,e]
```

JSON output (sorted keys): `engine, conventions, cap, mant, box_evals_total,
verdict{status, winner, leader, top_set}, log10_bf_best_vs_second{best,
second, lo, hi}, topologies[{id, newick, I_lo, I_hi, log10_I_lo, log10_I_hi,
posterior_lo, posterior_hi, box_evals, boxes_open}], wall_time_s,
input{fasta, map, L, n_pattern_classes, gap_policy, table_build_s}`.

Determinism: identical input → identical JSON except `wall_time_s` /
`table_build_s` (all tie-breaks integer/deterministic; no randomness).

## 8. Self-tests (`--selftest`, artifacts in selftest/)

a. **Tiny-L exactness** — random L=3 and L=5 alignments (one 'N' included);
   `I_T` computed exactly by full monomial expansion (`qe_exact.py`, packed
   base-8 degree keys, exact Fraction result) must be bracketed by the
   engine's enclosure for all 15 topologies.
b. **Symmetry** — the relabeling H→OT→CO→RN→H permutes the 15 exact `I_T`
   values (exact rational equality, 15/15) and engine enclosures of matched
   pairs overlap.
c. **Uninformative data** — L=0 and all-gap alignments give `I_T = 1` exactly
   for all 15; 100 identical sites give pairwise-overlapping enclosures and
   UNDECIDED with all 15 surviving.
d. **Signal recovery** — 2000 bp simulated (hand-built JC69 sampler, fixed
   seed 20260723) on `((H,OT),(CO,RN))` with internal x=0.65 (t≈0.32) and
   moderate tips (x=0.8, t≈0.17): the certified winner must be the generating
   topology.  Runs at its own cap (SIM_CAP = 250000, ~45 min single-threaded).

   **Status: NOT YET PASSING** — at 250,000 box evaluations the
   verdict is UNDECIDED with the correct leader (T11, the generating
   topology) and the correct rival structure (the four topologies sharing
   one true clade rank next; log10 enclosures: T11 lo −4626.5, close-rival
   hi −4592.5; true values measured by float optimization: sup f_T11 −4590.3,
   sup f_rival −4687.5).  The remaining ~34 orders of separation are blocked
   by two identified slacks: (i) the geometric-mean lower bound sits ~26
   orders under I_T11 (Jensen gap at the covered boxes), and (ii) the rivals'
   upper bounds carry ~95 orders of the pointwise convexity gap
   `Σ_c n_c (u_c − ln(1+u_c))` at coarse-box argmax vertices — it decays
   quadratically as |u_c| shrinks with refinement, so a several-fold larger
   cap, or a next-order upper bound (e.g. `ln(1+u) ≤ u − u²/(2(1+ū))` with a
   rigorous non-vertex maximization), closes it.  All other selftests pass;
   the enclosures themselves are certified regardless (selftest a brackets
   exact rationals with the same bound stack).
e. **Determinism** — two CLI runs on the same input produce identical JSON
   modulo wall time.

## 9. Float inventory

Floats appear in exactly two heuristic places — heap priorities use
integer log2 surrogates (no floats), and the §3.4 argmax shortlist uses a
float pass with a certified error radius; neither affects the validity of
any certified bound.  JSON log10/posterior fields are floats with outward
slack as described in §6.
