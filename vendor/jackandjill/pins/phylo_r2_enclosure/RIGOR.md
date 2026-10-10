# RIGOR.md — R2 register: enclosure semantics for `enclosure.py`

Every number this tool reports as an enclosure is a claim of the form

    the exact real value V satisfies  |V - mid| <= rad,

with `mid`, `rad` exact dyadic/rational numbers assembled from arb balls.
This file states the argument step by step for both stages and flags every
place where a non-rigorous quantity appears (none is on the enclosure path).

Background contract used throughout: FLINT/arb ball arithmetic is
*inclusion-isotonic* — every arb/acb operation on balls returns a ball
containing the image of every point of the input balls; `arb_mat.exp` is a
certified matrix exponential; python-flint comparisons (`<`, `>`) between
balls return True only when the relation holds for ALL points of the balls
(certain-comparison semantics). We rely on nothing else from the library.

---

## Stage 1 — JC69 quartet evidence (the gate)

**Object.** Z = ∫_{[0,1]^5} L(x) dx with L(x) = ∏_c s_c(x)^{w_c}, where the
product runs over the JC fold classes of the alignment columns, w_c are the
class counts (Σ w_c = N sites), and s_c is the pattern probability of a
class representative (folding is valid under JC because the transition
matrix and the uniform root distribution are invariant under simultaneous
relabeling of the 4 states, so every column in a class has the same
probability; the computed class counts were checked against the counts
in the R1 exact record) under the x-parameterization P_same = (1+3x)/4,
P_diff = (1-x)/4, uniform root, on the 5-edge unrooted quartet. Uniform
prior on [0,1]^5, so Z is the marginal likelihood.

**Step 1 (degree bound).** For one site, the pattern probability is
(1/4) Σ_{a,b} ∏_e P_e(·,·), a sum over the two internal states of products
in which *each edge factor appears exactly once* and each factor is affine
in its own x_e. Hence each per-site probability is multilinear (degree ≤ 1
in each variable), and L is a polynomial of degree ≤ N in each variable
separately (N = 68 for trnaq).

**Step 2 (quadrature identity).** n-point Gauss–Legendre integrates
polynomials of degree ≤ 2n−1 exactly. Applied axis by axis (Fubini; the
partial integrals of a polynomial are again polynomials of per-variable
degree ≤ N in the remaining variables), the tensor-product GL rule with
n = ⌈(N+1)/2⌉ = 35 nodes per axis satisfies

    Z  =  Σ_{i1..i5} w_{i1}···w_{i5} · L(t_{i1},…,t_{i5})     (identity)

with mathematically exact nodes/weights. This is an algebraic identity,
not an approximation — there is NO quadrature truncation error term.

**Step 3 (certified nodes/weights).** `arb.legendre_p_root(n,k,weight=True)`
(FLINT `arb_hypgeom_legendre_p_ui_root`) returns balls certified to contain
the exact node and GL weight. Affine transfer to [0,1] in ball arithmetic.

**Step 4 (ball evaluation).** The entire 52,521,875-term sum is evaluated in
arb ball arithmetic (128-bit working precision) with subtree message
caching (caching only reorders/reuses *ball* subexpressions; containment is
preserved under any evaluation order). The result ball contains the exact
value of the identity's right side, i.e. contains Z.

**Step 5 (lossless assembly, exact gate).** Each worker's partial sum ball
is shipped as exact dyadic integers (`man_exp` of midpoint and radius —
both exact in arb). The parent assembles mid = Σ mid_i, rad = Σ rad_i in
exact fmpq. The gate containment test

    |Z_exact_rational − mid| ≤ rad

is a comparison of exact rationals: no floating point of any kind is on
the verdict path. `Z_exact` is the reference exact rational (188/302-digit
numerator/denominator) from the independent R1 prime-reconstruction
pipeline (its exact-rational reference record, not shipped; two disjoint prime sets).

**Result (prec=128):** all three trnaq
topologies GATED — exact rational contained; relative width ≈ 1.8e-35
(12|34), 1.2e-35 (13|24), 6.6e-36 (14|23).
Reported logZ enclosures agree with the independent 50-digit reference values.

---

## Stage 2 — GTR+Γ quartet evidence

**Model (fixed rational GTR point).**
π = (3/10, 1/4, 1/5, 1/4), exchangeabilities s = (2,8,1,3,10,1)
(AC,AG,AT,CG,CT,GT), Q_ij = s_ij π_j (i≠j), zero row sums, normalized so
−Σ_i π_i Q_ii = 1. All entries exact fmpq. Rate heterogeneity: discrete
Gamma, NCAT = 4 equal-weight categories, shape α = 1/2, Yang-1994
*mean-category* rates. Branch prior: t_e ~ iid Exponential(rate 4/3).
Root frequencies π (reversible ⇒ root placement immaterial).

**Step 0 (change of variables — exact).** With u = exp(−4t/3):
P(u ≤ v) = P(t ≥ −(3/4)ln v) = exp(−(4/3)·(3/4)·(−ln v)) = v, so
t ~ Exp(4/3) ⟺ u ~ U(0,1). Hence
Z = ∫_{[0,1]^5} L_GTR(t(u)) du, t(u) = −(3/4) log u — the same unit cube,
no truncation of the branch-length domain and no Jacobian approximation
(the substitution is the exact inverse-CDF map). This is also exactly the
prior for which the stage-1 x-parameterization is the JC special case.

**Step 1 (category rates are enclosed, not assumed).** Bin edges c_k solve
P(α, α c_k) = k/4 for the regularized lower incomplete gamma P. We bracket
each c_k by bisection on exact rationals where each step moves an endpoint
only when arb's certain-comparison proves the CDF inequality; the final
bracket [lo,hi] therefore certainly contains c_k. The mean-category rates
r_k = 4·(P(α+1, α c_k) − P(α+1, α c_{k−1})) (c_0 = 0, c_4 = ∞; identity
∫_0^x s·gamma_pdf(s) ds = (α/β)·P(α+1, βx) with β = α) are then evaluated
on the bracket balls in arb. The likelihood below uses these balls, so the
final enclosure holds for the model with the *exact* Yang rates.

**Step 2 (transition matrices).** For an interval u ∈ [a,b] ⊂ (0,1]:
t(u) is monotone, so T = [−(3/4)log b, −(3/4)log a] is enclosed by the
union of the endpoint images (evaluating log on the wide ball itself is
avoided — outward rounding could push it below 0). P = exp(Q r_k T) via
`arb_mat.exp` (certified). Two entrywise intersections tighten but never
lose containment: P entries ∈ [0,1] (P(t) is stochastic for all real
t ≥ 0), and (QP) entries ∈ [−CQ, CQ] with CQ = max_i Σ_j |Q_ij| = 2
max_i |Q_ii| (|(QP)_ij| ≤ Σ_l |Q_il| P_lj ≤ Σ_l |Q_il| since P_lj ≤ 1).
Derivatives: dP/dt = r_k Q P exactly, and du-chain factors dt/du = −3/(4u)
are enclosed by endpoint monotonicity. All per-interval matrices are
memoized; memoization only reuses identical ball computations.

**Step 3 (site values and gradients over a box).** Pattern probabilities
(distinct columns — no JC folding, which would be invalid under GTR) are
assembled by pruning: p = (1/4)Σ_k Σ_{a} π_a P1[a,c1] P2[a,c2] Σ_b
P5[a,b] P3[b,c3] P4[b,c4], with gradient components obtained by replacing
one factor by its u-derivative (product rule; each edge depends on exactly
one u_e). Evaluated on box balls, every output ball contains the pointwise
value/partial for EVERY u in the box (inclusion isotonicity). Each site
value ball is intersected with [0,1] (it is a probability).

**Step 4 (per-box integral enclosure).** Two independent enclosures of
∫_box L du are intersected (both always valid; intersection of enclosures
is an enclosure):

*(a) plain form:* vol(box) · (∏_s p_s^{w_s} ∩ [0,1]).

*(b) log-space mean-value form* (used when every site ball is certified
positive): let ℓ(u) = log L(u) = Σ_s w_s log p_s(u), m the exact dyadic
midpoint, δ = u − m, h_e the half-widths. The gradient balls
G_e ⊇ {∂_e ℓ(x) : x ∈ box} are G_e = Σ_s w_s (∂_e p_s-ball)/(p_s-ball)
(a quotient of balls contains all matched-point quotients). Fix the exact
dyadic g_e = mid(G_e). By the mean value theorem along the segment m→u
(box is convex, ℓ real-analytic there since all p_s > 0):

    ℓ(u) = ℓ(m) + ∇ℓ(ξ_u)·δ  ∈  ℓ(m) + g·δ ± ρ,   ρ = Σ_e rad(G_e)·h_e ,

because |∇ℓ(ξ_u)·δ − g·δ| ≤ Σ_e |∂_eℓ(ξ_u) − g_e| h_e ≤ Σ_e rad(G_e) h_e.
Exponentiating and integrating (the linear exponential integrates in
closed form per axis, ∫_{−h}^{h} e^{gx} dx = 2h·sinh(gh)/(gh)):

    ∫_box L du  ∈  L(m) · vol(box) · ∏_e sinh(g_e h_e)/(g_e h_e) · e^[−ρ,ρ]

where L(m) is the ball value at the exact midpoint and e^[−ρ,ρ] is the arb
exponential of the symmetric ball. Every factor is a ball operation. The
first-order variation of ℓ across the box — the term that makes naive
interval evaluation of a 68-site product useless — is integrated exactly;
only the deviation ρ = O(h²) costs width, and it is *additive over sites*
(no product-of-sites amplification). This is the step that makes 5-D
subdivision converge at product-likelihood scale.

**Step 5 (tail strip).** The region ∪_e {u_e < 2^-400} has measure
1 − (1 − 2^-400)^5 ≤ 5·2^-400, and 0 ≤ L ≤ 1 everywhere, so its
contribution is enclosed by [0, 5·2^-400], added as an interval. All
evaluated boxes live in [2^-400, 1]^5, where t(u) is finite.

**Step 6 (partition and assembly).** The initial cells exactly partition
[2^-400,1]^5 (exact dyadic endpoints); each split replaces a box by its two
exact halves; each leaf is evaluated once (id-keyed). Leaf contribution
balls are shipped as exact dyadic integers and summed by exact integer
shift-accumulation; mid/rad are exact rationals. logZ endpoints are
computed from the exact rational interval via arb at 256 bits (log is
monotone; endpoint images are unioned).

**Step 7 (what floats are allowed to touch).** Heap priorities, split-dim
scores, and the pass-2 skip cutoff `lcut` are floats. They decide only
*which* boxes get refined and which boxes skip the (more expensive)
log-space pass, i.e. how fast the width shrinks — never the validity of a
retained enclosure. A box that skips pass 2 keeps its plain enclosure (a).

**Not certified (and clearly labeled as such):** the numpy/Sobol
importance-sampling cross-check in the stage-2 report
(`logZ_float_IS_check`). It is a smoke test that the enclosure brackets a
plausible value; it plays no role in the enclosure.

**Width honesty.** Stage 2's width is budget-limited (O(h²) per box,
adaptive refinement); the report JSON states the achieved enclosure, leaf
count and wall time. Nothing in the construction changes if the budget
grows — only the width.

---

## Precision notes

Working precision 128 bits (stage 1 relative widths ≈ 1e-35 show rounding
is nowhere near the reported widths); final interval-log conversions at
256 bits. All cross-process transfers are exact integers; there is no
serialization rounding anywhere.
