# RIGOR_JCR_R2.md — R2 register: enclosure semantics for `jcr_r2.py`

Every number this lane reports as an enclosure is a claim of the form

    the exact real value Z satisfies  |Z - mid| <= rad,

with `mid`, `rad` exact rationals assembled from arb balls. This file states
the argument step by step and names every library contract it relies on.
The enclosure is two-sided by construction; the delivered register is
nevertheless labeled by measurement (SPEC rule 3): 'R2' iff the certified
lower endpoint mid − rad is positive, 'R2-one-sided' otherwise.

Background contract (the same one `pins/phylo_r2_enclosure/RIGOR.md` uses):
FLINT/arb ball arithmetic is inclusion-isotonic — every arb operation on
balls returns a ball containing the image of every point of the input
balls. This lane relies on the following arb operations and nothing else:
scalar `+ − × /`, integer powers `**`, `arb.legendre_p_root(n, k,
weight=True)` (a ball certified to contain the k-th root of the degree-n
Legendre polynomial and a ball certified to contain its Gauss–Legendre
weight), `arb_mat` multiplication (each entry of the product is a ball
containing the corresponding dot product for every choice of entries in
the input balls), and `arb_poly` multiplication, integer powers,
`integral()` and evaluation — arb's polynomial arithmetic is ball
arithmetic coefficient by coefficient: each output coefficient is a ball
containing the corresponding coefficient of the product (power,
antiderivative, value) of any polynomials whose coefficients lie in the
input balls.

---

## Object

Model JC+R with r integer rate classes (MODELS.md entry): unrooted quartet
12|34, edges e1..e4 pendant and e5 internal, uniform root, JC69 in the
x-parameterization P_same(x) = (1+3x)/4, P_diff(x) = (1−x)/4. A class-j
site (j = 1..r) has every spectral variable exponentiated, x_e → x_e^j.
Priors: x_e ~ U(0,1) iid on the 5 edges; weights w = (w_1..w_r) ~
Dirichlet(1,..,1), the uniform (proper) distribution on the simplex
{w_j ≥ 0, Σ w_j = 1}. With u_c the count of fold class c (Σ u_c = N; folding
is valid because the mixture inherits the full S4 relabeling symmetry of
JC69, MODELS.md), the per-site likelihood and the evidence are

    p_c(x, w) = Σ_j w_j q_c(x_1^j, …, x_5^j),
    Z = ∫_simplex ∫_[0,1]^5 ∏_c p_c(x, w)^{u_c} dx dDir(w),

where q_c(y) = (1/4) Σ_{a,b} ∏_e P_e(·,·) is the plain JC69 pattern
probability of a representative of class c at edge variables y — a sum over
the two internal states of products in which each edge factor appears
exactly once, each factor affine in its own y_e. Hence q_c is multilinear
(degree ≤ 1 in each y_e), and q_c(x^j) has degree ≤ j in each x_e.

## Step 1 — the weight simplex in stick-breaking coordinates (exact)

For r ≥ 2 write, for v = (v_1..v_{r−1}) ∈ [0,1]^{r−1},

    w_1 = v_1,  w_j = v_j ∏_{i<j} (1−v_i)  (2 ≤ j ≤ r−1),
    w_r = ∏_{i≤r−1} (1−v_i).

This maps the open cube bijectively onto the open simplex (the inverse is
v_j = w_j / (1 − w_1 − … − w_{j−1})). The Jacobian matrix
∂(w_1..w_{r−1})/∂(v_1..v_{r−1}) is lower triangular with diagonal entries
∏_{i<j}(1−v_i), so |det| = ∏_{j=1}^{r−1} (1−v_j)^{r−1−j}. The uniform
distribution on the simplex has density (r−1)! with respect to Lebesgue
measure in the coordinates (w_1..w_{r−1}) (the simplex has volume
1/(r−1)!), therefore

    dDir(w) = (r−1)! ∏_{j=1}^{r−2} (1−v_j)^{r−1−j} dv        (exact)

(the exponent of the last factor, j = r−1, is zero). Sanity: r = 2 gives
dw_1 = dv_1 on [0,1]; r = 3 gives 2(1−v_1) dv_1 dv_2, total mass 1.

Every w_j is affine in each v_i separately, so each site factor p_c(x, w(v))
is affine in each v_i, and the N-site product has degree ≤ N in each v_i.
Multiplied by the Jacobian factor, the integrand has degree ≤ N + (r−1−j)
in v_j for j ≤ r−2 and degree ≤ N in v_{r−1}. The change of variables
turns Z into an integral of a POLYNOMIAL over the cube [0,1]^5 × [0,1]^{r−1}.
At r = 1 the simplex is a point (w = 1) and Z is the plain JC69 integral.

## Step 2 — degree in the branch variables

Each site factor p_c(x, w) is a polynomial of degree ≤ r in each x_e
separately (a w-combination of q_c(x^j), j ≤ r), so the N-site product has
degree ≤ rN in each x_e separately, with coefficients polynomial in v.

## Step 3 — the branch quadrature identity

n-point Gauss–Legendre integrates polynomials of degree ≤ 2n−1 exactly.
With n = ⌈(rN+1)/2⌉ nodes per branch axis (so 2n−1 ≥ rN) the tensor rule
applied axis by axis (Fubini; every partial integral of a polynomial is a
polynomial of the same per-variable degrees in the remaining variables) is
an ALGEBRAIC IDENTITY for the x-integral at every fixed v:

    ∫_[0,1]^5 L(x, v) dx = Σ_{i1..i5} ω_{i1}···ω_{i5} L(t_{i1}, …, t_{i5}, v),

with the mathematically exact nodes t_i and weights ω_i on [0,1]. There is
no quadrature truncation term. The same identity, with m_j = ⌈(N+r−j+1)/2⌉
nodes (2m_j − 1 ≥ N + r−1−j), integrates the outer stick variables
v_1..v_{r−2} exactly.

## Step 4 — the last stick variable is integrated exactly in `arb_poly`

At fixed branch nodes and fixed outer-stick nodes, write the site factor as
an affine polynomial in v := v_{r−1}: p_c = A_c + B_c v with

    A_c = Σ_{j≤r−2} w_j q_c(t^j) + P q_c(t^r),   B_c = P (q_c(t^{r−1}) − q_c(t^r)),
    P = ∏_{i≤r−2} (1−v_i)   (P = 1 at r = 2, where w = v_1 and p_c = q_c(t^2) + (q_c(t) − q_c(t^2)) v).

Then F(v) = ∏_c (A_c + B_c v)^{u_c} is a polynomial of degree N in v and

    ∫_0^1 F(v) dv = G(1) − G(0) = G(1),   G = the antiderivative with G(0) = 0.

The lane forms F by `arb_poly` powers and products of the affine factors,
takes `F.integral()` and evaluates it at 1. By the coefficientwise
inclusion property of arb polynomial arithmetic, every coefficient ball of
F contains the true coefficient for every choice of (A_c, B_c) in their
balls, the antiderivative's coefficients (c_k/(k+1)) likewise, and the
evaluation at 1 (a ball sum of the coefficient balls) contains
∫_0^1 F(v) dv. No approximation enters: the integral of a degree-N
polynomial is computed from its coefficients.

## Step 5 — certified nodes and weights

`arb.legendre_p_root(n, k, weight=True)` (FLINT
`arb_hypgeom_legendre_p_ui_root`) returns balls certified to contain the
exact k-th node and its GL weight on [−1,1]; the affine transfer to [0,1]
((x+1)/2, w/2) is ball arithmetic. The outer-stick weights carry the
Jacobian factor (1−v_j)^{r−1−j} evaluated on the node ball, and the overall
(r−1)! is an exact integer. Node counts are never reduced below the
identity's requirement (asserted at the driver: 2n−1 ≥ rN).

## Step 6 — ball evaluation of the identity's right side

Every quantity on the value path is an arb ball at the working precision
(128 bits by default): the node powers t_i^j, the per-node same/diff
factors, the leaf-pair tables, the per-grid-point site values q_c(t^j)
(the stage-1 JC worker's form (1/4) Σ_b W_b D_b with the internal-state
messages W and D — at r = 1 evaluated scalar by scalar in the stage-1
worker's order, at r ≥ 2 as one certified `arb_mat` product per (j, class)
over the whole (i3, i4) grid, the 1/4 folded into the D table), the affine
coefficients A_c, B_c, the polynomial F, its integral, and the weighted
sums over the grid. Reordering, vectorizing or caching only reuses ball
sub-expressions; containment is preserved under any evaluation order.
Hence the sum computed for each (i1, i2) task is a ball containing that
task's exact partial sum of the identity's right side, and the sum over
tasks contains Z.

At r = 1 no weight integral exists and the worker's tables and operation
order coincide with the pinned stage-1 JC worker
(`pins/phylo_r2_enclosure/enclosure.py`, `_w_init` / `_w_pair`): the r = 1
enclosure IS the JC69 stage-1 enclosure, endpoint for endpoint (gate V32).

## Step 7 — lossless assembly, exact endpoints, label by measurement

Each task ships its ball as exact dyadic integers (`man_exp` of midpoint
and radius, both exact in arb). The parent assembles mid = Σ mid_i,
rad = Σ rad_i in exact fmpq; the certificate's Z_lo = mid − rad and
Z_hi = mid + rad are exact rationals; the float log views are derived from
them and never feed a claim. The register is read off the exact lower
endpoint: 'R2' iff Z_lo > 0. The exact cross-check available inside the
exact JC+R micro envelope (the pinned micro engine's rational, gate V32 and
`px.verify_certificate`) is a test of the implementation, not part of the
argument: outside that envelope the enclosure rests on Steps 1–7 alone.

## What is NOT certified, and the wall

Nothing on the value path is a float. The only non-rigorous quantities are
wall-clock and grid-size figures used for admission (the router's
`jcr_r2_feasible`: the certified grid n^5 × ∏ m_j must not exceed the
stage-1 grid ceiling 76^5). The wall is cost, not rigor: the branch grid
grows as ⌈(rN+1)/2⌉^5, i.e. (N+1)^5 at r = 2 — measured walls per (N, r)
are recorded in the shipped receipt `pins/jcr_r2_measure/JCR_R2_MEASURE_ladder.json`
(sha-pinned, verified by gate V36; MODELS.md cites it). Working precision only affects
the width, never the validity; relative widths at 128 bits are far below
anything a downstream comparison can resolve.
