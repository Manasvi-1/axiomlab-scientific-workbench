# RIGOR_FREE_KAPPA — the free-kappa R2 enclosure for HKY85

Code: `phyloexact/lanes/free_r2.py` (this directory).  Pinned engine
files used, READ-ONLY and sha-verified before any compute:
`pins/phylo_r2_enclosure/enclosure_v3.py` (per-box forms), the
`enclosure_v2.py` and `enclosure.py` it imports, `RIGOR_V3.md`.

## 0. Target and scope

    Z = ∫_0^∞ Z(κ) p(κ) dκ,      Z(κ) = ∫_{(0,1)^5} L(u; κ) du,

L(u; κ) = ∏_sites P(col | u, κ) the HKY85 quartet likelihood at the exact
rational base frequencies π (1/4 each, or the rationalized ML point),
NCAT = 1; branch prior t_e ~ iid Exp(4/3) absorbed exactly by
u_e = exp(−4t_e/3); κ prior p = LogNormal(µ = 1, σ = 5/4) in ln κ (the
zoo's declared prior).  SCOPE: κ is the only free substitution parameter;
π is part of the model the certificate names.  Nothing here is claimed
for π free, for GTR, or for rate heterogeneity (see MODELS.md for the
cost walls by count).

## 1. Register split

FLOAT (placement only): the quantile grid that places the κ-box
endpoints (the endpoints themselves are then exact rationals), the
per-box MAP/Hessian presplit of the u-box containing the float MAP,
scheduling priorities (which κ-box, which u-box to split next), the stop
test.  If every float heuristic were wrong the enclosure would still be
valid (only wider).
RIGOROUS: the κ tiling identity (exact Fractions), the exponent
intervals (exact Fractions), every transition-matrix and derivative
ball, every per-box enclosure (v3's forms), the u-partition identity per
κ-box (exact Fractions, mandatory), the prior masses (arb balls bounded
outward to exact rationals), the assembled total (exact rationals), the
label test (exact).

## 2. Bound chain

(1) κ TILING.  Boxes [κ_0 = 0, κ_1], [κ_1, κ_2], …, [κ_n, ∞) with exact
    rational κ_k, checked at assembly by `tiling_identity` (first
    endpoint 0, last ∞, consecutive endpoints shared, κ_k ≤ κ_{k+1});
    a point box κ_k = κ_{k+1} is allowed (mass 0).  Then
        Z = Σ_j ∫_{box j} Z(κ) p(κ) dκ                      (exact).

(2) PER-BOX UNIFORM ENCLOSURE.  If [Z_lo^j, Z_hi^j] ∋ Z(κ) for EVERY κ in
    box j, and [m_lo^j, m_hi^j] ∋ m_j = ∫_{box j} p, then with all
    quantities ≥ 0,
        Σ_j m_lo^j Z_lo^j  ≤  Z  ≤  Σ_j m_hi^j Z_hi^j            (exact),
    computed in exact rationals.  Z_lo^j is clamped at 0 and Z_hi^j at 1
    (0 ≤ L ≤ 1, volume 1).  R2 iff the left side is positive (SPEC rule 3).

(3) THE UNIFORM ENCLOSURE OF Z(κ) OVER A κ-BOX is v3's box path run on the
    u-cube with transition-matrix balls that hold over (u-box) × (κ-box):
    RIGOR_V3 §2(2)–(7) is an argument for ONE integrand L(·; κ) at a time,
    and nowhere uses how the balls P, dP/dx, d²P/dx² were produced — only
    that, on a u-box X, each ball contains the true entry for every u ∈ X.
    Fix any κ* in the κ-box.  Our balls contain the entries at (u, κ*)
    for every u ∈ X (lemmas 1–3 below), so every v3 step (site jets over
    the box and at the exact u-midpoint, the Hessian balls, the corner-
    monotone positivity refinement, the second-order centered form with
    its exactly integrated per-axis quadratics, the ρ₂ envelope, the plain
    clamped enclosure, the intersection) yields a ball containing
    ∫_X L(u; κ*) du.  Summing over the exact u-partition (identity gated,
    v3 §2(1)) and adding the analytic strip interval gives
    [mid ± rad] ∋ Z(κ*).  κ* was arbitrary: the ball is uniform over the
    κ-box.  (The point-jet balls at the u-midpoint are balls over κ too;
    v3's `_iqe` is stated for every g* in the gradient ball, and c_e =
    mid(H_ee) is a chosen dyadic with the variation charged to ρ₂, so a
    κ-wide gradient/Hessian ball costs width, never validity.)

    Lemma 1 (closed form).  For HKY85 with Q_ij = s_ij π_j, s = (1,κ,1,1,κ,1),
    normalized to −Σ π_i Q_ii = 1, with Π_j = π_R (j ∈ {A,G}) or π_Y
    (j ∈ {C,T}), c₁ = π_Aπ_G + π_Cπ_T, c₂ = π_Rπ_Y, β = 1/(2(κc₁ + c₂)):
        P_ij(t) = A_ij + B_ij e^{−βt} + C_ij e^{−β(1 + Π_j(κ−1)) t},
        A_ij = π_j;  i = j: B = π_j(1/Π_j − 1), C = (Π_j − π_j)/Π_j;
        transition i ≠ j: B = π_j(1/Π_j − 1), C = −π_j/Π_j;
        transversion: B = −π_j, C = 0.
    A, B, C are exact rationals in π and do not depend on κ.  Verified
    symbolically (dP/dt = PQ and P(0) = I as exact sympy identities at a
    rational π) and numerically against the matrix exponential (gate V34
    re-runs the arb overlap check against `arb_mat.exp` and the float
    check against scipy at random points).  In u = e^{−4t/3}:
    e^{−λt} = u^{3λ/4}, so P = A + B u^{e₁} + C u^{e₂,j} with
    e₁ = 3β/4, e₂,j = 3β(1 + Π_j(κ−1))/4.

    Lemma 2 (exponent intervals).  β(κ) and λ₂,j(κ) = β(κ)(1 + Π_j(κ−1))
    are Möbius functions of κ (ratios of affine functions whose
    denominator 2(κc₁ + c₂) is positive on [0, ∞)); a Möbius function is
    monotone on any interval avoiding its pole, so on a κ-box the range
    is exactly [min, max] of the two endpoint values, computed as
    Fractions; κ = 0 and κ = ∞ take the exact limits (β → 0,
    λ₂,j → Π_j/(2c₁)).  The exponent balls E₁, E₂,j are the arb hulls of
    the exact endpoints.

    Lemma 3 (power ranges and the corner scheme).  For 0 < u ≤ 1, u^e is
    monotone in u for fixed e and monotone (decreasing) in e for fixed u.
    (a) Over a rectangle [u_a, u_b] × [e_lo, e_hi] the range of u^e is the
    hull of the four corner values (a function monotone in each variable
    separately attains its extremes at corners: sup = max over the two
    u-corners of a monotone function of e, each attained at an e-corner;
    likewise inf).  This holds for exponent intervals of either sign
    (used for u^{e−1}, u^{e−2}).  The code's `_upow_range` is this hull,
    with the four corners evaluated as arb balls of exact rationals.
    (b) For fixed u, P_ij = A + B u^{e₁} + C u^{e₂} is monotone in e₁ and
    in e₂ separately, so its range over the exponent rectangle
    [e₁]×[e₂,j] — which contains the κ-box's (e₁(κ), e₂,j(κ)) curve — is
    the hull of its values at the rectangle's corners, where the
    exponents are exact rationals.  (c) At an exact exponent pair the
    range over u ∈ [u_a, u_b] of f(u) = a u^{e₁} + b u^{e₂} is the hull of
    f(u_a), f(u_b) when the sign of f′(u) = a e₁ u^{e₁−1} + b e₂ u^{e₂−1}
    is certified over the interval (f monotone), else the hull of the
    two per-term ranges (a) union the endpoint values (valid; looser).
    In the code every endpoint power u_a^e, u_b^e the corner scheme takes
    is memoized BY THE EXACT VALUE of the exponent (a Fraction), never by
    an object identity: an id()-keyed memo of freed temporaries returns
    the power of another exponent and the sign test lies — when CPython
    recycles the id, which the allocator's state decides.  Gate V34(b)
    plants that defect's CLASS deterministically (a memo that conflates
    distinct exponents by construction, keyed by the endpoint alone)
    and must see it; the id()-keyed memo itself runs there as an
    un-gated diagnostic.
    `_pmats_free` composes (b) and (c); `_dmats_free` uses (a) termwise:
    t-chart D₁ = −λ₁ B u^{e₁} − λ₂,j C u^{e₂,j}, D₂ = λ₁² B u^{e₁} +
    λ₂,j² C u^{e₂,j} (from dP/dt = −λ B e^{−λt} …, an identity of the
    closed form); u-chart D₁ = B e₁ u^{e₁−1} + C e₂,j u^{e₂,j−1},
    D₂ = B e₁(e₁−1) u^{e₁−2} + C e₂,j(e₂,j−1) u^{e₂,j−2}, with λ, e the
    κ-box balls of lemma 2.  Every factor is a ball containing its true
    value at every (u, κ) of the box, so the products and sums are.

(4) PRIOR MASSES.  m_j = Φ((ln κ_{j+1} − µ)/σ) − Φ((ln κ_j − µ)/σ) with
    Φ(x) = (1 + erf(x/√2))/2, evaluated as arb balls at 256 bits (arb's
    log and erf are certified) from the exact endpoints; Φ(0⁺) = 0 and
    Φ(∞) = 1 are taken exactly for the tail boxes.  The ball is bounded
    outward to exact rationals [m_lo, m_hi], clamped to [0, 1].  The
    telescoping identity Σ_j m_j = 1 holds exactly by (1); the code also
    records that the ball sum contains 1 (a consistency receipt, not a
    bound).

(5) ASSEMBLY.  Per κ-box: v3's exact integer-shift assembly
    (`v2._assemble`) of the leaf balls, plus the analytic strip interval
    [0, 1 − (1 − 2^{−400})^5] in exact rationals (v1 proof), after the
    u-partition identity (`v3.partition_gate`) PASSED for that κ-box —
    a failed identity on any κ-box raises and no bound is emitted.  Then
    (2) in exact Fractions.  The certificate embeds every κ-box leg
    (exact endpoints, exact mass bounds, exact Z bounds, leaf count, the
    box's partition gate) so `px.verify_certificate` recomputes the total
    from the legs, recomputes the masses from the endpoints, and checks
    the tiling — it cannot re-run the u-subdivisions (the same limit as
    every stage-2 certificate: a narrower enclosure is not detectable
    without a second reference).

## 2b. An exact oracle for Z(κ) at a rational κ

At an exact rational κ the exponents e₁, e₂,j are rationals and every
transition entry is A + B u^{e₁} + C u^{e₂,j}; the quartet likelihood is
a sum over the two internal nodes' states per site of a product over the
five edges, and each edge's factor is a product over sites of such
entries — a finite sum of monomials u^E with rational E, so
∫₀¹ u^E du = 1/(E + 1) integrates it exactly.  `exact_Z_at_kappa` sums the
16^N internal-state assignments (N ≤ 5) in exact Fractions: an oracle
for Z(κ) independent of the interval layer (no ball, no sign test, no
corner scheme), which at κ = 1, π = 1/4 must equal the exact JC69 R1
value (a Fraction identity the gate asserts).

## 3. What the gate checks (V34)

(a) the closed form: arb overlap with `arb_mat.exp(Q t)` at exact rational
(κ, π, u) points and agreement with scipy's expm to 1e-10; row sums
contain 1; (b) the exponent intervals contain interior values (exact
Fractions); box balls CONTAIN (arb containment) the point balls at
interior (κ, u) samples on several boxes for P, D₁, D₂ in both charts,
and the u-derivative agrees with a finite difference; the
transition-entry containment leg: on u-boxes straddling the interior
extremum u* = (−B e₁ / (C e₂))^{1/(e₂ − e₁)} of a transition entry
(where the sign of f′ changes inside the box, so lemma 3(c)'s sign test
decides the branch) the layer's ball contains the closed form at exact
(κ, u) points (u* included, as 512-bit balls), and two planted defects —
a memo that conflates distinct exponents (keyed by the endpoint alone:
the class of the id()-keyed memo the lane once carried, deterministic
on every host, its collision asserted on the fixture), and the tight
branch taken without a certified sign — fail the same leg, the
id()-keyed memo itself an un-gated diagnostic; (c) exact rational
containment of Z(κ) at π = (3/10, 1/4, 1/5, 1/4), where the sign test
matters: the point box κ = 2 contains the exact Z(2) of §2b two-sided
(0 < Z_lo ≤ Z ≤ Z_hi) at the gate's point budget, and the box [3/2, 3]
contains the exact Z(κ) at κ = 3/2, 2, 5/2, 3 two-sided at a
verifier-controlled leaves budget with no clock (the driver's
refinement order is deterministic, so the partition reached is a
property of the box and the budget, not of the host; the gate counts
the leaves from the returned partition and re-runs the partition
identity on it, and a lower endpoint of 0 or a partition short of the
budget fails on every host); the JC limit — the point box κ = 1 and the
box [99/100, 101/100] at π = 1/4, where e₁ = e₂ and the sign test is
single-term — contains the exact JC69 R1 value two-sided;
(d) the front door with the label law, the certificate fields,
`verify_certificate`, and a tamper battery (mass, endpoint/tiling, total,
register, the lane identity sha, a lane-file swap by name, an identity
swap to the pinned v3 engine, the recorded v3 sha, the rigor sha, the
free-parameter claim); (e) the R3 plug-in of the same model;
(f) refusals by name (κ + π free and GTR+Γ4 free with the cost wall by
count; the 'ml' π mode on data lacking a base; `n_kappa` on other routes
or malformed).

## 4. Known limits (stated, not hidden)

* Width has an intrinsic floor per κ-box: the variation of Z(κ) across
  the box.  More κ-boxes lower the floor at the cost of one u-run each.
  No measured width or wall for this lane ships as a receipt; the gate
  prints its widths in the validation report.
* The κ-interval gradient/Hessian balls are wider than at a pinned point
  (true κ-variation plus the dependency loss of interval arithmetic
  between the u^{e₁} and u^{e₂} terms in the derivative matrices), which
  slows convergence relative to the pinned-point v3 run; validity is
  unaffected.
* The driver has no crash-safe log; a run either completes and assembles
  through the gates or emits nothing.
