# phyloexact model registry

Which models the package computes, on which registers, and the mathematical
reason wherever a register is impossible. The register ladder (R0–R3) is
defined in `GUIDE.md`; the router rules are in `SPEC.md`. Every model entering
the package satisfies the contract below or it doesn't enter.

## The contract

1. **Likelihood plug-in**: loglik(X) over the unit-cube parameterization where
   one exists (base-symmetric families), else over the model's natural
   parameter box with the prior transform documented. Vectorized over draws.
   Pattern-compression declared: fold-class (base-symmetric only — enforced by
   flag), site-pattern, or none.
2. **Register declaration**: which rungs this model can be computed on —
   R1 (exact; requires a rationality-lemma reference — no lemma, no R1 claim),
   R2 (enclosure; requires smoothness + a rigor note for the enclosure path),
   R3 (always available via plug-in). The router consumes this declaration;
   claims above the declared register get a scope certificate (the certificate
   names which boundary applies — theorem / envelope / measured wall — and
   what would serve the request instead).
3. **Validation gates**: (a) likelihood cross-check against an independent
   implementation (an established package, or a symbolic/closed-form
   evaluator) to a stated tolerance; (b) special-case reduction gates (e.g.
   K2P→JC at y=x, mixture→JC at R=1, GTR→JC at equal rates/freqs) —
   byte-identical where R1, tolerance-stated otherwise; (c) an entry in
   `px.validate()`.
4. **Adequacy hooks**: the model exposes its sufficient statistics for
   posterior-predictive checks (pattern-class frequencies minimum), so exact/
   certified model checking works uniformly.
5. **Provenance**: primary citation for the model definition (ref-checked, not
   from memory), and the parameter conventions pinned (rate vs mean,
   normalization).

**Missing data, side by side.**  Every QUARTET door (the exact, enclosure and
estimator lanes, the stage-2 routes, PAIL, the adequacy and grading doors,
the large-scale rung's ceilings and its window scan's rows mode) uses ONE
convention: a column carrying a gap or an IUPAC ambiguity code in any row is
DROPPED and the certificate states `N_used` (and `dropped_columns` where the
door reports it); every one of them reads the rows through the one
nucleotide normalisation first (upper-cased, U read as T: an RNA-spelled
alignment is the DNA alignment at every door, the scan included).  Every
door needs at least four taxa and refuses fewer by name.  The
five-taxon certified-ML rung (`px.quintet.adjudicate`, the vendored
sha-pinned engine) does NOT drop such a column: a gap / N / ambiguity code
is MARGINALIZED (the tip's partial likelihood summed over the states the
code admits) and the column counts in the report's `L`.  The two conventions
answer different questions (a sufficient-statistic register versus an ML
ranking) and are stated here so a column count read off one door is never
compared with the other's unawares.

## Capability table

Registers per built-in model. R0 (decidability) is dataset-level and
available for every taxon count 4 ≤ n ≤ `router.R0_N_TAXA_MAX` = 32 (a larger
set is refused by name), so it is not a column; what the model
decides is WHICH R0 register its ties may use — `raw` (any leaf-exchangeable
model: every row below except GM), `folded_k2p` (site likelihood invariant
under the ts/tv-preserving base relabellings: K2P and the JC family) and
`folded` (base-symmetric: JC69, JC-SR4, JC+R) — and the one model-level R0
exclusion (GM) is noted in its entry.

| model | R1 (exact) | R2 (enclosure) | R3 (ESTIMATE: float Monte Carlo, measured calibration, replicate spread on every result) |
|---|---|---|---|
| JC69 | available (quartets to N ≤ 150; under `auto` inside the MEASURED (N, m) envelope `router.JC_AUTO_ENVELOPE` {32: 25, 48: 25, 68: 25, 100: 20, 150: 10} read off `pins/frontier_measure/JC_CPU_MEASURE.json`, the R3 estimate delivered outside it with the measured wall named; `register='R1'` / `target='exact'` at any m) | available | available |
| JC69 + SR4 recoding (`'JC-SR4'`) | available | available | available |
| JC+R integer-rate mixtures (`'JC+R'`, `'JC+R<r>'`) | available at micro scale (measured envelope: r ≤ 2, N ≤ 14 at r=1, N ≤ 8 at r=2; see entry) | available (`lanes.jcr_r2`: certified tensor-GL × exact weight integral, two-sided by construction, label by measurement; grid envelope N ≤ 75 at r=2, N ≤ 28 at r=3, N ≤ 15 at r=4; walls in the shipped receipt the entry cites) | not built-in (a user plug-in runs at R3) |
| K2P (mech domain) | available at micro scale (N ≤ 35 envelope) | not built (the router refuses by name: no K2P enclosure lane; R1 within the envelope or R3) | available — first-class rung with its own calibration key (see below) |
| K3ST (`'K3ST'` = phys domain, `'K3ST-rect'`) | available at micro scale (measured envelope N ≤ 5 on both proven-rational domains; see entry) | not built (declared possible — polynomial integrand) | not built-in (a user plug-in runs at R3) |
| HKY85 (free κ/freqs) | not available — irrational eigenstructure (proof sketch below) | available at the rationalized ML point or at a point the caller pins (`lanes.zoo_r2`, v3 box path; label by measurement; `pinned_point=`); κ FREE under its declared prior with π pinned (`'HKY85-free-kappa'`, `'HKY85-free-kappa-mlpi'`; `lanes.free_r2`, label by measurement — see "Free-parameter R2" below); κ + π free refused with the cost wall by count | available |
| GTR+G (pinned parameter point) | not available — same obstruction | enclosure at the pinned rational point by the v3 box path; the label (R2 / R2-one-sided) follows the lower endpoint the budget closed — one-sided at the two budgeted receipts' budgets and two-sided at [−47.684, −47.537] (width 0.147 nats) on the 12-site battery fixture in the long-run assembly receipt, the exact assembly of a long checkpointed run at the pinned point, and two-sided at [−255.837, −255.636] (width 0.200 nats) on the pinned tRNA-Gln quartet in the long-run assembly receipt of that quartet, the same exact assembly of a long checkpointed run at the pinned point (GUIDE, R2 section; `pins/r2_measure/`) | available at the pin |
| GTR+Γ4 Yang (free rates/freqs/α) | not available — same obstruction | available at the rationalized ML point or at a point the caller pins (`lanes.zoo_r2`, v3 box path, NCAT = 4; label by measurement; `pinned_point=`); the free-parameter integral is refused with the cost wall by count (no interval spectral layer over an exchangeability box; 13-dimensional partition) | available |
| GM (general Markov, Barry–Hartigan) | not available at production scale — the 16^K wall (see entry) | not available — refused with the cost wall by count: a plain interval enclosure over the 63-cube tightens only once every axis has been narrowed, and that takes at least 2^63 boxes (the argument is in the entry) | WITHHELD in this release (the collapsed-SMC lane exists but its point has no derivable cross-build reproduction law: `px.evidence(..., 'GM', register='R3')` refuses by name, and the R1 / R2 refusals name no register of this package — see entry and GUIDE) |

Where an R1 cell says "not available", the reason is a proven class
obstruction, not a missing feature: HKY85, GTR+G, and GTR+Γ4 are not
group-based, their transition probabilities involve irrational eigenstructure,
and no rationality lemma exists for them — the evidence is not a rational
number, so there is nothing for an exact-Fraction register to return.
Requesting R1 anyway returns a scope certificate naming the obstruction.

K2P variants: `'K2P'` is the mech domain (default); `'K2P-rect'` is an
explicit opt-in certification rectangle that is unphysical in part (Z may
legitimately be negative there); `'K2P-gate'` is the JC projection. K3ST
variants: `'K3ST'` (= `'K3ST-phys'`) is Lebesgue on the physical image of
the rate-time orthant in the three spectral variables (the K3ST analogue of
the K2P mech domain; volume 1/4 per edge); `'K3ST-rect'` is the explicit
opt-in (0,1)^3 certification rectangle (unphysical in part; Z may be
negative). See `GUIDE.md`. Forced ties for the K2P class come from the R0 `folded_k2p`
register (columns identified up to the D4 relabellings that preserve the
purine | pyrimidine partition), the same symmetry behind the 36-class
folded kernel; gate V33 checks such a tie against the exact K2P R1 engine.

## Model selection and checking

Model SELECTION (exact/certified Bayes factors between registry members on
shared data) and model CHECKING (exact posterior predictive) are package
features riding the registers, not per-model work.

`px.compare_models()` returns an exact `Fraction` Bayes factor when both sides
are R1; the compound certificate embeds both sub-certificates plus the ratio;
mixing registers draws a scope certificate naming both models and their
registers, and `allow_mixed_registers=True` downgrades the claim register to
the weaker side; `px.verify_certificate` handles the compound type (gate V11).
Exact between-model Bayes factors work today at micro scale — e.g. JC69 vs
K2P-mech on a disclosed 32-column slice of the trnaq quartet, all three
topologies, cross-checked through the y-collapse gate against the independent
Parseval/CRT JC pipeline. Exact JC vs JC+R comparisons work inside the JC+R
micro envelope (both sides R1, both priors proper — no volume normalization);
beyond it `px.compare_models(..., register='R2')` carries the comparison as
a certified Bayes-factor interval from the two enclosures (claim register
R2) up to the JC+R enclosure lane's grid envelope, and the exact register
itself stays walled at locus scale (see the JC+R entry).

`px.grade_model()` and `px.check_adequacy()` are described in their own
sections below.

## K2P as a first-class estimator (R3)

Beyond its micro-scale exact register, K2P ships as a first-class R3 rung:
`certified_evidence` with `model='K2P'` uses a D4-orbit 36-class folded kernel
(numba with a numpy fallback, mirroring the JC fast-likelihood structure; the
fold is N-independent, so any number of sites) and the mech-domain unit-cube
prior transform x = ux^(2/3), y = uy·ux^(1/3) (weight-free pushforward to the
normalized mech prior; evidence returned in the Lebesgue convention, plus
nedge·ln(2/3)). The estimator carries a 5% defensive mixture (the
conserved-regime proposal-tail guard, a uniform stratum of its multi-start
mixture; `AMBIGUITIES.md`). Its calibration key is `'k2p-v2'`: a synthetic
calibration record banked ON THE SHIPPED ESTIMATOR is bundled (the 21
exact-anchored cases of the whole micro envelope N <= 35; the previous
estimator's `'k2p-v1'` / `'k2p-v1.1'` tables stay shipped as its record) —
re-calibrate for production use on your own data class. Front door:
`px.evidence(ds, topo, 'K2P', register='R3')` routes here (engine
`r3-k2p`, mech domain only — the rect rectangle and the gate projection
have no estimator of their own and are refused by name); the certificate
carries the K2P calibration reference and the logZ targets the SAME
banked Lebesgue-measure Z the exact R1 pair lane certifies. Validation
gate: V16 (calibration-free kernel identities + planted-mutation battery
+ the front-door route with verifier point-reproduction).
Provenance: Kimura (1980), J. Mol. Evol. 16:111–120, doi:10.1007/BF01731581.

## R3 estimator provenance

The R3 estimator is randomized quasi-Monte Carlo importance sampling:
scrambled Sobol' points (Sobol' 1967; Joe & Kuo 2008) drawn through
scipy.stats.qmc (Roy, Owen, Balandat & Haberland, JOSS 8 (2023) 5309),
combined over mixture components by the balance heuristic of Veach & Guibas
(1995) with a defensive uniform stratum in the sense of Hesterberg
(Technometrics 37 (1995) 185) and Owen & Zhou (JASA 95 (2000) 135). We thank
the SciPy QMC maintainers.


## Free-parameter R2 — κ integrated for HKY85 (`lanes.free_r2`, gate V34)

`px.evidence(ds, topo, model='HKY85-free-kappa', register='R2', minutes=,
procs=, n_kappa=)` returns a certified enclosure of

    Z = ∫_0^∞ Z(κ) p(κ) dκ,   Z(κ) = ∫_{[0,1]^5} ∏_sites P(col | u, κ) du,

p the declared κ prior (LogNormal µ = 1, σ = 1.25 in ln κ), branch prior
Exp(4/3) via u = e^{−4t/3}, base frequencies pinned by the model name
(`'HKY85-free-kappa'`: π = 1/4 each; `'HKY85-free-kappa-mlpi'`: the
rationalized ML point, /1000 simplex). The bound chain is
`phyloexact/lanes/RIGOR_FREE_KAPPA.md`: (i) a κ tiling of [0, ∞) with exact
rational endpoints (placed at prior quantiles, refined adaptively where the
enclosure stalls; the tiling is a Fraction identity at assembly); (ii) on
each κ-box an enclosure of Z(κ) uniform over the box — the pinned v3
per-box forms (`enclosure_v3.py`, sha-verified, never modified) driven with
transition-matrix and derivative balls that hold for every (u, κ) of the
box, from the HKY85 closed form P = A + B u^{e₁} + C u^{e₂,j} whose
coefficients are exact rationals in π and whose exponents are Möbius in κ
(monotone: endpoint values enclose; u^e monotone in u and in e: corner
hulls enclose); (iii) the prior mass of each box as an arb ball bounded
outward to exact rationals. The total is Σ m_lo Z_lo ≤ Z ≤ Σ m_hi Z_hi in
exact rationals; the label is 'R2' iff the lower endpoint is positive.
The certificate embeds every κ-box (exact endpoints, mass bounds, Z
bounds, leaf count, its u-partition gate) and `px.verify_certificate`
recomputes the tiling, the masses (arb, recorded precision) and the total
from the legs. The certificate's engine identity is the lane's own
module pin (`free_r2_lane` in `lanes/_pins.py`: the sha of
`lanes/free_r2.py`, resolved from the shipped pin table, so an edited or
swapped lane file fails by name), with the pinned v3 per-box engine it
drove recorded beside it (`engine.v3_engine`, bound to its pin) and the
rigor note a pin of its own (`free_r2_rigor`).

**Proven**: the closed form (symbolic dP/dt = PQ, P(0) = I; V34(a)
re-checks it against the pinned engine's arb matrix exponential and
scipy); the uniform-in-κ validity of the v3 per-box forms under
box-valid balls (RIGOR_FREE_KAPPA §2(3)). **Gated with exact oracles**
(V34): at a rational κ the closed form integrates termwise, so Z(κ) is
an exact rational for a tiny site count (`lanes.free_r2.exact_Z_at_kappa`,
N ≤ 5; it reproduces the exact JC69 R1 value at κ = 1, π = 1/4 as a
Fraction identity) — at a non-uniform π, where the transition entries
are non-monotone in u and the two-term sign test of the transition
layer decides its branch, the point box κ = 2 contains the exact Z(2)
two-sided (0 < Z_lo ≤ Z ≤ Z_hi) and the κ-box [3/2, 3] contains the
exact Z(κ) at κ = 3/2, 2, 5/2, 3 two-sided; the JC limit (point box
κ = 1 and the box [99/100, 101/100] at π = 1/4) contains the exact JC69
value two-sided. Every one of these legs runs at a verifier-controlled
leaves budget with no clock (the partition reached is the same on every
host, and the gate holds the lane to that: the partition reached on the
box under test is pinned by its sha256, leaf count and round count, and
the gate recomputes the digest from the returned leaves); the gate counts
the leaves of the box under test itself from the returned leaves, each
carrying the contribution the per-box form evaluated on it, re-assembles
every box's endpoints from them, re-runs the tiling of the u-cube on the
returned boxes (exact volume sum and pairwise-disjoint interiors),
RE-EVALUATES every listed leaf through the pinned per-box form on the
lane's own worker path and compares each contribution exactly, and
fails on a lower endpoint of 0, a list that does not tile, a leaf
without its contribution, a box under test short of its minimum or a
contribution the per-box form does not return.
The transition layer itself is gated at the entry level on u-boxes
straddling a transition entry's interior extremum against the closed
form at exact (κ, u) points, and two planted defects (a cache that
conflates distinct exponents, keyed by the endpoint alone — the class
of the id()-keyed cache the lane once carried, whose wrong power
CPython's id recycling produced only by allocator luck; the tight
branch without a certified sign) fail that leg deterministically on
every host, the id()-keyed cache itself run through the leg as an
un-gated diagnostic. Two-sidedness and
widths at the gate's budget are printed in the validation report, not
quoted here.

**Width**: the width floor of a κ-box's enclosure is the variation of
Z(κ) across the box, which no u-refinement lowers; closing the free
integral means closing many κ-boxes, each with its own 5-cube run, and
the lane splits κ adaptively where a box's u-refinement stalls. No
measured wall or width for this lane is quoted in this document: none
ships as a receipt under `pins/`.
For scale, on the 12-site fixture of gate V29 at the receipts' budget the
pinned-point HKY85 R2 at the ML κ on the same fixture is two-sided at [−47.923, −45.928] at
that budget (the 5-min receipt, `pins/r2_measure`).

**Refused by name, with the cost wall by count**: `'HKY85-free'` (κ + π
free): π free makes the closed-form coefficients interval-valued and
multiplies the θ-partition — one full 5-cube enclosure run per θ-box, so
a (κ, π) partition at the lane's default per-axis resolution (16 interior
κ-boxes + 2 tails = 18) needs 18⁴ = 104,976 θ-boxes, a cost wall by
count; `'GTR+G4-Yang-free'` (13 free): no interval transition layer
exists over an exchangeability box (the spectrum is irrational and not
monotone in the six exchangeabilities; the pinned engine's certified
spectral path holds at a rational point only) and the 13-dimensional
partition (18¹³ boxes) is a cost wall by count on top of it. Both
refusals name these reasons and the routes that serve instead (the
free-κ models, the pinned-point R2, or R3). `'HKY85-free-kappa-mlpi'`
on data in which a base never occurs refuses by name (the ML frequency
of an absent base is 0, not a positive point of the simplex; the unlock
is `'HKY85-free-kappa'`) -- the zoo models' own R2 route at the
rationalized ML point (HKY85 / GTR+Γ4-Yang without `pinned_point=`)
refuses the same condition by the same rule, naming the base and the
unlock `pinned_point=` -- and the mlpi model is ONE model PER TOPOLOGY:
`topology="all"`, the PAIL doors and `px.compare` across two topologies
refuse it by name before any leg computes (π fitted at each topology's own
ML point makes the legs different models: no posterior over topologies,
PAIL marginal or cross-topology Bayes factor exists across them; the
unlocks are `'HKY85-free-kappa'`, one caller-pinned point for every leg, or
the mlpi model one topology at a time), and `n_kappa=` is accepted on the free-κ R2
route only (a positive int up to the named ceiling
`lanes.free_r2.N_KAPPA_MAX`; anything else, or another route, refuses by
name).

## JC+R — exact micro register and certified enclosure for integer-rate mixtures (gates V24, V32)

Model `'JC+R'` (= `'JC+R2'`) / `'JC+R<r>'`, family JCR: site-rate
heterogeneity over JC69 with r integer rate classes on the ladder (1..r) and
mixture weights ~ Dirichlet(1,..,1). A class-j site evolves with all rates
multiplied by j, which exponentiates the JC spectral variable (x → x^j) —
exact for any real multiplier but polynomial only for integer multipliers,
which is why the model class pins integer rates: it is the exact-register
analog of discrete rate heterogeneity, NOT discrete-Gamma (+Γ4), whose
irrational quantile-mean rates destroy exact rationality. JC relabeling
symmetry survives the mixture, so folded 15-class counts are sufficient
(no raw-count requirement).

**Registers.** R1 available at MICRO scale under the proven JC+R rationality
lemma: the evidence is an exact rational with a-priori denominator bound
256^N · lcm(1..r·N+1)^5 · (N+r−1)!/(r−1)!, and the engine
(`pins/phylo_jcr_engine/engine.py`, wrapped read-only by `lanes/jcr.py`)
implements the lemma's constructive atom/lattice factorization directly.
The admission envelope is measured, not estimated: on the validation host a
call completes in seconds up to **N ≤ 14 at r=1 and N ≤ 8 at r=2; r ≤ 2**
(the router and the lane preflight share one feasibility test, so they can
never disagree), and beyond it the refusal names the parameter and the
limit. There is no locus-scale exact register at ANY r, and the reason is a
measured wall, not a missing proof: the mixture core is dense-cap-tracking,
with cost growing ~n^6.7 at two rate classes and ~n^8.2 at four —
about 1e19 multiply-adds for a tRNA-scale locus, 5.6–6.5 orders beyond
feasibility, robust to basis order, fit model, and any monotone
extrapolation. R3: no built-in JC+R likelihood ships; a user-supplied
`px.PlugIn` runs at R3 under the standard certificate rules.

Provenance (ref-checked): JC69 — Jukes and Cantor (1969), in Munro (ed.),
*Mammalian Protein Metabolism* III, Academic Press, 21–132,
doi:10.1016/B978-1-4832-3211-9.50009-7; integer-rate mixtures are the
exact-register analog of discrete rate classes (Yang, J. Mol. Evol. 39 (1994)
306).

**R2 (certified enclosure, `lanes/jcr_r2.py`, rigor note
`lanes/RIGOR_JCR_R2.md`).** Available for every r ≥ 1 inside a grid
envelope, requested by name (`register='R2'`) or by `target='enclosure'`
(`register='auto'` never spends the enclosure budget unasked; beyond the
exact envelope the auto/R1 refusal names `register='R2'` as the unlock).
The integrand is a polynomial: degree ≤ rN in each branch variable, and
— with the Dirichlet(1,..,1) simplex written in stick-breaking coordinates
v ∈ [0,1]^{r−1}, under which dDir = (r−1)! ∏_{j≤r−2}(1−v_j)^{r−1−j} dv
exactly — affine in every weight coordinate per site. The lane integrates
the branch cube by the stage-1 tensor Gauss–Legendre identity with
n = ⌈(rN+1)/2⌉ certified nodes per axis (exact for degree ≤ 2n−1 ≥ rN,
axis by axis), the outer sticks v_1..v_{r−2} by certified GL, and the
last stick exactly in `arb_poly` arithmetic (the product of affine
factors is a degree-N polynomial whose antiderivative is evaluated at 1);
every node, weight and operation is an arb ball at 128 bits, the per-task
partial sums travel as exact dyadic integers and the endpoints are
assembled in exact fmpq. There is no quadrature truncation term, so the
enclosure is two-sided by construction; the delivered register is still
read off the certified lower endpoint (R2 iff Z_lo > 0). At r = 1 the
worker reproduces the pinned stage-1 JC worker's tables and operation
order, so the r = 1 enclosure equals the JC69 stage-1 enclosure endpoint
for endpoint (the same integral; gate V32).

Envelope: the certified grid n^5 × ∏(outer-stick nodes) must not exceed
the stage-1 grid ceiling 76^5 (`router.JCR_R2_GRID_MAX`, the same
wall-sanity rule as forced R2 on JC, `AMBIGUITIES.md` A4), and r = 1
keeps the JC cutoff N ≤ 150 — so N ≤ 75 at r = 2, N ≤ 28 at r = 3,
N ≤ 15 at r = 4, N ≤ 9 at r = 5 (values computed from the shared
feasibility test; the router and the lane preflight share it). Beyond it
the refusal names N, r, the grid and the cutoff. The wall is cost, not
rigor: measured on prefixes of the pinned tRNA-Gln quartet through the
front door (the shipped receipt
`pins/jcr_r2_measure/JCR_R2_MEASURE_ladder.json`, sha-pinned in
`lanes/_pins.py`, emitted by `scripts/jcr_r2_measure.py` on the committed
package with its PRODUCER block and shipped by
`scripts/ship_r2_receipts.py`; the certificates and the walls are inside
it; gate V36 reads it through the pin layer, binds every leg's summary to
its embedded certificate and verifies every certificate against the
rebuilt prefix):

| r | N | certified grid | relative width (Z_hi−Z_lo)/Z_lo | register |
|---|---|---|---|---|
| 2 | 8 | 9^5 = 5.90e+04 | 7.0e-36 | R2 (exact micro value contained) |
| 2 | 12 | 13^5 = 3.71e+05 | 3.8e-35 | R2 |
| 2 | 16 | 17^5 = 1.42e+06 | 1.6e-34 | R2 |
| 2 | 20 | 21^5 = 4.08e+06 | 4.4e-34 | R2 |
| 2 | 24 | 25^5 = 9.77e+06 | 1.9e-33 | R2 |
| 2 | 30 | 31^5 = 2.86e+07 | 9.5e-33 | R2 |
| 3 | 8 | 13^5 × 5 = 1.86e+06 | 3.7e-36 | R2 |
| 3 | 12 | 19^5 × 7 = 1.73e+07 | 8.2e-36 | R2 |
| 3 | 16 | 25^5 × 9 = 8.79e+07 | 1.6e-35 | R2 |
| 4 | 6 | 13^5 × 5 × 4 = 7.43e+06 | 2.6e-36 | R2 |
| 4 | 8 | 17^5 × 6 × 5 = 4.26e+07 | 4.1e-36 | R2 |
| 1 | 14 | 8^5 = 3.28e+04 | 2.6e-36 | R2 (exact micro value contained) |
| 1 | 30 | 16^5 = 1.05e+06 | 6.0e-36 | R2 |
| 1 | 68 | 35^5 = 5.25e+07 | 1.8e-35 | R2 |

The exact micro register's cross-check ran wherever it reaches (r = 2 at
N = 8 and r = 1 at N = 14: the pinned micro engine's rational lies inside
the enclosure) and every certificate verifies against the shipped package
(gate V36). The r = 2 cost is the branch grid, (N+1)^5 points, so a
tRNA-scale window (N = 68, 69^5 ≈ 1.6e9 points) is a multi-process run
rather than an interactive one; the battery's parity tier (gate V32,
`--parity`) runs r = 2 at N = 60 and r = 2 on the full tRNA-Gln quartet
(N = 68) live with their widths printed. No number is quoted here for
r = 2 at N = 60 or r = 2 at N = 68, since no shipped receipt carries
those two windows; the parity tier's third window, r = 3 at N = 16 (the
shipped ladder receipt's leg, in the table above), is re-run live there
against the same receipt.
The mixture's certified register reaches the package's tRNA-scale window
at r = 1 (the full quartet, in the table) and its grid envelope admits it
at r = 2; its exact register does not.

**Gates (V32, default battery).** Inside the exact envelope the enclosure
must contain the exact JC+R rational (r = 1..4, exact Fraction
comparison); r = 1 must reproduce the JC69 stage-1 enclosure endpoint for
endpoint; the label law; `px.verify_certificate` with the exact
containment performed, and a tamper battery (relabel, endpoint, shifted
enclosure, engine sha, rigor-doc sha, rate-class count) that must fail by
name, and the structural-witness battery — the label is bound to every
witness of the quadrature identity (node counts per axis and per outer
stick, the grid, `engine.stats.N`, mode, lane, stage, method,
`prec_bits`, the dataset block's `N_used`), so a consistent r-relabel
and every single-field edit fail by name with the dataset and without
it; a leg beyond the exact envelope (tRNA-Gln prefix N = 12, r = 2)
delivers with its width printed and verifies with the exact cross-check
skipped by name, without the dataset and after a JSON round trip, its
consistent r-relabel failing by name; refusals by name (grid cutoff,
non-quartet, python-flint); the shared router/lane envelope. Parity
tier: r = 2 at N = 60 and on the full tRNA-Gln quartet, r = 3 at N = 16.
Gate V36 verifies the lane's honest certificates inside and beyond the
exact envelope at r = 2 and at r = 3 (with the dataset, without it, and
after a JSON round trip) and the shipped receipt below.

**Gates (V24, default battery).** The pinned exact fixtures recomputed LIVE
by independent nested symbolic integration of the model definition (no atom
table, no convolution); a split-independence certificate (a second
factorization with independent intermediates, byte-identical); the
mandatory reduction law r=1 ≡ JC69 checked as an exact oracle — the JC+R
value at r=1 must equal the shipped JC69 R1 value with identical num/den
through a DIFFERENT engine; the N=1 decomposition and degenerate-corner
identities; a planted-tamper battery (value and rate-class count); and the
envelope refusals by name.

**Prior note.** Both the JC and JC+R pinned priors are proper (the Dirichlet
weight measure has volume 1), so exact JC-vs-JC+R Bayes factors need no
prior-volume normalization. The ladder (1..r) fixes the overall rate scale
(unit first multiplier): a global rescale is a DIFFERENT model, not a
reparameterization — state this alongside any mixture-vs-plain comparison.

## K3ST — exact micro register for the three-substitution-type model (gate V35)

Model `'K3ST'` (= `'K3ST-phys'`) / `'K3ST-rect'`, family K3ST: the Abelian
group model on Z2 x Z2 (Kimura 1981) with three rates — alpha for the
transitions A<->G, C<->T; beta for the transversions A<->C, G<->T; gamma for
the transversions A<->T, G<->C. K2P is beta = gamma. The kernel is a
function of the group difference, so the four characters diagonalize it
(Hadamard conjugation): with the per-edge spectral variables
p = e^{-2(beta+gamma)t}, q = e^{-2(alpha+gamma)t}, r = e^{-2(alpha+beta)t}
the transition probabilities are the Hadamard rows (1+p+q+r)/4,
(1+p-q-r)/4, (1-p+q-r)/4, (1-p-q+r)/4 — the K2P factors at q = r. Every
pattern probability satisfies 256 p_s = sum over the 64 even characters of
chi(s) times a monomial with at most one of (p_e, q_e, r_e) per edge: an
integer polynomial with 64 terms of coefficient ±1, depending on s only
through its translation class (64 classes of size 4 — the sufficient
statistic; the K2P 36-class D4 fold merges the beta and gamma types and is
NOT sufficient, nor is the JC 15-class fold, so raw counts are required).

**The K3ST rationality lemma (proved; the full statement and proof are the
module docstring of `phyloexact/lanes/k3st.py`).** Under any product prior
on the spectral variables, Z = 256^{-N} sum_m W_u(m) prod_e M_e(m_e) with
W_u the integer atom convolution and M_e(a,b,c) = int p^a q^b r^c dpi_e on
a+b+c <= N, so Z is rational whenever those moments are. Two pinned
domains, both rational:

- **D-rect**, Lebesgue on (0,1)^3 per edge: M = 1/((a+1)(b+1)(c+1)),
  den(Z) | 256^N · lcm(1..N+1)^15. The certification rectangle (explicit
  opt-in; unphysical in part, Z may legitimately be negative).
- **D-phys**, Lebesgue on the physical image {0<p,q,r<1 : p>qr, q>pr,
  r>pq} of the rate-time orthant (alpha t, beta t, gamma t) — the K3ST
  analogue of the K2P mech domain {y < sqrt x}. The substitution has
  Jacobian 16pqr, so M = 2/((a+b+2)(a+c+2)(b+c+2)) (verified by sympy
  over the orthant and by numerical integration of the region in (p,q,r)
  coordinates, gate V35), volume 1/4 per edge (rate-times iid Exp(4)),
  den(Z) | 256^N · lcm(1..N+2)^15. Package default.

**What is NOT rational (the wall, stated precisely).** A K3ST edge at
fixed rate ratios traces the curve (p, p^s, p^s') with
s = (alpha+gamma)/(beta+gamma), s' = (alpha+beta)/(beta+gamma) — the K3ST
analogue of the K2P relation y = x^rho. Lebesgue in p along that curve has
moments 1/(a + s b + s' c + 1): rational iff s and s' are rational, and
NOT rational for irrational ratios; marginalizing the ratio pair over any
continuous prior turns those moments into logarithms (the evidence is
transcendental in general); a bounded-uniform prior on the rate-times
gives moments carrying e^{-kT}; a Gamma prior of non-integer shape gives
algebraic-irrational moments. None of these is served: only D-rect and
D-phys exist, and any other prior domain is refused by name.

**Registers.** R1 available at MICRO scale: the engine
(`pins/phylo_k3st_engine/engine.py`, wrapped read-only by `lanes/k3st.py`)
implements the lemma's count-basis factorization — the site atom is the
16-history sum of per-edge substitution TYPES, W_u the packed-key sequential
site convolution, and the kernel table K_N(n_eq, n_alpha, n_beta, n_gamma)
is filled by exact expansion against the moment functional (no ladder is
assumed). The admission envelope is measured, not estimated: the shipped receipt
`pins/frontier_measure/K3ST_MEASURE_n6.json` (`scripts/k3st_measure.py`;
one-class, two-class and five random all-distinct-class compositions per
N on both domains plus the gate's N=5 corner; every support, wall and exact
value in the receipt; sha-pinned and checked by gate V36). Max packed-key
support over the receipt's compositions (not over all count vectors):
49,984 at N=4, **650,240 at N=5**, 4,475,388 at N=6 — the support
grows by about an order of magnitude per added site at the all-distinct
corner and no base-cone collapse of the K2P kind is implemented, so the
fence is **N ≤ 5**, one site inside the receipt's own fence (the router and
the lane preflight share one feasibility test) and beyond it the refusal
names N, the limit and the receipt. The engine is exact at any N: the envelope is a measured wall of
this micro engine, not a limit of the lemma. R2: not built (declared
possible — the integrand is a polynomial). R3: no built-in K3ST estimator
ships (no calibration record grades one); a user-supplied `px.PlugIn`
runs at R3, and the refusal names it.

**Gates (V35, default battery).** Lemma 1 checked symbolically (sympy
expm of the K3ST generator equals the Hadamard-row form, and the engine's
row table equals it); the single-site closed forms on both domains
through the full front door; the **beta = gamma positive control**: the
K3ST count-basis contraction on the K2P sub-manifold q = r, evaluated
against the K2P engine's moment functionals, equals the SHIPPED K2P
engine's exact value byte for byte on both K2P domains (five count
vectors), and on p = q = r the JC69 exact value — a different engine
(ladders + staged contraction there, expansion + convolution here); the
count-basis route equals the Fourier monomial route exactly; a
brute-force sympy integration of the model definition (internal-state sum
of Hadamard-row edge factors, fifteen spectral variables over the cube)
reproduces the engine byte for byte at N=1 and N=2; the phys moments by
sympy over the rate-time orthant and by numerical integration of the
region; the N=5 all-distinct corner runs at R1 with its wall recorded in
the report; the verifier's full recompute and a tamper battery (value,
domain, model label, prior label); the envelope, folded-count, R2 and R3
refusals by name.

**Provenance** (ref-checked against CrossRef): Kimura M. (1981),
"Estimation of evolutionary distances between homologous nucleotide
sequences", Proc. Natl. Acad. Sci. USA 78(1):454-458,
doi:10.1073/pnas.78.1.454. Hadamard conjugation — Hendy M. D. & Penny D.
(1989), Syst. Zool. 38:297-309, doi:10.2307/2992396; Hendy M. D. & Penny D.
(1993), "Spectral analysis of phylogenetic data", J. Classification
10(1):5-24, doi:10.1007/BF02638451; Székely L. A., Steel M. A. & Erdős
P. L. (1993), "Fourier calculus on evolutionary trees", Adv. Appl. Math.
14(2):200-216, doi:10.1006/aama.1993.1011; Fourier analysis of the
Kimura 3ST model — Evans S. N. & Speed T. P. (1993), Ann. Stat.
21:355-377, doi:10.1214/aos/1176349030; group-based models in Fourier
coordinates — Sturmfels B. & Sullivant S. (2005), J. Comput. Biol.
12:204-228, doi:10.1089/cmb.2005.12.204. The rationality lemmas of this
package are statements about these classical coordinates; see also
Semple & Steel (2003) and Steel (2016) for the background. Conventions
pinned: states A=(0,0), G=(1,0), C=(0,1), T=(1,1); tree 12|34 with e5
internal; uniform root; the (p,q,r) ordering above.

## px.grade_model — the J3 misspecification meter (gate V13)

The saturated reference layer is `phyloexact/lanes/saturated.py` (stdlib-only).
`px.grade_model(ds, rep, convention='ambient', alpha=1)` gaps a model's
evidence against the saturated references and returns a compound certificate
(kind='model-grade'):

* **Headline = the sup ceiling gap** (theorem-grade: Z_M ≤ ∏(n_k/N)^{n_k}
  for EVERY i.i.d.-site model and EVERY prior; convention-independent).
* **The model's evidence enters every gap as its PROPER-PRIOR evidence**:
  the leg's evidence divided by its pinned prior's total mass, resolved by
  the leg's lane through the one shared table `evidence.PRIOR_VOLUME_OF_PRIOR`
  (the pinned K2P D-mech prior is unnormalized Lebesgue of mass (2/3)^5 over
  the five edges, ln = −2.027; the K3ST D-phys prior (1/4)^5, ln = −6.931;
  every other pinned prior is proper, mass 1, and its numbers are unchanged
  bit for bit) -- the same normalisation `compare_models` and PAIL apply.
  The certificate records it in `meter.prior_normalisation` (the exact mass,
  its log view, the law's one statement), an exact leg stays exact (Z / mass
  is a Fraction, the gap's exact ratio Z_sat · mass / Z_M), and two models'
  headlines on one dataset differ by exactly their proper-prior log Bayes
  factor per site: N · (headline_B − headline_A) = ln BF(A : B) as
  `px.compare_models` reports it (gate V13 holds the identity exactly on the
  ratios and within the log-view envelope on the floats).  A grade of the
  previous form (no `prior_normalisation` block: its K2P / K3ST headline
  carried the prior mass) is refused by name by the verifier's format
  window -- re-grade the report.
* **Both Bayesian Dirichlet(α) conventions quoted** — `ambient`
  (K = 4^n_taxa, coherent prior, DEFAULT) and `observed` (K conditioned on
  the data; sensitivity only). These are declared REFERENCES, not bounds:
  the ambient saturated evidence can sit BELOW the model (it does on trnaq
  at N=68 — the 255-parameter Occam penalty exceeds the fit gain); the
  sign is part of the result.
* **Register law**: every gap carries the WEAKER of (model register,
  saturated register) — the same weaker-of-two law the V11 tamper battery
  gates — and the exact ratio Z_sat/Z_model (num/den) iff both sides are
  exact.
* Folded-only datasets get a scope certificate (the ambient convention
  needs the raw 4^n_taxa pattern simplex; register law: no silent
  fallback).
* On the shipped trnaq fixture the exact meter is reproducible end to end
  (the N=68 exact evidence takes minutes; V13 gates the identities on
  small datasets instead).
* `px.verify_certificate` handles the compound kind: model sub-certificate
  recursively, saturated sub-certificates against their closed forms with
  the convention block BOUND to the dataset (n_taxa the dataset's taxon
  count, the ambient K = |ACGT|^n_taxa, the observed K the distinct-pattern
  count, N the site count -- recomputed, never read; a named skip without
  the dataset), the declared Dirichlet α held to the lane's domain and the
  prior string recomputed from it,
  `Fraction` recompute of the exact gap ratios, weaker-of-two law at gap and
  claim level, sha linkage, convention fields — tamper-gated in V9 (gap
  value, headline float, register upgrade, sub-cert sha linkage, convention
  field all FIRE).

## px.check_adequacy — exact posterior-predictive model checking (gate V14)

The adequacy layer (`phyloexact/lanes/adequacy.py`; contract point 4 made
executable). `px.check_adequacy(data, topology, model, register='auto',
workers=, cache_dir=)` computes, per declared sufficient-statistic class k,
the exact posterior predictive p_pred(k|n) = w_k·Z(n+e_k)/Z(n) (ratios of R1
evidences; Σp_pred = 1 as a `Fraction` identity, raises-on-failure), the
residual table, and the scalar discrepancy D = KL(observed class freqs ‖
predictive) in nats/site — the one-new-site analog of the J3 meter, sharing
its sup-saturated reference.

Provenance: posterior-predictive checking of substitution models follows
Bollback (2002, Mol. Biol. Evol. 19:1171) and, for the frequentist analog on
pattern counts, Goldman (1993); the exact-rational form of the predictive is
this package's contribution.

Class systems: JC69 = 15 fold classes (w_k = 4!/(4−j)!); K2P = 36 D4-orbit
classes from the pinned engine (raw counts required; the A,G,C,T purine-first
alphabet trap is documented at the builder); the R3 zoo = raw site patterns +
an '(unseen)' row + a fold-class VIEW keyed like the JC/J3 tables.  One
name, one statistic: the exact routes' discrepancy over the FOLD classes is
`discrepancy.D_nats_per_site` (with `saturated_logloss_per_site`,
`predictive_logloss_per_site`); the labeled R3 route's discrepancy over the
RAW SITE-PATTERN classes -- a finer class system, so a different and larger
number on the same data and model -- is `discrepancy.D_site_pattern_nats_per_site`
(with `saturated_site_pattern_logloss_per_site`,
`predictive_site_pattern_logloss_per_site`, `classes: 'site-pattern'` and
its own statistic name), never the fold-class field names.  Adequacy is
served for JC69 (R1 / R2 / R3), K2P (R1 ONLY: the exact 36-class D4-orbit
route, inside the K2P pair envelope N <= router.K2P_PAIR_N_MAX, m <=
K2P_PAIR_M_MAX, N_B <= K2P_PAIR_NB_MAX -- no labeled R3 adequacy route ships
for K2P: the float route's declared cube priors cover HKY85, GTR+Gamma4-Yang
(model `'GTR+G4-Yang'`) and JC69 -- the refusals name exactly these models --
so `register='R3'` for K2P, and `auto` beyond the pair envelope, are
refused BY NAME with that reason; K2P is HKY85 with equal base frequencies,
so `model='HKY85'` on the R3 route is the labeled check of the same
substitution class) and the zoo (R3); it is REFUSED BY NAME, on every
register, for K3ST (its sufficient statistic is the 64 translation classes,
not wired into the predictive chain) and for JC+R (an exact family whose
fold-class predictive chain is not wired in this release) -- contract point
4's hook is declared for them and answers with the named refusal.

Registers: 'R1-adequacy' (exact) / 'R2-adequacy' (certified
exact-rational interval bounds; gate V30) / 'R3-adequacy' (float-class,
LABELED, budget/seed/ESS + MC standard error recorded; its ENVELOPE: the pass draws branch lengths from the PRIOR, so its Kish ESS falls with the alignment length -- a few effective draws of 2e4..1e6 at a hundred sites and more, flagged by name below router.R3_ADEQUACY_ESS_MIN = 5; read such a table as indicative and calibrate against model-true replicates; budgets up to verify.RECOMPUTE_ADEQUACY_BUDGET_MAX = 300000 reproduce under the verifier's default mode; its site-pattern discrepancy prints NO analytic noise floor, the fold-class routes print a chi-square noise SCALE as a range); 'auto' takes the SAME router decision every
other door takes (one call site: the exact route only where the router's
`auto` decision for one evidence at the data's (N, m) is the exact register --
the CPU exact JC69 lane's measured envelope `router.JC_AUTO_ENVELOPE`
included -- else the LABELED R3 route with the router's route note carried
verbatim; `register='R1'` forces the exact route), downgrades R1→R3 only
with the reason RECORDED and never spends the R2 budget unasked. Certificates assemble through `certs.base_certificate`
+ `certs.adequacy_block`; `cache_dir=` gives crash-safe per-evidence
caching, and the int↔str digit cap is raised in `certs.py` (the exact
backing exp(N·D) reaches 10^4–10^5 digits at real-data scale).
`px.prior_predictive(model, topology)` is the N=0 reduction (V14-gated
against independent one-site integrals).

**R2 adequacy** (`register='R2'`, JC69 quartets on nucleotide fold
classes; needs python-flint): the same statistics as the exact route with
CERTIFIED bounds where the exact route has rationals. The sixteen
evidences Z(n) and Z(n+e_k) are enclosed by the stage-1 tensor
Gauss–Legendre enclosure (`lanes.r2`, two-sided, exact-rational
endpoints, the node count never reduced), then p_k ∈ [w_k Z_k,lo / Z_lo^hi,
w_k Z_k,hi / Z_lo] is sharpened by the exact identity Σp_k = 1 (which is
also a consistency gate on the legs), residuals shift by the exact
observed frequency, and exp(N·D) is bounded by monotonicity in every p_k
(with the Gibbs floor D ≥ 0); D and the log-losses are outward-rounded
float views through an arb ball of the log. The certificate embeds all
sixteen leg enclosures (each a full R2 evidence certificate with the rigor
doc and engine sha), states in one sentence what is certified, and
`px.verify_certificate` recomputes every entry from the legs and binds the
label exactly (`'JC69'`, the only label the route emits). Its envelope
lies inside the JC69 exact envelope (the stage-1 wall applies to the N+1
legs: N ≤ 149, and the exact route is routable at every such N): the R2
register is chosen for cost, not reach. `cache_dir=` checkpoints each
completed leg; `budget=`, `seed=` and `workers=` are refused by name on
this route. Refused by name for every other model (K2P, the zoo, JC+R, GM,
plug-ins: their class systems have no certified enclosure), for SR4-recoded
input, for non-quartets, without python-flint, and when a leg's certified
lower endpoint is not positive at the requested precision (`prec=`
unlocks). The exact and prior-predictive routes never emit the K2P gate
projection (`K2P-gate`: its predictive class system is the JC fold15
system under the JC prior) or a recoded label (`JC-SR4`); both front doors
refuse them by name. The labeled R3 route carries the adequacy lane's own
module pin as its sha-bound engine identity (`adequacy_lane`).

## Registry entries (contract-complete)

### HKY85 — model `'HKY85'` (aliases `'HKY'`, `'HKY-85'`), family HKY, d=9

1. **Plug-in**: `lanes.zoo.hky_cube_loglik` on [0,1]^9; cube order
   (t1..t5, κ, freq-stick ×3). Pattern compression: SITE-PATTERN (declared;
   base-asymmetric — folded counts draw a scope certificate from the
   router).
2. **Registers**: R1 not available — not group-based: irrational
   eigenstructure, no rationality lemma (the router's scope certificate names
   the obstruction). R2 available at the PINNED POINT:
   `lanes.zoo_r2` fits (κ, π) by maximum likelihood on the zoo's own
   plug-in, rationalizes the point (π to the /1000 simplex, κ to /100) and
   runs the certified subdivision over the five branch lengths at NCAT = 1
   by the v3 box path (`lanes.r2v3`), or takes the caller's own exact
   rational point (`pinned_point={"kappa": ..., "pi": [...]}`; no fit);
   the certificate records the point and who pinned it, and the label
   ('R2' / 'R2-one-sided') follows the measured lower endpoint. R2 with κ
   FREE: models `'HKY85-free-kappa'` (π = 1/4 exact) and
   `'HKY85-free-kappa-mlpi'` (π at the rationalized ML point) integrate κ
   under the declared LogNormal prior AND the five branch lengths
   (`lanes.free_r2`; the section "Free-parameter R2" below). R3 available
   (engine `r3-hky`; a caller's `prior=` is refused by name here -- the
   zoo integrates its declared priors only; the free-κ models at R3 run
   the plug-in of the same π-pinned model, engine `r3-hky-free-kappa`, a
   float cross-check of the enclosure, its certificate recording the
   pinned π so the verifier rebuilds the label and reproduces the point).
3. **Declared priors** (the declaration IS the model): branch t_e ~ iid
   Exp(4/3) via u=exp(−4t/3) (package standard); κ ~ LogNormal(µ=1.0, σ=1.25)
   in ln-space (BEAST2 BEAUti default kappa prior); (π_A,π_C,π_G,π_T) ~
   Dirichlet(1,1,1,1) flat via exact stick-breaking. Q_ij = s_ij·π_j with
   s = (1,κ,1,1,κ,1), normalized to −Σπ_iQ_ii = 1 (subst/site); states
   A,C,G,T.
4. **Gates (V10)**: reduction HKY(κ=1, π=¼) → JC vs the built-in
   `certified_evidence` JC69 loglik (tol 1e-8) AND a closed-form JC
   evaluator on unequal branches; HKY(κ) ≡ GTR(1,κ,1,1,κ,1) internal
   consistency (1e-9); prior-transform pins; live R3 end-to-end. Adequacy
   hook: `lanes.zoo.sufficient_stats` (raw site-pattern counts).
5. **Provenance** (ref-checked, Springer/PubMed): Hasegawa,
   Kishino & Yano (1985), J. Mol. Evol. 22:160-174, doi:10.1007/BF02101694.

### GTR+Γ4 Yang — model `'GTR+G4-Yang'` (alias `'GTR+Gamma4-Yang'`), family GTRG4, d=14

1. **Plug-in**: `lanes.zoo.gtrg4_cube_loglik` on [0,1]^14; cube order
   (t1..t5, rate-stick ×5, freq-stick ×3, α). SITE-PATTERN compression.
2. **Registers**: R1 not available (same proven-class obstruction as HKY85).
   R2 available at the PINNED POINT: `lanes.zoo_r2` fits
   (s, π, α) by maximum likelihood, rationalizes the point (π /1000, s /100,
   α /100) and runs the certified subdivision over the five branch lengths
   with NCAT = 4 certified Yang bins by the v3 box path, or takes the
   caller's own exact rational point (`pinned_point={"s": [...], "pi":
   [...], "alpha": ...}`; no fit); label by the measured lower endpoint.
   R3 available (engine `r3-gtrg4`). NOTE: `'GTR+G'` is the same form at
   the engine's own pinned trnaq point rather than a fitted one.
3. **Declared priors**: branch t_e ~ iid Exp(4/3); exchangeabilities
   (s_AC,s_AG,s_AT,s_CG,s_CT,s_GT) ~ Dirichlet(1^6) flat (stick-breaking);
   freqs ~ Dirichlet(1^4) flat; α ~ Exponential(mean 1) (BEAST2 default
   gammaShape prior; numerical guard α∈[1e-6,1e8] inside the discretization,
   prior mass outside < 1.1e-6, declared). Γ4 = Yang-1994 DISCRETE gamma,
   ncat=4 equal-weight MEAN-category rates (identical convention to the
   pinned R2 lane; the standard "mean" site-model averaging).
4. **Gates (V10)**: the Yang mean-category discretization checked LIVE
   against an independent mpmath high-precision evaluation of the
   quantile/incomplete-gamma form (5 alphas across the full range, tol
   1e-12; named skip without mpmath — a necessary check: published
   incomplete-gamma implementations exist whose continued fraction is
   defective for α ≳ 3.4, shifting category rates 3–4 by ~0.2, so the
   discretization is arbitrated by high-precision arithmetic, never by
   another package); reduction GTR(equal s, π=¼, ncat=1) → JC (1e-8)
   and Γ4 collapse α=1e9 → JC (1e-5); prior pins. Adequacy hook: shared
   `sufficient_stats`.
5. **Provenance** (ref-checked): GTR — Tavaré (1986), Lectures on
   Mathematics in the Life Sciences (AMS) 17:57-86; discrete Γ (mean
   category) — Yang (1994), J. Mol. Evol. 39:306-314, doi:10.1007/BF00160154.
   Prior defaults cross-checked against the Taming the BEAST (Barido-Sottani
   et al. 2018, Syst. Biol. 67:170) Prior-selection tutorial (BEAST2 κ
   LogNormal(1,1.25); gammaShape Exp(1)).

### GM (general Markov) — model `'GM'` (aliases `'general-Markov'`, `'Barry-Hartigan'`), family GM, d=63

1. **Plug-in**: `lanes.gm.gm_cube_loglik` on [0,1]^63 (contract form: 12
   stick coords/edge × 5 edges + 3 root coords, exact Beta-stick inverse
   CDFs; uniform cube ⇔ declared prior). The shipped estimator does not
   integrate this cube: it is a collapsed annealed SMC over the latent
   internal-state field A = ((x_s,y_s))_s with all 63 parameters integrated
   out EXACTLY by Dirichlet-multinomial conjugacy (a proven and verified
   lemma); production config n_sweeps=3, rho=0.9, cap=0.02; budget = SMC
   particle count P. Pattern compression: SITE-PATTERN (GM has NO base
   symmetry — neither the JC 15-fold nor the K2P D4 36-fold is sufficient;
   folded counts draw a scope certificate).
2. **Registers**: R1 not available at production scale, and the reason is a
   measured wall, not a missing proof: exact rationality IS proven, and
   `Fraction`-exact referee evaluation is feasible at micro scale, but the
   exact sum costs Λ(u) = ∏_s C(u_s+15,15) ≥ 16^K for K distinct site
   patterns — about 1.1e12 terms at K=10, and production loci have K ≥ 38.
   No R1 lane ships; the scope certificate names the wall. R2 not
   available, and the reason is a cost wall by count (the "R2 count"
   below), not a missing proof.
   R3 WITHHELD in this release: the engine `r3-gm-csmc` is not offered
   (`lanes.gm.RELEASE_OFFERS_GM_R3 = False`; `px.evidence(..., model='GM',
   register='R3')` is refused by name at the front door whatever the host
   carries), because no always-valid cross-build reproduction bound is
   derivable for a resampling particle estimator and no GM calibration
   record is a pin with a sha authority. The lane is package code (its
   engine identity the sha of `phyloexact/lanes/gm.py`, pin `gm_lane`);
   its kernels, reduction pins and record rules stay gated (V16 / V17)
   behind the flag. The verifier never reproduces a GM point: a GM R3
   certificate's point row is the named refusal `verify.GM_POINT_REFUSAL`
   in every mode (strict refuses the certificate), its calibration block
   is never bound to shipped bytes (a named failure), and the
   `$PHYLOEXACT_GM_CALIBRATION` record is never read.
3. **Declared priors** (the declaration IS the model): root π ~
   Dirichlet(1,1,1,1) AND every row of every edge matrix iid ~
   Dirichlet(1,1,1,1) — PROPER prior (total volume 1; BF needs no volume
   normalization). ROOT PLACEMENT IS PART OF THE DECLARATION: root = R1,
   the cherry join of the topology's first pair (GM likelihoods are
   re-rooting invariant, GM prior pushforwards are NOT — verified
   numerically at N=2). States A,C,G,T alphabetical; matrix rows = parent
   state. R0 class fence: GM sits OUTSIDE the leaf-exchangeable forced-tie
   class (counterexample on record) — `px.compare` never short-circuits GM
   on a stabilizer tie and the R0 precheck lists NO applicable tie
   register.
4. **Gates (V17)**: (a) calibration-record discipline — when a record
   resolves, its summary must equal a recomputation from its own runs;
   when none does, the front door refuses BY NAME; (b) reduction pins
   GM@JC-pin == `certified_evidence` JC69 TreeLik and GM@K2P-pin (ACGT
   coding, partner i XOR 2) == the K2P kernel, both driven through the
   FULL cube path, tol 1e-8; (c) the disabled importance-sampling path
   must refuse by name (see below). ERROR REPORTING: every certificate
   carries the seed-replicate SD at the configured budget (n_rep=4
   independent SMC replicates; float-class, LABELED internal-coherence
   bar) plus the pooled log-mean-exp view. CALIBRATION: behind the release
   flag the lane requires an `R3-cal-gm`-schema record
   ($PHYLOEXACT_GM_CALIBRATION, or staged at
   `phyloexact/lanes/data/calibration_gm_v1.json`); none is bundled, and in
   this release the front door refuses every GM R3 evidence request by
   name BEFORE any record is looked for (RELEASE_OFFERS_GM_R3 = False).
   Adequacy hook:
   `lanes.gm.sufficient_stats` (raw site-pattern counts).

   **R2 count (the argument; no measurement is quoted and none ships)**:
   the plain interval form the package's other R2 lanes use — a box
   partition of the parameter cube, an interval enclosure of the likelihood
   on each box clamped to [0, 1], the box contribution L × volume, greedy
   largest-width bisection — is refused for GM by count. GM has 63 free
   parameters: a root distribution and five unconstrained transition
   matrices, every row a point of the 3-simplex, each written in stick
   coordinates on the unit 63-cube (three sticks per row, an entry a
   product of stick factors u or 1 − u). The enclosure of a site-pattern
   probability on a box is the sum over the internal states of products of
   those stick intervals. Every stick the likelihood depends on — all 63
   once each leaf shows every base, the production case — enters some
   site-pattern probability as a factor of some term, and while its axis
   still spans the whole unit interval that factor is [0, 1]; the width of
   a product with a [0, 1] factor equals the upper bound of the remaining
   factors, a quantity that bisecting the OTHER axes drives to the value of
   those factors, not to zero. So that site's enclosure has a width floor
   that only narrowing that axis lowers, and the certified bound on the
   likelihood cannot tighten below it until every axis the likelihood
   depends on has been narrowed. A partition of the unit 63-cube into boxes
   each narrower than one half along every axis has at least 2^63 boxes
   (each such box has volume at most 2^−63), and under greedy widest-axis
   bisection — which bisects by width, not by dependence — that depth is
   where the first such box appears. Tensor quadrature is out by the same
   count (n^63 nodes). No R2 GM lane ships; the router's refusal names this
   count.

   **Why the general importance-sampling estimator is disabled for GM**:
   the importance-sampling chain used elsewhere in the package (pilot-MH +
   product-Beta/copula RQMC-IS over the parameter cube) is measurably
   biased for GM — 3.0–5.7 nats low on ALL 8 exact k=4 referee cases
   (including N=1, where Z = 1/256 exactly) and ~6.4 nats low on trnaq and
   an N=300 synthetic — while its diagnostics look healthy (ESS-frac
   1e-4–3e-4, top-1 weight 0.13–0.62). That path is removed for GM:
   requesting it raises by name, and gate V17(c) checks that the refusal
   fires.

   **Validity envelope** (binding; full statement in
   `GM_CORRECTION_CONTRACT.md`): GM evidence values are licensed only
   inside the validated tiers of the backing calibration/referee record —
   exact-referee tier first, coherence tier (weaker, data-class-bound)
   second; beyond them the lane serves fit-ladders only, because an
   out-of-envelope sequential sampler can return alive-looking,
   arbitrarily wrong logZ values (an adaptive ladder's ESS setpoint is a
   control target, not a health metric). Any GM evidence value must state
   which tier of its record covers its N.
5. **Provenance** (ref-checked, projecteuclid/DOI): general Markov model —
   D. Barry & J. A. Hartigan (1987), "Statistical analysis of hominoid
   molecular evolution", Statistical Science 2(2):191-207,
   doi:10.1214/ss/1177013353. Identifiability — J. T. Chang (1996), "Full
   reconstruction of Markov models on evolutionary trees: identifiability
   and consistency", Math. Biosci. 137:51-73,
   doi:10.1016/S0025-5564(96)00075-2; E. S. Allman & J. A. Rhodes (2003),
   Math. Biosci. 186:113-144, and (2008), Math. Biosci. 211:18-33.
   Estimator: a collapsed annealed sequential Monte Carlo sampler in the
   sense of Del Moral, Doucet & Jasra (2006), J. R. Stat. Soc. B 68:411
   (annealing after Neal 2001, Stat. Comput. 11:125), with the 63 GM
   parameters integrated out by Dirichlet–multinomial conjugacy.
   Conventions pinned:
   row-stochastic parent-row matrices, ACGT alphabetical coding, R1
   rooting, Dirichlet(1^4) blocks.

## Frontier models — built, or a measured wall with a worked R3 plug-in (gate V35)

Every model below either ships with an exact register or ships with (i) a
worked, tested `px.PlugIn` example under `examples/` that runs at R3 today,
(ii) the specific obstruction that stands between it and an exact or
enclosure register, and (iii) a measured pilot receipt. The plug-in
identities are gated by V35 (their walls recorded in `VALIDATION_REPORT.json`,
a per-run output); the documented-budget pilots are emitted by
`scripts/frontier_pilots.py` on the N=68 tRNA-Gln quartet and SHIPPED as
`pins/frontier_measure/FRONTIER_PILOTS.json` (producer block, embedded
certificates, walls; sha-pinned in `lanes/_pins.py` and checked by gate
V36 — every row bound to its certificate, every certificate verified on
the pinned quartet). Every wall quoted for a pilot lives in that receipt.
The pilots are R3 POINTS with no error bound: a plug-in's point is graded
by no calibration record of its own, and at N = 68 the quartet lies
outside the shipped JC record's regime (N <= 32) besides -- each pilot
certificate says 'ungraded' by name (`calibration.regime`).

- **K3ST**: BUILT — the exact micro register above (both rational
  domains, N ≤ 5 measured envelope, gate V35).
- **JC+R at locus scale**: the micro-scale exact engine ships (see the
  JC+R entry above), but a locus-scale exact engine is ruled out by
  measurement — the exact-core cost tracks the dense cap at ~n^8.2 for
  r=4, putting a tRNA-scale locus at ≈1e19 multiply-adds, 5.6–6.5 orders
  of magnitude beyond feasible.
- **Covarion (two-state switch on JC69; Tuffley & Steel 1998)** —
  `examples/covarion_plugin.py`, d = 7 (five branches, switching scale
  nu ~ Exp(1), stationary ON fraction pi_on ~ U(0,1); declared priors in
  the file). Register reachable today: R3 via `px.PlugIn` — the shipped
  pilot on the 68-site quartet at budget 20,000 (`FRONTIER_PILOTS.json`).
  The obstruction to an exact register is structural: the hidden switch
  destroys the base symmetry the exact registers' Hadamard fold relies on
  (the 8-state kernel is not a function of a group difference on the
  observed alphabet), and the site likelihood is not a polynomial in
  per-edge variables with a rational-moment prior — the 2x2 switch blocks
  have eigenvalues -(lam+nu)/2 ± sqrt(((lam+nu)/2)^2 - lam nu pi_on),
  lam in {0, 4/3}, so the edge factors are exponentials of irrational
  functions of (nu, pi_on). No rationality lemma, no R1. An R2 enclosure
  would be the v3 box path over the seven parameters with the spectral
  certification replaced by the closed-form 2x2 blocks; it is not built.
  Identities gated (V35): pi_on = 1 is JC69 pointwise (gate tolerance
  1e-9) and, as a branch-only plug-in, its R3 evidence matches the EXACT
  JC69 R1 value on the 12-site prefix within the calibrated run tolerance
  at budget 10,000 (the tolerance read from the shipped calibration
  table; the measured deviation is in the gate's report); nu = 0 is JC +
  invariant sites (independent closed form, 1e-9); the closed-form 8x8
  transition matrices equal scipy expm of the covarion generator
  (1e-10).
- **CAT-lite (two-profile Poisson mixture; Lartillot & Philippe 2004)** —
  `examples/cat_mixture_plugin.py`, d = 12 (five branches, two flat-
  Dirichlet profiles, weight w ~ U(0,1)). R3 via `px.PlugIn` — the shipped
  pilot at budget 20,000 (`FRONTIER_PILOTS.json`). The obstruction: a single
  rational profile pi already gives F81 factors e^{-mu t} with
  mu = 1/(1 - |pi|^2), so a per-edge variable x_e = e^{-t_e} makes each
  factor x_e^mu — polynomial only for integer mu, and two classes need
  x^{mu_1} and x^{mu_2} simultaneously (the integer-rate JC+R situation,
  whose measured cost wall rules out locus scale); integrating the
  profiles over the simplex destroys even that (mu(pi) is a rational
  function of the integration variables and int x^{mu(pi)} dpi is an
  exponential-integral, transcendental). A pinned-profile integer-mu
  CAT-lite would be an exact register of JC+R type at JC+R cost; not
  built. Identities gated (V35): identical profiles equal single-profile
  F81 pointwise (the F81 evaluator itself equals the zoo HKY85 at
  kappa = 1, an independent implementation; gate tolerance 1e-9; F81:
  Felsenstein 1981, J. Mol. Evol. 17:368–376, doi:10.1007/BF01734359);
  uniform profiles equal JC69 pointwise and, branch-only, the exact JC69
  R1 value within the calibrated tolerance.
- **MSC quartet (multispecies coalescent; Rannala & Yang 2003)** —
  `examples/msc_quartet_plugin.py`, d = 3 (balanced species tree with
  cherry height T ~ Exp(4/3), root increment D ~ Exp(4/3), population
  size theta ~ Exp(1)); the gene tree is integrated out over the 25
  coalescent histories of the balanced quartet by NQ = 6 Gauss–Legendre
  (inverse-CDF-substituted truncated cherry waiting times) / Gauss–
  Laguerre (root waiting times) quadrature — 5,400 gene trees per
  parameter draw, each scored by JC69 on its fold-class counts. The
  declared model IS this discretized integral. R3 via `px.PlugIn` — the
  shipped pilot on the 68-site quartet at budget 2,000
  (`FRONTIER_PILOTS.json`). Obstruction: the coalescent density is a product of
  exponentials of the coalescence heights and the JC69 likelihood on the
  gene tree is a polynomial in e^{-4h/3} of those same heights, so at a
  PINNED rational (T, D, theta) every history's integral is a rational
  number of JC type (an exact register of JC+R cost, not built); but the
  species-tree parameters enter through e^{-2D/theta} and e^{-4T/3}, and
  integrating (T, D, theta) over any continuous prior leaves exponents
  that are rational functions of theta — no polynomial structure, no
  rationality lemma. An R2 enclosure would be the v3 box path over
  (T, D, theta) with certified Gauss rules; not built. Identities gated
  (V35): with no data the quadrature reproduces the gene-tree topology
  probabilities 1 - (2/3)e^{-2 tau}, (1/3)e^{-2 tau} x2 (tau = 2D/theta)
  within the gate's 1e-10 tolerance; the no-ILS limit theta -> 0 equals
  JC69 on the species tree (pendants T, internal 2D) within 1e-4.
  Declared-quadrature sensitivity on the 68-site quartet is recorded by
  the gate, not gated: NQ = 6 vs NQ = 12 differ at random parameter
  points by the amount printed in the gate's report (the sharply peaked
  68-site likelihood is under-resolved by six Laguerre nodes); no other
  quadrature order or Monte Carlo referee is receipted by this package.
  Per-window products remain NOT an MSC method; this plug-in is the only
  MSC object in the package and it is float-class.
- **Free-parameter R2 beyond κ**: κ free for HKY85 ships (`lanes.free_r2`,
  "Free-parameter R2" above; the pinned-point R2 holds the substitution
  parameters at the rationalized ML point or at a point the caller pins);
  κ + π free for HKY85 and the 13 free parameters of GTR+Γ4 are refused
  by name with the cost walls by count stated there. **R2 adequacy for models
  other than JC69** (the JC69 R2 adequacy
  route ships, gate V30; K2P's 36-class system would need a K2P stage-1
  enclosure, which does not exist) is refused by name. A **GM enclosure** is
  refused with the cost wall by count (GM entry, "R2 count": the argument; no
  measurement is quoted and none ships). Two-sidedness of a stage-2
  enclosure is measured per run (SPEC rule 3).
