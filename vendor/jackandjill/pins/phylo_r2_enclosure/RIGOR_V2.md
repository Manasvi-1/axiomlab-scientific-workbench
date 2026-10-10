# RIGOR_V2 — R2 v2: two-sided certified GTR+Gamma4 enclosure

Files: `enclosure_v2.py` (all v2 code); the v3 record (`RIGOR_V3.md`,
`GATE_RESULTS_V3.json`) supersedes the v2 gate record. v1 files
(`enclosure.py`, `RIGOR.md`) are imported READ-ONLY and unmodified.

Target and SCOPE: Z = ∫_{(0,1)^5} L(u) du for the trnaq 12|34 quartet;
branch prior t_e ~ iid Exp(4/3) is absorbed EXACTLY by u_e = exp(-4 t_e/3)
(density of u_e is uniform on (0,1); v1 RIGOR.md §stage-2). Models:
JC69 (sanity gate; exact rational Z banked from R1) and the PINNED-POINT
GTR+Gamma4 (phyloexact 'GTR+G'): pi=(3/10,1/4,1/5,1/4), s=(2,8,1,3,10,1),
alpha=1/2, Yang-1994 mean-category rates, NCAT=4, ALL FIXED at the same
exact rational point as v1 stage-2; the integration variables are the
d=5 branch cube ONLY. This is NOT the free-parameter d=14 'GTR+G4-Yang'
zoo integral — no free-parameter enclosure is claimed anywhere in this
lane.

---------------------------------------------------------------------------
## 1. Register split (heuristics vs bounds)

FLOAT (heuristic, non-rigorous — used ONLY to decide *where* to work):
  * `float_stage` (`enclosure_v2.py`): Sobol scan + L-BFGS MAP + numeric
    Hessian. Output only steers the warm-start presplit (which boxes to
    pre-refine) and the split-target widths. Written to
    `v2_float_<model>_<case>.json`, labeled `register: FLOAT`.
  * v1's float IS estimate (`gtr_float_logZ`) — diagnostic cross-check only.
  * Scheduler priorities, batch order, stop tests on running float sums.
NO numerical value from this register enters any bound. If the float stage
were arbitrarily wrong, the enclosure would still be VALID (only slower).

RIGOROUS (arb balls with outward rounding / exact fmpq end-to-end):
  * every per-box enclosure, every P-matrix entry, the gamma-rate
    enclosures, the final interval assembly, the strip bound, the gate
    containment tests, and the reported logZ interval.

---------------------------------------------------------------------------
## 2. Bound chain

(1) Domain partition. The evaluated leaves are a finite partition of
    [2^-400, 1]^5 into axis-aligned boxes with exact dyadic-rational
    endpoints (initial grid + midpoint bisections; `v1._split_box`).
    The complement strip {min_e u_e < 2^-400} has volume
    1-(1-2^-400)^5 < 5·2^-400 and 0 <= L <= 1 (likelihood of a
    probability model), contributing the exact interval
    [0, 1-(1-2^-400)^5], added in fmpq at assembly
    (`adaptive_run`, same as v1). At Z ~ 2^-369 (JC) this is a
    ~2^-29 relative perturbation — absorbed in the reported interval.

(2) Per-box enclosure (UNCHANGED v1 code, `v1._g_box`): intersection of
    (a) plain interval evaluation of L(box)*vol, L clamped to [0,1];
    (b) log-space mean-value form: for l = log L and box center m,
        l(u) ∈ l(m) + g·δ ± ρ with g = mid(G), ρ = Σ_e rad(G_e) h_e,
        where G_e are balls containing ∂_e l EVERYWHERE on the box
        (additive over sites; `v1._grad_logL`); the linear term is
        integrated EXACTLY (∫ e^{gδ} = 2h sinh(gh)/(gh)), giving
        ∫_box L ∈ L(m)·vol·Π_e [sinh(g_e h_e)/(g_e h_e)]·exp(±ρ).
        Applied only when every pattern-probability ball is certified
        positive and ρ < 500. Proof in v1 RIGOR.md; v2 calls this code
        verbatim.
    Any finite partition with valid per-box enclosures sums (exactly,
    step 5) to a valid enclosure of Z — the v2 scheduler changes are
    therefore RIGOR-NEUTRAL (see §3).

(3) P-matrix enclosures (NEW in v2 — replaces arb_mat.exp for speed and
    tightness; `_pmats_jc`, `_pmats_spec`, initializer `_init_v2`):
    * JC (NCAT=1, unit rate): exp(Q_JC t) at u = e^{-4t/3} has the exact
      closed form P_same=(1+3u)/4, P_diff=(1-u)/4, and QP = Q·P has
      QP_same=-u, QP_diff=u/3 (direct multiplication of the exact
      rational Q with P). Both are monotone linear in u, so the interval
      image over box edge [a,b] is the exact fmpq endpoint hull, taken
      as arb(lo).union(arb(hi)) ⊇ truth. Clamped to [0,1] / [-CQ,CQ] as
      in v1 (valid: P stochastic, QP row-bounded).
    * GTR (`spectral_certified`): with D=diag(pi), D^{1/2} Q D^{-1/2} is
      symmetric by exact rational similarity (reversibility), so the
      spectrum of Q is REAL. The characteristic polynomial of den·Q is
      computed EXACTLY (fmpz_mat.charpoly on the integer matrix den·Q)
      and its roots enclosed by certified complex root isolation
      (fmpz_poly.complex_roots / arb). Checks enforced at run start:
      all multiplicities 1, the four enclosures pairwise DISJOINT
      (certified simple spectrum), exactly one enclosure contains 0.
      Since Q·1=0 exactly, 0 is a true eigenvalue and (by disjointness)
      it is the one in that enclosure: it is snapped to the exact 0.
      Realness lets us take real parts of the acb enclosures rigorously.
      Frobenius covariants M_i = Π_{j≠i} (Q - λ_j I)/(λ_i - λ_j) are
      interval-evaluated with the certified λ enclosures; since the
      formula is exact for the true λ's (Lagrange interpolation on a
      simple spectrum), the interval result CONTAINS the true spectral
      projectors. Then, for u in the box edge and rate category k,
          P  = exp(Q r_k t(u)) = Σ_i u^{κ_ik} M_i,   κ_ik = -(3/4) r_k λ_i,
          QP = Q·P            = Σ_i λ_i u^{κ_ik} M_i,
      an identity for every diagonalizable Q; all of u (ball hull of the
      exact fmpq endpoints), κ_ik (ball product of the certified Yang
      rate interval r_k — v1 `gamma_rates_certified`, rigorous bisection
      on arb's regularized incomplete gamma — and the certified λ_i),
      and M_i are balls, and arb's pow/mul/add are outward-rounded, so
      the computed entries CONTAIN the true entries for EVERY u in the
      box. Clamps as in v1.
      Defense-in-depth (not needed for validity): Σ_i M_i ∋ I and
      Σ_i λ_i M_i ∋ Q entrywise (asserted at startup); runtime
      cross-check against v1's arb_mat.exp enclosures showed entrywise
      overlap and ~12x tighter balls on wide intervals (cat-3, u width
      1/32: ±0.0057 vs ±0.067).
      If ANY certification step fails, the code returns None and the run
      falls back to v1's arb_mat.exp path (never happened for this Q).

(4) Crash safety: every evaluated cell (id, exact dyadic box, dyadic
    ball as integer man/exp pairs, split scores) is appended to
    `v2_cells_<tag>.jsonl` before it can be split; splits are logged as
    tombstones. A rerun replays the log (torn tail line tolerated) and
    resumes with the identical leaf partition. Ball transfer is dyadic-
    integer, hence LOSSLESS (no decimal round-trip; cf. the banked
    sympy.nsimplify lesson — no float/decimal ever touches the register).

(5) Exact assembly (`_assemble`, v1 scheme): each leaf ball is
    (mm·2^me) ± (rm·2^re) with integer mm, rm; sums are integer shifts
    to the common minimum exponent, then a single fmpq scaling — EXACT.
    Strip interval added in fmpq. Final report: lo = mid-rad,
    hi = mid+rad in fmpq; logZ enclosure via arb(lo).union(arb(hi)).log()
    at 256 bits (outward-rounded); width_nats = upper bound of
    log(hi/lo). Containment tests are |Z_exact - mid| <= rad in EXACT
    fmpq arithmetic.

---------------------------------------------------------------------------
## 3. Why v1's stage-2 lower bound collapsed, and why the v2 scheduler fixes it

Summary: v1's `lcut` economy skipped the
mean-value pass on every box whose plain upper bound sat >40 bits below
the current refinement front. With the front at ~2^-180 and the true mass
at ~2^-369, ALL mass-carrying boxes were skipped, so their lower bounds
stayed at plain-interval ~0 and the total lower endpoint was <= 0
(logZ_lo = -inf); the upper bound crept down only ~h^2 per 32-fold cell
multiplication. v2 removes the skip entirely (the pass is pure
scheduling; validity never depended on it): once a box is fine enough
for positivity and ρ < 500, its radius collapses to ~2ρ·L(m)·vol — the
true local mass scale — and the priority queue (largest radius first)
then does exactly the right thing: total radius ≈ 2·(mass-weighted ρ)·Z.
The float-MAP presplit merely front-loads this collapse. None of these
choices appear in any bound; they only decide which boxes get refined.

Two further scheduling repairs proved necessary at GTR scale (both
rigor-neutral: they only change WHICH exact partition is produced):
* pick_split_dim (`enclosure_v2.py`): v1's plain-only boxes store TIED
  split scores (the halfwidths), and argmax-on-ties always split dim 0 —
  so the two structural obstructions were never attacked: (a) boxes
  touching a u=1 face (mismatch probabilities -> 0 there; positivity of
  the pattern balls fails by interval slop until the face is isolated),
  and (b) "deep columns" [2^-400, w] (branch-time range T = -(3/4)log u
  spans ~200 units; P balls stay wide — in GTR the SLOW Gamma category
  mixes only at u < ~2^-500, i.e. never on the domain — so these boxes
  are plain-only forever). The v2 chooser detects plain-only boxes
  (scores == halfwidths) and weights dims by T-range + face proximity.
* split_children (`enclosure_v2.py`): a deep column descends only one
  dyadic level per queue visit under bisection (midpoint of [2^-400,w]
  is w/2). v2 emits the 15 dyadic shells + tail in ONE operation (an
  exact tiling of [a,b] — same partition invariant as bisection).
  Probe: the tail [2^-400, 2^-20] x (narrow others) has plain radius
  ~5.5e-125, negligible at the ~1e-112 budget, so one multiway split
  retires a column that bisection needed ~15 queue visits for.
Diagnostic for the record (GTR mid-run, 477k leaves): radius shares of
the top-60k boxes: 33% deep-column, 10% u=1-face, 9% both, 8%
mass-region — measured from the .jsonl cell log (replayable).

Feasibility law (measured, float register): with per-box width
~ Σ_e H_ee h_e², JC MAP Hessian diag ≈ (234, 151, 262, 355, 216),
mass region ~ ±4σ per axis, the box path needs ~(8·sqrt(5/eps))^5 cells:
eps=1 nat → ~3e5; eps=0.46 → ~2e6; eps=1e-3 → ~1e13 (IMPOSSIBLE at any
feasible budget; this is intrinsic to O(h²) box forms in 5-D, not a code
limitation). Hence the JC gate's 1e-3-nat leg is discharged by the
polynomial-EXACT evaluator (§4 leg B), while the box path is validated by
exact containment at its honest achieved width (§4 leg A).

---------------------------------------------------------------------------
## 4. JC sanity gate (gap-4) — two legs, one exact reference

Reference: exact rational Z for trnaq 12|34 under JC69 with the SAME
u-parameterization/prior, banked by R1 and two-prime-set verified
(the R1 exact-rational control for this quartet; logZ = -261.40306415034736590814...).
Both legs test |Z_exact - mid| <= rad in exact fmpq.

Leg A (validates the GTR code path): the v2 adaptive-box machinery — the
IDENTICAL `_g_box` / `_pmats_jc` / scheduler / assembly used for GTR
(JC = NCAT=1, unit rate, pi=1/4, s=1 through the same code) — run on the
JC case. Gate: containment (hard); width reported honestly (cannot reach
1e-3, §3).

Leg B (meets the 1e-3-nat width leg): v2's sub-box tensor Gauss-Legendre
evaluator (`_glb_init`/`_glb_pair`/`jc_gl_boxes`) on the 2-box
decomposition [0,1/2]∪[1/2,1] × [0,1]^4. The JC integrand is a
polynomial of degree <= N (#sites = 68) in EACH u_e separately; the
affine map to a sub-box preserves per-axis degree; n = 35 >= (N+1)/2
GL nodes per axis are therefore EXACT per axis (degree 2n-1 = 69 >= 68),
and by Fubini the tensor rule is exact on each box. Nodes/weights are
certified balls (arb.legendre_p_root), all arithmetic arb, assembly and
containment exact fmpq. The ONLY error is arb rounding: width ~1e-30.
This leg exercises v2's sub-box evaluator + multi-box exact assembly.
(It is exact only for POLYNOMIAL integrands, i.e. JC; it cannot replace
the box path for GTR, whose integrand has irrational u-powers.)

## 5. GTR+Gamma4 two-sided enclosure (gap-5)

v2 adaptive-box machinery, spectral P-matrices, target width 1 nat,
honest measured width reported whatever it is. Float IS cross-check
(non-rigorous) recorded for diagnostics only.

---------------------------------------------------------------------------
## 6. Gate results

(the v2 gate results as measured; the v2 result files are not shipped
and the v3 record supersedes them)

* gap-4 leg B (JC GL exact): PASS.
  logZ = [-261.4030641503473659081437165404568962 +/- 4.60e-35],
  width 1.75e-35 nat <= 1e-3;  |Z_exact - mid| <= rad in exact fmpq: TRUE.
  (2-box decomposition, n=35 nodes/axis).
* gap-4 leg A (JC box machinery): containment PASS / width-vs-1e-3 FAIL.
  |Z_exact - mid| <= rad in exact fmpq: TRUE (the correctness gate on the
  GTR code path). Honest final width 1.889 nats TWO-SIDED,
  logZ in [-262.25206, -260.36344], 623,731 certified leaves (first run
  3.532 nats).
* gap-5 (GTR+Gamma4 pinned point): FAIL vs the 1-nat two-sided target —
  ONE-SIDED as measured: logZ_hi = -244.46607, lower -inf,
  3,348,945 certified leaves. For scale: v1's certified upper bound was
  -54.44; the (non-rigorous) float IS estimate is ~ -255.7. The
  machinery's two-sidedness is proven on JC (leg A); GTR two-sidedness
  needs the v3 forms (§7). Shipped as measured, 2026-07-11.

---------------------------------------------------------------------------
## 7. PLATEAU — why the box path stalls; v3 recommendation (future work)

Observed (both models; radius census over the .jsonl cell logs): after
the mass region converges, the residual radius is spread over ~1e5
PLAIN-ONLY boxes of two kinds — (i) boxes touching a u=1 face, where
mismatch-pattern probabilities -> 0 and interval lower bounds fail
positivity by ball slop until the face is finely isolated; (ii) deep
near-0 columns, where |dt/du| = 3/(4u) blows up (mean-value rho >= 500
always) and, for GTR, the slow Gamma category (r_1 ~ 0.033) never mixes
anywhere on the domain (mixing would need u < ~2^-500), keeping its P
balls wide. Plain enclosures there decay only ~O(h) per queue visit, so
the TOTAL radius decays roughly linearly in evaluations (measured: JC
rel 0.79 -> 0.74 over ~40 min; GTR radius ~4-5x/hour against 8 remaining
orders of magnitude). Wall-clock cannot close this; it is a
form-order/parameterization limitation, not scheduling.

v3 recommendation (<=5 lines):
1. Second-order centered forms: integrate the diagonal quadratic of
   log L exactly per axis via erf (arb-certified), demoting the error to
   cross-Hessian + O(h^3).
2. log-u (T-space) charts for the near-0 region, absorbing 3/(4u) so the
   mean-value form activates on columns.
3. Positivity via monotone corner evaluation of the u^kappa spectral
   form (certified lower corners for p_c) instead of ball sums —
   unlocks the mean-value form at the u=1 faces at current box sizes.

Two scheduling-register fixes made during the v2 runs affected no bound:
every stop test recomputes its running sums with a fresh `math.fsum`
(`fresh_sums`), and u**kappa on coarse first-column boxes is evaluated by
monotone endpoints (§2(3)) rather than a hull ball.
