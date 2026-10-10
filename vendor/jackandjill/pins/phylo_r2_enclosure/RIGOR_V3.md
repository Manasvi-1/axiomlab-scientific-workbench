# RIGOR_V3 — R2 v3: second-order box path with partition-identity gating

Files: `enclosure_v3.py` (all v3 code; imports v1 `enclosure.py` and v2
`enclosure_v2.py` READ-ONLY) and `GATE_RESULTS_V3.json` (the machine
record of section 4).  No v1/v2 file is modified.

Target and SCOPE: unchanged from RIGOR_V2.md §0 — Z = ∫_{(0,1)^5} L(u) du,
trnaq 12|34 quartet, branch prior t_e ~ iid Exp(4/3) absorbed exactly by
u_e = exp(-4 t_e/3); JC69 (calibration; exact rational Z banked) and the
PINNED-POINT GTR+Gamma4 (same exact rational pin as v2; d=5 branch cube
only, no free-parameter claim).

---------------------------------------------------------------------------
## 1. Register split (unchanged)

FLOAT (placement only): v2's `float_stage` MAP/Hessian (drives presplit),
scheduler priorities, batch order, stop tests, chart/guard thresholds
(`TCHART_B`, `TRANGE_GUARD`, `RHO_CAP` — these choose WHICH form/box is
attempted, never what a bound says).  If every float heuristic were wrong,
enclosures would still be valid (only slower).
RIGOROUS: every per-box enclosure, all P/derivative-matrix enclosures, the
erf/erfi integrals, the interval assembly, the partition-identity gate
(exact Fractions), containment tests (exact fmpq).

---------------------------------------------------------------------------
## 2. Bound chain

(1) DOMAIN PARTITION + IDENTITY GATE (v2 §2(1) plus enforcement).
    Leaves are a finite partition of [2^-400, 1]^5 into axis-aligned boxes
    with exact rational endpoints (initial sixths grid + midpoint
    bisections + the v2 multiway dyadic-shell tiling; all children tile
    their parent exactly).  The complement strip contributes the exact
    interval [0, 1-(1-2^-400)^5] in fmpq at assembly (v1 proof).
    ENFORCEMENT (new): the partition property is no longer an argument
    about the log — it is CHECKED: at every assembly the leaf volumes are
    summed in EXACT Fraction arithmetic (`partition_gate`) and must equal
    (1-2^-400)^5 EXACTLY, else `report_v3` raises and refuses to emit any
    result json.  No partition identity, no bound.
    Crash-safe log protocol (`adaptive_run3`/`replay_v3`): a root MANIFEST
    is the first fsync'd line; children eval records (each carrying its
    parent id) are written and fsync'd BEFORE the parents' split
    tombstones; on replay, children whose parent lacks a tombstone are
    DROPPED (their parent is still a live leaf) and manifest roots without
    eval records are re-evaluated.  Hence every reachable log state
    replays to an exact partition.  Exercised: (a) live SIGKILL mid-run →
    resume gate PASS; (b) deterministic torn-tail truncation (children
    written, tombstones cut) → 512 orphans dropped, gate PASS (deficit 0).

(2) PER-BOX ENCLOSURE — SECOND-ORDER CENTERED FORM (`_g_box3`).
    Always valid, always intersected with the plain interval enclosure
    (L clamped to [0,1], v1 argument).  On a box X (convex) with per-axis
    chart variables x_e (u_e or t_e = -(3/4) log u_e, §3) and expansion
    point m (the exact rational u-midpoint; its t-image is a ball):
    Taylor with Lagrange remainder along the segment m→x gives, for the
    log-integrand l~ (= log L plus, for t-axes, the exactly-linear prior
    log-Jacobian log((4/3)e^{-4t/3})),
        l~(x) = l~(m) + Σ_e g_e δ_e + (1/2) δ^T H(ξ) δ,   ξ ∈ X.
    With H(X) the interval Hessian over the box (certified balls, §4),
    c_e = mid(H_ee(X)) an exact dyadic choice, and |δ_e| ≤ h_e:
        l~(x) ∈ l~(m) + Σ_e g_e δ_e + (1/2) Σ_e c_e δ_e² ± ρ₂,
        ρ₂ = (1/2) Σ_e rad(H_ee(X)) h_e² + Σ_{e<f} mag(H_ef(X)) h_e h_f.
    Exponentiating and integrating (Fubini; the ± ρ₂ envelope is constant):
        ∫_X L du ∈ L(m) · Π_{t-axes}(4/3)u*_e · Π_e I_e · exp(±ρ₂),
    where I_e = ∫ exp(g_e δ + c_e δ²/2) dδ over the exact axis range
    (u-axes: exact dyadic ±h_e; t-axes: ball images of the exact
    endpoints).  ρ₂ demotes the error to cross-Hessian + O(h³): the v2
    first-order form paid Σ_e H_ee h_e² (full diagonal), v3 pays only the
    diagonal's VARIATION (O(h³)) plus the cross terms — measured per-box
    tightening 9.5–137x (JC), 5.4–9.8x (GTR); see GATE_RESULTS_V3.json
    (gap1_centered_form_unit_check).
    The form is attempted only when every pattern ball is certified
    positive (§5) and ρ₂ < 500 — both are attempt-gates, not validity
    assumptions.

(3) THE 1-D INTEGRALS I_e (`_iqe`) are enclosed by the intersection of
    two independently valid enclosures:
    (a) product bound: ∫ exp(gδ)dδ (exact antiderivative when the ball g
        excludes 0, else mean-value) times the range enclosure of
        exp(cδ²/2) (pointwise factor bound; both factors positive);
    (b) when the sign of c is certified: the exact closed form
        c<0:  e^{-g²/(2c)} √(π/(-2c))·(erf-difference at the endpoints),
        c>0:  the same with erfi,
        arb-ball evaluated (arb's erf/erfi are certified); the enclosure
        holds for EVERY g* in the ball g and every endpoint in its ball
        (continuity of the closed form + outward rounding).
    Intersection of valid enclosures is valid; a failed intersection
    (impossible unless a bug) falls back to (a) alone.

(4) DERIVATIVE-MATRIX ENCLOSURES (`_dmats`), per chart:
    * t-chart:  dP/dt = r_k·(QP),  d²P/dt² = r_k²·Q·(QP), with QP the v2
      certified Q·P enclosure and Q the exact rational generator — an
      identity for P = exp(Q r_k t); BOUNDED as t→∞ (this is what kills
      the 3/(4u) blowup on deep columns).
    * u-chart, JC: P is exactly linear in u (P_same=(1+3u)/4,
      P_diff=(1-u)/4): dP/du = const (exact), d²P/du² ≡ 0.
    * u-chart, GTR: spectral form (v2 §2(3), certified simple spectrum):
      dP/du = Σ_i κ_i u^{κ_i-1} M_i, d²P/du² = Σ_i κ_i(κ_i-1) u^{κ_i-2} M_i;
      u^x is monotone in u for every fixed real x, so the union of the
      endpoint ball-images contains the range for every exponent in the
      certified κ balls.  The GTR v3 path REQUIRES the certified spectral
      data (no matrix-exp fallback; the run refuses to start otherwise).

(5) HESSIAN BALLS OVER THE BOX (`_jets`): for site pattern probabilities
    p_s (additive over rate categories, multilinear in the per-edge
    matrix entries), the first/second partials substitute the derivative
    matrices of §4 edge-by-edge (product rule for the multilinear form —
    exact algebra, ball evaluation).  Then
        H_ef(log L) = Σ_s w_s (F_ef/p_s - (F_e/p_s)(F_f/p_s)),
    every factor a box ball evaluated at the same x, so the resulting
    ball contains H_ef(x) for EVERY x in the box.  Point jets at m give
    g_e and L(m) the same way (point intervals).

(6) CORNER-MONOTONE POSITIVITY (`_corner_refine`): for a pattern whose
    plain ball is not certified positive, the axis-signs of ∂p/∂x_e over
    the box (from the F_e balls; for t-axes the u-sign is flipped since
    dt/du < 0) certify the minimizing/maximizing corner per axis; p is
    then evaluated at the exact corner points (uncertified axes keep
    their full interval — a valid relaxation bracketing the box min/max
    by monotonicity in the certified axes).  The refined ball
    (intersection with the plain ball) is a valid enclosure of p over
    the box and is certified-positive at box sizes where the plain hull
    fails by ball slop — this unlocks form (2) on the u=1 faces.  Boxes
    containing the all-ones corner have inf p = 0 for mismatch patterns
    and legitimately stay plain-only (their volume → 0 under refinement).

(7) ASSEMBLY: v1/v2 exact integer-shift scheme (`v2._assemble`), strip
    interval added in fmpq, logZ interval at 256 bits outward-rounded,
    containment |Z_exact - mid| ≤ rad in exact fmpq — all unchanged —
    but only reachable through the §2(1) partition gate.

---------------------------------------------------------------------------
## 3. Charts

Axis e uses the t-chart iff b_e ≤ 1/16 (exact fmpq test on the box, so the
chart is a deterministic function of the partition — scheduling register).
The partition itself NEVER leaves u-space (exact rationals); only the
per-box integral is computed in t where chosen: ∫_a^b f(u) du =
∫_{t(b)}^{t(a)} f(e^{-4t/3})·(4/3)e^{-4t/3} dt exactly (monotone C¹
substitution), with the ball images of the exact endpoints as limits.
The prior Jacobian is exactly linear in log-space and is absorbed into the
linear term of (2) (slope -4/3, value (4/3)u*_e exact rational).

## 4. Gates (machine record: GATE_RESULTS_V3.json)

* gap-1 unit check: brute 4^5 v3-subdivision interval CONTAINED in the
  single-box v3 interval on all test boxes (mass/face/deep, JC and GTR);
  tightening factors in GATE_RESULTS_V3.json.
* Partition-identity gate: MANDATORY at every assembly (see §2(1));
  exercised by SIGKILL and torn-tail tests.
* JC calibration (gap-2): PASS. width 0.04673 nats TWO-SIDED, logZ in
  [-261.42575, -261.37902], 6,665,764 leaves, a 15-minute pilot plus a
  45-minute capped resume on 48 cores;
  containment of the banked exact rational Z (two-prime-verified,
  logZ = -261.40306415034736...) TRUE in exact fmpq through the gated
  assembly (partition gate PASS, deficit 0).  Containment + width were
  independently re-verified from the banked cell log.
  PLATEAU BROKEN: v2 flat at 1.889 nats; v3 40x below with the
  width-vs-time slope still negative at the budget cap (-1.5e-4 /s).
* GTR (gap-3): honest ONE-SIDED as measured.  logZ_hi = -252.10507,
  lower endpoint <= 0 (rel radius 2.28 when the run ended), 3,033,883 leaves,
  a 15-minute pilot plus about 60 minutes of the capped resume on 64 cores
  before the driver process ended; banked by assembly-only replay of the cell log
  (partition gate PASS, deficit 0, 0 orphans dropped).  For scale: v2's
  final upper bound was -244.466 after 2.5h x 88c — v3 is 7.64 nats
  tighter in ~1/3 the core-hours, and the pilot alone (-246.56 at 15
  min) already beat it.  Two-sidedness of the v3 machinery is proven on
  JC (gap-2); the GTR lower bound needed the remaining ~90 min of budget
  (float rel was falling ~2e-4/s in log when the run ended).

## 5. Crash-safety note

* The banked GTR run ended before its budget; NO BOUND WAS AFFECTED: per
  the crash-safe protocol the banked cell log replayed to an exact
  partition (gate PASS, deficit 0, 0 orphans — the end landed between
  batch fsyncs) and the result json was produced by `assemble` from the
  banked cells only.  This is exactly the failure mode v3's partition
  logging was built to survive, exercised on the banked artifact.
* Scheduling-register note: the [round] float `rel` telemetry is
  diagnostic only; all banked numbers come from the exact fmpq assembly.
