# AMBIGUITIES.md — recorded resolutions where the spec is ambiguous

`SPEC.md` and the model registry (`MODELS.md`) leave some readings open.
Each entry here records one such ambiguity, the resolution implemented, and
the reason for it.  Nothing register- or certificate-relevant was resolved
silently: where a judgment call affects what a certificate claims, the call
is written down here and, where possible, gated in `px.validate()`.

## A1. Rule 1 ("requested comparison is forced-tied") vs single-topology `evidence()`

SPEC rule 1: "ALWAYS compute R0 first (free): if the requested comparison is
forced-tied, return the R0 certificate with the tie verdict — no arithmetic."
`px.evidence(ds, topology=...)` requests ONE topology's evidence, which is
not a comparison; a tie does not determine the value, so returning only the
R0 certificate would leave the request unanswered.

Resolution: the R0 pre-pass ALWAYS runs and its verdict (stabilizer orders,
forced tie pairs, the pairs involving the requested topology, and which tie
register applies to the requested model) is embedded in every certificate as
`r0_precheck`; `evidence()` then computes the value.
`px.compare(ds, topoA, topoB, model=...)` implements rule 1 literally: a
forced-tied comparison returns the R0 certificate with the tie verdict and
does NO arithmetic.  Tie applicability is register-honest: raw-stabilizer
ties hold for any leaf-exchangeable model; folded ties only for
base-symmetric models (JC/Neyman — so `compare` under K2P/GTR uses the raw
register only).

## A2. K2P full pair-mode feasibility: "N ≲ 40" alone is not tractable

SPEC rule 2 pins "K2P quartets — N ≲ 40 full".  The engine's own measured
envelope (`pins/phylo_k2p_engine/ENGINE.md`, "Anchor scale practically
reachable") shows N ≤ 40 is NOT sufficient: the mixed-cone size is driven by
m (m ≳ 13 and/or N_B ≳ 25 are out; m = 11 is already hour-scale).  The
staged cost FORM (the cone bound) over-estimates real sparse supports by
~100x, so it cannot serve as the cutoff either.

Resolution (register-relevant, so documented): R1 K2P full pair-mode
requires N ≤ 40 (SPEC) AND m ≤ 11 AND N_B ≤ 24 (the measured envelope).  One
shared pure function (`router.k2p_pair_feasible`) is used by both the router
and the execution-time preflight so they can never disagree.  Refusals
report the measured (N, m, N_B) and the pinned cost form value.

Corollary, so the SPEC constant misleads no one: m ≤ 11 and N_B ≤ 24 jointly
imply N = m + N_B ≤ 35, so the SPEC's "N ≤ 40" NEVER binds — the effective
full pair-mode ceiling is N ≤ 35.  The N ≤ 40 constant is kept (it is the
SPEC's number) but it is not the operative constraint.  Also worth stating:
within-envelope corners (m = 11, N_B = 24) are hour-scale, not minute-scale;
"feasible" means "the engine finishes", not "fast".

## A3. "any-N gate-projections" for K2P

SPEC rule 2 says K2P gate-projections are "any-N".  The gate projection IS
the JC evaluator (same staged engine, b-marginalized), whose validated CPU
envelope the same SPEC pins at N ≤ 150 for JC.  "Any-N" read literally would
promise, e.g., N = 10^4 on CPU, which is not validated at any scale beyond
N = 68.  Resolution: gate-projections inherit the JC CPU cutoff
N ≤ 150; beyond it the request raises RegisterUnavailable naming the cutoff.
(Router constant `JC_CPU_N_MAX`, one place to relax later.)

## A4. Forced R2 on JC and the N-wall

SPEC rule 3 assigns R2 to "smooth-but-not-group-based" models; forced
`register='R2'` on JC is nevertheless meaningful (stage-1 tensor-GL is
exactly the JC machinery, two-sided).  Implemented with a wall-sanity cutoff
N ≤ 150 (grid is ceil((N+1)/2)^5 certified points; N=150 is ~2.5e9 points).
Cutoff documented in the router; beyond it RegisterUnavailable names the
measured grid size.  The JC+R enclosure lane (`lanes.jcr_r2`) applies the
same rule to its own grid — ⌈(rN+1)/2⌉^5 branch points times the
outer-stick weight nodes must not exceed 76^5 (`router.JCR_R2_GRID_MAX`),
so N ≤ 75 at r = 2 — and its refusal names N, r, the grid and the cutoff.

## A5. JC denominator-bound form for the R1 certificate

SPEC requires a "denominator-bound check" in R1 certificates.  The engine
pins the pair-mode bound (256^N * lcm(1..hi)^10, hi = N+1 rect / 2N+3
mech).  For the JC gate route the Lemma-1 form used by the independent
JC/CRT pipeline (den | 256^N * lcm(1..N+1)^5) was verified against the
exact N=68 denominator and is the form checked in JC certificates.  Both
checks are a-priori bounds on the REDUCED denominator, i.e. genuine
certificate checks.

## A6. "m" in dataset_stats

SPEC defines dataset_stats = (n_taxa, N, m, folded/raw counts available)
without defining m.  Implemented as the mixed-site count: the number of
sites whose column is NOT cherry-constant (fold class not in {xxxx, xxyy})
after the topology permutation — this is simultaneously (a) the K2P engine's
|u_A| under JC folding, (b) the driver of the staged mixed cone, and (c) the
GPU-farm modulus coordinate (M = m+1), which makes "large-m JC
(m in [100, 250])" exactly the GPU envelope.

## A7. Large-m JC with N ≤ 150

The CPU exact route's cost grows with the mixed sites m AND with N (the
constant columns enter the 5-D gate cone), so 'N ≤ 150 regardless of m' is
not a service promise `auto` can keep: the receipt's saturated cells at
N = 100 with m = 25 and at N = 150 with m = 15 already exceed the per-call
budget below, and the cost keeps growing with m.  Resolution: the
`auto` envelope of the lane is MEASURED (`scripts/jc_cpu_measure.py`,
receipt `pins/frontier_measure/JC_CPU_MEASURE.json`, `router.
JC_AUTO_ENVELOPE` {32: 25, 48: 25, 68: 25, 100: 20, 150: 10} read off it: per grid N the largest m whose
saturated cells all completed within `JC_AUTO_SECONDS_BUDGET` = 480 s -- a
budget above the shipped trnaq quartet's own measured exact wall, N = 68
with m = 25, the receipt's trnaq row, so that quartet stays exact under
`auto`); inside it
`auto` runs the exact lane, outside it `auto` delivers the R3 ESTIMATE with
a route note naming N, m, the row's m_max and the measured wall of the
nearest saturated cell, and `register='R1'` or `target='exact'` runs the
exact lane at any m (the wall is the caller's to spend by name).  The GPU
envelope is consulted only for N > 150; rule 2 orders the clauses the same
way ("JC quartets ... N ≤ 150" before "Large-m JC").

## A8. JC auto-routing outside every R1 envelope

For auto JC with N > 150 and m OUTSIDE [100, 250]: rule 2's raise is pinned
to the GPU envelope ("route there IF available"), and rule 4 says "R3
otherwise".  Implemented: auto falls to R3 (with the calibration-reference
certificate); forced R1 raises with the measured N, m and both envelope
statements.  Inside the GPU envelope WITHOUT a card, auto takes the same
documented fallback -- the R3 ESTIMATE, LABELLED R3, with the exact
route's wall (the missing card) noted on the certificate by name -- exactly as
one mixed column either side of the envelope; rule 2's "NEVER silently
downgrade" is met by the label and the note (an R3 certificate never reads as
R1), and a FORCED register='R1' still raises there naming the card (gate V6
holds both cells).  Refusing auto inside the pocket would leave a
few-hundred-site quartet unserved under the default register on every CPU
host while its neighbours in m were served.

## A9. GPU compute path: CPU-gated, device execution not run here

The GPU backend wrapper (routing, probe-gating, unavailability reporting) is
V6-tested, and the lane's marshaling + CRT + self-gate pipeline is exercised
end-to-end by gate V8 through the kit's CPU engine (`core_spec.Z_spec`, the
byte-identity reference for `gpu_spec.Z_spec_gpu`).  What is NOT exercised
by the shipped battery is the GPU-device execution itself (it needs a CUDA
card).  Stated in `lanes/gpu.py`; `gpu_spec.py` carries a GPU-vs-CPU
byte-identity smoke selftest for CUDA boxes.

## A10. R3 estimator default mode

certified_evidence defaults to mode 'v2'; the shipped calibration table is
the recorded 'v1' grid ('v2' passes the accuracy gate but is not the repro
path).  Conservative default here: JC R3 uses mode='v1' (the recorded repro
spec); plug-in/GTR R3 use 'v2' (v1 is the frozen uniform-prior spec, but
both are float-class and carry the same calibration reference and the
plug-in caveat).  Override with mode='v1'/'v2'.

## A11. Canonical row serialization

"dataset_sha256 = sha256 of the canonical row serialization" — canonical
form chosen: order-independent (rows sorted by taxon name; sequences
uppercased with U->T, BEFORE column dropping), version-prefixed
("phyloexact/rows/v1"); count datasets hash their sorted nonzero count
items ("phyloexact/counts/v1").  The per-request taxa ORDER is recorded
separately in the certificate.  Documented in `dataset.py`.  Gate V12
checks the order-invariance both ways.

## A12. GPU-lane marshaling: global automorphism, NOT per-site

The canonicalization xyzx->xyzz-style maps (xyzx->xyxz, xyzy->xyyz,
xyzz->xxyz) are value-preserving on SINGLE-unsupported-class datasets
(validated byte-identical to exact R1).  Applied PER SITE on mixed datasets,
that map is NOT value-preserving: different sites would be transformed by
different tree automorphisms, which is not a change of variables of the iid
edge prior.  Concrete byte-level counterexample (gated in V8):
{AGCA:1, AGCG:1, ACGG:1, AAAA:2, AACG:1} — the kit on per-site-canonicalized
counts disagrees with the exact R1 value.

Implemented instead: search the eight 12|34 tree automorphisms for ONE
GLOBAL sigma mapping every present class into the kit's 11-class domain
(Z(sigma u) = Z(u) exactly); if none exists (always for xyzw; also e.g.
xxyz+xyzz together, or xyzx+xyzy+xyzz together), refuse cleanly BY NAME.
Refusal beats a wrong exact value — a silently wrong exact number is exactly
the failure class the register law exists to prevent.  Consequence, stated
plainly: on real alignments whose class support is not globally marshalable,
the GPU lane refuses and points to the CPU exact route / R3; full 15-class
kit support is a kit v2 item.

## A13. Quartet topology keys on non-quartet datasets

A quartet topology KEY ('12|34' etc.) with n_taxa != 4 raises; the explicit
escape hatch is `subset=[four taxa names]`, which re-derives the dataset so
the certificate's `taxa` and `dataset_sha256` describe exactly the data
analyzed.  Taxa are never silently dropped.

## A14. Empty-after-dropping alignments

An alignment whose columns are 100% dropped (non-ACGT everywhere) RAISES in
evidence()/decidability() rather than certifying the empty-product Z = 1.
Every certificate carries a `dataset` block ({kind, N_used,
dropped_columns}) so partial dropping is disclosed on the certificate
itself.  (Chosen over the "return with a dropped_all flag" alternative: an
evidence value on zero sites answers no question anyone asked.)

## A15. Saturated/adequacy lanes: copy-verbatim / adapt-in-place

The saturated and adequacy lanes are absorbed from closed standalone
modules.  Resolution: `lanes/saturated.py` is a byte-identical copy
(sha256-equal) of the pinned standalone module (shipped at
`pins/jill/saturated/saturated.py`); `lanes/adequacy.py` is adapted only
in its plumbing (sys.path shim dropped, relative imports, certificates
assembled through `certs.base_certificate` + `certs.adequacy_block`); the
pinned originals stay in place as the closed reference implementations.

## A16. V13 gate (a): sympy.nsimplify excluded

`sympy.nsimplify` is excluded from every exact-register path in this
package (it silently round-trips through floats at ~1e-20; the adequacy
module documents the same exclusion).  The integral of exact Rational
inputs is already an exact Rational, so `sympy.simplify` alone suffices;
V13's gate (a) keeps the comparison an exact `sp.Rational == Z_sympy`
equality.

## A17. grade_model on folded-only datasets: the whole call refuses

The ambient saturated reference needs the raw 4^n_taxa pattern simplex, so
it must refuse on folded-only datasets — and `grade_model` quotes BOTH
Bayesian conventions on every grade, so a folded-only dataset can never
produce a complete grade certificate (the ambient reference is always part
of the output).  Resolution: `grade_model` refuses folded-only datasets
outright (RegisterUnavailable naming the missing raw patterns), rather than
emitting a partial certificate with a silently absent ambient column.  The
lane functions remain callable directly on fold-class counts for anyone who
wants the class-level ceiling with their own caveats.

## A18. verify_certificate on compound kinds without a dedicated verifier: refusal by name

The spec does not define `verify_certificate` behavior for the compound
certificate kinds.  Dispatching by register would mis-verify them as plain
R1 certs (a false tamper signal); returning a schema-only pass would look
like substantive verification.  Resolution: every compound kind the package
emits has a dedicated verifier (`model-comparison`, `model-grade`,
`topology-sum`, `adequacy-check`, `prior-predictive`, `pail-marginal`,
`pail-row`; gates V9, V11, V28, V31), and a kind the dispatch does not name
— the standalone `'misspec-gap'` certificate of the saturated lane, which
names its inputs by logZ only and is verified inside the model-grade
compound that embeds it, and any unknown kind — raises
`NotImplementedError('verify-<kind>: ...')` naming the kind, refusal by
name matching the package pattern (`'adequacy-r2-v2'`).  Two producer
readings taken when the J5 / PAIL verifiers shipped: (i) a `pail-row`
certificate embeds, per model, the three per-topology EVIDENCE
certificates beside that model's full marginal block, never the
`pail-marginal` compound itself (the schema's "a compound never embeds
another compound"); (ii) the prior predictive divides by the model's
total prior mass (`prior_volume_total`, (2/3)^5 for the unnormalized K2P
D-mech Lebesgue prior, 1 for a proper prior) so that its sum-to-one
identity is the identity sum_k w_k Z({rep_k: 1}) == vol — the K2P prior
predictive did not emit at all before this reading — and it carries the
base schema with `dataset_sha256` and `taxa` None (zero conditioning
sites); passing a dataset to verify it fails by name.
  The `'R2-adequacy'` register of `'adequacy-check'` (px.check_adequacy with
register='R2') dispatches on the REGISTER before the kind branches, so gate
V25 sees it as a register branch; its verifier recomputes the whole table
from the embedded leg enclosures (gate V30), while the R1 / R3 routes of the
kind take the adequacy-check branch (gate V31).

## A19. Adequacy/saturated register names in the strength maps

Three register-strength maps implement the weaker-of-two law:
`evidence._REG_ORDER`, `verify._REG_ORDER`, and the saturated module's own
`_STRENGTH`.  The saturated module is absorbed VERBATIM (byte-identical,
A15), so its map is not touched; the compound register names are added to
`evidence._REG_ORDER` and `verify._REG_ORDER` at their base-rung strengths
(R1-adequacy/R1-saturated/R1-saturated-sup = R1-strength exact; R2-adequacy
= R2-strength enclosure; R3-adequacy = R3-strength float-class).  compare_models never emits these names, so V11
behavior is unchanged; the entries exist so the law has one consistent
ranking wherever compound claims are compared.

## A20. Pin resolution order: first-existing-path wins, NO integrity fallthrough

Pins resolve in order (a) `$PHYLOEXACT_PIN_ROOT` / `--pin-root`, (b)
bundle-local (the `pins/` directories beside the package), with the sha256
recorded in the pin table the authority regardless of which path served
the bytes.  The open question was the corrupt-local case: when a HIGHER
layer resolves (the file exists) but its bytes fail the authority check,
does the resolver fall through?  Resolution: it raises
`PinIntegrityError` rather than falling through to a lower layer.  Falling
through would let a corrupt bundle validate green while other bytes silently
served — exactly the theater the tamper gate exists to expose.  Existence
chooses the path; the hash then judges it.  Gate V15 pins both directions
(corrupt MUST fail, restored MUST pass).

## A21. Which pins carry recorded sha256 authorities

Every single-file pin carries a recorded sha256 authority (`PIN_SHA256` in
`phyloexact/lanes/_pins.py`) — CODE pins (engine sources, direct_ref.py)
as well as DATA pins — because a pin whose content can drift silently is
not a pin; a legitimate lane update requires an explicit, reviewed
regeneration of `PIN_SHA256` from the bundle bytes.  Directory pins
(r3_pkg, gpu_kit, quintet_cases, phylo_bio_dir, jill_saturated_dir)
resolve by existence only: no dir-level hash exists, and their per-file
byte authority lives in the gates and records that read them (e.g. the
calibration file records per-case input sha256 authorities and is itself
content-hashed into every R3 certificate).

## A22. Dedicated closed-form verifier for the saturated sub-certificates

`kind='model-grade'` verification needs the three saturated sub-certificates
checked, but their registers (`R1-saturated`, `R1-saturated-sup`) are not
dispatchable evidence registers (A18/A19) and they carry no engine file to
hash — their warrant IS a closed form.  So `_verify_saturated` re-derives
them: value parses exactly, the logZ float is a view of the exact value
(1e-9), K bookkeeping is internally consistent (ambient: K_used == K_ambient
== 4^n_taxa >= K_observed; observed: K_used == K_observed), and — dataset
permitting — Z is recomputed byte-identically from the raw pattern counts
(sup: prod n^n / N^N; Bayesian: rising-factorial form at the certificate's
own alpha and K).  The recompute uses identity-permutation counts: Z_sat
depends only on the count MULTISET, which is leaf-permutation invariant, so
the compound's topology field need not be consulted.  Fraction arithmetic
throughout; `sympy.nsimplify` remains excluded (A16).

## A23. Model-grade register-upgrade tampering: where detection anchors

The weaker-of-two law is enforced at three coupled places: each gap's
register must equal weaker(model sub-cert register, saturated sub-cert
register); the compound claim must equal the sup (HEADLINE) gap register;
and the gap inputs' register/exactness flags must match the embedded
sub-certificates.  A tamper that relabels the compound AND the gap
registers still fails against the model sub-certificate's own register
field — and relabeling THAT turns the sub-certificate into a schema-
invalid R1 (no value/engine block) that fails its recursive verification.
The exact-ratio-withheld law is enforced as an iff: a ratio present with
a float-class model input fails, and a ratio absent with an exact R1
model input also fails (deleting the ratio is tampering, not modesty).

## A24. V15's tamper target and subprocess legs

The staged "minimal bundle" is ONE file (the Phe fixture fasta at its
bundle relpath), read by gate V1 — so the two subprocess legs run
`python -m phyloexact.validate --gates V1 --pin-root <staged>`; a full
battery run per leg would add wall for zero extra discrimination.  The
other pins intentionally fall through to the bundle-local layer during
the gate, which is itself a live demonstration of per-pin resolution
independence: a bundle may stage any subset of pins and each is
independently resolved and byte-checked.  The staged file is copied from
`pin_path("quintet_phe_fasta")` (sha-verified source), so the gate cannot
accidentally bless a corrupt authority copy.  The legs exercise BOTH
pin-root mechanisms (the `--pin-root` flag on the corrupt/FAIL leg, the
`$PHYLOEXACT_PIN_ROOT` env var on the restored/PASS leg), assert the
nonzero/zero exit codes AND the per-gate status in the emitted reports,
and grep the FAIL report for `PinIntegrityError` + the staged LOCAL path
so a fail-for-the-wrong-reason cannot masquerade as detection.

## A25. "Named refusal" vs "scope certificate": vocabulary

The user-facing vocabulary is "scope certificate": every query returns a
certificate; inside the declared envelope, a value with its register label;
outside, a scope certificate naming exactly which boundary applies
(theorem / envelope / measured wall) and what would serve the request
instead.  That vocabulary is used in `GUIDE.md`, `MODELS.md` (roster column
+ prose), the validate.py output strings (gate titles, check names, module
docstring), and the router's docstrings.  Names that carry the other
vocabulary and why they stay:

1. Machine-checkable name fields: `verify-<kind>-v2` is byte-exact (a
   certificate field); the zoo R2 registers are live at the pinned point
   (`lanes.zoo_r2`) and the R2 adequacy route delivers certified bounds
   for JC69 quartets (`lanes.adequacy._r2_route`, gate V30; every other
   model is refused by name with `RegisterUnavailable`).
2. The exception class `RegisterUnavailable` is the raising / catching
   API; the docs define it AS the scope certificate.
3. Internal identifiers and lane-internal reason strings: reason strings
   are substring-matched by V6/V10, so their wording is part of the
   battery; none of the checked fragments contain the word "refuse", so
   the vocabulary applies at the documentation layer without touching
   assertions.

## A26. The shipped default calibration is SYNTHETIC; the printed tolerance is MEASURED; the number is an ESTIMATE

The R3 register is an ESTIMATE register: every estimate carries a
content-hashed calibration reference, so SOME calibration record must ship
for the lane to exist, and every estimate carries its own replicate spread.
Resolution: the shipped `calibration_v2` record (the default) is built from
SYNTHETIC quartet cases (simulated under JC69 itself with a seeded
generator; no biological data), with exact anchors computed live by the
shipped R1 engine, banked ON THE SHIPPED ESTIMATOR (`scripts/
r3_bank_calibration.py`; the previous estimator's `calibration_v1` stays as
its record).  The TOLERANCE a certificate prints is not that table's own
summary: it is read off the shipped SEED-SWEEP record
(`pins/r3_calibration_sweep/R3_SEED_SWEEP.json`, `scripts/r3_seed_sweep.py`,
record `R3-seed-sweep-v2`, measured on the shipped estimator) -- every served
mode x every rung x ten seeds x the pinned cases, (JC69) saturated quartets
to N = 32, m = 9 and (both lanes) the symmetric-rows family on both
topologies, against exact R1 anchors -- by the rule class tolerance = 3 x
the largest measured |estimate - exact| at the rung, rounded UP to two
significant digits, the rung GRADED iff that is at most 0.25 nats and
DROPPED (ungraded by name) otherwise.  As shipped: the JC69 lane's default mode `v1`: 10000 graded at 0.13, 100000 graded at 0.014; `v2`: 10000 DROPPED (3 x max|dev| = 0.55), 100000 graded at 0.016; `survey`: 10000 graded at 0.061, 100000 graded at 0.0098; the K2P rung `v1`: 100000 graded at 0.032, 500000 graded at 0.016; `v2`: 100000 graded at 0.11, 500000 graded at 0.019 (nats; record R3-seed-sweep-v2, 55 cases, 2680 runs over 10 seeds; regime JC N <= 32, m <= 9, K2P N <= 35, m <= 11).  The
figure is INDICATIVE ACCURACY MEASURED ON THE CALIBRATION CLASS, NOT A
BOUND, and the label says so; the point's error figure is max(class
tolerance, 3 x its replicate spread), and a run whose replicates disagree by
more than the class tolerance is UNGRADED by name.  Only the lane's DEFAULT
prior is swept: a caller `prior=` is served and UNGRADED by name.  The
record grades the estimator's MACHINERY on that data class; its id and its
producer block say so, and the certificate carries the record's identity
beside the table's.  Why the estimator changed: on a quartet whose row
pairs are identical (or nearly), scored on the topology that separates
them, the branch-length integrand has two modes that are each other's
image under the tree's automorphisms; the previous single-chain pilot found
one and its single fitted proposal read ln 2 low AT THE GRADED RUNG, inside
the declared regime, on every such quartet -- a measured tolerance on
conserved cases did not transfer to that class.  The estimator now proposes
from every automorphic image of every mode several dispersed chains find
(a deterministic mixture), and the record sweeps that class explicitly.
For production error bars on a different data class, re-calibrate against
your own exact anchors and cut a new calibration version from its gate
report.  The K2P estimator declares `calibration_key='k2p-v2'`, and a
synthetic K2P record IS likewise bundled (`calibration_k2p_v2`, the 21
cases of the whole micro envelope anchored to the shipped exact R1 K2P
engine, banked on this estimator; the previous estimator's `k2p-v1` /
`k2p-v1.1` tables stay as its record); the same machinery-not-your-data-class
grading caveat applies.  The GM lane requires a user-supplied record
($PHYLOEXACT_GM_CALIBRATION); exact GM referee anchors are not generable by
shipped code, so no synthetic GM record can honestly ship.

## A27. K2P R3 estimator rung: judgment calls

1. **Wiring K2P into a READ-ONLY pinned package.**  The `lanes/r3.py`
   header declares the pinned r3 package READ-ONLY, and the K2P estimator
   had to be wired into certified_evidence.  Resolution: NEW files only
   (k2p.py, fastlik_k2p.py) plus minimal registry edits (__init__ exports,
   calibration VERSIONS entry, Estimator default-calibration-by-model-key).
   engine.py and fastlik.py (the graded JC numerics, gated via the V5
   regression path) are UNTOUCHED.
2. **Evidence convention: Lebesgue, not normalized.**  The exact engine's
   K2P-mech Z integrates dx dy over D_mech^5 with UNNORMALIZED Lebesgue
   measure (per-edge mass 2/3; verified sum_s Z({s:1}) = (2/3)^5 exactly).
   All pinned R1 values (V3) use this convention, so the R3 estimator
   targets the SAME number: loglik_cube = loglik_tree + nedge*ln(2/3).
   The normalized-prior evidence is Z*(3/2)^nedge; documented in k2p.py
   and the calibration schema's model field.
3. **Cube transform is weight-free by construction.**  x = ux^(2/3),
   y = uy*ux^(1/3) pushes U[0,1]^2 to exactly the normalized uniform prior
   on D_mech (density 3/2); no Jacobian term, no accept/reject.  Chosen over
   x = ux, y = uy*sqrt(x) + explicit weight because v1's product-Beta
   proposal fits the transformed posterior better and the frozen v1 spec
   has no prior-weight hook.
4. **V16 pinned points are value pins against the certified pattern
   polynomials** (the engine's own atom source), not reruns of the staged
   contraction; tolerance 1e-9 absolute on loglik (doubles land ~1e-14).
   The planted-mutation battery counts nan (negative mutant site
   likelihood) as maximal detection.
5. **Defensive mixture.**  On the K2P mech cube the conserved-regime
   posterior concentrates near the cube's u=1 face, the moment-fit
   product-Beta proposal picks exponents ~30-50, and ONE scrambled-Sobol
   point near u=0 in such a coordinate carries log-weight ~ +300 (loglik
   is bounded below by N log(1/256), the proposal density is not) — a
   single seed can poison a top-budget estimate.  Fix: stratified 5%
   defensive uniform mixture in rqmc_is (Hesterberg-style; weight bound
   loglik + log(1/eps)); declared per-model (K2P.defensive_mix = 0.05),
   JC stays defensive=0.0 on the ORIGINAL code path (bit-identity
   re-proven by the regression gate after the change).  JC (d=5, broader
   posteriors) never trips this failure.
6. **MH boundary handling in incumbent-style comparisons: reflection,
   not clipping.**  Clipping piles a proposal atom on the cube boundary;
   with a fitted Beta reference of shape < 1 the reference log-density
   diverges there and stepping-stone chains stick.  Reference shapes are
   also clamped >= 1.  The frozen JC v1 pilot (engine.pilot_mh) KEEPS its
   clipping — it is the graded spec and its uniform-prior target is
   bounded.

## A28. GM R3 collapsed-SMC rung (lanes/gm.py): judgment calls

1. **GM budget = SMC particle count P, not evals.**  The lane's cost atom
   is the site-update (one collapsed-Gibbs site resample); a "budget" in
   likelihood evaluations is meaningless for a sampler whose parameters
   are integrated out exactly.  budget=P (production config n_sweeps=3
   rho=0.9 cap=0.02); the certificate's n_evals field records TOTAL
   SITE-UPDATES across the adaptive ladder and all replicates, and a
   certificate note says so.  The front door's generic default
   budget=100000 therefore lands GM at P=100000: valid and deterministic
   but far above typical calibrated budgets; the per-call seed-replicate
   SD is computed fresh either way, so the honest error bar survives
   uncalibrated budgets.  No silent remap of the default was added
   (register law).
2. **Error reporting = seed-replicate SD, labeled float-class.**  Every
   GM evidence call runs n_rep=4 independent SMC replicates (derived
   seeds seed*1000+101+r, disjoint from small calibration seed grids)
   at the configured budget; the value of record is the replicate-mean
   logZ and the certificate carries the seed SD + the pooled
   log-mean-exp view (the SMC estimator is unbiased for Z, not logZ).
   This is an internal-coherence bar, NOT a certified enclosure —
   stated in the certificate note verbatim.
3. **numba is REQUIRED; there is deliberately no pure-python fallback.**
   A calibration record grades the compiled kernels verbatim; a python
   reimplementation would be an ungraded estimator variant silently
   substituted under the same calibration id (a register-law violation).
   Without numba the router refuses R3 GM by name (the capability probe
   carries a presence-only 'numba' key).  Kernel determinism:
   per-particle RNG streams make runs reproducible for fixed seed
   regardless of thread count.
4. **A calibration record is REQUIRED; none is bundled.**  The R3
   register's certificate embeds a content-hashed calibration reference;
   without a record the lane refuses BY NAME (unlock:
   $PHYLOEXACT_GM_CALIBRATION, or a record staged at
   `phyloexact/lanes/data/calibration_gm_v1.json`).  See A26 and
   `GM_CORRECTION_CONTRACT.md` for why no synthetic GM record can
   honestly ship.
5. **estimate_v2/v1 HARD-REMOVED for GM only.**  The importance-sampling
   chain used elsewhere in the package (pilot-MH + product-Beta/copula
   RQMC-IS over the parameter cube) is measurably biased for GM —
   several nats low on exact referee cases while its diagnostics look
   healthy.  mode='v1'/'v2' raises RuntimeError by name for model 'GM'
   (the V17 tripwire; lanes/gm.py also ships always-raising
   estimate_v1/v2 stubs).  The JC/GTR/zoo/K2P lanes KEEP their graded IS
   chains — the removal is scoped to GM, where exact referees proved the
   failure.
6. **R0 tie theorems are scoped for GM, executably.**  The pinned
   decidability module states its tie theorems with an explicit H0-H3
   hypothesis list, and GM sits OUTSIDE the leaf-exchangeable forced-tie
   class (H0, root-irrelevance, fails for rooting-dependent models; a
   recorded counterexample scopes the claim).  The fence is executable,
   not just prose: `_r0_precheck` lists NO applicable tie register for
   family GM, and `px.compare` never short-circuits a GM comparison on a
   stabilizer tie.  The module's own gate passes (folded {e,(13)}, 6
   pairs; raw trivial).
7. **verify_certificate is calibration-lane-aware.**  R3 certificates
   whose calibration_id starts with 'R3-cal-gm' are checked against
   lanes.gm.calibration_info() (id + summary + file sha); all other R3
   certs keep the certified_evidence table check.  Dispatch is on the
   certificate's own id — a GM cert claiming the JC calibration id fails
   the summary match (tamper direction covered by the existing V9 hash
   battery).

## A29. Shipped fixture policy

The bundle ships toy fixtures plus ONE small real sample per role, each
with public provenance: the trnaq quartet (Rfam RF00005-derived; fasta +
counts file, cross-format-gated in V12) as the quartet alignment fixture,
and the hominoid mt-tRNA-Phe quintet (NCBI RefSeq accessions in its
provenance sidecar) as the five-taxon fixture.  Everything else the
battery consumes is synthetic (generated in-gate or shipped as small
synthetic fixtures with recorded authorities: the quintet selftest and
fuzz-locus banks, the synthetic calibration cases).  Reference values are
mathematical known answers, live recomputations, or deterministic-engine
reproductions — the battery checks that the routines RUN CORRECTLY, it
does not re-derive scientific results.

## A30. The verifier's engine-identity law without a hatch: judgment calls

1. **The spectral farm's identity is the runner file, not a directory.**
   The kit directory stays a directory pin; the files a farm value depends
   on (the GPU runner, its CPU byte-identity reference, the grouping and
   CRT modules) are single-file pins, the runner's sha is the ONE engine
   identity a farm certificate carries, and the other three ride on the
   engine block as `kit_files`, checked against the pin table.  A farm
   certificate produced through the CPU reference engine (the battery's
   honest specimen; never a route the router serves) carries the CPU
   runner's identity and its own model label.
2. **A farm value beyond the exact JC evaluator's ceiling, on a host
   without the GPU farm, is a NAMED skip -- not a pass, not a failure.**
   The exact JC evaluator recomputes a farm value within its ceiling; the
   farm itself is the only engine beyond it, and it needs torch + CUDA.
   The report says "unverifiable on this host" and the verification rests
   on the sha-bound kit identity, the farm's recorded self-gates, the
   Lemma-1 bound and the sup ceiling (a fabricated value above the ceiling
   fails).  `recompute=True` reproduces it on a CUDA host and never crashes
   elsewhere.
3. **The GM lane is package code, so its identity is its own module's
   pin.**  `phyloexact/lanes/gm.py` is a single-file pin (`gm_lane`); the
   lane's engine block records that sha; an edit to the lane module is a
   pin update, like an edit to any vendored engine.
4. **The R3 estimator package: one identity, the module graph beside it.**
   The package front end (`estimator.py`) is the R3 engine identity; the
   value-determining modules (engine, models, prior, the fast likelihoods,
   the K2P kernel, the calibration loader) are pins recorded as
   `package_files` and checked; the package directory pin is kept as
   `package_pin` for resolution.
5. **Exact label sets, not prefixes.**  Every register's model label must
   be EXACTLY one the producing lane emits (evidence.py's own constants for
   the R3 plug-ins); a certificate carrying a label the package never
   issues fails by name rather than being interpreted.
6. **A caller-pinned zoo point is part of the model it names.**  The
   certificate's `pinned_point` says who pinned it, the model description
   says so too, and no `ml_fit` block exists for a caller's point; a
   caller-pinned JC point (kappa 1, pi 1/4, NCAT 1) is the one stage-2
   point with an exact reference, and the containment cross-check runs
   there.
7. **A receipt that is dirty says how.**  `scripts/r2_measure.py` records
   the porcelain status lines whenever `package_git_dirty` is true; the
   shipped receipts must be clean (V36), and the producing host's name is
   not part of the record (the platform string is).

## A31. Declared limits (stated)

1. **K2P under `register='auto'` has no seconds budget.**  Inside the exact
   pair-mode lane's measured (N, m, N_B) envelope `auto` IS the exact lane,
   whose wall on a 20-30-site quartet with a handful of mixed sites is
   minutes to hours of CPU; the JC69 lane's measured auto envelope
   (`router.JC_AUTO_ENVELOPE`, 480 s per call) has no K2P analogue.
   `register='R3'` returns the graded K2P estimate at once; the GUIDE's
   COST UNDER AUTO paragraph says so beside the Quickstart lines.
2. **An R3 certificate off quartets carries no `r2_available` note
   block** (no enclosure lane exists off quartets); a five-taxon
   certificate carrying one is refused by the verifier's by-route options
   row and must be re-issued.
3. **The exact adequacy route's float views are libm views.**  See GUIDE,
   `px.check_adequacy`: `D_nats_per_site` and the per-site log-losses on the
   `'R1'` route are `log(num) - log(den)` of the exact backing integers, good
   to ~1e-14 nats/site and not correctly rounded; the certified `'R2'` route's
   views are directed roundings of certified bounds.  The exact backing the
   `'R1'` certificate carries is what the verifier binds.
4. **Battery pages are read as UTF-8 on any locale; a non-ASCII TMPDIR under
   an ASCII filesystem encoding is the host's to fix.**  The gates that read
   the package's own pages open them with `encoding='utf-8'`; a host whose
   Python runs with UTF-8 mode and locale coercion both disabled AND a
   TMPDIR path containing non-ASCII bytes can still fail inside the standard
   library's path handling (set `PYTHONUTF8=1` or an ASCII TMPDIR there).
5. **`scripts/r2_measure.py` writes bare `Infinity` tokens in its own
   wrapper fields for a one-sided leg** (GUIDE, JSON CONVENTIONS): the
   script's bytes are bound by the shipped receipts' producer blocks, so the
   spelling stays until the receipts are re-measured; the embedded
   certificates are RFC 8259.
6. **The quintet default budget policy** (GUIDE: an ABSTAIN with many rivals
   on status BUDGET is a budget outcome; `cap=` / `total_budget=` is the
   caller's knob; the retry fires only at two to four survivors).

## A32. Declared limits and judgment calls (stated)

1. **`pyproject.toml` keeps `license = {file = "LICENSE"}`.**  Newer
   setuptools print a deprecation notice for the table form on an editable
   install; the SPDX form (`license = "..."` + `license-files`) needs
   setuptools 77 or newer in the isolated build environment, which the Python
   floor's bundled tooling does not guarantee offline.  The table form stays
   until the floor moves; the install itself is unaffected.
2. **The text-scan RULE's own vocabulary.**  The hygiene rule
   (`phyloexact/textscan.py`) names the classes of text a shipped record
   must not carry -- a producing host's filesystem roots and run-tree
   citations (class `fleet_root_fragments`), its host names (`host_names`),
   its process placement -- and that naming appears in the module, in the
   battery legs and gate titles that hold the rule (`phyloexact/validate.py`,
   GATES.md V32 / V36, the SPEC's gate descriptions), in the ship scripts
   under `scripts/`, and in three pinned records their scripts wrote
   (`pins/pinned_notes_scrub/SCRUB.json`, `pins/parity/PROVENANCE.json`,
   `pins/r2_measure/RUN_LOGS.json`).  Each names what was REMOVED from the
   shipped records; rewording the rule's nouns would re-ship the three
   records with their scripts and producer heads.
3. **Gate V9 (s4) on an interpreter without the int/str digit limit** (Python
   older than 3.10.7): the certificate-integer ceiling is still checked, but
   the clause 'the interpreter's limit lowered in-gate' cannot be exercised
   there; the row's detail prints `host_limit: None`.  Gate V20's sibling row
   is a named skip on such an interpreter.
4. **The R2 leg error-figure convention is recognised by value** (SPEC 'The
   float law'): a certificate whose stored figure is exactly the half width
   verifies with the informational convention row.  This version's producer
   never writes the half figure; the admission is by value so that no
   verdict reads the suite label.
5. **`px.pail_aggregate` on rows written by an earlier producer** (no
   `model_order` list) needs `labels=` explicitly and says so by name; the
   roles are never inferred from a mapping's key order.
6. **The K2P and K3ST model names are canonical** ('K2P', 'K2P-rect',
   'K2P-gate', 'K2P-rect-gate', 'K3ST', 'K3ST-rect') whatever the caller's
   spelling; a refusal text or a PAIL row label written by an earlier
   producer may show the caller's spelling instead.

## A33. Judgment calls (stated)

1. **compare_models serves the same model string twice; pail_row refuses
   duplicate models.**  `px.compare_models(ds, t, ("JC69", "JC69"))` is the
   explicit self-comparison control (log BF exactly 0 at the exact registers,
   0 within `error_nats` at R3: the battery uses it to hold the error figure)
   and is served as asked; ONE model under TWO spellings (`("JC69", "jc")`,
   `("k2p", "K2P")`) is refused by name at both doors, identity read off the
   parsed model.  `px.pail_row` refuses any duplicate because its row keys
   (`delta_<A>_minus_<B>`, `ln_Zbar_<label>`) are per model label.
2. **An earlier certificate without a recorded alphabet is read as its
   producer read it**: every row as nucleotide letters (a column with a letter
   outside them dropped as missing data), protein rows for a recoded (JC-SR4)
   request -- never by auto-detection.  Such a producer applied the one
   nucleotide normalisation (U read as T) to every row it hashed; a protein
   alignment carrying a selenocysteine `U` verified against such a certificate
   from the path is therefore hashed by this verifier under the protein reading
   (U kept) and would fail the hash row by name -- no shipped or known
   certificate is of that shape; the caller's own Dataset built as the producer
   built it verifies.
3. **Tied windows are SKIPPED by the H3 emitters, not written at equal
   weights.**  A window whose R0 block ties all three topologies (or whose top
   margin is 0) carries no topological information; writing its three
   resolutions at 1/3 each would add rows without signal to the wASTRAL / wQFM
   inputs, so the emitters list it under `skipped` by name instead.  A user who
   wants the neutral rows can generate them from the scan's `r3.posterior`
   (1/3 each on such a window).
4. **`label` on an R0 certificate is informational.**  It is the caller's name
   for the window / run, admitted by the closed key set and read by no check;
   a certificate relabelled by hand verifies exactly as before (the statement
   is about the rows, bound by `dataset_sha256`).
5. **`subset=` / `taxa=` accept a dict's key view as ORDERED.**  Python
   dicts keep insertion order, so `d.keys()` is read in that order like a
   list; a `set` / `frozenset` is refused by name.  A dict built FROM a set
   inherits the set's arbitrary order -- the package cannot see that origin;
   pass a list when the order was never chosen.
6. **A two-way tied window is SKIPPED by the H3 emitters, like a three-way
   one.**  When the estimate's argmax lies inside a pair the window's R0 block
   proves tied, the third topology may still be disfavoured; writing the two
   tied resolutions at 1/2 each would encode that, but the emitters' inputs
   are single resolved quartets with a support, so the window is listed under
   `skipped` with the pair named.  A user who wants the split information can
   read it from the row's `r3.posterior` and `r3.tie`.
7. **A PAIL row of an earlier format over a recoded and an unrecoded model
   on protein rows verifies leg by leg.**  An earlier producer served
   `pail_row(ds, ('JC-SR4', 'JC69'))` on protein rows: the JC-SR4 legs read
   the recoded rows (26 columns), the JC69 legs the nucleotide-letter reading
   of the same rows (3 columns).  Each leg's statement is true of its own
   reading and the row's arithmetic is their difference, so the certificate
   verifies (the compound block in the supplied-rows form, SPEC 'Compounds
   bind one row set'); this version's producers refuse to BUILD that object
   (one row set per compound), which is the better science -- the two
   evidences are about different columns.
8. **Identical scan windows share one estimate per CHUNK.**  Two copies of a
   window in different chunks of one run are estimated under different chunk
   seeds and may differ within the stated error; within a chunk they are
   identical by construction.
