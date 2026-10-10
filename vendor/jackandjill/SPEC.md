# phyloexact — package specification (v1.0.0)

`phyloexact` computes phylogenetic evidence that carries its own guarantee:
register-honest (every number is labeled by the strength of the claim behind
it), hardware-adaptive ("it runs on what it can or what it must"), and
self-certifying (the validation suite ships inside the package and its report
is the package's warrant).

Companion documents: `GUIDE.md` (user guide, full API quickstart, how to run
the validation battery), `MODELS.md` (the model-registry contract),
`AMBIGUITIES.md` (the conservative reading adopted wherever this spec is
ambiguous — those readings are binding), `GM_CORRECTION_CONTRACT.md` (the GM
evidence lane's validity envelope), `ROADMAP.md` (known limitations and
future work).

## Front door

    import phyloexact as px
    ds  = px.Dataset.from_fasta(path, taxa=[...])      # or from_rows/from_counts
    rep = px.evidence(ds, topology='12|34', model='JC69',
                      register='auto', target=None)     # target: precision hint
    rep.value          # exact Fraction (R1) or float logZ view (R2/R3)
    rep.register       # 'R0'|'R1'|'R2'|'R2-one-sided'|'R3' actually delivered
    rep.certificate    # machine-checkable dict (schema below)
    px.decidability(ds, topology=None)   # R0 certificate directly (4 <= n_taxa <= router.R0_N_TAXA_MAX = 32)
    px.validate()                # the self-certification suite (see below)

Further entry points, with quickstart examples in `GUIDE.md`: `px.compare`
(two-topology comparison; forced ties return R0 with no arithmetic),
`px.compare_models` (exact between-model Bayes factors), `px.grade_model`
(J3 misspecification meter), `px.check_adequacy` (J5 exact posterior-predictive
checking), `px.pail_evidence` / `px.pail_row` / `px.pail_aggregate` (tree-free,
topology-marginalized model comparison), `px.hill` (the large-scale rung:
window scans, exact sup ceilings, impossibility grading, certified weight
files), `px.quintet` (certified five-taxon adjudication),
`px.verify_certificate` (machine-check register certificates and every
compound kind -- model-comparison, model-grade, topology-sum, adequacy-check
(the R2-adequacy register through its own verifier), prior-predictive,
pail-marginal, pail-row; a standalone misspec-gap, any unnamed kind and
the large-scale rung's own certificates -- an H2 sup ceiling, an H3 weight
sidecar, `suite_version` 'hill-...' -- refuse by name, the latter with
their own checkers named),
`px.capabilities()` (the import-time probe snapshot). `px.evidence(...,
topology="all")` sums the evidence over every unrooted quartet topology:
an exact Fraction sum with exact posterior topology probabilities at R1,
an interval sum with certified posterior bounds at R2, a float
log-sum-exp with the propagated estimator error at R3; five taxa are
refused by name to the quintet rung and larger taxon sets are refused by
name with the two routes stated (gate V28).

DATASETS.  Every FASTA read by the package -- `Dataset.from_fasta`, the
quintet front door, the large-scale rung's pattern counter -- passes ONE
parser (`phyloexact/fastaio.py`): UTF-8 with or without a byte-order mark,
whitespace inside sequence lines dropped, case folded; a bare header, text
before the first header, a record name occurring twice and a file with no
record are refused BY NAME.  `from_fasta(taxa=)` applies the subset before
the equal-length check; a missing taxon is a `MissingTaxaError` (a
`ValueError` and a `KeyError`) naming the taxon and the file's records;
unequal lengths name the records and lengths.  `from_counts` refuses a
fractional or negative count by name and SUMS the counts of keys that
coincide after normalisation.  A sequences dataset carries an `alphabet`
('nucleotide' | 'protein': detected from the letters -- one outside the
IUPAC nucleotide set makes the rows protein -- or stated by the caller);
normalisation is keyed on it (U -> T in nucleotide rows only; in protein
rows U is selenocysteine and is kept); `'JC-SR4'` refuses a
nucleotide-alphabet dataset and every nucleotide model refuses a
protein-alphabet dataset, by name; the large-scale rung's window scan
(`python -m phyloexact.hill.scan --rows`) reads its rows through the same
normalisation (`dataset._norm_seq` under the nucleotide alphabet: an
RNA-spelled window is the DNA window, U scored as T, never dropped).  Every
register needs at least FOUR taxa (`evidence.MIN_TAXA`): a dataset with
fewer is refused BY NAME at every door (`evidence.refuse_below_four_taxa`:
px.evidence with any topology spelling, topology='all', px.compare,
px.compare_models, the PAIL doors, px.check_adequacy, px.decidability)
before any parse or compute -- three taxa have one unrooted tree and no
split to evaluate; the JC69 R3 lane's 'any taxon count' means any n >= 4.
RECORD ORDER never changes a number:
the exact registers read a multiset of site patterns, and every R3
estimator lane (JC69 at every mode, K2P, the zoo plug-ins, the H1 window
scan) computes in ONE canonical frame -- taxa sorted by name, the topology
re-expressed there (`lanes.r3.canonical_frame`) -- so one labelled quartet
in any record order gives byte-identical logZ at the same seed and budget
(gate V5); the certificate keeps the caller's frame.

## The register ladder

| register | claim class | output |
|---|---|---|
| **R0** | decidability: tie/stabilizer theorems — claims about ALL methods and priors in the declared class | stabilizer group (generators + order) per register (raw / folded_k2p / folded), invariant classes, topology orbits (explicit for n ≤ 7, the requested topology's orbit beyond) / forced pairs |
| **R1** | exact: rational numbers, zero error (group-based models) | exact `Fraction` + denominator-bound check + engine id |
| **R2** | enclosure: rigorous intervals with proof | exact-rational interval endpoints + rigor reference + node count |
| **R3** | ESTIMATE: float Monte Carlo, its accuracy MEASURED against R1/R2 anchors on a calibration class, its replicate spread on every result | point + label (graded with the indicative error figure, or UNGRADED) + calibration reference + budget/seed + replicates |

Register law: (1) R3 output is an ESTIMATE (float-class): it never feeds an
exact or enclosure (R0/R1/R2) claim, is never called one, and a quantity
read off several legs carries the WEAKEST register of its legs whatever
their order (`registers.weakest_register`, the ONE helper every producer
and the verifier read); (2) R3 accuracy is measured BY exact/enclosure anchors, never the
other way around; (3) every result carries a (register, certificate) pair
naming the engine or calibration and the capability snapshot it ran under;
(4) forced registers never silently downgrade — an infeasible request raises
`RegisterUnavailable`, which IS the query's scope certificate: it names the
boundary that applies (theorem / envelope / measured wall) and the smallest
capability that would serve the request instead (`unlock`).

## Router rules (register='auto')

1. ALWAYS compute R0 first (free): if the requested comparison is forced-tied,
   return the R0 certificate with the tie verdict — no arithmetic.  R0 is
   available for every taxon count 4 ≤ n ≤ `router.R0_N_TAXA_MAX` = 32 (the
   "R0 for general taxon counts" section below; the verifier recomputes the
   stabilizer chains only inside that ceiling); a forced `register='R0'`
   routes there for any such n and is refused by name below four taxa (no
   unrooted topology exists) and above the ceiling (naming it).  Every
   topology argument -- a split key, a rooted or unrooted Newick over the
   taxa names, a quintet key -- passes ONE front door
   (`evidence.canonical_topology`) and becomes the canonical key the
   certificate carries: '((a,b),(c,d));' and '12|34' are the same request
   and give the same certificate; a Newick with branch lengths, a leaf that
   is not a taxon, an unresolved tree are refused by name.
2. R1 if model ∈ {JC69, JC-via-SR4-recoding, K2P (mech domain), JC+R
   (integer-rate mixtures), K3ST (phys / rect domains)} AND the measured
   feasibility admits it. JC quartets: the exact latent/collapsed
   route for N ≤ 150 on CPU (the K2P engine's gate mode IS the JC evaluator,
   verified byte-identical against the exact JC reference at N = 68). K2P
   quartets: N ≤ 40 full pair-mode — the engine's measured envelope (m ≤ 11
   mutation classes, N_B ≤ 24 base sites) is the operative constraint and
   implies N ≤ 35, so the N ≤ 40 line never binds (`AMBIGUITIES.md`) — and
   gate-projections (the JC-projection of K2P) at the JC cutoff. Mech domain
   is the DEFAULT; the certification rectangle only by explicit opt-in (an
   unphysical parameter domain on which the evidence Z may legitimately be
   negative). K3ST quartets: the exact micro engine within its measured
   envelope (N ≤ 5, both rational domains; `MODELS.md`), phys domain the
   default and the rectangle by explicit opt-in; beyond it the refusal
   names N and the limit. Large-m JC (m ∈ [100, 250], N > 150) requires the GPU backend —
   routed there IF torch+CUDA and a card are present and N ≤
   `router.GPU_N_MAX` (the farm's site ceiling: the largest N whose
   Lemma-1 denominator its 31-bit prime supply at the top of the
   m-envelope covers, derived by `scripts/gpu_site_ceiling.py`; refused by
   name above it -- the same ceiling the verifier builds the Lemma-1 bound
   up to), else `RegisterUnavailable` with the exact hardware/feasibility
   reason. NEVER silently downgrade.
3. R2 if the model is smooth but not group-based and the target precision
   is enclosure-grade: stage-1 machinery (certified tensor Gauss–Legendre)
   for polynomial integrands — JC69 quartets, and the JC+R integer-rate
   mixtures (`lanes.jcr_r2`: tensor-GL over the branch cube with
   n = ⌈(rN+1)/2⌉ nodes per axis times the exact Dirichlet weight integral
   in stick-breaking coordinates, `phyloexact/lanes/RIGOR_JCR_R2.md`;
   admitted while the certified grid stays within the stage-1 ceiling 76^5
   points, so N ≤ 75 at r = 2, and refused by name beyond it; requested by
   name or by `target='enclosure'`, since JC+R has an exact register inside
   its micro envelope); stage-2 adaptive certified subdivision over
   the five branch lengths for GTR+Γ at the engine's pinned point and for
   the zoo (HKY85, GTR+Γ4-Yang) at the rationalized ML point of their
   substitution parameters (`lanes.zoo_r2`), and for HKY85
   with κ FREE under its declared prior and π pinned (`'HKY85-free-kappa'`,
   `'HKY85-free-kappa-mlpi'`; `lanes.free_r2`: an exact κ tiling, a
   uniform-in-κ enclosure per κ-box from the pinned v3 forms under
   κ-interval closed-form transition balls, certified prior masses, the
   mass-weighted total in exact rationals — asked for by name, never
   under `auto`). The delivered
   label follows the MEASURED enclosure: 'R2' when the certified lower
   endpoint is positive within the budget, 'R2-one-sided' (a certified
   upper bound) otherwise; the certificate carries the budget and the
   reason. Nothing is labeled two-sided that the computation did not close.
   The box path is a keyword of `px.evidence`: `box_path="v3"` (the
   default: the sha-pinned `enclosure_v3.py`, fork start method
   required, the exact-Fraction partition identity checked at assembly)
   or `box_path="v1"` (the sha-pinned `enclosure.py` matrix-exponential
   subdivision, start-method neutral, no partition gate; the lane refines
   for at most `router.R2_V1_LEAVES_MAX` leaves inside the clock budget --
   the ONE leaf ceiling the verifier reproduces up to); it applies to
   the stage-2 models only, any other value is a `ValueError` by name,
   and the certificate records the path that ran in `box_path`. The v3
   admission guards (python-flint, the pin shas, the start method) run
   before any fit or compute; under a non-fork start method the refusal
   names the start method and the `box_path="v1"` unlock and carries the
   capability CLASS `fork` (`RegisterUnavailable.capability`; the
   free-κ lane's refusal the same). The start method is a capability
   class of the probe (`capabilities()["fork"]`, the method itself in
   `start_method`): every battery leg, plant fixture and coverage claim
   that calls a fork-inherited route is gated on it by name, exactly as
   on python-flint.
    `px.verify_certificate` enforces this law on every R2 certificate from
    ONE sha-bound engine identity: the engine sha is resolved through the
    shipped pin table (never by path, stage, model text or the presence
    of a field; an unknown sha fails by name, and no lane has a hatch),
    the lane follows from that identity and the certificate's structure
    (the v1 module's stage-1 tensor grid vs its stage-2 box path; the v3
    module), and every further requirement is derived -- the register and
    one_sided flag from the certified lower endpoint (the stage-1
    producer labels by measurement too: a lower endpoint that is not
    positive at a low arb precision ships as 'R2-one-sided'), the rigor
    document pin, the box path and the partition identity (v3: the
    certificate's gate flags READ -- a declared identity, its own leaf
    count bound to node_count.leaves, the identity itself a named skip
    since the certificate carries no leaf-box witness; the v2 / v1
    module shas equal to their pins), the
    admissible model and prior labels (stage-1: exactly 'JC69' or
    'JC-SR4' with the JC prior; stage-2: the model description
    recomputed from the pinned point, who pinned it included), and the
    exact containment cross-check wherever an exact reference exists:
    stage-1 (on the SR4-recoded rows for a JC-SR4 label, mandatory with a
    dataset) and a zoo point pinned AT the JC point (kappa 1, pi 1/4,
    NCAT 1 -- the caller-pinned JC-limit leg of the shipped receipts);
    containment alone is not a value check where reproduction is
    possible, so the stage-1 enclosure itself is REPRODUCED inside
    RECOMPUTE_N_MAX under 'auto' and recompute=True alike (beyond it
    under recompute=True) and compared endpoint for endpoint exactly,
    the reproduced endpoints handed out on the report for a compound to
    bind to, and under recompute=False the leg's value check -- the
    containment and with it the reproduction -- is the named skip
    naming recompute=False (strict refuses); every R2 certificate's upper
    bound is at most 1 (a Z above 1 is
    one no lane certifies, refused by name in every mode); on an HKY
    pinned point the exchangeability vector s is a VALUE the verifier
    derives from kappa ([1, kappa, 1, 1, kappa, 1]) and binds a recorded
    s to on its own row before any lane reads either.
    The zoo's R2 route takes a caller-pinned point (`pinned_point=`, an
    exact rational point; the certificate says `pinned_by: 'caller'` and
    carries no ML fit) beside the fitted one; with `topology="all"` one
    caller-pinned point is one model for every leg, so the sum delivers,
    while the fitted case stays refused by name (three ML points would be
    three models).  The same law governs R1 -- the K2P engine's gate /
    pair modes, the JC+R engine, the spectral farm kit's runner files as
    pins with the kit module graph and the farm's self-gates bound to the
    certificate; the model label must be EXACTLY one the lane emits
    ('JC69', 'JC-SR4', the K2P-gate GATE-PROJECTION label, 'K2P (mech |
    rect domain)', 'JC+R (r=R ...)', 'JC69 | JC-SR4 (<runner>)') with
    that lane's prior; engine stats N is bound to the usable-site count
    of the data the lane SAW (the SR4-recoded rows for a JC-SR4 label,
    the certificate's N_used) never to the raw row length; Z > 0 except
    on the K2P rect rectangle; Z below the theorem-grade sup ceiling of
    the data; a farm value beyond the exact JC evaluator's ceiling on a
    host without the GPU farm is a NAMED skip ('unverifiable on this
    host'), never a pass and never a crash -- and R3 (the estimator
    package's front end and its value-determining modules as pins --
    twelve: the estimator, engine, models, prior, likelihood,
    K2P and calibration modules and, bound later
    (`lanes.r3.R3_PACKAGE_PINS_SINCE`), the survey engine of
    mode='survey', the dataset fold every mode reads, the register label
    and the package entry; an edited survey.py once moved a front-door
    survey point with every identity row green; the verifier hashes
    EVERY module on disk against its pin itself, so of the shas a
    certificate RECORDS a null or wrong one fails by name while an
    unrecorded one is named as informational (a certificate of an
    earlier format that records eight of the twelve verifies, strict or
    not, with the four named; nothing reads its label) -- the
    GM lane's own module; the model label must be EXACTLY one the R3
    lanes emit and names the lane; the embedded estimator record bound
    field by field to the certificate; the prior string bound to the
    lane or, with `prior=` on the JC / K2P lanes, recomputed from the
    exact Beta parameters the certificate carries; with a dataset the
    point is REPRODUCED through the same shipped lane for JC, K2P, the
    GTR+Gamma4 plug-in and both zoo plug-ins -- NOT GM: its point route is
    refused by name in this release (verify.GM_POINT_REFUSAL, see 'The
    float law'; strict refuses) -- under THE FLOAT LAW's class F1 (the
    section 'The float law' below states it once: the R3 point and the
    R3-adequacy importance pass are SEEDED REPRODUCTIONS, recomputed on the
    verifier's own build and held to a bound B the verifier DERIVES from
    the site count, the state count and the summed-term count -- never
    to a field the certificate carries about itself: the recorded
    capability snapshot is printed in the row and read by nothing, so
    deleting or editing it changes no comparison; gate V9 (s20) plants it
    (an honest certificate verifying with its recorded build edited or
    deleted, a 3e-10 and a 1e-9 relative nudge of the point failing by name
    whatever the snapshot says, an adequacy predictive and the ESS nudged
    failing by name); a budget above the reproduction
    ceiling fails by name unless recompute=True; the calibration table is
    the LANE's shipped table opened through the pin layer only --
    `verify.R3_CALIBRATION_PINS`, the three shipped tables pinned with a
    sha authority in `lanes/_pins.py`, a table edited on disk refusing by
    name at production and at verification -- and the certificate's
    recorded calibration sha is bound to the PIN TABLE's sha for that
    table, never to a file the certificate itself locates by path or sha;
    GM ships no table, so a GM certificate's calibration is never bound, a
    named failure, and the lane's `$PHYLOEXACT_GM_CALIBRATION` unlock is a
    producer mechanism the verifier never reads).  Gate V36 verifies an
    honest certificate of every shipped route so a verifier that rejects
    the package's own output cannot ship.  THE CERTIFICATE-FORMAT WINDOW.
    A certificate names the package version that emitted it
    (`suite_version`, 'phyloexact-X.Y.Z'); the verifier reads certificates
    of every FORMAT it knows, this version's and the pre-1.0 development
    formats listed here.  Each branch's format is identified by the
    earliest suite version whose certificates of that branch this verifier
    reads (`verify._CERT_FORMAT_SINCE`): R0, adequacy-check,
    prior-predictive, pail-marginal and pail-row from format 0.2.0; the
    model-comparison compound from format 0.2.1 (its headline
    `comparison.log_bf_A_over_B` the proper-prior log Bayes factor on
    EVERY compound, the legs' prior volumes divided out; a compound of the
    earlier form carried the raw view difference of its legs) and the
    model-grade compound likewise (`meter.prior_normalisation`: every
    gap's model-side evidence the PROPER-PRIOR evidence, the leg's pinned
    prior mass by its lane divided out -- the K2P D-mech (2/3)^5, the K3ST
    D-phys (1/4)^5, every other lane 1 -- so two models' headlines differ
    by exactly their proper-prior log Bayes factor per site; a grade of
    the earlier form carried that mass in its headline); the R3 register
    from format 0.2.2 (the estimator itself is part of the format: a
    multi-start defensive mixture over the modes and their symmetric
    images with a replicated importance stage, the certificate carrying
    the `replicates` block and the estimate label -- an R3 point of an
    earlier format was produced by an estimator this package does not
    ship and is refused by name on the window; the superseded estimator
    modules' shas are entries of `lanes._pins.PIN_HISTORY` in the class
    'estimator change', whose verdict is that same refusal, never a
    tamper); every other branch from format 0.1.0.  A branch several
    engines share (R2 / R2-one-sided) is refined by the RECORDED engine
    identity, the engine sha resolved through the shipped pin table, never
    a label the certificate declares: `verify._CERT_FORMAT_SINCE_ENGINE`
    binds the JC+R enclosure lane's certificate (jcr_r2_lane, the split
    digest) to format 0.2.0, so a JC+R certificate labelled 0.1.0 is
    refused on the gap whatever its label says.  Two differences between
    the formats are NOT format changes and the verifier covers both
    arithmetics without reading which version wrote the certificate: the
    topology sum's float route (format 0.2.0 computed each posterior
    through the rounded ln Z_total; the posterior envelope is derived for
    both routes) and the stage-2 v1 fallback's refusal text (written
    inside `method` in format 0.2.0, in `notes` since; the displayed-texts
    row binds either spelling).  The R3 entry (0.2.2) rests on the ESTIMATOR CHANGE: every R3
    certificate of an earlier format records the previous estimator's
    identity (`engine.sha256`, `engine.package_files`) and is refused on
    the gap; relabelled to the current version such a certificate is
    refused BY NAME on the engine-identity resolution row, the pin table's
    HISTORY carrying its estimator sha in the class 'estimator change'
    ('issued under superseded pin ... re-issue': never a tamper, never a
    reproduction against different bytes).  The verifier refuses an
    older-format certificate BY NAME as a version gap ("predates this
    verifier ... re-emit"), never as a tamper; a certificate from a later
    package is refused by name too, and a `suite_version` that is not a
    phyloexact version string (absent, malformed, a pre-release tag, a
    non-ASCII digit, a leading zero: the grammar is `phyloexact-X.Y.Z`
    with ASCII decimal integers) is refused by name on every branch,
    since no window can be read from it.  Inside the window the label is
    INFORMATIONAL: no row reads it for a verdict.
    ACCEPTED PRIOR PINS.  A pinned file rewritten by a TEXT-ONLY change
    (the pinned-notes scrub of comments, notes and sys.path fallbacks;
    the K2P calibration tables' citation scrub -- never a
    value-determining line) keeps its previous sha256 in the pin table's
    append-only HISTORY (`lanes._pins.PIN_HISTORY`: the superseded sha,
    the date, the record that made the change, the successor sha;
    entries are appended, never removed or edited, and a superseded sha
    is never a current authority; each entry carries its CLASS, one of
    `lanes._pins.PIN_HISTORY_CLASSES` -- 'text-only', 'non-value code
    change' (a package-code lane whose refusal, pool-width or snapshot
    code changed with every value path byte-identical: `free_r2_lane`, a
    CHAIN of four entries running to the current authority;
    `jcr_r2_lane`, one intermediate; `adequacy_lane`, its
    prior-predictive snapshot taken at emit time, then its floor / flag
    code) or 'reduction-order change' (the SAME sums reduced in a
    different order, every emitted float moved by at most law F1's
    derived bound so a certificate issued under the prior bytes verifies
    under F1 -- never a change of estimator, seed stream or model:
    `adequacy_lane`, its per-class column sums over the draws made
    pairwise, measured below 1e-13 relative) -- so the verdict text is
    true per entry).  COMPLETENESS:
    for every pin a certificate can carry as a sha (the engine pins, the
    R3 package's modules, the kit's files, the rigor documents, the
    calibration tables) EVERY blob the file has had in the delivered
    history since the first head certificates were issued from
    (`validate.V36_RELEASE_HEAD`) is the current authority or a HISTORY
    entry -- gate V36 walks `git rev-list <that head>^..HEAD -- <path>`
    per pin and fails by name on a gap, with a plant.  A certificate that
    records a superseded sha -- the R1 engine identity, an R2 rigor
    document, a calibration table, a spectral-kit module, an adequacy
    compound's R1 digest engines, a package-code lane -- VERIFIES against
    it, the row carrying the verdict 'verified against superseded pin
    <sha>, superseded <date> by a <change>' (and every compound's
    aggregate row lifting its legs' verdict by name); it is never refused
    as a tamper or as 'not a shipped pin', and the local pinned file is
    still hashed and held to the CURRENT authority.  A sha in neither
    table names no pin and fails by name; a sha that resolves to a pin
    that is not an ENGINE (a document, a table, a fixture:
    `verify.ENGINE_PIN_KEYS`) is refused by name on the engine-identity
    row, never named as the engine.  Every HISTORY entry is held by
    gate V36 to its record by object (the chain, the class, the scrub
    record's row, the table's own scrub block, or -- for a lane -- a commit of the
    delivered history carrying the previous bytes at the pin's path;
    three plants).
    LEGACY-FORMAT FIXTURES.  Genuine certificates of the earlier formats
    ship as fixtures, sha-pinned and PROVENANCE-bound to their emitting
    heads, and gate V36 holds the verifier to its verdict on each:
    `pins/cert_format_0_1_0` carries one format-0.1.0 certificate of every
    branch whose format changed (each refused on the gap alone as the
    ONLY failed check -- the window is read BEFORE the schema, dataset and
    identity checks, so the format-0.1.0 prior predictive, which carries
    none of prior / dataset_sha256 / taxa / capability_snapshot, is never
    called malformed), the format-0.1.0 R3 fixture (it carries the
    format-0.2.0 identity block without the four modules bound later,
    `lanes.r3.R3_PACKAGE_PINS_SINCE`; under its own label and relabelled
    0.2.0 it is the version gap, relabelled current it is refused by name
    on the engine-identity row) and the genuinely previous-format R3
    certificate (`cert_0_1_0_R3_pre_package_files.json`: no
    `engine.sha256`, no `engine.package_files`; refused on the gap and,
    relabelled current, on the engine identity); `pins/cert_format_0_2_0`
    carries format-0.2.0 certificates emitted under engine / rigor bytes
    the pin table has since superseded (`accepted_prior_pin_fixtures`: an
    R1 JC69 quartet, an R1 K2P pair, a stage-1 JC69 R2 enclosure, an
    HKY85-free-kappa R2 certificate (held under recompute=True; strict off
    by the lane's design limit below), an R2-adequacy compound -- each
    verifying ok=True inside the window with the accepted-prior-pin
    verdict named and the chain walked entry by entry to the current
    authority, a zeroed sha refused by name), the format-0.2.0
    model-comparison compound (the version-gap refusal, its recorded
    headline read as the raw view difference), six format-0.2.0 R3
    topology sums (their legs R3 points of the previous estimator: the
    window refusal of the legs carried up by name, a re-emission case),
    the F81-point stage-2 certificate (verifies) and a matrix of
    format-0.2.0 certificates across kinds x model spellings x inputs,
    each held to its verdict in every `dataset=` form.  The limits are documented, not
    hidden: on the stage-2 v3 path a NARROWER (or a wider) enclosure
    that still contains the reference is not detectable without a second
    reference (the stage-1 lane inside RECOMPUTE_N_MAX and the v1 path
    under recompute=True are reproduced, so both are refused there by
    name); no exact reference
    reaches the v3 spectral path away from the JC point (every
    exact-reference model has a repeated spectrum there), so pinned-point
    HKY85 / GTR+Gamma4
    enclosures rest on the pinned engine, the label law and the
    partition identity; a CONSISTENT relabel of a JC gate value as a
    K2P pair value (mode, model, prior and domain rewritten together) is
    refused with the dataset everywhere -- inside the pair lane's
    feasibility envelope by the pair recompute, outside it by name (the
    front door preflights every pair call on that envelope, so no
    shipped route produces a pair value there) and, within the JC gate's
    recompute ceiling, by the exact JC evaluator run as the negative
    reference -- but WITHOUT the dataset it is not detectable, since
    both modes share one engine pin and the JC value satisfies the
    looser pair bound (the mixed-site count that decides the envelope
    needs the data); a user plug-in ('plugin:<name>') has no shipped lane, so the
    verifier can only refuse a JC run relabelled as it at the RECORDED
    budget + seed + mode -- the same relabel at another seed is not
    detectable -- and its point stands unreproduced, by name.  The same
    law covers the upgrade lanes: the JC+R enclosure lane's label is
    exactly 'JC+R (r=R ...)' with R bound to the certificate's rate-class
    count AND to every structural witness of the quadrature identity
    that count names -- the node counts per axis and per outer stick and
    the grid recomputed from (N, R), stats.N bound to the dataset block
    and to the data, the lane's exact mode / lane / stage / method
    strings, a quartet split key, prec_bits bounded by the certified
    radius -- so a consistent r-relabel fails on the witnesses, not
    only on the label; the SPLIT is bound by the class digest
    (`engine.stats.class_sha256`: the sha256 of the split-dependent
    class list the lane integrated, recomputed from the data under the
    certificate's split) -- the check is bound to the JC+R ENGINE
    identity and no field the certificate declares (its suite_version, a
    label) switches it off: every JC+R certificate carries the digest, a
    certificate of that lane without it fails by name as a dropped
    witness, and a 0.1.0-labelled JC+R certificate is refused earlier on
    the engine-bound version gap.  The exact guarantee: the digest binds
    the class LIST, so a quartet-split relabel under which the class
    list differs fails by name with the dataset at every N; when two
    splits yield one class list (data symmetric under the leaf swap) the
    relabelled certificate is a true statement (the same integral, the
    same Z) and passes.  The class-weight MULTISET binds no split, being
    invariant under every leaf permutation (the three splits share it
    at N = 12 as at every N), so the populated-class COUNT check is a
    consistency check only.  A relabel that rewrites the digest
    consistently for the new split is a different integral and is
    caught only by recomputing the value: inside the enclosure recompute
    envelope (`verify.JCR_R2_RECOMPUTE_GRID_MAX` certified grid points,
    or `recompute=True` at any grid the lane serves) the lane is re-run
    under the certificate's split at its prec_bits -- at most
    `verify.JCR_R2_RECOMPUTE_PREC_MAX`, above which the re-run is refused
    by name in every recompute mode, so no certificate integer sets the
    verifier's cost -- and the WHOLE enclosure is compared EXACTLY: the
    lane is deterministic and exact in its assembly (the same exact
    rationals at every process count and on every repetition; gate V32
    holds it), so each certified endpoint and the mid / rad pair must
    EQUAL the re-run's (tolerance 0 -- no slack a certificate can hide
    in) and the register is bound to the re-run's own lower endpoint;
    a narrower, a wider or a shifted enclosure, an endpoint one unit of
    its own denominator off, and a positive lower bound the re-run does
    not certify each fail by name with the verdict named (a midpoint
    inside both intervals is never enough), and
    inside the exact micro envelope the exact JC+R rational must be
    contained; (N, R) must lie inside the lane's own feasibility envelope
    (`router.jcr_r2_feasible`, recomputed from N and R: the front door
    preflights every JC+R enclosure call on it, so no shipped route
    emits a certificate outside it -- refused by name with or without
    the dataset, as the K2P pair lane's is, never a skip the
    certificate's own (N, R) selects); prec_bits is capped by
    `verify.JCR_R2_PREC_BITS_MAX` before 2^prec_bits is built (a larger
    value fails by name, never an unbounded integer); beyond the
    recompute envelope a consistent split relabel with a recomputed
    digest is not detectable from the certificate alone (a named skip
    stating that limit; `recompute=True` closes it -- and forces the exact
    micro engine beyond its envelope only up to the named lattice ceiling
    `verify.JCR_MICRO_FORCE_LATTICE_MAX`, above which the forced reference
    is the lane re-run, the skip saying so).  Documented limits:
    without the dataset the digest cannot be recomputed and the lane
    cannot be re-run -- named limits of the split binding, stated as
    named skips (status 'skipped', not counted among the performed
    checks), never passes of the split; a digest that is absent or
    malformed still fails by name as a dropped witness;
    outside the micro envelope a relabel that rewrites every witness
    consistently for another (N, R) is a different computation the
    verifier cannot re-run without the engine.  A free-κ certificate carries
    every κ-box leg, its model and prior are recomputed from the pinned π
    and its mode, and the verifier recomputes the κ tiling (Fraction
    identity), the prior masses (arb at the recorded precision) and the
    total from the legs, binds every κ-box gate's leaf count to its box
    and their sum to node_count.leaves, READS the κ-box Z bounds
    themselves (a named skip: the per-box u-subdivisions are not re-run
    and no leaf list is carried; strict refuses) and performs the two
    exact references the lane has -- with π = 1/4 every κ-box containing
    κ = 1 must contain the exact JC69 R1 value (the model at κ = 1 IS
    JC69; every recompute mode but recompute=False, inside
    RECOMPUTE_N_MAX), and under recompute=True the lane's own exact
    oracle Z(κ) at one rational κ inside EVERY κ-box (N ≤
    `lanes.free_r2.EXACT_Z_N_MAX`, and κ-boxes × 16^N inside the verifier's
    ONE work ceiling `EXACT_Z_ORACLE_WORK_MAX` -- the oracle evaluates
    every box and the box count is the certificate's, so beyond the
    ceiling the oracle row is a named skip, strict refuses, and no
    evaluation is paid) must lie inside that box's bounds;
    the 'ml' π mode's provenance label is bound to the fit record (the
    pinned π on the /1000 simplex, the recorded fitted frequencies
    rationalizing to it through the zoo's one rounding rule; the fit
    itself not re-run, stated) on the R2 and R3 free-κ lanes and on the
    zoo's ML-pinned points; its engine identity is the lane's own module pin
    (`free_r2_lane`) with the pinned v3 engine bound beside it; the K3ST micro
    engine's label is exactly 'K3ST (phys|rect domain; ...)' with the
    domain bound to the engine's record; the R3 plug-in of the free-κ
    model records its pinned π, its label is rebuilt from it and its
    point reproduced at that π; an R0 certificate's identity is the
    general-n stabilizer lane's own module pin with the pinned S_4 / S_5
    engine recorded beside it as the cross-check engine.  κ + π free and
    GTR+Γ4 free enclosures are refused by name with the cost wall by
    count, a GM enclosure with its own count (the 2^63-box argument),
    recorded in `MODELS.md`.
4. R3 otherwise (any model via plug-in loglik): returns estimate + calibration
   reference; certificate = calibration file id + anchor grading summary +
   budget/seed. This is the only register allowed for surveys.  The JC69
   estimator lane (`r3-jc`: Felsenstein pruning on the tree) serves ANY taxon
   count on one unrooted binary topology -- the canonical quintet key at
   n = 5, the canonical Newick beyond, its certificate verifying like a
   quartet's (the lane's arity derived as any n on a canonical key; the
   estimator re-run on the tree the key names); every R1 / R2 lane and every
   other R3 lane is a quartet lane (five branch variables over four taxa) and
   a five-or-more-taxon topology there is refused by name with the routes
   that exist (JC69 at R3, R0, `px.quintet` for five taxa, `subset=` for a
   quartet of the taxa).
5. `register='R1'|'R2'|...` forces; an infeasible force ⇒
   `RegisterUnavailable` with the measured reason (m, N, hardware). No silent
   fallbacks anywhere.

## Certificate schema (every rep carries one)

    {register, model, prior, dataset_sha256, taxa, topology,
     # R1: exact fraction (num/den strings) + denominator-bound check + engine id
     # R2: enclosure [lo, hi] as exact dyadics + rigor doc ref + node count
     # R3: point + calibration file id + anchor grading summary + budget + seeds
     # R0: per register (raw / folded_k2p / folded): stabilizer group as
     #     generators + order + chain identity (elements listed to order 720),
     #     invariant classes, topology orbits with the orbit-stabilizer
     #     identity (n <= 7) or the requested topology's orbit, forced pairs
     #     (n <= 5), register statement; the action convention; the pinned
     #     S_4 / S_5 engine's agreement at n = 4, 5; an optional 'label' (the
     #     caller's window / run NAME from px.decidability(ds, label=...):
     #     an informational string, admitted by the closed key set, read by
     #     no check)
     # compound kinds (model-comparison, model-grade, topology-sum): summary +
     #   every leg certificate embedded; every claim recomputable from the legs
     suite_version, capability_snapshot, wall_seconds}

Every certificate's TOP-LEVEL key set is CLOSED for its kind / register
(`verify.CERT_TOP_LEVEL_KEYS`: the keys the shipped producers write, the
by-route options included -- an extra key fails by name; the R3
register's options are held per LANE: `free_parameters` / `pinned_point`
/ `ml_fit` only on the free-kappa plug-in lane, `prior_parameters` only on
the JC / K2P lanes, `r2_available` present exactly when the router names
an R2 route for the model at that site count and then equal to the
router's block), and every DISPLAYED block is bound: an R1 certificate's
`denominator_bound` to the verifier's own recomputed bound, its
`engine.stats` to the exact recomputation's, every register
certificate's `r0_precheck` summary to a recount on the rows the lane saw
(a named NOT BOUND skip without the dataset; a register certificate
WITHOUT the block is a named skip and refused under strict=True, never a
silently absent row), and the displayed LABELS a reader takes a route by:
a stage-2 R2 certificate's `engine.stage` and `method` are exactly the
texts the resolved route writes (`evidence.r2_stage2_texts`, one table for
the producers and the verifier: the GTR+Gamma engine point, a zoo pinned
point by family and ncat, the free-kappa lane; v3 or v1 box path by the
resolved engine identity; a v3 refusal's own note goes to `notes`, which
are informational), an adequacy certificate's `engine.lane` / `engine.mode`
the labeled R3 route's own texts with the engine block exactly {pin, path,
sha256, lane, mode}, an R3 certificate's `calibration.anchor_register` the
pin-held table's own field and its embedded estimator record's `register`
the pinned estimator package's REGISTER -- a reader-facing description of
another route rides no passing certificate.

THE DATASET HASH.  `dataset_sha256` is the SHA-256 (hex) of a text built
from the normalised dataset alone: for a sequences dataset the header line
`phyloexact/rows/v1`, then -- for a PROTEIN-alphabet dataset only -- the
line `alphabet<TAB>protein`, then one line `name<TAB>row` per taxon in
SORTED name order (rows as normalised: whitespace removed, upper-cased, U
read as T in nucleotide rows); for a counts dataset the header
`phyloexact/counts/v1` and one `key<TAB>count` line per pattern in sorted
key order (`Dataset.sha256`).  The hash is record-order independent, and
the READING enters it exactly where it changes the dataset: the same bytes
read as amino acids are another dataset (no nucleotide site), so a protein
dataset's hash carries the alphabet line while every nucleotide dataset's
input is the bare form -- every nucleotide certificate ever issued keeps its
hash.  A certificate's dataset block records `alphabet` ('nucleotide' |
'protein', the reading the rows were counted under, declared by the caller
or detected); a certificate WITHOUT that field was written by a producer
whose hash input never carried the alphabet line, and the verifier holds it
to that form (`Dataset.sha256_untagged`; the field set decides, never the
suite label -- the two forms coincide for nucleotide rows) and READS a path or
a mapping handed as `dataset=` the way that producer read it: every row as
nucleotide letters (a column with a letter outside them dropped), protein rows
for a recoded request -- never auto-detection (a caller's Dataset read under
the other alphabet is refused as the ARGUMENT, by name, with the unlock).  The
certificate's taxa are SELECTED FIRST from a file, a mapping or a superset
Dataset (a ragged record outside them is not the certificate's data), and a
counts mapping stands for the certificate's four taxa under the names it
records.  With `dataset=`
the verifier binds the recorded `alphabet` to the provided dataset's (a named
row) and, when `dataset_sha256` does not match while the same rows read under
the OTHER alphabet reproduce it, fails a row naming the contradiction (the
recorded alphabet is not the reading the rows were hashed under).
The dataset block discloses the usable-site count the engines actually saw
(`N_used`), how many non-ACGT columns were dropped before counting and the
`alphabet` the rows were read under; for
a recoded request (`JC-SR4`) `N_used` / `dropped_columns` describe the
RECODED rows the engine saw, with the recoding scheme and the recoded rows'
sha256 recorded beside them, while `dataset_sha256` hashes the rows as
supplied (and `alphabet` names their reading, 'protein') -- on a single
certificate AND on a compound over recoded legs (a JC-SR4 topology sum,
PAIL marginal / row, a JC-SR4-vs-JC-SR4 comparison: the compound's block
is its legs' block, `certs.inherit_recoded_dataset_block`; the verifier
decides a compound's recoding on its legs' model LABELS and requires the
sub-block there, and holds the compound's N_used / dropped_columns /
recoding to the legs' one row set).  An R3
certificate under a caller's `prior=` carries `prior_parameters` (the
exact per-coordinate Beta parameters); a zoo R2 certificate's
`pinned_point` block says who pinned the point (`pinned_by`: `ml_fit` or
`caller`).

THREAT MODEL.  The certificate verifier serves honest use: it reproduces the
certified quantity from the dataset and the shipped engines and it catches
honest mistakes and accidental corruption of a certificate, a receipt or an
install. It is not designed as a security boundary against a deliberate
forger who can write to the certificate, the receipts, the repository or the
interpreter's environment; the structural rules below (no verdict keyed on a
field the certificate carries about itself; reproduction exact or within a
derived bound; every skip named) are the design discipline that keeps honest
verification meaningful, not a claim of tamper-proofness. The same scope
holds for the HILL sidecar checkers (`python -m phyloexact.hill.verify_cert`
and the H2 ceiling re-check): they bind a scan's outputs to the caller's own
witness and catch honest corruption; they are not a boundary against a
writer of both files.

Compound certificates (model comparison, model grading, adequacy, PAIL, the
topology sum) embed their sub-certificates with sha linkage; a compound never
embeds another compound. `px.verify_certificate` verifies exactly the
kinds its own dispatch names; the two marked lists below
are read against `phyloexact/verify.py` by gate V25, so they cannot drift
from the code:

<!-- convention: every backticked name between a marker line and its closing marker is parsed by gate V25 and checked against verify_certificate's dispatch; nothing else in the span is read -->
<!-- verify-kinds -->
- verified: the register certificates `R0`, `R1`, `R2`, `R2-one-sided` and
  `R3`, the compound kinds `model-comparison`, `model-grade`,
  `topology-sum`, `adequacy-check`, `prior-predictive`, `pail-marginal` and
  `pail-row`, and the `R2-adequacy` register of the adequacy-check kind
  (px.check_adequacy with register='R2': every embedded stage-1 leg
  enclosure verified and bound to the compound, the label law, the whole
  table recomputed in exact arithmetic from the legs, the float views
  checked outward (each view held to the JSON number type the lanes emit:
  a string or a bool is refused by name, never coerced through float();
  an integral number re-spelled without its '.0' by another serializer is
  the same JSON number and is read numerically), the fold-class view's
  counts through the
  guarded integer parser, the certified sentence verbatim, and -- dataset
  permitting, cheap by default up to N = 12 -- the sixteen enclosures
  re-run and the exact R1 values checked inside every bound); the
  validation suite (gates V9, V11, V28, V30 and V31) plants an edit of
  every load-bearing field of these certificates and shows each is
  detected by name -- within the threat model stated above (honest
  mistakes and accidental corruption; the plants are the design
  discipline's controls, not a claim of tamper-proofness against a
  forger who controls the inputs).
  The two PAIL kinds embed the full per-topology evidence certificates
  (pail-row per model, beside that model's marginal block) and every
  headline is recomputed from them; the J5 kinds on their R1 / R3 routes
  carry evidence digests (register, exact value, logZ view, denominator
  bound, engine id), each bound to the pinned engine and rechecked from
  first principles, with the summarized evidences recomputed live where
  the data are given (or, for the prior predictive, defined by the
  certificate itself).
<!-- /verify-kinds -->
<!-- verify-refused -->
- refused by name: `misspec-gap` (a standalone gap certificate from the
  saturated lane names its inputs by logZ only; it is verified inside the
  model-grade compound that embeds it) raises NotImplementedError naming
  the kind, as does any kind the dispatch does not name.
<!-- /verify-refused -->

Bindings of the compound and R3 verifiers that once rested on the
certificate's own fields: a model-grade compound whose model leg is an
R2 / R2-one-sided enclosure has the gap's model-side logZ bound to the
leg's exact endpoints by the producer's one rule (the midpoint
0.5 (ln Z_lo + ln Z_hi) of a two-sided enclosure, ln Z_hi of a
one-sided one; any register without a binding rule fails by name, never
a presence test) -- and to the endpoints the verifier REPRODUCED where
the stage-1 leg's re-run ran (under recompute=True, inside
RECOMPUTE_N_MAX and beyond it; the leg's report hands them out), so a
leg widened with the exact value still contained and the gap's input
following the producer's rule fails on the leg's reproduction row and
on the three gap rows under recompute=True and under 'auto' alike (the
default mode reproduces a stage-1 leg inside RECOMPUTE_N_MAX; under
recompute=False the leg's value check is the named skip naming
recompute=False, strict refusing); a model-comparison
compound's prior volumes are recomputed for each leg BY THE LEG'S LANE
IDENTITY (`verify._leg_prior_volume`: the verifier's exact-label
resolvers off the sha-resolved engine identity, the lane's prior through
the one shared volume table -- an R1 leg the lane's declared prior, K2P
D-mech (2/3)^5, K3ST D-phys (1/4)^5, the others 1; an R3 leg on the JC /
K2P estimator lanes the lane's BASE prior whether or not a caller's Beta
prior (`prior=`, mode 'v2', `prior_parameters`) replaced the banked
uniform one -- the K2P lane integrates the mech domain's Lebesgue measure
(mass 2/3 per edge) times a proper density on its unit cube, so its total
mass is (2/3)^5 under any Beta prior; the other R3 lanes and every R2
lane proper, 1, the stage-2 zoo and free-κ R2 lanes' STRUCTURED mapping
among them; never a free-text lookup on the leg's prior string, which
once read 1 on the Beta description of a K2P R3 leg, refused the honest
compound and admitted the raw headline on a volume of 1) and the
Bayes-factor / BF-interval identities use those recomputed volumes; its headline `comparison.log_bf_A_over_B` is bound
to the legs on EVERY compound as the PROPER-PRIOR log Bayes factor the
certificate's own `prior_note` defines (R1/R1: the ln of the exact
proper-prior Bayes factor on the recomputed volumes, compared exactly;
otherwise (view(A) − ln vol(A)) − (view(B) − ln vol(B)) with each leg's
view by the producer's rule -- R1 the ln of the exact value, R3 the
point, R2 the midpoint of the certified log endpoints or ln Z_hi when
one-sided -- and vol the leg's total prior volume RECOMPUTED through the
shared table (K2P D-mech (2/3)^5, K3ST D-phys (1/4)^5, every other pinned
prior 1, so a compound of proper priors keeps view(A) − view(B) bit for
bit), compared exactly and inside the log endpoints of a verified BF
interval; the raw pinned-prior view difference on a Lebesgue-prior leg
is refused by name -- the same K2P-vs-JC69 pair once verified at two
headlines 2.03 nats apart, the proper-prior one at R1/R1 and the raw one
at R3/R3; the producer (`evidence.compare_models`, `_proper_log_bf`)
emits the same quantity, the format change the window names at format 0.2.1;
null only where no view exists), and the compound's own statement of
that law, `comparison.prior_note`, is bound VERBATIM to the one
statement the producer emits (`evidence.PRIOR_NOTE`: the row binding the
number is beside the row binding the text a reader takes the headline
by; a reworded, empty or missing note fails by name, as the PAIL row's
note does); WHAT the headline is -- `comparison.log_bf_kind`: 'exact'
(R1/R1), 'point inside a certified interval' (two two-sided R2 legs),
a 'point view', or a ONE-SIDED BOUND (leg A one-sided: an UPPER bound on
ln BF(A:B), since that leg's view is ln Z_hi; leg B one-sided: a LOWER
bound; both: neither, each said with a note) -- is derived from the two
legs' registers by one rule (`certs.log_bf_kind`) and bound to the
recorded text (a bound relabelled a point fails by name); an R1/R1 comparison that withholds the
exact ratio and the Bayes factor fails the withheld law by name (a
non-R1 comparison's 'exact ratio recheck' skip names the legs' registers
as its cause), and a comparison of two two-sided R2 legs that withholds
its BF interval fails the interval-withheld law by name (the label law
inside each leg binds 'R2' to a positive certified lower endpoint, so the
enclosure the legs define exists: a shape no lane emits, once admitted
with the claim register left R2); a model-grade compound's R2 model leg
is at or above the graded-leg precision floor `router.R2_PREC_BITS_MIN`
(the ONE constant `grade_model` and the verifier share: an honest
enclosure at a lower precision is wider and the grade's point headline
moves inside the leg's own width, so the front door refuses a lower
precision by name and the verifier fails the floor row by name); its
reader-facing labels (`model` = '<A> vs <B>
(model comparison)' with each name the model the corresponding leg's
exact label names through the verifier's own lane resolvers,
`comparison.order`, `comparison.A/B.model` / `.register`, `prior`) are
bound to the legs; the topology sum's topology-prior description and
arithmetic label and the PAIL marginal's topology-prior label are bound
EXACTLY to the lanes' enumerated strings (never by a prefix a planted
suffix could ride); an R3 user plug-in's negative reference is a check
only when the JC lane RAN at the recorded triple to a finite point -- a
recorded estimator mode outside the estimator package's own served
modes is refused by name before any run, a non-finite JC point and any
exception inside the run other than the host's named exhaustion fail
the row by name; the embedded estimator record is bound BY ITS SERVED
MODE'S OWN RECORD FORM (`verify.R3_ESTIMATOR_RECORD_FORMS`, held to the
pinned package's `MODES` by gate V9): a 'v1' / 'v2' record carries the
model's build_loglik meta (model; plug_in for the plug-in lanes), a
'survey' record (the lockstep quartet engine, JC-only) the engine's meta
-- topology, taxa, tree, NO model key -- with n_evals == budget and the
banked uniform prior; an honest survey record once failed this row in
every mode on the v2 form's meta.model while a v2 record relabelled
'survey' passed without the dataset; the front door refuses `prior=`
with mode 'survey' by name (the survey engine returns before a prior is
read: a Beta prior was once dropped and the certificate labelled with
it);
the zoo and free-κ R3 lanes bind `engine.zoo` byte for byte to the zoo
lane's identity block (the zoo module carries no pin in this tree, a
stated limit; the free-κ plug-in module is hashed on disk against its
pin); the GM lane's estimator-record row is a named skip (the lane
emits no estimator record; one planted on the GM identity is refused),
its own record `engine.gm_csmc` is bound to the certificate by the
lane's rules (the point EXACTLY the numpy mean of the recorded
replicates, the SD EXACTLY their numpy sample SD -- the lane's own
arithmetic on the same floats, no band; the replicate count, budget and
seed derivation, every integer through the guarded parser); the GM
re-run is NOT performed in this release (the point route is refused by
name, verify.GM_POINT_REFUSAL), so a recorded SD / replicates / count are
UNVERIFIED records; a PAIL marginal's resolution SD is that record, and
the resolution is a named skip ('seed-replicate SD unverified'; strict
refuses).

Declared limits of the compound verifiers (the R1 register's own relabel
limit is stated with that register above): on the exact adequacy route
without the live recompute, a consistent swap of two Z(n+e_k) digests
between classes of equal multiplicity, with every table row re-derived
from the swapped digests, is not detectable (the sum identity is
permutation-invariant within a multiplicity class and each digest is
individually well-formed); the recompute there is a named skip, never a
pass of the value, and recompute=True closes the gap. On the labeled R3
adequacy route above the verifier's budget ceiling without
recompute=True the importance-sampling re-run FAILS BY NAME naming the
ceiling (the R3 point rule): no certificate integer selects a skip of
the decisive re-run. Likewise an R1 JC+R or K3ST certificate whose
(N, rate-class count) lies outside the lane's own feasibility envelope
(recomputed by the verifier from the dataset's N and the label's count)
FAILS the recompute by name -- no shipped route emits it -- and never
rests on the engine identity and the denominator bound alone. A
structurally malformed certificate (a load-bearing field missing, null or
of the wrong type — a block replaced by a string, the taxa list by an int,
the register by a list) fails by name in one structural check, whichever
check read it (the schema, dataset-order and format-window checks
included: the guard covers every read of the certificate's content, an
overflowing endpoint included); every base-schema field the verifier
reads is TYPED in the schema check (`verify._SCHEMA_TYPES`: taxa a
non-empty list of str -- null only on a zero-site prior predictive;
topology str -- null only on an R0 decidability certificate; model /
register / suite_version str; prior str or a structured dict (the
zoo's pinned prior, a compound's per-model labels); capability_snapshot
a dict -- taken at EMIT time (`capability.snapshot_now`: the start
method and the fork class read live, the rest the import-time probe), so
a certificate records the start method the emitting process ran its
worker pools under, never the import-time reading (the lane preflights
read the start method without fixing the multiprocessing context,
`capability.start_method`, so a caller refused on a spawn host may still
choose fork: the unlock text names `set_start_method('fork',
force=True)`); wall_seconds a finite non-negative
real; dataset_sha256 a sha256 hex string or null), so a
wrongly typed field fails by name with or without a dataset, and the
taxa COUNT is bound to the split label's arity (`verify._topology_arity`:
a quartet split key names exactly four taxa, read in taxa order), so a
well-typed list of five names or three over a quartet split fails by
name with or without a dataset (gate V9); a wall_seconds integer beyond
float range is refused by field name, never as an OverflowError; the
arity is also DERIVED from the lane the verifier resolves
(`verify._lane_arity`: every shipped R1 / R2 lane and every R3 lane but
the JC69 estimator's is a quartet lane, so its certificate must name one of
the three quartet split keys and exactly four taxa, read with or without
a dataset -- a quartet certificate relabelled to a non-key topology with
five taxa fails by name, never keyed on its own topology field; the JC69
R3 lane serves any taxon count and its certificate must name the
CANONICAL key of a fully resolved unrooted tree on exactly the listed
taxa -- the quintet key at n = 5, the canonical Newick beyond -- parsed
and re-canonicalised by the verifier, a non-canonical or unresolved label
failing by name; gates V9, V6); the
verifier raises only on a non-certificate argument, an unknown kind and a
pin integrity error (gate V36).  Two verification modes
(`verify_certificate(cert, dataset=None, recompute='auto', strict=False)`):
under `recompute='auto'` every value is recomputed inside the verifier's
own envelopes, each COMPUTED from the dataset and the certificate's
LABEL, never from a cost field the certificate carries (so a consistent
relabel inside an envelope fails by the value), and beyond each the
value check is a NAMED skip stating 'UNVERIFIED beyond the recompute
envelope' (the report's ok can be True with the value unverified, and
the skip says so) that `recompute=True` closes by re-running the lane
up to the verifier's own named ceiling: the exact R1 recompute and
the stage-1 JC enclosure's exact containment inside `RECOMPUTE_N_MAX`
(its own reproduction -- the lane re-run at the certificate's prec_bits
on the tensor grid N forces, compared endpoint for endpoint exactly --
inside `RECOMPUTE_N_MAX` under 'auto' and `recompute=True` alike, the
envelope computed from the dataset and the precision held to
`R2_PREC_BITS_MAX` before any re-run, and beyond it under
`recompute=True` up to `STAGE1_R2_RECOMPUTE_N_MAX`, the lane's own
front-door ceiling; under `recompute=False` the leg's value check --
the containment, and with it the reproduction -- is the named skip
naming recompute=False, strict refusing); the JC+R enclosure re-run inside `JCR_R2_RECOMPUTE_GRID_MAX`
(beyond it at any grid the lane serves); the R2-adequacy sixteen-
enclosure re-run inside `ADEQUACY_R2_RECOMPUTE_N_MAX`; the exact JC+R
micro engine forced beyond its measured envelope only inside its
receipted corner cells (`JCR_MICRO_FORCE_N_MAX`, the engine's measured
cost driver, with the stretched lattice `JCR_MICRO_FORCE_LATTICE_MAX`
as the r-bound at each N; above either the forced reference is the lane
re-run, named; the R1 JC+R path applies the same ceilings: outside the
lane's own feasibility envelope and beyond the recorded corner cells the
value is refused by name in every mode, never a micro engine run at a
lattice the certificate's rate-class count sets; the R1 K3ST path
likewise: beyond the lane's own fence, `router.k3st_feasible` recomputed
from the dataset's N -- the ONE fence the front door preflights every
K3ST call on -- the value is refused by name in every mode and
`recompute=True` never forces the exact K3ST micro engine there, so no
dataset a certificate names sets the verifier's cost above the front
door's own fence).  The stage-2 v1 box
path (the pinned enclosure.py at a pinned point, entered through
px.evidence(box_path='v1') for GTR+G or the zoo models) has NO exact
reference away from the JC point, so its value is the NAMED skip
'UNVERIFIED in this mode: the v1 box-path value is re-run only under
recompute=True' under `recompute='auto'` at every size (strict=True
refuses it), and `recompute=True` REPRODUCES it: the pinned engine's
round sequence is deterministic (a heap keyed on the box radii and ids,
batches split in key order; the clock only stops it), so the verifier
re-runs the engine at the certificate's pinned point and dataset to the
certificate's OWN round count -- node_count.leaves on the engine's round
lattice init_cells^5 + rounds * batch, both read from the engine's entry
point, a structural witness checked in every mode -- at the
certificate's prec_bits on the verifier's process count, the clock and
the budget field never read, and compares the whole enclosure endpoint
for endpoint EXACTLY -- the reproduction is bit-deterministic (the
engine's exact dyadic-assembled mid / rad are the same rationals at every
process count and on every repetition; gate V9 holds this), so the
tolerance is 0 and each certified endpoint and the mid / rad pair must
equal the re-run's -- BOTH endpoints whether or not the certificate is
one-sided, with the REGISTER bound to the re-run's own lower endpoint,
never to the certificate's Z_lo (lo_rerun <= 0: the engine certified an
upper bound only, so the certificate must be R2-one-sided with Z_lo equal
to that endpoint, a positive certified lower bound there being 'lower
bound not certified by the reproduction', refused by name; lo_rerun > 0
forces a two-sided certificate whose endpoints equal it; a disjoint pair
is named first; a scaled, shifted, narrower or wider enclosure, and an
endpoint one unit of its own denominator off, fail by name with the
verdict named).  The leaf witness selects the point of reproduction and
nothing else: whatever round count a certificate names, it must
reproduce the engine's true state at that round exactly, so no leaf
count and no budget field loosens the check; the cost is capped by the ONE leaf
ceiling `verify.R2_V1_RERUN_LEAVES_MAX` == `router.R2_V1_LEAVES_MAX`,
the same the front door's v1 lane stops refining at, and a certificate
above it names a run no shipped route makes and is refused by name in
every mode.  A zoo point pinned AT the JC point -- READ from the PARSED
pinned point (ncat 1, every exchangeability 1 as derived from kappa on
an HKY point, every frequency 1/4), never from which keys the raw block
carries, so a block with s omitted or null is the JC point when kappa is
1 -- has the exact JC69 reference as well inside `RECOMPUTE_N_MAX`;
beyond it, or on a non-key topology, that reference is the NAMED skip
'UNVERIFIED beyond the recompute envelope' as a check row (strict=True
refuses it), never a silent omission.  Its lane is never resolved from
strings alone: beside
the engine block's own witnesses a stage-1 certificate carries the
tensor grid recomputed from N, and a stage-2 v1 certificate carries
node_count.leaves and a pinned_point block bound to the pinned module's
own GTR point (pinned_by 'engine', lanes.r2._enc()) or to the zoo's
rationalization / caller form -- on an HKY point the exchangeability
vector is DERIVED by the verifier from kappa ([1, kappa, 1, 1, kappa, 1]
in exact Fractions) and a recorded s is bound to it before any lane
reads either (a kappa relabel with s kept, or an s edit with kappa kept,
fails by name), and pinned_by is READ, never defaulted.  The R3 point
and the labeled R3 adequacy pass are the ONE exception, and the
difference is stated here: their budget is part of the CLAIM (the
calibrated error bound is indexed by it), so a budget above
`RECOMPUTE_BUDGET_MAX` / `RECOMPUTE_ADEQUACY_BUDGET_MAX` is a FAILURE
by name under 'auto' (an unreproduced point would leave its error bound
unverified), never a skip, and `recompute=True` reproduces it up to
`RECOMPUTE_BUDGET_FORCE_MAX`; the refusals that need no reproduction
-- the R3 point's budget ceilings and estimator mode, the adequacy
pass's two budget ceilings, the R3 point's JC-SR4-over-a-count-dataset
impossibility -- run FIRST in every mode, with or without the dataset,
so a recompute=False or dataset-None return never pre-empts them (the
adequacy pass's estimator budget and the R3 seed go through the guarded
integer parser).  The R1 JC+R a-priori denominator
bound lcm(1..rN+1)^5 (N+r-1)!/(r-1)! is built ONLY inside the ONE
ceiling the router owns (`router.jcr_feasible`, or a receipted corner
cell `verify.jcr_micro_force_admits` admits): beyond it the bound step
is refused by name in every mode with no lcm and no factorial computed,
never a cost the certificate's rate-class count sets.  The R3
calibration table's BYTES are hashed on the read that parses them
(lanes.r3: the bytes read once, held to the pin table's authority, then
parsed; the pin layer hashes every served file on every resolution,
never a per-process memory of an earlier read), so a table edited in
place after an earlier verification in the same process refuses by name.
The model-grade compound's top-level prior block is bound to its legs
(prior.model == the model leg's prior; prior.saturated == the ambient
reference's prior == the Dirichlet string recomputed from meter.alpha
and the ambient K), and so are its top-level model, topology and taxa
labels (cert.model == the model leg's model in the lane's own frame,
cert.topology == the leg's split, cert.taxa == the leg's taxa in order
-- the bindings the topology-sum compound has); the sup reference's
N_used and a recorded K_observed are bound to the dataset in every mode
where it is given, as the ambient and observed references' blocks are.
The declared Dirichlet alpha of a saturated reference (and meter.alpha)
goes through the guarded integer parser and the lane's ONE ceiling
(`verify.SATURATED_ALPHA_MAX` == `lanes.saturated.ALPHA_MAX`, the front
door's own refusal) BEFORE any rising product, in every mode.  The
enclosure's TEXT views (enclosure.logZ_enclosure, endpoint_encoding --
the string the shipped records print as lnZ) are recomputed byte for
byte from the exact Z_mid / Z_rad by the lanes' own pinned formatter
(lanes.r2.enclosure_views) and bound on every R2 lane; without
python-flint the string cannot be recomputed and the row is a named skip
(strict refuses).  Every integer a report row ECHOES from a certificate
(a node count, a leaf count, a table total, a gate's leaf witness) is a
BOUNDED view (`verify._bounded_view` / `_int_view` / `_text_view`: an
integer of more than a few hundred bits named by its digit count, never
printed; a string cut to a few dozen characters; a container cut to
`verify._BOUNDED_VIEW_ENTRIES` entries per level, containers nested
deeper than `_BOUNDED_VIEW_DEPTH` levels NAMED, not printed, and the
whole view held to a budget of `_BOUNDED_VIEW_BUDGET` units that
containers, markers and scalars ALL spend (the view's bytes are bounded,
not only its scalar count: a branching tree of empty mappings once made a
200 kB view) -- an info row once carried a 250k-digit node count raw, a
32^3 nest once made a multi-megabyte row and a 3000-deep one raised out
of the verifier; RecursionError is in the structural backstop, so no
certificate content raises out of `verify_certificate`; and the report's
SINK holds every row to `verify.ROW_INFO_BYTES_MAX` bytes of info and
`ROW_TITLE_CHARS_MAX` of title, RE-MEASURED after the bounded view is
substituted and cut to a one-line text if still over -- gate V9 (s21)
plants a branch-8 depth-5 tree); the dataset
hash, the taxa list, the register, the topology, the engine's pin label,
the JC+R class digest and rate-class count are echoed through the same
views; and the R2 lanes hold `partition_gate`, `node_count` and
`engine.stats` to their lane's EXACT key sets, their SHAPE (a mapping: a
bare string there is a by-name row) and their leaf TYPES -- v3
`partition_gate` {passed, leaves, deficit, deficit_float: the real 0.0}
and `node_count` {leaves}, the free-kappa lane {passed, deficit[, note: a
short string]} and {kappa_boxes, leaves} (positive integers through the
guarded parser), v1 `partition_gate` absent or {passed: null[, note]} and
`node_count` {leaves}, no `engine.stats` block at all on stage-1 / v3 /
free-kappa / v1 (only the JC+R lane carries one), the JC+R `node_count`
{gl_nodes_per_axis, outer_stick_nodes, total_grid_points} and
`engine.stats` {N, R, class_sha256, classes, gl_nodes, grid_points,
outer_stick_nodes, wall_s} (wall_s a finite real, classes a positive
integer): an extra key or an untyped value rides no passing certificate.
A DISPLAYED number is bound or not displayed: a saturated reference's
`logZ_per_site` == `logZ / N_used`, an R2-adequacy row's
`observed_freq.float` == n_k / N (as on the R1 / R3 routes), the
free-kappa `node_count.kappa_boxes` == the theta partition's own box
count, and the dataset block of EVERY certificate that carries one --
single R1, every R2 lane, R3, R0, the R1- / R2- / R3-adequacy checks and
every compound -- is EXACTLY {kind, N_used, dropped_columns[, recoding]}
and the provided dataset's, through the ONE binder
(`verify._bind_dataset_block`: the block's SHAPE -- exactly these keys,
typed, the recoding sub-block present iff the model the verifier resolves
is recoded and refused on a compound -- is held in EVERY mode, so a
missing, key-extended or recoding-planted block fails by name with or
without the dataset; WITHOUT the dataset the block's VALUES are then
reported NOT BOUND by a named skip on every kind -- never silence -- and
strict refuses; WITH it they are bound to the data, the recoded rows' sha
included); the saturated-reference legs a model
grade embeds carry the saturated lane's own block, EXACTLY {kind,
N_used, K_observed} == ('counts_raw', the dataset's site count, its
distinct-pattern count) (`verify._verify_saturated`); the sixteen
enclosure legs an R2-adequacy compound embeds go through the same binder
leg by leg, each against the fold-count dataset the compound's own class
table implies for it (Z_data: the base counts, N sites; Z_plus_class: the
base plus that class's representative site, N+1), in every mode, with or
without the caller's data (`verify._ar2_table_leg_datasets`) -- and since
the verifier thereby HOLDS every leg's data, the legs' `dataset_sha256`
and the sixteen-enclosure re-run are bound and performed from the table in
every mode too; only the table's own class counts and the compound's block
wait for the caller's dataset (named skips without it); a prior
predictive's block, for which no dataset exists, is held EXACTLY equal to
the lane's zero-site constant (`lanes.adequacy.PRIOR_PREDICTIVE_DATASET_BLOCK`:
{kind 'none', N_used 0, dropped_columns 0[, the note]}).  No branch binds
a dataset block partially.  A stage-2 pinned point with ncat > 1 NAMES its Gamma
shape: alpha absent or null is refused by name by the parser, by the
zoo lane and by the front door, never defaulted; and the converse: a
present alpha at ncat == 1 (a shape on a one-category point, which no
lane reads -- the lanes emit alpha null there) is refused by name by
the parser, never read and ignored.  Every certificate
integer the verifier reads (engine.stats.N and .R, N_used, n_taxa, the
K bookkeeping, ncat, node_count.leaves, budgets, seeds, n_evals,
prec_bits, the saturated alpha) goes through the guarded integer parser
(`verify._cert_int`, the digit ceiling applied to int objects as to
strings) BEFORE any label, bound, grid or engine reads it, and a
refusal names the field and the ceiling, never the integer; the JC+R
rate-class count is bounded by name (`router.JCR_R2_R_MAX`, derived from
the grid ceiling; `verify.JCR_MICRO_FORCE_R_MAX`, derived from the
lattice ceiling) before any grid witness or lattice power is built.
Every certificate-driven cost is bounded
by ONE verifier-side ceiling per quantity that the front door shares
(`router.R2_PREC_BITS_MAX` == `verify.JCR_R2_RECOMPUTE_PREC_MAX`, read
by the JC+R re-run, the stage-1 re-run and the R2-adequacy re-run;
`router.R3_BUDGET_MAX` == `verify.RECOMPUTE_BUDGET_FORCE_MAX`; the
estimator modes' budget FLOORS (`router.R3_BUDGET_MIN`, MEASURED on the
pinned estimator with margin, refused BY NAME before any compute --
`router.R3BudgetBelowFloor`): mode 'survey' spends a FIXED 1000-point
pilot (`max(1000, budget // 5)`) and integrates with the remaining
`budget - 1000` draws -- with a handful of importance points the point
spreads by nats (measured: 2-4 nats at 1001, 0.1 nat by 1100), floor
1100; modes 'v2' (pilot = 20% of the budget) and 'v1' (pilot = budget //
5) keep one pilot sample per ten evaluations and fit the proposal to
them -- below about 300 evaluations the fit is degenerate and the point
reads systematically LOW with a seed spread that looks converged
(measured on JC69 quartets against the exact value: 13-16 nats low at
100, 2-5 nats low at 150-300, 0.4 nat at 1000, under 0.1 nat from 1500),
floor 1500 for both; the R3-adequacy route's raw importance pass has its
own floor, 500 draws (`R3_BUDGET_MIN['adequacy']`, read by the adequacy
lane wherever the R3 route is DECIDED -- register 'R3' and 'auto' alike
-- before any draw: an MC standard error is never reported from a
handful of draws -- one draw once reported mc_se 0) and an
EFFECTIVE-draw law (`router.R3_ADEQUACY_ESS_MIN`: a table whose Kish ESS
lies below it is FLAGGED by name in the certificate's notes, 'low
effective sample size', its MC standard errors not to be read as
converged); every floor is held by the VERIFIER too, from the numbers:
an R3 leg whose budget lies below `R3_BUDGET_MIN[estimator_mode]`, or an
adequacy table below the adequacy floor, is refused by name for every
suite version (the number is known wrong there), the effective-sample-
size fact is the verifier's own row (SPEC 'Verifier-stated
disclosures': a table below `router.R3_ADEQUACY_ESS_MIN` is stated LOW
ESS from the verifier's re-run and refused under strict; the lane's flag
is a claim held to that fact), and the ONE R3 block constructor refuses
a budget below the floor by name as the front door does; richer
families (HKY85's free frequencies and kappa) keep a nat-scale seed
spread above the floor until the calibration table's graded budgets,
which is what the 'ungraded' note below says; above the floor, a
point that is still not a finite number -- a dataset-dependent band
where every importance weight underflows -- is refused BY NAME at the
ONE R3 block constructor (`certs.R3PointNotFinite`, naming the budget
and the mode with the unlock 'raise the budget'): the front door never
emits a certificate whose value is not a number, and the
verifier refuses one by name ('point is a finite JSON number'); and a
budget above the floor but at a rung the seed-sweep record does not grade
(below its first swept rung, or at a DROPPED rung) emits the point with NO
error bound -- the certificate says so by name in its notes ('ungraded:
...' with the measured cause; the graded-route note 'graded against R1
anchors' is replaced there, never carried beside it) and the verifier
STATES 'ungraded' on the NUMBERS as its own row (the guarded budget against
the rungs of the block it derives from the pin-held record, SPEC
'Verifier-stated disclosures': a leg carrying
the graded-route note below the floor, or an 'ungraded:' note above it,
contradicts the fact and fails by name; a stripped note changes nothing
-- the row states the fact), a compound reading it propagates error
None / decidable None and the verifier's error-bound row names the
ungraded leg(s) (a MODEL COMPARISON's `comparison.error_note` says so
too; an 'ungraded:' error_note on a compound with no ungraded leg fails
by name); and the ONE UNGRADED LAW under `strict=True`: EVERY compound
that reports a
between-model or between-topology quantity read off an ungraded R3 leg
-- the model comparison's log Bayes factor, a PAIL row's deltas, a PAIL
marginal, a topology sum / posterior -- is REFUSED by name (an ungraded
float carries no error bound, so no strict claim rests on it;
`verify._strict_refuse_ungraded`, the legs decided on their numbers);
`router.R2_JC_N_MAX` == `verify.STAGE1_R2_RECOMPUTE_N_MAX`;
`router.R2_V1_LEAVES_MAX` == `verify.R2_V1_RERUN_LEAVES_MAX`, the v1
lane's own leaf ceiling; `router.R0_N_TAXA_MAX` == `verify.R0_N_TAXA_MAX`,
the R0 lane's taxon ceiling -- px.decidability and px.compare refuse a
larger taxon set by name, and the verifier recomputes the stabilizer
chains (Schreier-Sims from the certificate's own generators, every
register's generator list at most n(n-1)/2, the lane's own maximum),
the closure orders, the subgroup chain and the orbit closures only
inside it, refusing a certificate outside it by name BEFORE any chain is
built; `router.R2_MINUTES_DEFAULT` is px.evidence's
default clock budget and never a verifier strength): a request
the front door accepts verifies with its value recomputed, and above the
ceiling both refuse by name (gates V9, V30, V32).  Every rational or
integer a certificate carries -- a leg's value, an enclosure endpoint, a
kappa box, the topology-sum SUMMARY block (topology prior, per-topology
prior / posterior / posterior bounds, Z_total, the posterior-sum
identity), the free-kappa pinned pi, every stage-2 pinned_point rational
(before the zoo's model_desc / is_jc_point reads it), every adequacy
table count (a row displaying n = 3.9 refused by name), the R0
stabilizer's order and chain orbit sizes (the chain COMPARED to the
independent Schreier-Sims chain before any product is built, and the
product built from the recomputed chain only -- the chain itself built
only inside the R0 cost ceiling above), the JC+R node counts
(node_count and engine.stats, echoed bounded), the stage-2 v1 leaf
count (the ONE leaf ceiling checked before the round witness is read
from it and before any echo) -- is parsed through
the ONE guarded parser (`verify._cert_fraction` / `_cert_int`): exponent and float
notation are refused by name, and a digit string above
`CERT_RATIONAL_DIGITS_MAX` is refused naming that ceiling on every host
(the conversion is chunked below CPython's own str->int digit limit, so
the host's limit never decides).  That ceiling is ONE constant the
producers share (`certs.CERT_RATIONAL_DIGITS_MAX`, 200000 digits): a
producer whose exact value would exceed it -- the model grade, whose
saturated references carry about N log10 N digits -- REFUSES BY NAME
before emitting (`px.grade_model` above `certs.digit_ceiling_sites()`
sites, the sup denominator's length predicted from the counts' prime
exponents before any big integer is formed, and read again off the legs),
so no shipped route emits a certificate the verifier refuses to parse; the
large-scale rung's own sup ceiling (`px.hill.sup_ceiling_from_counts`,
whose checker is the recomputation, not this parser) carries integers of
any length, built coprime by prime-exponent cancellation and written in
sub-quadratic time (`phyloexact/bigint.py`).  An R3 certificate's `prior_parameters`
block goes through `verify._cert_beta_parameters` (JSON numbers only --
a string never reaches the pinned BetaPrior's Fraction(), which once ran
unbounded on a ten-character field -- integers under the digit ceiling,
finite positive values, at most the lane's cube dimension of them) before
any pinned code reads it; the `suite_version` grammar bounds each
component to `SUITE_VERSION_COMPONENT_DIGITS` digits and a refusal echoes
the label bounded (`_text_view`), never whole.  The R3 estimator mode and a stage-2
pinned point's pinned_by are READ from the certificate, never defaulted
(a certificate without them is refused by name).  The verifier's own
resource exhaustion inside ANY re-run (the v1 reproduction, the JC+R
enclosure re-run, the R3 point reproduction, the adequacy passes) -- a
MemoryError; the host refusing memory or a process at the shared pool
(OSError / BlockingIOError with errno ENOMEM or EAGAIN), a file
descriptor (EMFILE / ENFILE), disk space (ENOSPC) or a thread (the
interpreter's RuntimeError "can't start new thread"); or the pool
layer's own wrapped form (lanes._pool.PoolResourceExhaustion) -- is
recognized by ONE predicate (`verify._is_resource_exhaustion`, reading
the pool layer's one errno tuple and predicate `lanes._pool._is_exhaustion`)
at every re-run guard, re-raised to the top level and named 'verifier
resource exhaustion' -- never reported as the certificate's value
failure (an OSError with another errno, or a RuntimeError with another
text, stays the failure it is); an exhaustion of any of those classes at
the shared pool's GROW is named once and leaves the verifier usable (the
new pool is created before the old one is closed, so the live pool keeps
serving).  The shared pool is never wider than ONE ceiling,
`lanes._pool.POOL_WIDTH_MAX` -- the admitted core count of the process
(`capability.CAPABILITIES['cores']`: os.cpu_count() clamped by the
cgroup-v2 cpu.max quota), the number every lane's default concurrency
reads (`lanes._pool.admitted_width`); a request above it is a chunk
count, never extra workers (the width was once one worker per logical
core of the host, and width x worker footprint outran the memory admitted
to a small scope).  A stage-2 v1 zoo point's rate-category count is one of the
lane's own families (`lanes.zoo_r2.FAMILY_NCAT`: 1 for HKY85, 4 for
GTR+Gamma4-Yang), refused by name in every mode before any re-run: the
re-run's per-site cost is linear in ncat and is set by the lane's family,
never by a certificate integer (the guarded parser's 1..64 is a type
bound, not the re-run's ceiling).  Every re-run inside the verifier is a function of (certificate,
dataset) alone, never of the shared pool's history: every worker task
sets the flint working precision and every module global it reads from
ITS OWN payload at task entry (lanes._pool), so no task at another
precision leaves a state a later reproduction inherits.  The pin layer
hashes a pinned file's bytes on disk on EVERY read (`pin_path`,
`pin_sha256`, `read_pin_bytes`), never from a per-process memo, so a
pinned module edited in place after an earlier verification in the same
process refuses by name on the engine-identity row; and the bytes PARSED
or EXECUTED are the bytes HASHED (one read: `read_pin_bytes` / `json_pin`
hand the held bytes to the parser -- the calibration tables build their
`CalibrationTable` from the held bytes without the vendored loader's own
open, the regression cells read their case files through the shas the
pin-held table records for them, the spectral kit's sources are parsed
from the held bytes, the shipped ladder and force-ceiling records
likewise; the census of these sites is taken by AST over every call whose
argument resolves to a pin-path value, aliases included, never by
spelling) and DECODED as the interpreter decodes them
(`lanes._pins.decode_python_source` wherever Python source that an
interpreter also executes is parsed: the pin finder's ONE loader, which
refuses at import, by name, a governed module whose declared source
encoding is not utf-8 -- `SourceEncodingRefused`, a `PinIntegrityError`;
the receipt script binding; the gates' AST reads of the shipped modules).  Every named skip
under `recompute=False` names recompute=False as its cause when the
dataset was given (the R3 point, the R2-adequacy re-run and the
containment cross-checks alike).  `strict=True` is the
mode with NO opt-out: ANY skipped check anywhere in the certificate tree
(a value not recomputed, a dataset not given, `recompute=False`, an
engine absent on this install -- in the certificate itself or inside
any embedded leg of a compound: the topology-sum, model-comparison,
model-grade, pail-marginal and pail-row verifiers re-enter
`verify_certificate` on every leg with the same `strict`, and a leg's
skip is one more named failure at the parent, 'strict mode (strict=True):
sub-certificate ...') makes ok=False BY NAME ('strict mode ... value not
verified', the skipped checks listed) -- EXCEPT an INFORMATIONAL skip,
typed as such at its emit site (`_Report.add(..., kind='skip',
informational=True)`; the row carries `informational: true`): a check
not applicable to this certificate's shape that leaves no value
unverified -- a non-R1/R1 comparison's 'exact ratio recheck' (no exact
ratio is claimed), an R0 certificate's search counts and walls (summaries
beside its claims), the GM lane's estimator-record row (the lane emits
none), a zero-site prior predictive's dataset rehash (it names no
dataset), the free-κ containment row where the lane's own oracle rows
performed the exact references -- is not refused under strict (the
refusal text is true of the object: honest R3/R3 and mixed R1/R3
comparisons, comparisons of stage-1 R2 legs, R0 and prior-predictive
certificates verify under strict=True); every other skipped row is a
value not verified and strict refuses it by name -- BY DESIGN a
certificate or compound carrying a stage-2 v3 leg (its partition
identity DECLARED, no v3 re-run exists) or a free-κ leg (its per-box
bounds READ; the exact oracle's ONE work ceiling `EXACT_Z_ORACLE_WORK_MAX`
= 2^20 internal-state assignments is exceeded by the lane's default 18
kappa-boxes × 16^N for every dataset of N >= 4 sites, so away from the
JC point a free-κ certificate on four or more sites has no reproduction
path in this verifier) never verifies under strict on any install: those
rows are value skips and the refusal is true of them (the stage-2 v1 box
path is re-run under recompute=True and does verify); the sixteen legs of an
R2-adequacy compound are valued by the compound's own re-run (a
compound-level check, named when skipped), never inside the legs --
gate V32 holds both modes on a fully consistent r-relabel inside and
beyond the envelope, gate V9 on compounds with one leg skipped.  The
sixteen-
enclosure re-run of an R2-adequacy compound compares each leg ENDPOINT
for endpoint EXACTLY (tolerance 0: the lane's assembly is
bit-deterministic; each certified endpoint and the mid / rad pair equal
to the re-run's, the leg's two-sided register bound to the re-run's own
lower endpoint; a narrower, wider or shifted leg, an endpoint one unit
of its own denominator off, or a positive lower bound the re-run does
not certify fails by name with the verdict named; gate V30's in-gate
consistent narrowings, one inside the old tolerance rad_rerun / 2^8),
and the stage-1 JC enclosure re-run (`verify.STAGE1_R2_RECOMPUTE_N_MAX`)
compares the same way with the same register binding (gate V9).  Every
R1 a-priori denominator bound (the gate, pair, K3ST, JC+R and spectral
farm lanes, and the adequacy kinds' digest battery) is built only inside
the lane's ONE front-door ceiling -- `router.JC_CPU_N_MAX`,
`router.K2P_PAIR_N_MAX`, `router.k3st_feasible`, `router.jcr_feasible`
or a receipted corner cell, `router.GPU_N_MAX` -- applied before any
lcm or factorial runs, and with the dataset only at the dataset's own N:
beyond the ceiling the bound step is refused by name in every recompute
mode (gate V9); the saturated reference's ambient K is read off
K_ambient's own bit length, never a power raised to a taxon count the
certificate declares.  Guard order: a non-certificate argument
and a refused kind (misspec-gap, an unknown kind) raise by name first;
then the certificate-format window is read, and a certificate outside it
is refused with the version gap as the only check performed; only a
certificate inside the window reaches the schema, dataset and identity
checks.  R3 IS AN ESTIMATE.  Its certificate's FIRST note is the LABEL,
built by ONE function (`lanes.r3.estimate_label`) from the pin-held record,
the regime verdict and the run's replicates: `R3 estimate (float Monte
Carlo), calibration class <record>/<lane>/<mode>/rung <b>: measured max|dev|
x3 = <tol> nats on the swept class (indicative accuracy measured on the
calibration class, not a bound); replicate spread <s> nats over <R> internal
replicates; error_nats = max(class tolerance, 3 x replicate spread) = <e>`,
or `R3 estimate (float Monte Carlo), UNGRADED (<cause>): ...`; the verifier
rebuilds the label from the record, its own regime verdict and the
replicates block and holds the certificate's to it (equality with the
dataset, head and grade kind without it) -- an estimate is never relabelled
upward, and the exact registers' vocabulary never appears on an R3
certificate.  THE MEASURED TOLERANCE.  The error figure an R3 point may
claim is read off ONE shipped record and through ONE reader: the SEED-SWEEP
record (`pins/r3_calibration_sweep/R3_SEED_SWEEP.json`, pin `r3_seed_sweep`,
record `R3-seed-sweep-v2`, written by `scripts/r3_seed_sweep.py` ON THE
SHIPPED ESTIMATOR from a clean committed tree and bound by gate V36 to its
script and producing head like every shipped receipt) -- every estimator
mode the front door serves, at every budget rung, over ten seeds per cell,
on the pinned calibration cases, (JC69) saturated quartets and (both lanes)
the symmetric-rows family (identical or one-off row pairs, with and without
constant columns, on the topology that splits the pairs and on the one that
joins them), each run held against its exact R1 anchor with its replicate
spread recorded -- and `lanes.r3.grading_state` (the tolerances block
DERIVED from that record for the point's sweep lane and estimator mode,
`lanes.r3.sweep_tolerances`, at the point's budget, under the regime verdict
and the run's replicate spread).  A rung's printed CLASS TOLERANCE is 3 x
the largest |estimate - exact| measured there (rounded up to two significant
digits): indicative accuracy measured on the calibration class, NOT a bound;
a rung whose tolerance exceeds the record's usefulness bar (0.25 nats) is
DROPPED and a point at it is UNGRADED by name with the measured numbers; a
budget carries the tolerance of the largest swept rung at or below it; a
lane or mode the record does not sweep (the plug-in / GTR / zoo /
free-kappa lanes) carries NO tolerance.  THE REPLICATE SPREAD.  Every R3
certificate carries `replicates` (R = `certified_evidence.estimator.
REPLICATES` = 4 independent scrambled replicates of the run's importance
stage from one fitted mixture, their log-evidences and their spread, max -
min); the point's error figure is `error_nats = max(class tolerance,
lanes.r3.ERROR_SPREAD_FACTOR = 3 x spread)`, and a run whose replicates
disagree by more than the class tolerance is UNGRADED by name (cause
`replicates`); the verifier reproduces every replicate in its seeded re-run
under law F1's bound and recomputes the spread, so the spread that grades a
point is a reproduced number.  The certificate's `calibration.tolerances`
block is that derived block DISPLAYED (record id, pin, sha256, lane, mode,
rule, `run_abs_dev` over the graded rungs, `max_abs_dev` / `n_runs` per
swept rung, `dropped_rungs`), and the verifier derives it again from the
pin-held record and holds the display byte-equal; the estimator package's
own calibration TABLE (its id, path and sha; `v2` / `k2p-v2`, banked on the
shipped estimator by `scripts/r3_bank_calibration.py`) stays the engine's
identity and is bound as before, but its anchor summary grades nothing.
THE CALIBRATION REGIME is the second UNGRADED cause, decided the same way:
a measured tolerance transfers only to requests of the data class the
record swept (`lanes.r3.lane_regime`: the swept taxon counts, the largest
site count N and mixed-site count m, the lane's DEFAULT prior only), so a
request OUTSIDE it -- a longer or more saturated alignment than any swept
anchor, a taxon count the record never swept (every JC69 R3 request beyond
four taxa in this release), or ANY caller prior (`prior=`: no measured
tolerance exists under it; concentrated shapes are measured nats low at
graded budgets) -- carries NO error figure whatever its budget: the
certificate records the verdict by name (`calibration.regime`: declared,
this request's coordinates with `caller_prior`, `inside`, the reasons) with
the UNGRADED label naming the cause, the verifier RECOMPUTES the verdict
from the pin-held record and the dataset (the block is a displayed value
bound to that recomputation; the figure every compound propagates reads
the recomputed verdict, never the block), and every compound reading such
a leg carries no error figure and is refused under strict -- ONE rule:
strict refuses a compound whose headline depends on an UNGRADED R3 leg (a
topology sum, a PAIL marginal or row, a model comparison, and a model
grade -- its gaps are such headlines), the
refusal row naming, per leg, the verifier's own reading of why (a rung the
record does not grade is cured by a graded rung; a lane, mode or request
outside the record has no graded budget: an exact register serves a strict
claim there).  An endpoint-singular Beta prior (`BetaPrior` with a shape
below `lanes.r3.BETA_SHAPE_MIN` = 1) is refused by name at the front door
(the cube-coordinate sampler does not resolve it), a shape that is not a
finite positive number or exceeds `BetaPrior.SHAPE_MAX` = 1e6 at
construction; shapes in [1, 1e6] are SERVED and ungraded.

## The float law

One law for every floating-point number a certificate carries, in three
classes, and NO branch anywhere keyed on a field the certificate carries
about itself (its capability snapshot, its suite label, its notes, its own
tolerance copy, a witness path it names): the verifier decides from what
IT holds -- the dataset, the pin table and its HISTORY, its own
recomputation, its own build.  Certificate inputs (budget, seed, mode,
model, topology) are bound BY the reproduction, so they are inputs, not
labels.  Every certificate float in a value row passes the type law first
(`verify._cert_float_view`: a JSON number, never a string or a bool -- a
padded string once passed through `float()`; JSON has ONE number type, so
an integral real another serializer re-spelled as an integer (jq, a
JavaScript round trip) is read numerically, exactly; an infinite view is
spelled as the JSON string `"inf"` / `"-inf"` -- RFC 8259 has no infinity
literal -- by every producer (`certs.json_real`) and read back by this law,
a legacy real infinity read the same), and every row's info names the law
that ran (`F1` / `F2` / `F3`).  A JSON object is unordered: no row reads a
mapping's key order (labelled rows are compared as label sets / maps; the
PAIL row's model order is read off `cert.model`, the Deltas' directions
off their keys), so a certificate re-serialised with `sort_keys=True`
verifies identically (gate V37 (c') holds this and the integral
re-spelling over every fixture kind).

(F1) SEEDED REPRODUCTIONS -- the R3 point, the R3-adequacy importance
pass (predictives, MC standard errors, ESS).  NOT the GM lane: its
collapsed annealed-SMC point is a resampling particle estimate that
BRANCHES on float comparisons (systematic-resampling thresholds, the
adaptive temperature step's bisection), so a one-ulp libm difference
between two builds can change a resampling index and move the estimate
by its Monte-Carlo scale, not by ulps -- no reproduction bound is
derivable from N, the state count and the particle budget, and no count
the record reports (its site-update total once fed B, budget-linear) may
stand in; no GM calibration pin ships either.  The GM point's
reproduction route is therefore REFUSED BY NAME in every mode
(`verify.GM_POINT_REFUSAL`: a named skip 'NOT VERIFIED in this release',
strict refuses the certificate) and the front door does not emit GM R3
certificates (`lanes.gm.RELEASE_OFFERS_GM_R3 = False`,
`lanes.gm.release_unavailable`); the lane's kernels, reduction pins and
record rules stay gated (V16 / V17), and it returns with a pinned
calibration AND a point-reproduction law.  For the F1 kinds the verifier
recomputes on ITS build from (the dataset it holds, budget,
seed, mode) and passes iff |cert - recomputed| <= B, B the DERIVED
floating-point reproduction bound of the estimator's reductions:

    B(N, k, n) = 2 * s * u * (c0 * k * N + d(n)),   u = 2^-53 (binary64 unit roundoff)
    d(n) = ceil(log2 n) + c1                        (the pairwise reduction depth)

N the site count and k the state count times the rate classes (4; 16 under
four discrete-Gamma classes), both read off the dataset and the model; n
the number of summed importance terms, derived from the budget (one
log-weight per likelihood evaluation); every input of B is a quantity the
VERIFIER determines -- N and k from the dataset it holds and the model it
resolved, n from the budget it reproduces with -- never a count, depth or
build the record reports about itself; c0 = 10 the per-state operation depth
by first-order rounding analysis (the pruning products, the k-term node
and root sums and the logarithm give at most 4.5 roundings per state of
one site's log-likelihood; the draw's inverse-CDF / log-density chain
moves the evaluation point by at most 5 ulps per state of log-likelihood
slope); d(n) the rounding DEPTH of the n-term weight reduction the
estimators actually perform -- a PAIRWISE summation (the R3 point's
log-sum-exp is scipy's `logsumexp` over numpy's 1-D `sum`; the adequacy
pass's weight, ESS and per-class column sums are 1-D numpy sums,
`lanes.adequacy._colsum_pairwise` -- numpy reduces axis 0 of a C-ordered
array SEQUENTIALLY, so the lane never does), whose relative error on a
sum of positive terms is at most (ceil(log2 n) + c1) u with c1 = 16
covering numpy's unrolled 128-term blocks of eight 16-term lanes, their
combination, the max-shift and the closing exp / log1p: B grows with
log2 of the budget, never with the budget (a bound linear in n once
admitted a 1e-9 relative nudge at budget 1e7); s = 8 the stated SAFETY
FACTOR over the analysis (platform libm ulps, LAPACK eigenvector paths);
the factor 2 because producer and verifier each deviate from exact
arithmetic.  B is absolute on a log-evidence (in nats); a ratio of two
weight sums inherits it as a relative bound -- a predictive 2B, the ESS
(a ratio of squared sums) 4B; an MC standard error is held to the
ABSOLUTE bound 2B(se + p), i.e. 2B(1 + p/se) relative to se (se is the
root of a weighted sum of squares about the predictive p, so p's own
deviation enters it; at the adequacy floor that is ~3e-10 relative to a
small se while 1e-12 relative to p); the unseen-mass row, one minus the
observed mass, 2B absolute.  At the served envelope's corner -- budget =
`router.R3_BUDGET_MAX` = 1e7, N = 1, k = 4 -- B = 1.4e-13 nats; for the
survey point at N = 12, budget 2000, B = 9.0e-13; at N = 1000, k = 16
(GTR+Gamma), budget 1500, B = 2.8e-10 on a log-evidence of thousands of
nats (7e-14 relative).  VALIDATED, not fitted: on the cross-build matrix
(four numerical builds -- numpy 2.2 / 2.4 / 2.5, scipy 1.15 / 1.16 /
1.18, three OpenBLAS builds -- every build emitting sixteen certificates:
survey / v1 / v2 JC, K2P, HKY, GTR+Gamma R3 points at N = 12 .. 1000, JC
points at budget = R3_BUDGET_MAX with N = 1, 12 and 1000, three
R3-adequacy tables incl. one at the route's floor, an R3 model
comparison; every build verifying every emission) every honest
certificate verifies on every cell with the worst observed |cert -
recomputed| below B, and a 1e-9 and a 3e-10 RELATIVE nudge of the point
/ a predictive / a leg's point -- with the recorded build DELETED from
the capability snapshot -- FAILS on every cell, the producing build and
the budget-1e7 corner included (gate V9 (s20) plants the same on the
running install; the matrix's numbers are not quoted here).  What a nudge test can show is bounded by B itself, and B is
LINEAR IN N by derivation (the site term c0 k N): for an R3-adequacy
table the bound is RELATIVE -- 2B x |p| on an observed row's predictive
(2B absolute on the unseen-mass row, 4B relative on the ESS) -- and 2B
reads 1.4e-11 at N = 100, 1.4e-10 at N = 1000, 7.1e-10 at N = 5000
(k = 4; computed by `verify._repro_bound`) -- so at N = 5000 a 3e-10
relative nudge of a predictive lies INSIDE 2B and verifies, by
construction and correctly (it is below the reproduction error two
honest builds may show), while a nudge above 2B fails by name at every
N.  The bound is VALIDATED on NON-DEGENERATE cells, never only on
ESS-collapsed ones (a table whose estimator kept one effective draw
exercises no k N term and no MC standard error, and strict refuses it on
the ESS floor anyway): an HKY85 table at N = 12 whose importance pass
keeps an ESS of tens and a GTR+Gamma table at N = 40 with a single-digit
ESS, each EMITTED on one numerical build and VERIFIED on two others
(three numpy / scipy builds), the honest cross-build |delta| of every
re-run predictive, MC standard error and ESS recorded against its bound
(2B, 2B(se + p), 4B) with the re-run rows read by title, and -- with
every F2 dependent of the edited field re-derived so the F1 row ALONE
decides -- an mc_se nudged to 0.9 x its bound verifying and to 1.1 x
failing by name, a predictive likewise at 0.9 x / 1.1 x 2B and the ESS
at 0.9 x / 1.1 x 4B; the large-N cells (N = 250 .. 5000) record the
predictive's |delta| against 2B and its 0.9 x / 1.1 x nudges and are
named for what they are (ESS-collapsed, strict-refused).  The claim is
stated per N and per row kind, never as one relative figure for every
table.  The recorded capability snapshot is INFORMATIONAL: printed in
the row ('producer build X (as recorded), verifier build Y, |delta| = d
<= B = b (derived: formula)'), read by no comparison -- deleting or
editing it changes nothing (a design that selected an exact comparison
versus a 1e-9 band on that field would let a deleted field opt a nudged
point into the band; planted: `r3.point_3e-10_nobuild`,
`r3.point_3e-10_otherbuild`).  The residual, stated: a discrete branch
of the seeded pilot (a Metropolis accept, a resampling index) that flips
between two builds is outside a first-order analysis; its probability per
certificate is of the order of the pilot length times u and it has not
been observed; such a certificate fails by name on the other build and
verifies on its own build class.

(F2) DETERMINISTIC FUNCTIONS OF BOUND FLOATS -- a compound's log-sum-exp
of its legs' points, the float-route posteriors, a per-site view (logZ /
N), a log Bayes factor as the difference of two leg views, a PAIL margin,
a Delta between two displayed marginals, a copy of a leg's point in a
summary.  The verifier recomputes with the producer's ONE formula (the
shared function: `evidence.float_route_sum`, `_proper_log_bf`, the
lane's `_discrepancy_float`, ...) from the leg values it bound; IEEE
arithmetic on the same inputs is identical everywhere, so the comparison
is EXACT up to the libm calls in the formula, whose derived envelope (one
ulp per exp / log, u per operation on the stated magnitudes:
`verify._E_ops`) is the bound -- of order 1e-13, never a band.  The
magnitudes `_E_ops` takes are a SCALE (u times |x|), and every one is the
verifier's own recomputation or a leg view the leg's own row binds to its
recomputation within that row's envelope: a certificate cannot widen the
acceptance of a wrong value through them -- widening an envelope by d
nats would need a magnitude inflated by d / u ~ d x 4.5e15, which the
binding row on that very view refuses first.  The
topology-sum float route's posteriors are recomputed by the verifier from
ITS leg logs as ln P(T) = ln pri_T + (lz_T - m) - ln S and compared IN LOG
SPACE under that envelope (a 1e-106 posterior rewritten as 9e-10 is off
by 220 in log and fails by name; an absolute 1e-9 band once passed it),
held to 0 <= P(T) <= 1 EXACTLY (a posterior above 1 refused by name; the
producer's arithmetic P(T) = w_T / S never emits one -- pri_T exp(lz_T -
ln Z_total) once gave 1.0000000000000544), P(T) = 0 accepted only where
the recomputed log posterior lies in the double underflow region, a
subnormal's coarse spacing added to its envelope, and the sum held to 1
within 4(T+1) ulps.

(F3) VIEWS OF EXACT OBJECTS -- the float of a certified rational (a
predictive, an observed frequency, a residual, a prior volume, a class
probability), the log view of an exact evidence, of an enclosure endpoint
(`enclosure.logZ_lo_float` / `logZ_hi_float` on EVERY R2 branch), of a
saturated reference, of an exact Bayes factor or misspec ratio, the exact
adequacy route's per-site log-losses.  The verifier recomputes the view
from the certified exact object with the package's one rounding function
per view kind: a rational's float (CPython's correctly rounded integer
division, identical on every platform) and an outward-rounded arb view are
compared EXACTLY; a logarithmic POINT view (an R1 evidence's `logZ`, a
topology sum's `ln_Z_total` and per-leg `logZ`, an exact Bayes factor's
`log_bf`, a prior volume's logarithm) is written by the evidence front
doors as the double NEAREST the exact logarithm (`logview.ln_nearest`:
decimal logarithms at 60 digits, correctly rounded; certificates of a
format before 0.2.2 carry `math.log(p) - math.log(q)`), and by the lanes that
print saturated references, misspec ratios and per-site log-losses as
ln p - ln q through libm; a logarithmic view of an exact BOUND (an R2
enclosure's `logZ_lo_float` / `logZ_hi_float`, a topology sum's
`ln_Z_total_lo` / `_hi`) is DIRECTED (`logview.ln_down` / `ln_up`) and is
held to ENCLOSE its exact endpoint, decided exactly (the R2 section).  The
verifier recomputes every logarithmic view with `lanes.saturated.
log_fraction` -- ln p - ln q through libm for every integer below 2^900
(`log_int` calls `math.log` directly; only above 900 bits, where
`math.log` of the integer would lose range, does it split off a power of
two -- the same value to within the formula's own rounding) -- and
compares under that formula's derived rounding envelope

    E(p/q) = 8 u (|ln p| + |ln q| + 2)

(each logarithm correctly rounded to an ulp on either platform, one
subtraction, the split's extra rounding inside it) -- a function of the
certified value, of order 1e-12, never a band, and wide enough for both
spellings (the nearest double is inside every libm's envelope): a 5e-10
relative nudge of a log view fails by name, while a view a few ulps off
its exact value (up to ~E / ulp, some tens of ulps on a PAIL ln Zbar or a
top margin) lies inside the envelope and verifies -- stated, not exact,
because two platforms' libm logarithms may differ by an ulp on an honest
certificate; a string or whitespace-padded view is refused by the type law
before any comparison.  The R2 adequacy-check certificate's float views are NOT
libm views: every probability / residual / sum view is RECOMPUTED from
its certified exact bound with the lane's one rounding function
(`lanes.adequacy._frac_pair`: the correctly rounded float, one ulp
outward) and every log view (D, the predictive and saturated log-losses
per site) with `lanes.adequacy.ln_bounds_float` (the arb ball of the log
at `R2_LOG_PREC` bits, its directed bound, one ulp outward), and compared
EXACTLY -- a view widened to 7.0 or a doubled D_hi, still 'outward', is
refused by name (planted: `ar2.float_views`, `ar2.log_views`).
Error-bound DISPLAYS (error_nats: a leg's calibrated tolerance read off
the shipped table, an R2 interval width, their max, or the sum of two on a
PAIL delta) are law-F2 floats: the verifier derives them from the shipped
tables and the bound views by the producer's own arithmetic (a copy, a
max, one addition on the same floats) and compares EXACTLY.  The R2 leg's
figure is the FULL width of its directed float interval -- the one rule;
an earlier producer that printed the HALF width is recognised BY VALUE
(the stored figure equals the half-width figure recomputed from the leg's
own certified endpoints) and reported on an informational row ('...
error figure(s) are the legs' HALF interval widths -- an earlier
producer's convention, recognised by VALUE ...'), never by the suite
label the certificate carries: a compound relabelled to any version inside
its window verifies with verdicts identical row for row, and a stored
figure that is neither the full nor the half width fails by name.

## The bound-field table

Every certificate field the verifier binds to a recomputed quantity is
derived by ONE function that the producer writing it and the verifier
reading it both call (`phyloexact/bound.py`, `BOUND_FIELDS`): the Beta
prior's dimension on an n-taxon tree (`cube_dimension`: 2n-3 JC69 edges,
two coordinates per quartet edge for K2P), a leg's total prior volume by
its lane (`lane_prior_volume`: the K2P mech domain's (2/3)^5 under any
proper density on the estimator's cube, the K3ST phys domain's (1/4)^5,
1 otherwise), which rows a compound's dataset block describes
(`compound_block_form`, read off the field set: the recoded rows, or -- an
earlier format's compound over recoded legs -- the supplied rows), the
plug-in name rule (`plugin_name_refusal`), the ordered reading of
`subset=` / `taxa=` (`ordered_names`), the quintet door's integer options
(`quintet_integer_options`), the fold-class column order (`fold_labels`),
and the rules that already lived in one place (model identity, the weakest
register, the nearest-double log view, the dataset hash, the legacy
alphabet reading, the stage-2 route texts, the leg error figure, the
integer reader).  `python -m phyloexact.bound --md` prints the table with
every producer and verifier CALL SITE found by parsing the shipped source
and the count of second implementations of each rule (patterns that would
be one), which is zero; gate V28 runs that audit and then produces and
verifies every certificate kind under every documented option VALUE.

## Compounds bind one row set

A compound certificate -- a model comparison, a topology sum, a model
grade, a PAIL marginal or row, an adequacy check -- is a statement about
ONE set of rows.  Each register leg records the rows it binds: its taxa
in order, the `dataset_sha256` of the rows as supplied, its dataset
block's `N_used`, and for a recoded model (`JC-SR4`) the recoding
sub-block `{scheme, recoded_sha256}` naming the rows its engine actually
saw.  The verifier holds EVERY leg of a compound to the same row set and
the compound's own taxa / `dataset_sha256` to the legs'
(`verify._bind_one_rowset`, one row per compound; per model block and
across the models on a PAIL row): a recoded leg beside a raw leg -- a
JC-SR4 leg's likelihood of SR4(D) beside a JC69 leg's likelihood of D --
is refused by name, since the ratio of likelihoods of two different
datasets is not a Bayes factor and a saturated ceiling of one row set is
no bound on another's evidence; a model grade admits no recoded leg at
all (its ceilings are suprema / Dirichlet references of the rows AS
SUPPLIED), and its theorem-grade HEADLINE carries a SIGN row: the sup
gap ln Z_sup - ln Z_M >= 0 (the recomputed exact ratio Z_sup/Z_M >= 1
when both legs are exact, the bound float gap otherwise) or the
compound fails by name -- a negative 'theorem-grade' headline is never
certified.  The producers refuse the same requests by name before any
leg runs (`evidence.mixed_rowset_refusal`: `compare_models` and
`pail_row` whose models recode differently, `grade_model` on a recoded
model's report); to work on the recoded rows, recode first
(`px.recode_sr4(ds)`, the public recoder every refusal names) and compare
or grade 4-state models on that one dataset.  Gate positive controls for
the recoded lane use fixtures whose legs share one row set and whose
headline is non-degenerate (`cmp_r2`: JC69 vs JC+R2, log BF != 0);
planted (gate V37's registry): the compound's taxa reordered, a recoding
sub-block on one leg, one leg's N_used moved, a recoded model leg in a
grade, the sup ratio inverted (`cmp.one_rowset_*`, `ts.one_rowset_recoding`,
`grade.one_rowset_recoded_model`, `grade.headline_sign`,
`pail.one_rowset_recoding`, `prow.one_rowset_across_models`) fail by name. A compound's OWN dataset block is read in the form its field set shows (`bound.compound_block_form`): with a `recoding` sub-block it describes the recoded rows exactly as the legs do; WITHOUT one while a leg carries one -- a format-0.2.0 compound over `JC-SR4` legs -- it describes the rows AS SUPPLIED under the nucleotide-letter reading: its `N_used + dropped_columns` is the legs' column count, every leg is on the same supplied rows (taxa, `dataset_sha256`, columns), legs of one recoding agree on their whole row set, and with the dataset in hand `N_used` / `dropped_columns` are bound to that reading of the provided rows.

## Verifier-stated disclosures

A DISCLOSURE fact about a certificate -- that an R3 leg is UNGRADED
(a budget rung the seed-sweep record does not grade, a lane or mode it does
not sweep, a request outside its regime, internal replicates that disagree
by more than the class tolerance: the point carries no error figure), that
an R3 point's LABEL is the one the pin-held record licenses (rebuilt by the
verifier and compared), that an R3-adequacy table's
effective sample size lies below `router.R3_ADEQUACY_ESS_MIN` (its MC
standard errors are not converged), that a compound's log Bayes factor /
topology posterior / PAIL margin carries NO error bound because a leg is
ungraded -- is COMPUTED BY THE VERIFIER from what it holds and stated as
ITS OWN row on every certificate of the kind, whatever the certificate
says about itself: the guarded budget against the rungs of the tolerances
block the verifier derives from the pin-held seed-sweep record for the
leg's lane and mode, under the regime verdict it recomputes
(`verify._r3_grading_rows`, `lanes.r3.grading_state`);
the ESS of the verifier's OWN re-run when the pass was reproduced --
and 'NOT DETERMINED here' when it was not (a skipped or refused re-run:
the recorded value is quoted as unverified, no definite fact stated from
it, and the claim-contradiction row is then NOT DECIDED either -- a named
skip -- so nothing is ever read off the recorded ESS;
`verify._adequacy_ess_disclosure`); the list
of ungraded legs (`verify._error_bound_disclosure`).  A certificate CLAIM
that contradicts the verifier's fact fails by name, matched by claim
FAMILY on the normalised note text (case folded, whitespace collapsed:
`verify._claim_family`, `verify._low_ess_claim`; the router's ROUTE NOTES
-- `router.ROUTE_NOTES`, `R3_ROUTE_NOTE`, `K2P_R3_ROUTE_NOTE`: the ONE
vocabulary table the producer and the verifier share, naming the route a
request took and never the grade of the number -- excised whole by their own
templates before a note's family is read, so an `auto` fallback note can
never read as a grading claim), never by an exact prefix: any graded /
error-figure claim -- a graded LABEL ('... measured max|dev| x3 = 0.05 nats
on the swept class ...'), 'graded: ... error bound 0.03 nats', a stale
graded-route note of an earlier package -- on an ungraded budget (the
row's info carries the migration text: re-emit at a graded budget, or read
the point alone -- the grading row states the fact), any 'ungraded' claim on a graded
budget, any low-ESS claim ('low effective sample size ...', 'the ESS is
low') on a table whose ESS is at or above the floor, an 'ungraded:'
`error_note` on a compound none of whose legs is ungraded (or an error_note
that is not an ungraded-family note at all).  An ABSENT
claim is never a failure: a stripped 'ungraded:' note, a stripped low-ESS
flag, a dropped `error_note` change nothing, because the verifier's row
carries the fact.  Refusals under `strict=True` are decided on the
verifier's facts, never on notes: a between-leg quantity read off an
ungraded R3 leg (`verify._strict_refuse_ungraded`), and an R3-adequacy
table whose ESS lies below the floor, are refused by name.  NOTHING
branches on a field the certificate carries about itself: there is no
law keyed on the recorded engine sha (an accepted prior pin resolves the
identity and is named in the identity row; it waives nothing), none on
the suite label (`suite_version` is INFORMATIONAL -- the format window
reads it per branch, no value row does; an honest R1 certificate
relabelled to an earlier version inside the window verifies with verdicts
identical row for row, gate V36),
and no VERDICT read off the notes -- the notes are read for exactly two
purposes: to refuse a claim that contradicts a verifier-computed fact
(above), and to hold the two notes a lane MUST write to their presence and
text (the R2-adequacy route note naming the sixteen stage-1 enclosures at
the summary's precision; the PAIL row's 'MIXED REGISTERS' note, required
iff the row's registers differ) -- a required note's absence fails by name,
its presence decides no value.  Planted (gate V37's registry): the
graded-route note on an ungraded R3 leg in four phrasings
(`r3.grading_claim`, `_space`, `_lower`, `_errbound`), a low-ESS claim on
a table above the floor in three (`afl.ess_flag`, `_lower`, `_phrase`), an
'ungraded:' and a 'Graded: ...' error_note on an R1/R1 comparison
(`cmp.error_note_contradiction`, `cmp.error_note_graded_claim`), and the
ONE ungraded law under strict (`tsum.strict_ungraded`: a graded topology
sum's leg re-labelled to an ungraded budget is refused) fail by name; an honest
low-ESS table verifies non-strict with the verifier's row and is refused
under strict on the verifier's re-run, the flag stripped or the recorded
engine sha rewritten to an accepted prior pin changing nothing (gate V31
(b')); and the matrix engine sha := each accepted sha of
the adequacy lane x label {current, two earlier labels inside the window}
x flag {kept, stripped} yields identical verdicts cell for cell (the
label-absent cells fail the format window alone).

## Provenance: git isolation

Every git command the battery runs -- gate V36's readers of the
repository beside the package, gate V38's scratch-repository builds and
inner reads -- goes through ONE isolated invocation
(`validate._git_isolated`): the caller's environment minus EVERY `GIT_*`
variable except the discovery ceiling `GIT_CEILING_DIRECTORIES` (which
the caller sets -- V38 ceils its inner copies at the scratch parent -- and
which no layer below strips: a ceiling only narrows discovery; an exported
`GIT_DIR` once made the readers describe a foreign repository as the
package's own, `GIT_CONFIG_COUNT` once injected a hooks path) and git's
foreign-owner test knob; `GIT_CONFIG_GLOBAL=/dev/null`,
`GIT_CONFIG_NOSYSTEM=1`, `HOME` and `XDG_CONFIG_HOME` a scratch directory
(no configuration file of the verifying user or the host is read: a
`~/.gitconfig` `core.hooksPath` / `core.fsmonitor` once EXECUTED the
user's hook and monitor programs during V36 / V38 and rewrote the
checkout's index); `GIT_TERMINAL_PROMPT=0`, `GIT_OPTIONAL_LOCKS=0` and
`--no-optional-locks` on every read-only subcommand (a reader never
rewrites the checkout's index); on every command a command-line
configuration prefix (`validate._GIT_ISOLATION_CONFIG`, which outranks a
repository's own `.git/config`) neutralising EVERY program-valued key a
repository could set -- `core.hooksPath=/dev/null`, `core.fsmonitor=false`,
`core.untrackedCache=false`, `log.showSignature=false`,
`gpg.program` / `gpg.ssh.program` / `gpg.x509.program` = `/bin/true`,
`core.attributesFile=/dev/null`, `diff.external=`, `core.pager=cat`,
`pager.log=false`, `credential.helper=`, `core.askPass=`,
`core.sshCommand=/bin/false`, `core.editor` / `sequence.editor` =
`/bin/false`, `core.alternateRefsCommand=`, `protocol.allow=never` and,
per protocol, `protocol.file.allow` / `protocol.ext.allow` /
`protocol.git.allow` / `protocol.ssh.allow` / `protocol.http.allow` /
`protocol.https.allow` = `never`
(a repository-local `log.showSignature` + `gpg.program` once ran a program
on `git log`, an attributes filter driver once ran on `git status`, and a
PARTIAL clone's promisor once LAZY-FETCHED a missing object on a plain
`cat-file` read -- running the repository's `remote.<name>.uploadpack`
program or an `ext::` url and writing packs into the delivered object
store: lazy fetch is off (`GIT_NO_LAZY_FETCH=1` in the environment of
every git process the helper starts, readers and scratch builds alike,
honoured by git from the 2024-05 maintenance releases on; the object-side
guard below does not depend on it) and
every transport is refused per protocol on the command line -- the
per-protocol keys because git's `protocol.<name>.allow` is more specific
than `protocol.allow`, so a repository whose own `.git/config` sets
`protocol.file.allow=always` would beat the generic key alone and the
command line wins only on the same key -- so a promisor-held object is the
declared named skip 'not readable in the delivered history', never a
fetch, on either leg alone; the scratch BUILDS of gate V38 that clone on
purpose append `protocol.file.allow=always` after these, the last and
winning value for their own local clones, together with
`remote.origin.uploadpack=git-upload-pack` -- the upload-pack PROGRAM of
their origin pinned to git's own on the command line, which beats a
repository's key and reaches the child processes git hands
`GIT_CONFIG_PARAMETERS` to (git's LOCAL transport is the exception: it
runs `git-upload-pack` / `pack-objects` inside the source repository with
that variable unset, so only the environment legs -- `GIT_NO_LAZY_FETCH`,
`GIT_CONFIG_GLOBAL` / `GIT_CONFIG_NOSYSTEM`, `HOME` -- and the
partial-source refusal below hold there) -- and
`remote.origin.promisor=false`, and lazy fetch stays OFF for them too);
and, in
the ENVIRONMENT, `GIT_ALLOW_PROTOCOL` set to the EMPTY allow-list for a
reader (git then refuses EVERY transport -- file, ext, git, ssh, http(s),
ftp(s) and any remote helper -- whatever a repository's own
`protocol.<name>.allow` says; a scratch build gets `file` alone), so that
'either leg alone suffices' holds for every scheme, not only the six the
per-protocol keys name; the readers invoke
PLUMBING ONLY, ENFORCED INSIDE THE HELPER (`validate._git_subcommand_allowed`:
a subcommand outside the caller's allow-list -- `validate._GIT_PLUMBING`
for a reader, `validate._GIT_BUILD_SUBCOMMANDS` = the plumbing plus `init`
/ `add` / `commit` / `checkout` / `merge` / `clone` / `fetch` for a scratch
build on the gate's own repositories -- raises `GitSubcommandRefused`
before git runs; the subcommand MUST be the FIRST token of the caller's
argument vector (the helper supplies `-C <cwd>` and every `-c key=value`
itself: a leading `-C`, `-c`, `--namespace`, `--git-dir`, `--work-tree`,
`--config-env=`, `--exec-path=` or any dash token is refused by name, so
no porcelain rides behind an allowed plumbing NAME in a global option's
value slot and no configuration override lands after the isolation
prefix); and so does an OPTION outside a plumbing command's option
allow-list: `ls-files` only with `--error-unmatch` / `--cached` / `--`
(`validate._GIT_LSFILES_OPTIONS`: both of the first two required, before
any `--`; `-m` / `--modified`, `-o`, `-d` / `--deleted`, `-k`, `-s`, `-t`,
`-u`, `--with-tree=`, `--format=`, `--debug`, `--sparse` and every other
dash token refused by name in ANY position -- the worktree-comparing
forms hash a modified tracked file through a repository's clean filter
driver program, a same-size edit is enough), `config` only
as `--get*` for a reader, and `cat-file` only with `-t` / `-e` / `-p` /
`-s` / `--batch-check` and the type words (`validate._GIT_CATFILE_OPTIONS`;
`--filters` and `--textconv`, which RUN a repository's filter and textconv
driver programs, `--batch*`, `--path=`, `--use-mailmap` refused by name,
gate V38 (o) plants each, `ls-files --error-unmatch --cached -m` included),
so a repository's `.gitattributes` filter / diff / textconv drivers, which
the `-c` prefix cannot neutralise, are unreachable through the helper
whatever a future caller asks; `rev-parse`
for heads, trees, prefixes and the toplevel; `cat-file` for object types,
existence and blob bytes; `rev-list` for ancestry, per-path history and counts;
`merge-base --is-ancestor`; `config --get*` (`--type=bool` where git
reads a boolean) for the shallow / partial-clone facts; and
`ls-files --error-unmatch --cached` as the index-membership lookup that
decides whether a repository above the package tracks its files -- no
stat refresh, no filter, no fsmonitor query; the reader list is EXACTLY
these six subcommands, the ones the readers call: `symbolic-ref` (a
ref-WRITING form in its two-argument use), `count-objects`, `ls-tree` and
`for-each-ref`, once listed and never called, are outside it) -- never `git status`,
`git log`, `git diff` or `ls-files -m / -o`, the commands that refresh
stat data and consult filter drivers, the fsmonitor and signature
programs: the package's DIRTY state is decided by object, the delivered
files' tree sha (`lanes._pins.package_tree_sha`) against git's committed
subtree of the package at HEAD (`rev-parse HEAD:<prefix>`;
`validate._v36_package_dirty`); plus the gate's own
identity, no signing, no template and `protocol.file.allow=always` on the
scratch builds (`init` / `add` / `commit` / `clone` on repositories the
gate itself creates), which are CONFINED: a build subcommand runs only
with a working directory inside a directory the gate created and
registered (`validate._GIT_BUILD_ROOTS`; `_git_isolated` refuses any other
cwd by name before git runs -- a `checkout -f HEAD` in a foreign
repository would run that repository's `filter.<x>.process` driver; the
build's own repositories carry no attributes and read no configuration
but the helper's); and NEVER a `safe.directory` override: git's
ownership guard is not lifted anywhere.  'PARTIAL / PROMISOR' IS DECIDED
AS GIT DECIDES IT (`validate._git_partial_clone_facts`, rule (f) of the
law: a predicate that mirrors the tool's behaviour uses the tool's own
parser, never a string compare): a `remote.<n>.promisor` that git's
boolean parser reads true (`git config --type=bool`: yes / on / 1 / true
in any case; a value git cannot parse counts as partial), ANY
`remote.<n>.partialclonefilter` with or without a promisor key,
`extensions.partialclone`, or a promisor PACKFILE (`*.promisor` beside a
pack under the object store or its alternates) -- any one makes the
checkout partial; a `remote.origin.promisor=yes` clone once read 'whole',
its reader rows asserted a false object fact, and the fetched-history
construction ran a transport against it.  The reader rows of a partial
checkout print the named partial-clone skip; and NO TRANSPORT RUNS
AGAINST A CHECKOUT THE VERIFIER HAS NOT PROVED NON-PROMISOR: gate V38's
shallow and fetched-history constructions refuse a partial source by
name (`V38_SOURCE_PARTIAL_RC`, the named skip) before any git command,
and fetch only from a repository the helper itself wrote -- an
alternates-backed bare clone (`clone --bare --shared`: no pack transfer
from a complete source, the helper's configuration; a SHALLOW source
reached through a linked worktree is refused by name before it,
`V38_SOURCE_SHALLOW_WORKTREE_RC` -- git's local transport reads the
worktree's git dir for the shallow boundary, not the common dir, and would
die traversing the cut parents) of the proved checkout -- never from the
delivered checkout directly; so on a git that predates
`GIT_NO_LAZY_FETCH` an upload-pack in a promisor source cannot be
reached either (gate V38 (p) plants promisor=yes, filter-only,
promisor-packfile and unparsable-promisor clones, each naming a
marker-writing `remote.origin.uploadpack`: all read partial with the
reason, the honest twin not; the construction refuses each and builds
from the twin; the marker never runs).  No git version floor is needed
for safety: `--type=bool` needs git 2.18 or newer to READ the promisor
flag, and an older git reports every checkout as partial (the named
skip), never as whole.  The shipped producer and ship
scripts read the package's git identity through the same invocation
(`scripts/_producer.py` -> `validate._git_isolated`, dirty by the tree
sha; `scripts/ship_r2_receipts.py`, `scripts/scrub_cert_fixture_paths.py`,
`scripts/rebind_producer_heads.py` and the two measurement scripts
`scripts/r2_measure.py` / `scripts/jcr_r2_measure.py` through it -- no
shipped script runs `git status` or a raw git of its own).  The
measurement scripts' git helpers were re-routed AFTER their shipped
receipts were measured: the receipts carry a `producer.script_rebind`
block written by `scripts/rebind_producer_script.py` FROM THE DELIVERED
HISTORY (`from` = the script's blob at the producing head, `to` = the
current bytes = `producer.script_sha256`, the functions the change stayed
inside).  Gate V36 binds EVERY shipped receipt's measurement script to
its blob at the receipt's RECORDED TREE UNCONDITIONALLY
(`validate._v36_receipt_script_binding`): the blob of the script the
verifier names for the receipt is read at `package_git_tree` -- the ONE
object the receipt's head row resolves (by head, or by tree under a
rewritten history), so the two rows bind the same object and a fabricated
`package_git_head` with the honest tree kept changes nothing (it once
turned the read into 'unreadable' and the row into a skip); in a whole
history (no shallow boundary; no promisor remote, partial-clone filter,
partial-clone extension or promisor packfile, as git decides them) a blob
git cannot serve under that tree is a FAILURE by name, and only a
genuinely cut history is undecided (the named skip, its text true of the
object).  When sha256(blob) == `producer.script_sha256` ==
sha256(the shipped bytes) the script AT THE RECORDED TREE IS THE SHIPPED
SCRIPT (and a rebind block is refused: nothing was re-bound); when the
shipped bytes DIFFER from the blob the re-bind law applies and a receipt
carrying no `script_rebind` block FAILS by name -- the block's presence
decides nothing but which named row prints (a receipt whose block was
deleted and whose `main()` was edited once passed every leg).  What the
identical path establishes is that the recorded tree carries the shipped
script, never that the measurement ran from THAT tree rather than a later
tree carrying the shipped script: the recorded head / tree is the
receipt's own claim, held consistent with the delivered history, and a
receipt relabelled FORWARD to a later commit whose tree carries an edited
script (with its shas following) satisfies every predicate -- the receipt
analogue of the same-script-ancestor limit stated for records under
'V36', inherent (no verifier-held object distinguishes it from an honest
re-measurement at that commit).  The re-bind law, held by
object: `from` == the blob's sha, `to` == the shipped sha ==
`producer.script_sha256`, the historical blob and the current file the
same module outside the VERIFIER's constant exempt set
`validate.SCRIPT_REBIND_EXEMPT = ('_git', 'git_info')` (AST comparison
of both sources DECODED EXACTLY AS THE IMPORT SYSTEM DECODES THEM --
`lanes._pins.decode_python_source`: `tokenize.detect_encoding` for the BOM
and the PEP 263 cookie, `importlib.util.decode_source` for the text -- and
a declared source encoding other than utf-8 on the shipped script OR the
blob REFUSED BY NAME on every path, identical or re-bound, before any sha
or AST comparison can certify it: under a cookie naming another codec,
`unicode_escape` for one, the interpreter executes text a utf-8 parse
never shows -- an escaped newline inside a comment of `main()` becomes a
statement -- and a compare of the utf-8 readings once returned equal on
exactly that; gate V36 plants the cookie with a hidden statement, a
latin-1 cookie, and the honest utf-8-BOM twin on every receipt)
-- never outside a list the record names: a record whose
`unchanged_outside` names any other function is refused by name -- AND
the exempt helpers themselves BOUND: exactly one plain top-level
definition each (no decorator, default argument, annotation, async twin
or second definition -- each executes at import or in the measuring
process) whose AST equals the verifier's canonical helper text
`validate.SCRIPT_REBIND_EXEMPT_CANON`.  So the shipped script differs
from the code that produced the measured values only INTO the two
canonical git-identity delegations (which hand off to
`scripts/_producer.py`, code that runs when the script is re-run, never
when the shipped values were measured); undecided by name where the
history does not serve the blob.  The producer helper records the
package's git identity ONLY in state 'repo' (`scripts/_producer.git_state`
= `validate._v36_repo_state`: the package's own delivered history beside
it), and its bare readers `git_head` / `git_tree` / `git_dirty` are gated
on the same state (None outside it); in any other state -- a package
vendored untracked under someone else's checkout, or committed INTO a
foreign repository, once recorded THAT repository's HEAD -- head, tree and
branch are None and the state is named; its dirty flag is True / False
decided by object or the string 'undecidable', and the ONE producer block
every ship script records (`scripts/ship_r2_receipts.producer_block`)
refuses by name unless the state is 'repo' and dirty is exactly False.
A repository ABOVE the package that git refuses (dubious ownership: a
repository another user owns) is NOT OURS -- state 'tarball (a repository
above the package is not ours: <git's reason>)', nothing of it read or
executed (a probe that lifted the guard once ran that repository's
`core.fsmonitor` as the verifying user; probed now under
`GIT_TEST_ASSUME_DIFFERENT_OWNER=1` with a marker-writing fsmonitor and
hooks: state tarball, no marker); git's refusal is quoted whole (its
first stderr line).  The battery of record runs once inside a HOSTILE
host cell: TMPDIR and HOME inside a committed foreign repository whose
`.git/config` and whose `HOME/.gitconfig` set marker-writing
`core.hooksPath` / `core.fsmonitor`, `log.showSignature=true` with a
marker-writing `gpg.program` and a gpgsig-carrying HEAD, an attributes
file mapping every path to a marker-writing `filter.evil.clean`, `GIT_DIR`
exported at it and `GIT_CONFIG_COUNT` injecting the hooks path -- AND the
package the battery reads is itself a `blob:none` PARTIAL clone of the
delivered repository (via `file://` from a full clone) whose promisor
remote's `uploadpack` is a marker-writing program, carrying the same
repository-local configuration and a gpgsig-carrying HEAD; the cell is
inspected after the run: no marker file anywhere under the cell, the
partial clone's pack count unchanged (nothing fetched), the commit counts
unchanged, the index shas unchanged.

## R0 for general taxon counts

JSON THAT TRAVELS: an integer above 2^53 in magnitude in an R0
certificate (`n_topologies` = (2n-5)!! from n = 18 on, a stabilizer
order) is written as a DECIMAL STRING (`certs.wide_ints_as_strings`), so
a float-only JSON reader cannot round it; the verifier reads the string
or a bare integer alike (`certs.wide_ints_from_strings`, at most 200
digits) and compares as integers.

`px.decidability(ds, topology=None)` and `px.compare(ds, A, B, model=...)`
serve every dataset with n ≥ 4 taxa (`phyloexact/lanes/r0_general.py`).
The theorem: with σ ∈ S_n acting on a site pattern by row relabelling and B
a group of base relabellings acting per site, every σ that fixes the
multiset of B-classes of the columns forces Z(T) = Z(σ·T) for every
unrooted topology T under every model whose site likelihood is B-invariant
and satisfies the leaf-exchangeability hypotheses H0–H3 (root-irrelevance,
one transition family on every branch, iid branch priors). Three registers
ship, one per base group, and each is a subgroup of the next:

| register | base group B | class of models the ties hold for |
|---|---|---|
| `raw` | trivial | any leaf-exchangeable model (GTR, CAT, K3ST, mixtures; not general Markov — the class fence in `AMBIGUITIES.md`) |
| `folded_k2p` | D4, the ts/tv-preserving relabellings (order 8) | K2P-class models; JC69 included; not K3ST (D4 exchanges its two transversion rates, so its site likelihood is D4-invariant only when they coincide) |
| `folded` | S_4, all 24 base relabellings | base-symmetric models (JC / Neyman-k) |

The model decides which registers a comparison may invoke (`px.compare`:
JC family all three, K2P raw + `folded_k2p`, GTR / HKY / zoo raw only, GM
none). Folded-count datasets carry only the `folded` register, and the
verifier binds the REGISTER SET to the dataset it holds: with the
dataset, the certificate's stabilizer blocks must be exactly the
registers `lanes.r0.dataset_patterns` emits for that dataset kind -- a
block for a register the lane refuses for the kind (a `folded_k2p` or
`raw` block on fold counts, which once verified strict on its
internal-consistency rows alone) fails by name and its recount row says
why, a supported register's dropped block fails by name; without the
dataset a fold-count certificate carries `folded` alone and the recount
is the named skip strict refuses.  The certificate's top-level
`topology` is bound too: null exactly when no register block carries a
`requested` verdict; non-null it parses as a topology of the taxa and
every block carries `requested` with `requested.topology` its parsed
key (a relabelled topology, or a dropped per-register verdict, fails by
name).

The stabilizer is computed without enumerating S_n: a stabilizer chain
(base points 0..n−1) whose level-k orbit is found by a depth-first search
over row assignments pruned by two exact necessary conditions — per-taxon
invariant classes (raw: state composition + pairwise joint compositions;
`folded_k2p`: pairwise same/transition/transversion profiles; `folded`:
pairwise agreement counts) and the prefix projection of the defining
multiset identity (the canonical forms commute with taking a prefix). Every
accepted leaf satisfies the defining identity, no stabilizing element is
ever pruned, |G| = Π (chain orbit sizes) by the orbit-stabilizer theorem,
and the witnesses form a strong generating set (the module docstring
carries the completeness argument). A search past `NODE_BUDGET` nodes is
refused by name from every front door (`RegisterUnavailable` naming the
unlock: the module constant, read at call time); no partial group is ever
issued.

Topologies are split sets; there are (2n−5)!! of them. For n ≤ 7 (945) the
certificate lists every orbit of every register explicitly, each with the
counted identity |orbit| · |Stab_G(T)| = |G|; for n ≤ 5 the forced pairs are
listed as pairs (the shipped quartet keys `12|34` and quintet keys
`ab|cd|m`). For n ≥ 8 the full set is refused by name (the ceiling and the
count are stated) and `topology=` (a Newick string over the taxa names)
returns that topology's orbit under each register with the same identity,
refused by name when the orbit provably exceeds `ORBIT_MAX` (a lower bound
|G| / |Aut(T)| is stated) or when its enumeration would. `px.compare` on two
named topologies decides the tie for any n by a witness search (a σ in the
register's stabilizer carrying A to B, pruned by the induced-quartet
constraint); the witness rides IN the R0 certificate the verdict returns
(the `forced_tie` block: register, topologies, witness, model compared)
and is recounted by the verifier; `register='R0'` forced on an untied
pair is refused by name. Groups of order ≤ 720 are listed in full; larger
groups are carried by generators and order. `px.verify_certificate`
recomputes the group from the generators (Schreier–Sims closure order and
chain orbit sizes, the order identity, listed elements), re-closes every
orbit and the requested orbit, checks the orbit-stabilizer identity as
arithmetic on every row and recounts |Stab_G(T)| over the group
enumerated from the generators (up to `GROUP_ENUM_MAX`; a named skip
beyond it), the within-orbit pairs, a refused orbit's lower bound, the
subgroup chain, the invariant classes against the generators and the
witness against the group, the pair and the model's admitted registers;
every label the certificate carries (model, prior, base group, register
statement, invariant description, action convention, refusal and
identity texts) is bound by exact equality to the lane's constants (rule
3); binds the register set to the dataset kind and the requested
topology to the per-register verdicts (above); and, with the dataset,
recounts every generator and the witness for EVERY present register
(never a silent skip), recomputes the invariant classes, brute-forces
S_n at n ≤ 6, re-searches at n ≥ 7 and re-runs the pinned S_4 / S_5
engine at n = 4, 5 (gate V33).

## Hardware adaptivity ("runs on what it can or what it must")

Capability probe at import: cores (cgroup-quota aware), python-flint,
torch+CUDA and GPU memory, numba (the GM collapsed-SMC kernel is compiled and
has no ungraded fallback), and the multiprocessing start method as the
capability class `fork` (`start_method` the method itself: the one the
program fixed, else the platform default, read without fixing it -- the
zoo v3 stage-2 engine and the free-κ lane drive a fork-inherited worker
pool and refuse by name under any other start method; Linux defaults to
fork before CPython 3.14 and to forkserver since, macOS and Windows to
spawn -- spawn and forkserver are ONE class, non-fork, in every refusal,
skip row and battery law; no law reads the literal method). The
capability classes are named
`flint`, `fork`, `numba`, `torch`, `cuda`; `capability.unlock(cap)` is the
ONE unlock text per class and `capability.have(cap)` the class NOW (`fork`
read live, the rest the snapshot). The router consults the probe; every
`RegisterUnavailable` names the missing capability AND the smallest capability
that would unlock the request, a refusal of capability carrying its class
by name. The probe snapshot is embedded in every
certificate, so a result can always be audited against the hardware it ran on.

## Implementation layout

    phyloexact/lanes/    register engines: r0 (decidability), r1 (exact
                         JC/K2P), jcr (exact JC+R micro), jcr_r2 (JC+R
                         enclosure), k3st (exact K3ST micro), r2
                         (enclosure), r3 (calibrated estimators), gm
                         (collapsed-SMC GM lane), zoo (HKY85,
                         GTR+Gamma4-Yang), adequacy (J5), saturated
                         (J3 references)
    examples/            worked, tested R3 plug-ins (covarion switch on JC,
                         two-profile CAT mixture, MSC quartet by
                         quadrature); gate V35 runs them
    phyloexact/hill/     the large-scale rung H1–H4 (scan, ceiling, grader,
                         weights, bench)
    phyloexact/quintet/  the exact quintet engine + the A3 certified-ML
                         layer (vendored, provenance-checked)

Reference artifacts — exact values, fixtures, calibrations — ship beside the
package and are sha256-checked whenever they are read; see `GUIDE.md`,
"Pinned data and integrity".

## px.validate() — the self-certification suite (THE deliverable)

Every gate is a fast code-check: exact-arithmetic identities on the
shipped fixtures (mathematical known answers or values computed live),
tamper batteries that must fire, refusals that must name their reason, and
named skips for absent engines. A leg that did not run on the host is a
row of status 'skipped' with ok null (the sentinel `validate.SKIPPED`,
or the info idiom 'SKIPPED ...'), never ok:true: the gate line prints
its skipped count, the report carries n_skipped per gate and the
skipped legs with their unlocks, and the OVERALL line counts them --
a reduced host's PASS is never read as a pass of the legs it skipped.
Rows are counted PER LEG, not per row: every capability-gated leg is a
skipped row under the title it carries where the capability is present
(the certificate verifier's flint-fixture legs and the flint-only rows of
its partial legs, the topology sum's R1+R2 mix, R2 sum and one-sided
legs, the K2P estimator's numba bit-identity, the head resolution on the
tarball path and the numba-cache plant of the honest-routes gate, the
parity rows through the same row model), and where a gate's whole
python-flint block does not run (the zoo R2, R2-adequacy, J5/PAIL, JC+R
enclosure, free-κ and honest-routes gates) it emits one skipped row PER
LEG TAG from its own leg list (`V29_FLINT_LEGS` ... `V36_FLINT_ROUTE_LEGS`
in `validate.py`), so the OVERALL line's skipped count names every leg
that did not run -- never one row standing in for many legs, never one
PASS row titled 'named skip' standing in for the rows it could not run.
The fork start method is a capability class of the same law: every leg
that calls a fork-inherited route (the zoo v3 box path, the free-κ R2
lane) is, under any other start method, a skipped row PER LEG naming the
class, the start method here and the unlock (`V29_FORK_LEGS`,
`V36_FORK_ROUTE_LEGS`, the certificate verifier's (s8), the model
comparison's v3 and free-κ positive controls, the zoo gate's live-shape
leg, the topology sum's caller-pinned zoo sum), the lane's refusal
asserted beside them, and every start-method-neutral form of the same
leg is PERFORMED there (the v1 box path through `box_path="v1"`, the
model comparison's v1 compound, the free-κ R3 plug-in); a gate's tally
of its own legs (the certificate verifier's `V9_LEG_NEEDS`) is derived
PER LEG from the leg's capability classes and held exactly, never from
'python-flint present => every leg run'.
Gate V37 (e) holds this on simulated reduced hosts: fresh interpreters
with python-flint (the gates V4, V9, V16, V28, V29, V30, V31, V32, V34 and
V36) and with numba (the gates V8, V16 and V17) masked exactly as the no-flint battery runner masks them,
and with the `spawn` start method forced before the package import (the
gates V9, V10, V11, V28, V29, V36 and V37, on a host whose own method is
fork), the OVERALL count read back equal to the rows of status 'skipped',
every such row ok null, no PASS row whose title stands in for a skipped
leg, each per-leg list's every tag a skipped row, and under `spawn` every
fork-only leg a skipped row naming the class with its neutral form
performed and the inner coverage gate passing with its fork-route
fixtures NOT RUN by name.
The suite proves the routines run
correctly in the tester's environment — a bounded default tier, no GPU, no
external data (walls are printed at run time, never documented).

    V1   R0 on the Phe quintet fixture: folded stabilizer {e,(13)}, 6
         forced pairs (raw register trivial)
    V2   R1-JC: the pinned exact reference values, small-N prefix
         split-independence byte-identity on the trnaq quartet, a
         topology-permutation cross-check
    V3   R1-K2P: all six pinned exact values, both domains
    V4   R2: certified containment of the exact rational on a small trnaq
         prefix (containment is containment); refusal by name without
         python-flint; degenerate honest inputs (one and two sites); the
         directed-rounding law of the R2 float views: 36 stage-1
         enclosures (N = 6 .. 24) and 12 topology sums whose float views
         and report intervals enclose their exact endpoints and the exact
         evidence, decided exactly against 60-digit logarithms
    V5   R3: regression subset over the shipped synthetic calibration
         (3 cases × 2 budgets × 2 seeds) within its recorded tolerances,
         plus a live recomputation of an exact anchor
    V6   Router: forced-register matrix — every (model, scale, hardware-mask)
         cell returns either the correct register or the correct
         RegisterUnavailable reason; includes the silent-downgrade trap;
         the R1 engine block produced per lane (the K2P-gate projection
         certificate with `engine.entry` = the JC evaluator it called,
         JC69, K2P mech / rect with `engine.domain`, JC+R) carrying the
         pin key beside the sha, and the R3 lane's pin key; the spectral
         farm route served at `GPU_N_MAX` and refused by name one past it
    V7   Recoding: partition gates + the SR4-vs-Dayhoff-4 distinction test +
         SR4 → JC-engine end-to-end
    V8   GPU-lane class-domain marshaling through the CPU engine:
         byte-identity vs exact R1 on the canonicalized classes; clean scope
         certificates for the non-marshalable combinations
    V9   Certificate verifier: genuine R0–R3 and compound certificates
         verify; the tamper battery (num/den, enclosure endpoints, stabilizer
         orders, calibration hash, dataset sha, gap value, register upgrade,
         sub-certificate linkage, convention field) must fire; the
         model-grade ambient reference bound to the dataset (n_taxa,
         K_ambient = |ACGT|^n_taxa, K_observed and N recomputed from the
         dataset and the certificate's values held to them: a four-taxon
         grade re-emitted on the three-taxon simplex with its gap rebuilt
         fails by name in every recompute mode; a named skip without the
         dataset, refused under strict); the R3 calibration table bound
         to the pin table (a consistent path+sha pair of another shipped
         file -- recode.py, the K2P table -- fails by name); the
         engine-identity law has no hatch among the planted relabels (a
         value-edited R1 certificate dressed as a spectral-farm certificate
         -- an arbitrary sha, or the farm runner's pinned sha with passing
         self-gates -- is refused; the plants are the threat model's
         controls, SPEC 'Certificate schema');
         R1 / R3 / R0 relabels, a value above the sup ceiling, a forged
         estimator record and a user-plug-in relabel are refused); every
         base-schema field typed, a wall_seconds integer beyond float
         range refused by field name, and the taxa count bound to the
         split label's arity (five names or three over a quartet split
         fail by name without the dataset and with it); without
         python-flint every flint-fixture leg ((s10)-(s12), (s19) and
         (s12'): `V9_FLINT_LEGS`) is a NAMED skipped row carrying the
         install route -- never a pass on a shorter row count -- while
         (s13), (s14), (s15), (s16), (s17) and (s18) need no python-flint
         and RUN there on the R1, R3 and model-grade fixtures (they were
         once skipped there under a false cause; (s16)'s spectral-farm kit
         arm needs numba and is
         its own skipped row without it, the leg then PARTIAL by the
         tally's per-leg table -- never a truthy skip folded into the pass
         row), the flint-only rows of the legs that also
         run there ((s3)'s prec plant, (s4)'s two free-kappa parser
         plants: `V9_FLINT_PARTIAL_ROWS`) named skipped rows under their
         own titles, the free-kappa leg (s8) a named skipped row naming
         the fork class and the start method on a host whose start method
         is not fork (the lane drives a fork-inherited pool), and the
         gate's last row TALLIES the legs run, the
         legs partial (rows run beside named skipped rows) and the legs
         skipped from the gate's ONE leg list (`V9_LEGS`, the tally regex
         derived from it; a row tagged outside the list fails the tally
         by name) and holds the tally EXACTLY to the expectation derived
         PER LEG from the leg's own capability classes (`V9_LEG_NEEDS`:
         `flint` for the R2-fixture legs, `flint` and `fork` for (s8),
         none for the rest; the partial legs `V9_PARTIAL_LEGS`) -- never
         'python-flint present => every leg run'; the stage-2 v1
         box path's value check CHECKS: the pinned engine reproduced to
         the certificate's own round count and the whole enclosure
         compared endpoint for endpoint EXACTLY (the reproduction
         bit-deterministic at procs 2 and 8 and on repetition; tolerance
         0) with the register bound to the re-run's own lower endpoint
         (the bound scaled by 1e-30, a disjoint and an in-envelope
         shift, a 1000x narrower and a 2x wider enclosure each failing
         by name with the verdict named; on the engine's round-0 state
         Z_lo lifted by 0.99 of the old tolerance and relabelled
         two-sided failing on the register row and the value, Z_hi or
         Z_lo moved by 0.99 of it, both ends narrowed, and an endpoint
         one unit of its own denominator off failing by name; the
         budget field never a strength; the leaf witness off the
         engine's lattice, the next round's count and a count above the
         ONE leaf ceiling refused by name; the full stage-1 relabel
         failing at N=1 and N=8); a MemoryError inside the v1, JC+R and
         R3 re-runs named as verifier resource exhaustion, and the
         host's exhaustion at the shared pool (OSError ENOMEM,
         BlockingIOError EAGAIN, OSError EMFILE / ENFILE / ENOSPC, the
         thread-limit RuntimeError, the pool's wrapped form) named the
         same way by one predicate (an ENOENT and a plain RuntimeError
         staying the value failure), each class at the pool's grow named
         once with the live pool serving; the pool's ONE width ceiling
         (the admitted core count, the lanes' default concurrency) holding
         a request above it with the pool serving; the R3 budget ceilings and the
         estimator mode refused by name before any recompute=False
         return, the R3 point at RECOMPUTE_BUDGET_MAX + 1 failing by
         name under 'auto' and reproducing under recompute=True, the
         adequacy estimator budget through the guarded parser; the
         calibration table's bytes hashed on the read that parses them
         (an in-place edit after an honest verification in the same
         process refused by name); the model-grade compound's top-level
         prior block bound to its legs; the parser plants keyed on the
         parser's own refusal text carried in the failing row (never a
         wall clock: the same verdicts under a clock skewed forward
         in-gate); the R1 a-priori denominator bound built only inside
         the lane's one front-door ceiling (each honest certificate with
         stats.N one past its ceiling refused by name naming it in
         every mode with the shipped bound builders patched to raise
         and never entered; a stats.N the dataset contradicts building
         nothing), the adequacy digest battery's bound the same, the
         saturated reference's K bookkeeping read off K_ambient's bit
         length (n_taxa := 10^10 refused by name under an address-space
         limit no such power fits); the stage-1 JC enclosure re-run at
         N = 41 compared exactly with the register bound to the re-run
         (the lane at another process count reproducing the front
         door's exact mid / rad bit for bit; Z_lo lifted by 0.99 of the
         old tolerance, both endpoints narrowed by it, and an endpoint
         one unit of its own denominator off each failing by name); the
         elastic leg of a model-grade compound -- the stage-1 leg widened
         with the exact value still contained (Z_lo / 1000, Z_hi x 1000,
         Z_lo := 0 with Z_hi x 1e6 relabelled one-sided, Z_hi := 1,
         Z_hi := 1e6), the gap's logZ by the producer's rule and every
         mirror rebuilt -- failing by name on the leg's reproduction row
         (the enclosure reproduced inside RECOMPUTE_N_MAX) and on the
         three gap rows (bound to the reproduced endpoints) under
         recompute=True with and without strict and under 'auto' alike,
         the leg's value check a named skip under recompute=False only
         (strict refusing), a Z above 1
         refused without the dataset, Z_lo := 0 alone refused through
         the leg's register binding, the reproduction bit-identical at
         1 and 4 pool processes; the
         v1 reproduction a function of (certificate, dataset) alone,
         never of the shared pool's history (the same exact state before
         and after stage-1 and JC+R tasks at other precisions ran on the
         same pool, the honest certificate verifying both times; the
         polluted plant -- the engine's boxes evaluated at another
         precision under tables built at the certificate's -- failing by
         name with the verdict named; the stage-1 N = 41 state the same
         after foreign-precision tasks); an exhaustion at the pool's grow
         named once with the live pool still serving (the honest v1 and
         JC+R certificates verifying in the same process); the labeled
         R3 adequacy pass's two budget ceilings refused by name before
         any recompute=False or dataset-None return; the R3 point's
         JC-SR4-over-counts refusal before the recompute=False return;
         the sup reference's N_used and K_observed bound to the dataset
         in every mode; the engine-identity row's module shas hashed on
         disk at every verification (four staged R3 modules edited in
         place after a first verification refused by name in the same
         process); the model-grade compound's top-level model / topology
         / taxa labels bound to the model leg; the declared Dirichlet
         alpha through the guarded parser and the lane's one ceiling
         before any rising product (a 4000-digit alpha refused by name
         with zero rising calls in every mode, the front door refusing
         ALPHA_MAX + 1, an honest grade at ALPHA_MAX verifying); the two
         value tamper controls asserting the ROW their title names (the
         R3 point moved with its estimator record failing only the
         reproduction row, the R2 enclosure shifted whole failing only
         the exact containment row); the battery's own row model (a
         skipped leg is status 'skipped' with ok null); a model-grade
         compound on an R2 and on an R2-one-sided model leg verifying
         under recompute=True and strict with 0 skipped, the gap's
         model-side logZ shifted with every mirror rebuilt failing by
         name on exactly the three gap rows in every mode; the R3 user
         plug-in's negative reference failing by name carrying the
         exception class when the JC lane raises inside the re-run, a
         recorded mode outside the estimator's served modes refused by
         name before any run; engine.zoo bound byte for byte to the zoo
         lane's identity block on the zoo and free-κ R3 lanes (an empty,
         a forged and a one-model-short block each failing by name); the
         'ml' π mode's provenance label bound to the fit record on the
         free-κ R3 and R2 lanes (a pinned π off the /1000 simplex with
         the labels rebuilt, and a fit record rounding to another point,
         each failing by name)
    V10  Model zoo (HKY85, GTR+Gamma4-Yang): the Yang mean-category
         discretization vs an independent mpmath high-precision evaluation,
         HKY→JC and GTR→JC reduction gates, prior-transform pins, register
         declarations (the public R2 delegators executed: the python-flint
         refusal with the import blocked, the `zoo_r2` result shape with
         it -- under a start method other than fork the v3 refusal
         asserted and the live-shape leg a skipped row naming the fork
         class), live R3 end-to-end
    V11  compare_models: exact between-model Bayes-factor fractions, the
         y-collapse reduction gate (K2P gate projection vs JC69, BF = 1
         exactly), scope certificate on register mixing,
         compound-certificate tamper battery; the prior volumes
         recomputed from the legs' pinned prior strings through the
         shared table and the Bayes-factor identities rebuilt on them (a
         volume relabelled with the BF and its log rewritten
         consistently failing by name in every mode), the compound's
         labels bound to the legs (cert.model, cert.prior,
         comparison.A/B.model / .register and comparison.order swapped
         or relabelled, the numbers untouched, failing by name in every
         mode; the honest R1/R1, gate-projection and mixed compounds
         performing both rows); a STRUCTURED prior (the zoo v3 and
         free-κ R2 legs) resolved to its volume by type with the honest
         HKY85-vs-JC69 R2/R2 and free-κ R2 compounds as positive
         controls -- the zoo compound's v1 form
         (`px.compare_models(..., box_path="v1")`: the box path routed to
         the stage-2 leg alone, the stage-1 leg untouched; start-method
         neutral) performed on every python-flint install, its v3 form
         and the free-κ compound under the fork start method and skipped
         rows by name naming the class and the start method otherwise (a
         v3 positive control once crashed the gate on a spawn host); the
         headline log BF bound to the legs on every
         compound (R1/R1, mixed, R3/R3, R2/R2, one-sided R2: +5 nats
         failing by name in every mode) as the proper-prior log Bayes
         factor on the recomputed volumes; the R1/R1 comparison's withheld
         law (both exact fractions withheld behind a forged log BF
         failing by name under strict=False, never a skip naming another
         cause; the mixed compound's skip naming its registers); the
         R2/R2 interval-withheld law and the graded-leg precision floor
         planted in the coverage registry (gate V37)
    V12  Shipped fixtures: cross-format identity of the trnaq counts file
         vs the fasta, provenance-sidecar coherence of the Phe fixture,
         canonical dataset-hash invariance
    V13  grade_model (J3): saturated closed form vs direct symbolic simplex
         integration; sup ≥ model checked as an exact Fraction THEOREM; the
         weaker-of-two register law; folded-only scope certificate
    V14  check_adequacy (J5): sum-to-one as a Fraction identity; the full
         small-N table reproduced by an independent direct integrator;
         prior-predictive reduction + exchangeability; labeled R3 fallback
         with named scope certificates
    V15  Reference-data integrity: a staged bundle with ONE corrupted byte
         must FAIL validation, and PASS again once the byte is restored;
         a tandem bank-and-sha edit of `pins/parity` and a tandem
         table-and-sha edit of `pins/certified_table` staged under
         `--pin-root` must FAIL V26 by name (both records are opened
         through the pin layer, `parity.verify_provenance`
         pin_key='parity_provenance' / 'certified_table_provenance',
         never at a raw path; every file a record lists is resolved
         through the record's own layer order, so the staged edit is the
         copy read)
    V16  K2P R3 estimator: the 36-class folded kernel vs the exact engine's
         certified pattern polynomials at 10 pinned rational points (1e-9),
         the K2P(y=x)→JC reduction (1e-10), same-seed numba == numpy
         bit-identity (without numba a SKIPPED row under that title,
         counted on the OVERALL line), planted-mutation battery; the front-door
         register='R3' route (engine r3-k2p, K2P calibration reference in
         the certificate) with verifier point-reproduction and a
         calibration-swap plant that fails by name
    V17  GM R3 collapsed-SMC: calibration-record discipline (schema
         self-consistency when a record resolves; refusal by name when none
         does), GM→JC / GM→K2P reduction pins (1e-8), the old-IS-chain
         landmine, the 16^K exact-R1 obstruction scope-certified; on GM
         certificates built through the lane's own front doors with a
         deterministic stub sampler and a staged synthetic record (named
         skips without numba): the estimator-record row a named skip on
         the GM identity, a planted estimator record refused by name,
         the lane's record (engine.gm_csmc) bound to the certificate by
         the lane's rules (the point moved alone, the SD relabelled
         alone, another seed's replicate seeds, another particle count
         each failing by name), NO re-run diagnostics row (the GM point
         route refused by name in this release: a consistently rewritten
         point / SD leaves the record row passing and the point row the
         named REFUSAL), and a PAIL marginal over GM legs naming its
         resolution SD unverified with or without a record (the named
         skip present by name; strict refusing)
    V18  PAIL: JC/K2P legs exact-identical to independently computed
         per-topology evidences; mixed-register rows refused by name without
         allow_mixed_registers and claim-downgraded with it; the aggregate
         arithmetic re-derived
    V19  hill H1 window scan: synthetic windows — a corrupt window refused
         by name, exact sup-ceiling fractions cross-checked, same-seed R3
         bit-identity, the L5 register wording verbatim
    V20  hill H2 ceiling/audit: the two-integer lemma re-verified by
         exhaustive exact enumeration (28,628 partitions across 465 (N,K)
         pairs, N ≤ 30, exp-free integer comparison); a staged consistent
         report graded CONSISTENT and a doctored copy firing both
         impossibility flags under claim discipline; a >4300-digit
         certificate serialized standalone in a fresh subprocess run under
         the bytecode law (`-B`, a scratch pycache prefix: no `__pycache__`
         entry written into the audited tree; a header-matched `ceiling.pyc`
         carrying a wrong function under the source's own mtime / size
         stamp, planted at the tree's cache path, is NOT honoured -- the
         source is compiled and the honest value returned -- while the
         standard import, the control, executes it)
    V21  hill H3 certified weights: emit → parse-back round trip
         byte-consistent, both sidecar certificates verifying against the
         scan output THE CALLER supplies (`verify_cert --scan PATH`, or
         `--manifest PATH` naming it) with the conditionality sentence
         verbatim, refused rows skipped by name; with NO caller witness the
         verdict is `FORMAT-VERIFIED (no value witness supplied)` with exit
         code 3, never `VERIFIED` (the sidecar's own recorded source path is
         never the witness); the WEIGHT FILE is the CALLER's -- the
         sibling of the sidecar path passed, or `--weights PATH` -- and the
         sidecar's recorded `output.path` is NEVER opened (a label, held to
         the weight file's basename: a sidecar copied alone beside a
         doctored file it names is `CANNOT VERIFY`, exit 2, never a verdict
         read off that file; gate V21 plants it); the manifest read in the layout `hill.scan`
         writes (`outputs.scan_out_jsonl` + `outputs.scan_out_sha256`,
         `source.taxa`; a manifest recording no scan sha refused by name, an
         honest manifest over a doctored scan file failing on the manifest-
         sha row); the LEAF NAMES the file is re-rendered under are the
         CALLER's (`--taxa A,B,C,D`, else the manifest's `source.taxa`, else
         per-row taxa the scan rows carry) and the sidecar's `taxa_default`
         must EQUAL them -- a sidecar whose `taxa_default` is permuted with
         its weight file re-rendered from the genuine rows under the
         permutation and its output sha / line count updated (consistent on
         its face; the 12|34 posterior lands on another split) fails by name
         against `--scan --taxa` and against `--manifest`; with `--scan` AND
         `--manifest` together the manifest the caller holds is a trust
         anchor, not a taxa source only: its recorded scan sha must exist
         and equal the `--scan` file's (a doctored scan handed as `--scan`
         beside the pinned manifest, or a sha-less manifest, fails by name)
         and `--taxa` must equal its `source.taxa`; with a witness but no
         caller-held taxa the value binding is NOT performed and the verdict
         says so (`FORMAT-VERIFIED (no caller-held taxa: value binding NOT
         performed, ...)`, exit 4), never `VERIFIED`; the 7-case tamper
         battery (including an edit to
         the weight file itself, the weight file edited TOGETHER with its
         recorded output.sha256 -- the verifier binds the file to the
         RENDERING of the caller's scan rows, `weight file == render(the
         caller's scan rows)` byte for byte through the emitter's own
         row_to_wqfm_lines / row_to_wastral_line, so a wrong weight with a
         rewritten sha fails by name -- and that forgery PLUS a doctored
         copy of the scan output the sidecar points itself at, its recorded
         scan sha rewritten to match: caught by name on the render row and
         on `the sidecar's recorded scan_out_sha256 equals the CALLER's
         witness`, and under `--no-sources` or without a witness never
         `VERIFIED`)
    V22  hill H4 bench: run_case refuses by name off-device, never a silent
         CPU fallback; on a CUDA box the device is recorded instead
    V23  Quintet rung: vendored-source provenance re-hashed, the
         exact-register selftest fixture reproduced bit-identically, the
         fuzz-locus fixture re-adjudicated bit-identically through the
         certified-ML layer against the matching engine-path bank,
         register-honesty fences checked verbatim (exact rung is
         window-scale only; the certified-ML layer is its own
         IEEE-754-with-outward-pads register, not R1); the package-level
         name-map surface (quintet.adjudicate) bit-equivalent to the
         direct vendored path, with seat-set / missing-record refusals
         by name
    V24  JC+R exact micro engine: fixtures vs live independent symbolic
         integration; split-independence; r=1 == JC69 exact oracle
         (different engines, identical num/den); tamper battery; envelope
         refusals by name
    V25  Documentation drift guard: the verified / refused lists in the
         "Certificate schema" section above, parsed from their marker
         spans, against `px.verify_certificate`'s dispatch read from the
         source by AST, equal in both directions; planted controls (a
         kind the code does not verify added to the verified list, a
         refused kind dropped, a kind or register branch the lists do not
         name added to a copy of the code, the refusal tuple hoisted
         behind a name in a copy of the code) must fail by name, never
         pass on an empty set
    V26  Paper-parity sweep: the front door (`px.evidence` / `px.compare`)
         against every archived exact value in the inventory
         `pins/parity/PAPER_PARITY_INVENTORY.json` (66 rows over 57
         distinct values; every bank and dataset vendored and
         sha-verified against `pins/parity/PROVENANCE.json` before use,
         which names each file's record-relative source and, for the
         records whose absolute source-path fields were replaced when
         vendored, the original record's sha256; that record and the
         certified table's `pins/certified_table/PROVENANCE.json` are
         themselves pinned -- pins `parity_provenance` and
         `certified_table_provenance` -- and opened through the pin layer
         only, with a tandem file-and-sha plant per record failing by
         name at the pin layer). Rows the router serves
         at R1 must reproduce the archived exact rational byte-for-byte
         (route law and float views checked); rows outside the exact
         envelope must be refused by name under forced R1 while
         `register='auto'` delivers a labeled R3; the forced tie is an
         R0 theorem and the computed pair an exact BF. The three classes
         (runnable / byte-verified / scope-certified) and the
         distinct-value count are tallied from the inventory object; rows
         the shipped engines do not reproduce are listed by row and
         class. By default the gate runs its default legs (pin
         checks, tally, every refusal row, the R0 tie) and names the
         exact R1 rows as a declared tier exclusion; `--parity` runs the
         inventory's fast-tier R1 rows; `--parity --full` runs every row
    V27  Gate-list drift guard: `GATES.md` (number, tier, one-line title;
         regenerated with `--write-gates-md`) parsed against the `GATES`
         tuples of `phyloexact/validate.py` read from the source by AST,
         equal in both directions and in order; planted controls (a gate
         added to `GATES.md` only, a tuple added to a copy of the code
         only, renumbering / retitling / re-tiering in a copy of
         `GATES.md`, the table removed, the `GATES` name moved) must fail
         by name or refuse, never pass on an empty parse
    V28  Evidence summed over topologies (`px.evidence(topology="all")`):
         the exact R1 sum Z_total = sum_T prior_T Z_T, the posterior
         identities P(T) = prior_T Z_T / Z_total and sum_T P(T) = 1 as
         Fraction identities, the MAP winner, equality with PAIL's
         uniform-prior marginal; integer and decimal (float-typed)
         priors normalized as exact Fractions (numpy floats read as the
         decimal typed; NaN / inf refused naming `topology_prior`);
         explicit equal weights labelled `uniform` and verifying;
         `topology_prior` on a single-topology call refused; a zoo model
         at R2 refused by name before any leg runs (each leg would be
         pinned at its own ML point: three models) while ONE caller-pinned
         point (`pinned_point=`) delivers the sum, every leg containing or
         bounding its exact JC69 value at the JC limit, and verifies (under
         the fork start method with python-flint; a skipped row naming
         both classes and the start method otherwise); the
         R3 route with the propagated
         error bound recomputed from the legs; mixed registers (planted)
         claim the weakest leg; the R2 interval sum with the sharp
         posterior bounds, a planted one-sided leg making the claim
         `R2-one-sided` (without python-flint every flint-fixture row --
         the R1+R2 mix, the R2 sum and its tamper battery, the one-sided
         legs and theirs, `V28_FLINT_ROWS` -- is a SKIPPED row under its
         own title, counted on the OVERALL line); refusals by
         name (three taxa; five taxa -> the quintet rung; six taxa ->
         not enumerable, both routes named; a non-positive sum, live on
         K2P-rect and planted);
         `px.verify_certificate` on the compound kind recomputing every
         register from the embedded legs, a JSON round trip, and a
         tamper battery over the summary, the legs and the cross-leg
         identity fields; one locus of the vendored eighteen-locus PAIL
         demonstration (`pins/pail_demo`) reproduces the archived exact
         legs and their sum. Parity tier: all eighteen loci and the
         tRNA-Gln quartet
    V29  Pinned-point zoo R2 enclosures (HKY85 / GTR+Gamma4-Yang,
         `lanes.zoo_r2`): the ML fit and its exact rationalization,
         the router, the v3 preflight (start-method guard) firing
         before the ML fit under a simulated `spawn` (on a spawn host the
         simulation is the live method and the leg runs), under a start
         method other than fork the lane's refusal asserted (naming the
         start method and carrying the class `fork`) with every v3 leg
         (`V29_FORK_LEGS`) a skipped row by name and the v1 box-path legs
         performed, a short live
         enclosure on the v3 engine that prints nothing to stdout, with
         the label-by-measurement rule and `px.verify_certificate` on
         it, and a short live enclosure on the v1 box path through
         `px.evidence(box_path="v1")` with its value REPRODUCED under
         recompute=True to its own round count, both endpoints compared
         EXACTLY on the one-sided certificate with the register bound to
         the re-run's own lower endpoint (Z_hi scaled by 1e-30 and a
         [1e-60, 2e-60] rewrite failing by name naming the certified
         upper bound; Z_lo lifted by 0.99 of the old tolerance or set to
         1e-12 and relabelled two-sided failing by name on the register
         row and the value; Z_hi lowered by 0.99 of the old tolerance
         failing by name), the HKY pinned point bound (s derived from
         kappa; pinned_by never defaulted), the kappa=8 value
         transplanted onto the kappa=1/8 point failing, and a JC-point
         v1 certificate's exact reference performed inside
         RECOMPUTE_N_MAX and a named skip beyond it, the JC point read
         from the parsed pinned point (s present, omitted or null all
         performing the reference; the forged enclosure with s omitted
         failing by name); a discrete-Gamma pinned point names its shape
         (a caller-pinned GTR+G4-Yang v1 certificate with
         pinned_point.alpha := null refused by name on the guarded
         parser in every mode, the lane and the front door refusing the
         alpha-less point; the honest alpha = 1 certificate
         reproducing); the zoo point's rate-category count one of the
         lane's families (pinned_point.ncat := 8 and := 64 refused by
         name in every mode with the lane never entered -- never a
         re-run paid at a certificate integer); the enclosure's text
         views (logZ_enclosure,
         endpoint_encoding) recomputed byte for byte from the exact
         endpoints by the lanes' own pinned formatter and bound (a
         forged log string, a forged encoding note, a deleted string
         and a trailing space each failing by name in every mode).
         Parity tier: the JC-limit
         containment of the exact JC69 R1 value and both zoo enclosures
         at the receipts' budget (the process count capped by the
         capability probe's cgroup-aware core count); the v3
         partition-identity row reading the gate flags and saying so with
         the gate's leaf count bound to node_count.leaves (a typed gate
         without the lane's leaf count, a gate leaf count of 1 and a
         node_count one past the gate's each failing by name), the
         identity itself a named skip (strict refusing) on the honest
         certificate; the 'rationalized from the ML fit' label bound to
         the fit record (a fit record rounding to another /1000 point
         failing by name)
    V30  R2 adequacy (`px.check_adequacy` with register='R2', JC69
         quartets): certified exact-rational interval bounds on the J5
         statistics, propagated from sixteen stage-1 enclosures; on
         three fixtures (two count fixtures on two topologies, a
         12-site trnaq prefix) every exact R1 value of the same check
         -- each leg evidence, each predictive, each residual, the
         exp(N D) backing, D as an arb ball -- lies inside its certified
         bound, the sum-identity sharpening inside the ratio bounds, the
         sum bounds containing 1; `px.verify_certificate` passes with
         the dataset (the sixteen enclosures re-run and compared exactly
         -- tolerance 0, the honest Z_data leg equal to the lane at
         another process count bit for bit, the leg's register bound to
         the re-run's own lower endpoint -- and the exact R1 containment
         performed, not skipped), without it, and after a JSON round
         trip; an in-gate consistent narrowing (Z_rad / 2) and one
         inside the old tolerance rad_rerun / 2^8, each rebuilt through
         the route, failing by name with the verdict 'narrower'; a
         tamper battery (table bounds, backing
         endpoints, a leg enclosure, a leg's label, engine sha, node
         count and precision, the certified sentence, multiplicity,
         counts, dataset and leg hashes, float views moved inward; then
         the exact-label law -- the route's one label 'JC69' -- the
         compound-level bindings (register law, module version, the
         route note, the dataset block, the enclosure summary, the class
         system, the discrepancy and sum-identity statements) and a
         drop / null / wrong-type fuzz, each with and without the
         dataset) fails by name without raising; refusals by name (other
         models and SR4 input, the stage-1 wall for the N+1 legs,
         register relabels at the verifier, budget / seed / workers on
         the R2 route), cache_dir honored with per-leg checkpoints, and
         register='auto' never spending R2. Parity tier: the trnaq
         40-site prefix against the exact R1 check (containment, widths,
         walls)
    V31  `px.verify_certificate` on the J5 and PAIL compound kinds
         (adequacy-check on both routes, prior-predictive,
         pail-marginal, pail-row): honest certificates on small
         fixtures verify with every claim recomputed from the embedded
         digests or legs -- Fraction identities on the exact routes
         with the summarized evidences recomputed through fresh engine
         calls, the labeled R3 adequacy route's importance-sampling
         pass re-run from its budget and seed, PAIL errors from the
         SHIPPED calibration tables -- and again after a JSON round
         trip; a tamper battery per kind (edited headlines, edited or
         dropped legs / digests / rows, relabelled model / prior /
         taxa / register / label -- the exact-label law checked without
         the dataset and with recompute=False -- a compound nested as a
         leg, a seed-SD block planted on non-GM legs, the labeled
         route's engine identity and estimator strings, wrong-typed
         blocks) must fail by name without raising; the prior-volume
         table is one table shared by the producers and the verifier
         (K2P D-mech (2/3)^5, K3ST D-phys (1/4)^5, every other pinned
         prior 1) with honest K3ST and K2P-gate marginals, colliding-
         family rows (K2P vs K2P-rect, K3ST vs K3ST-rect, JC69 vs
         JC-SR4) and a one-sided R2 marginal and row (an infinite
         propagated error that matches itself) verifying with and
         without the dataset and after a JSON round trip, with the
         propagated inf replaced by 0.0, -1.0, 1e308, True or 'inf' on
         the marginal, a model, a Delta and consistently everywhere
         refused by name with the dataset, without it, with
         recompute=False and after a JSON round trip; refusals by name (a
         standalone misspec-gap, an unknown kind, a prior predictive
         for a non-exact family, a dataset passed to a zero-site
         certificate, the K2P gate projection and recoded labels at
         both J5 front doors, JC-SR4 in a row on a counts dataset); the
         K2P prior predictive sums to 1 through the D-mech prior's total
         mass (2/3)^5; the labeled
         route under the float law's derived bound (the ESS nudged 3e-10
         relative, an MC standard error moved by 1e-10 and a predictive
         nudged 3e-10 with the recorded build deleted, each refused by
         name) and the R3 point and the
         adequacy pass bit-identical at 1 and 4 BLAS / OMP threads in two
         fresh interpreters
    V32  JC+R R2 enclosure lane (`lanes.jcr_r2`, `RIGOR_JCR_R2.md`):
         inside the exact JC+R micro envelope the enclosure contains the
         exact JC+R rational (r = 1..4, exact Fraction comparison, widths
         printed); r = 1 reproduces the JC69 stage-1 enclosure endpoint
         for endpoint (the same integral); the label law;
         `px.verify_certificate` with the exact containment performed; a
         tamper battery (relabel, endpoint, shifted enclosure, an
         overflowing endpoint, engine sha, rigor-doc sha, rate-class
         count) that must fail by name without raising; the value
         recompute comparing the WHOLE enclosure EXACTLY (tolerance 0:
         the lane at procs 2 and 8 assembles the certificate's exact
         mid / rad bit for bit; the register bound to the re-run's own
         lower endpoint): a narrower (Z_rad / 1000), a wider, a shifted
         enclosure, one narrowed inside the old tolerance rad_rerun /
         2^8 and one with its upper endpoint a unit of its own
         denominator up, each with consistent endpoints, failing by name
         with the verdict named, inside the micro envelope and beyond it
         at N = 12; a consistent
         (N, R) relabel outside the lane's own feasibility envelope
         refused by name with and without the dataset in every recompute
         mode; the precision ceilings (a prec_bits above
         `JCR_R2_RECOMPUTE_PREC_MAX` refused by name on the value recompute
         in every mode; 10^9 and 10^14 failing the floor check by name,
         2^prec_bits never built); the digest without the dataset a named
         skip not counted as performed; the forced exact-micro path at
         N = 4, r = 4 (the containment performed) and its named lattice
         ceiling (lowered in-gate: a named skip naming the ceiling), both
         ceilings bound to the shipped record
         `pins/jcr_micro_force/JCR_MICRO_FORCE_CEILING.json` through the
         pin layer (its cells exactly the admitted corner cells; the
         record's TEXT scanned with the verifier's ONE text rule
         (`phyloexact.textscan`, on the raw bytes and on every decoded
         string, a fragment found anywhere in a string -- no rooted path
         fragment, string or token, no run-tree citation behind any
         prefix, no dot- or home-relative path, no producing-host root, no producing-host
         host name) with a planted host path and a planted run-tree
         citation each found by name and the hostile variants planted
         into the record's own text -- a './'-prefixed citation, a JSON
         '\/'-escaped host path inside prose, '$HOME/' and '~user/'
         forms, a '../' chain to a host path -- each found by class; its
         producer block bound to the ship script the verifier
         names for it, by name and sha, with a recorded clean head), and the
         R1 JC+R path under the same ceiling (an N = 5 certificate
         relabelled r = 40 refused by name under recompute=True with the
         micro engine never entered -- a call sentinel on the engine,
         never a wall-clock bound; the R1 a-priori denominator bound
         built only inside `router.jcr_feasible` or a receipted corner
         cell: the N = 5 certificate relabelled r = 40 and r = 100000
         has the bound step refused by name in every mode with
         `lanes.jcr.bound_check` never entered and the engine's lcm /
         factorial patched to raise); the split
         binding bound to the ENGINE identity: a 0.1.0-labelled JC+R
         certificate and the downgrade tamper (split relabelled, digest
         dropped, version rewritten 0.1.0) refused on the engine-bound
         version gap in every mode, a consistent split relabel (digest
         recomputed) failing by the enclosure value recompute inside the
         recompute envelope, the digest's exact guarantee stated on
         swap-symmetric data (equal class lists, a true relabel
         verifies); a leg beyond the exact envelope (tRNA-Gln prefix
         N = 12, r = 2) that delivers with its width printed and verifies
         with the exact cross-check skipped by name and the value
         recompute performed, without the dataset and after a JSON round
         trip, its consistent r-relabel failing by name on the identity's
         structural witnesses and its consistent split relabel by the
         value; a leg beyond the recompute envelope (N = 16, r = 2) whose
         value recompute is a named skip stating the limit, where the
         consistent split relabel is not detectable from the certificate
         alone (the same named skip) and `recompute=True` closes the gap;
         refusals by name (grid cutoff, non-quartet, python-flint) and
         the shared router/lane envelope; the determinism witness the
         same after a stage-1 JC task and a v1 box task at another
         precision ran on the same pool; the rate-class count through
         the guarded integer parser before any cost (the R1 and R2 JC+R
         certificates with a 10^6-digit stats.R refused by name naming
         CERT_RATIONAL_DIGITS_MAX in every mode, the corner predicate,
         the bound builder and the lane's grid witnesses never entered,
         no report row carrying the integer).
         Parity tier: r = 2 at N = 60 and on the full tRNA-Gln quartet
         (N = 68), r = 3 at N = 16 (widths and walls printed)
    V33  R0 for general taxon counts (`lanes.r0_general`): planted
         symmetric datasets at n = 6, 7, 8 (two identical rows,
         palindromic columns, an S_3 and a D4-paired construction) with
         the stabilizer equal to the planted group in order, generators
         and elements, and equal to a brute force over S_n at n ≤ 7;
         the topology orbits at n = 6 against a brute-force enumeration
         over every group element and all 105 topologies; the
         orbit-stabilizer identity; forced ties consistent with exact R1
         evidence on quartets (JC69 and, for the `folded_k2p` register,
         K2P); `px.compare` with `register='R0'` forced on a tied pair
         (the witness in the certificate) and on an untied pair (refused
         by name); the witness search against orbit membership;
         `px.compare` ties by witness on Newick topologies at n = 8 and
         never for GM; refusals by name (three taxa, the full topology
         set beyond n = 7, the requested-orbit cap, malformed topologies,
         the node budget from every front door with the unlock live);
         the pinned S_5 engine's agreement on the Phe quintet;
         `px.verify_certificate` with and without the dataset after a
         JSON round trip on every certificate (n = 4 and a group beyond
         the element-listing ceiling included) and a tamper battery (a
         generator that does not fix the data behind a structurally
         consistent lie, an orbit that is not an orbit, a pair across
         orbits, an order edit, a requested-orbit edit, a listing edit, a
         topology-stabilizer-order lie beyond the listing ceiling, a
         refused orbit's lower-bound lie, the label relabels, the
         cross-check / subgroup-chain / chain / order-identity /
         invariant-class edits, witness edits, the GM fence) firing by
         name; the R0 cost ceiling before any recomputation (n_taxa 160
         and one past `router.R0_N_TAXA_MAX` with S_n generators, and a
         generator list above n(n-1)/2, each refused by name with the
         chain routine never called -- a call sentinel, no clock; the
         honest n = 8 certificate calling it once per register; the
         front door refusing a larger taxon set by name)
    V34  Free-κ R2 enclosure (HKY85, κ integrated under its declared
         prior, π pinned; `lanes.free_r2`): the closed-form transition
         layer against the pinned engine's arb matrix exponential and
         scipy; exponent intervals; the box balls CONTAIN the point balls
         for P/D1/D2 in both charts; the transition-entry containment leg
         on u-boxes straddling the entry's interior extremum (where the
         two-term sign test decides the branch) against the closed form
         at exact points, with two planted defects failing it (a cache
         that conflates DISTINCT exponents, keyed by the endpoint alone
         -- the class of the id()-keyed cache the lane once carried --
         its collision asserted on the fixture, deterministic on every
         host; the tight branch without a certified sign), the
         id()-keyed cache itself an un-gated diagnostic whose count is
         printed, never a verdict; exact
         rational containment of Z(κ) against the closed-form oracle at a
         non-uniform π (the POINT box κ = 2 and the κ-box [3/2, 3]) and
         against the JC69 value at the JC limit (the point box κ = 1 and
         the box [99/100, 101/100]) -- EVERY containment leg runs the
         lane at a verifier-controlled LEAVES budget with no clock, and the
         partition reached on the box under test is PINNED (its sha256
         recomputed by the gate from the returned leaves == the verifier's
         pin == the lane's reported digest; the leaf count and the u-rounds
         likewise: the same partition on every host, asserted, never
         printed only; the row's κ_lo / κ_hi the box the gate passed)
         under ONE verdict of six named predicates computed
         by the gate from the returned leaves, the oracle and the gate's
         OWN re-evaluation of every listed leaf through the pinned per-box
         form (`lanes.free_r2.LeafEvaluator`, the lane's own worker path
         -- a consistency test against the lane's own form; independence
         rests on the oracle containment and the shrunk-radius margin
         row below):
         boxes (the returned κ-box rows ARE the boxes the gate passed to
         the lane -- every row's exact κ_lo / κ_hi, the tails included,
         never the box the lane reports -- and the re-evaluation runs
         under the GATE's box; the parity tier's adaptive rows tile
         [0, ∞), stated), two_sided (0 < Z_lo ≤ Z(κ) ≤ Z_hi against the oracle on the
         reported endpoints; the [3/2, 3] box at κ = 3/2, 2, 5/2, 3; a
         lower endpoint of 0 fails by name), identity (every returned
         κ-box list TILES the u-cube: exact volume sum AND pairwise-disjoint
         interiors, re-run on the returned rational boxes; a bisected list
         passes it), assembly (every box's reported endpoints re-assemble
         EXACTLY from the contributions its leaves list, every leaf listing
         one), budget (the leaves the box under test lists ≥ the gate's box
         minimum, counted in that box ALONE -- padding another box fills
         nothing) and reproduces (every listed contribution == the per-box
         form re-run by the gate on that leaf under the gate's box,
         compared exactly -- a typed contribution, or one evaluated under a
         relabelled box, fails) -- a lower endpoint of 0, a list that does
         not tile, a leaf without its contribution, a box short of its
         minimum, a relabelled box or a typed contribution FAILS on every
         host, no skip keyed on anything the lane reports; the [3/2, 3]
         box's shrunk-radius MARGIN row: the oracle containment holds with
         every listed radius shrunk by the verifier (rad·(1 − 2^-10),
         re-assembled from the listed contributions) -- the one check of
         the lane's radii that does not run the lane's own form; a lane
         under-reporting its radii by less than that shrink while still
         containing the oracle is not detectable by any oracle (the limit
         stated), and a lane re-pinned to do so is a different package
         (the pin table is the package identity), outside the certificate
         threat model; eleven planted defects on the [3/2, 3]
         box run as fixtures, each failing exactly the predicates it
         claims (the pinned partition relabelled to the point box κ = 2
         with every contribution the form's value under that box and the
         endpoints re-assembled, its endpoints containing the oracle:
         boxes and reproduces, and the pinned row on the box; every
         radius scaled by the dyadic factor that keeps the oracle inside
         the reported endpoints but not the shrunk ones: the margin row,
         and reproduces; a leaf's ball widened to the trivial ball with the
         endpoints re-assembled: two_sided and reproduces; an early stop,
         asserted still open at its stop, reporting closed endpoints:
         assembly and budget; that early stop bisected without evaluation
         up to the budget: assembly; a copy-padded list, an overlap+gap
         shift carrying the shifted box's re-evaluated contribution, and a
         duplicated box -- the two volume-preserving plants passing the
         volume-sum identity alone: identity; a bisected leaf with halved
         child balls and one with a typed zero ball: reproduces; a
         cross-box fill of the early stop's tail up to the total budget:
         two_sided, assembly and budget), proven isolated by holding every
         plant's failing set to its claimed set; the report carries the
         exact endpoints as rational strings and each claimed box's
         partition sha256 (recomputed and reported), the float log view
         beside them as a view; the forked-
         child accounting holds the child to every [3/2, 3] row by title
         with the count from the rows table, the same accounting run as
         a row on the fork path with its plant (the isolation row
         deleted) failing; the front door with the label law,
         the κ tiling, recomputed masses and total, `verify_certificate`
         and a tamper battery (identity swaps by name); the R3 plug-in of
         the same model; refusals by name (κ + π free and GTR+Γ4 free
         with the cost wall by count, GM with its 2^63-box count; R1;
         `auto`; the 'ml' π mode on data lacking a base; `n_kappa` on
         other routes, malformed or above the named ceiling
         `lanes.free_r2.N_KAPPA_MAX`), with the refusal ORDER asserted under
         the live capability and with python-flint masked: the argument
         preflights (`n_kappa`; the 'ml' π mode's bases; at the lane entry
         π and the κ partition) refuse by name FIRST, a well-formed R2
         request then refuses naming python-flint; the lane's own pins are
         preflighted before the flint import, so the pin-preflight leg runs
         on every install. Under a start method other than 'fork' the
         live legs (c)-(e) run in a forked child when the platform offers a
         fork context, else they are a named skip listing what did not
         run. Parity tier: the 12-site fixture at the parity LEAVES
         budget (no clock) at π = 1/4 and at the ML π -- the identity,
         assembly, budget (the tier's total over every box) and reproduces
         predicates over every returned κ-box list, the register by the
         measured lower endpoint and the widths printed; on the live
         certificate the κ-box Z bounds a named skip (strict refusing),
         the JC-point reference performed under 'auto' and
         recompute=True and the 16^N oracle performed under
         recompute=True (the 3-site fixture), every box's Z bounds
         scaled by 1e-3 with the totals and the enclosure rebuilt failing
         by name on the JC-point row under 'auto' and on both reference
         rows under recompute=True, one box's Z_hi lowered below the
         oracle's value at its probe κ failing by name on the oracle
         row, a box gate's leaf count contradicting its box and the
         boxes' counts contradicting node_count.leaves each failing by
         name on the legs row
    V35  The frontier: the K3ST exact micro engine (Lemma 1 by sympy
         expm; the single-site closed forms on both domains through the
         front door; the β = γ positive control byte-identical to the
         shipped K2P engine on both K2P domains and the all-equal
         collapse to JC69; the count-basis route == the Fourier route;
         sympy brute-force integration of the model definition on an
         N=2 fixture; the phys moments by sympy over the rate-time
         orthant and by numerical integration of the region; the N=5
         corner at R1 with its wall recorded, not gated; the verifier's
         recompute and a tamper battery with the `engine.mode` string
         bound; beyond the router's fence (lowered in-gate) the recompute
         fails by name in every mode and `recompute=True` never forces the
         micro engine (a call sentinel on the engine records zero calls;
         the fence is the one the front door shares); refusals by name —
         the envelope, folded counts, R2, R3,
         an unsupported domain, and `check_adequacy` /
         `prior_predictive` naming the unwired 64-class sufficient
         statistic) and the three worked R3 plug-ins (covarion on JC,
         CAT-2 profile mixture, MSC quartet by quadrature): pointwise
         reduction identities against independent evaluators, the
         branch-only plug-ins against the exact JC69 R1 value within the
         calibrated tolerance, the MSC pilot end to end; the walls
         recorded in the report, the pilot receipts shipped under
         `pins/frontier_measure` and checked by V36
    V36  Every shipped route's honest certificate verifies (the verifier's
         regression guard), with every engine identity resolved from the
         pin table asserted per certificate: each R1 lane (JC gate, the
         K2P-gate projection, K2P mech / rect pair, JC-SR4 on ACGT-letter
         and on amino-acid rows with N_used bound to the recoded rows,
         JC+R, the spectral farm's certificate produced through the kit's
         CPU reference engine -- the GPU entry a named skip naming CUDA,
         the beyond-ceiling recompute a named skip), each R3 lane (JC,
         K2P, HKY85, GTR+G, GTR+G4-Yang, JC-SR4, the front-door `prior=`
         on JC and K2P, a user plug-in; GM a named skip asserting the
         refusal names numba or its calibration record), R0, the
         compounds (comparison, grade, topology sums under default /
         explicit-equal / non-uniform priors, an R3 `prior=` sum, a
         planted mixed sum) and, with python-flint, every R2 lane
         (stage-1 JC and JC-SR4 on both row kinds, a low-precision
         one-sided stage-1 label, the JC and JC-SR4 topology sums, a
         JC69-vs-JC+R2 comparison on one row set, HKY85 on the v3 path, a caller-pinned
         JC-limit point with the exact containment, a caller-pinned
         degenerate-spectrum point falling back by name to the v1 path,
         GTR+G on the v1 path, the v1 box path, a base-shaped v1
         certificate; GTR+G and the zoo legs on v3 under `--parity`;
         under a start method other than fork the v3 and free-κ R2
         routes (`V36_FORK_ROUTE_LEGS`) skipped rows by name naming the
         fork class and the start method, the v1 box-path routes and
         the free-κ R3 plug-ins performed) --
         with the dataset and after a JSON round trip; K3ST on both
         domains at R1 (with and without the dataset) and its compounds
         (comparison, pail-marginal with the (1/4)^5 phys volume,
         pail-row); the J5 and PAIL compounds over every shipped label;
         the shipped measurement receipts (`pins/r2_measure`) read
         through the pin layer with a planted one-byte edit refused by
         name, their producer blocks (a committed CLEAN package head, the
         engine pins, no host name), the fixture sha, the exact JC69
         block against the live R1 value, every leg's summary fields
         bound to its embedded certificate, and every embedded
         certificate -- the JC-limit leg included -- verified on every
         install, with or without python-flint; the shipped JC+R
         enclosure receipt (`pins/jcr_r2_measure`) likewise (producer
         block with the shipped lane, rigor-doc, micro-engine and fixture
         shas, no host, no load; every leg bound to its certificate with
         the width and the exact-micro containment recomputed; every
         certificate verified against the rebuilt tRNA-Gln prefix with
         the dataset, without it and after a JSON round trip, the
         cross-check performed inside the micro envelope and a named
         skip beyond); the frontier receipts (`pins/frontier_measure`:
         the K3ST envelope measurement with its gate-corner and small-N
         rows recomputed through the pinned engine and its fence
         RECOMPUTED from the rows' walls against the router's
         K3ST_FENCE_SECONDS_BUDGET (a verifier-side constant the recorded
         producer budget is bound to by name, never read as the budget),
         equal to the receipt's and covering the router's K3ST_N_MAX,
         planted fence inconsistencies refused, an overstated recorded
         budget refused -- a CONSISTENCY recount of the receipt's own
         RECORDED walls (the producing run's self-reports): recorded, not
         gated; no wall is measured in the battery (it keys no verdict on
         a clock), so an understated recorded wall passes the recount,
         and the rows verified by object are the gate-corner and small-N
         recomputations beside it; the three R3 plug-in pilots with
         each row bound to its embedded certificate, verified on the
         pinned tRNA-Gln quartet, and every shipped frontier receipt's
         whole text scanned with the ship script's text rule); every
         shipped RECEIPT's own producer block (the frontier pilots and
         K3ST measurements, the two r2_measure receipts, the JC+R ladder,
         the two long-run assemblies) bound to the measurement script the
         verifier names for it in its table (`V36_SHIP_PRODUCER` by pin
         key: the name AND the sha of that shipped file, never the
         receipt's own claim -- a receipt relabelled to another shipped
         script with that script's sha, the PROVENANCE row copied in
         tandem, fails at the receipt by name; three plants per receipt:
         the relabel, a fabricated name with a zeroed sha, the right name
         with another file's sha); every
         shipped record with a producer block (the three PROVENANCE
         records, the micro-force ceiling record, the run-log record
         `pins/r2_measure/RUN_LOGS.json`) bound to the ship script the
         verifier names for it in its own table (`V36_SHIP_PRODUCER`:
         the name AND the sha of that shipped file -- never the script
         the record itself names; a record relabelled to another shipped
         script with that script's sha fails by name), its ship-time
         package head RECORDED with its tree sha (`package_git_tree`, the
         tree of that head -- invariant under a history rewrite that
         touches commit messages, which the recorded heads once did not
         survive) and RESOLVED in the delivered history
         (`_v36_head_resolution`: the head a commit object of the delivered
         repository, an ancestor of the delivered HEAD, its tree exactly
         the recorded one, and the blob of the ship script the verifier
         names for the record AT THAT TREE hashing to
         `producer.script_sha256`, and the pin table at that tree carrying
         the record's key with another sha while the tree carries neither
         the record's shipped bytes nor a pin naming them, the shipped
         bytes in some commit of the delivered history
         (`_v36_record_commit_binding`) -- what this proves is PROVENANCE:
         a resolvable commit of the delivered history carries the ship
         script's bytes and the record's pin key at the recorded tree;
         never the record's own commit (a record cannot name a tree that
         contains itself: a relabel to the ship commit or to the delivered
         HEAD fails by name), and never that the producer ran from THAT
         tree rather than from another tree carrying the same script bytes
         and the key -- the record's identity is its pin sha, the ship
         script's bytes are bound by their own sha, and the head/tree is
         checked where present and a SKIPPED row where absent; the
         documented limit (a hostile construction, not held
         by any gate): a re-labelled record committed on top of a stale
         same-script ancestor, or as a merge whose first parent is that
         stale tree, satisfies every predicate above -- a rule of the form
         'the recorded tree is the ship commit's first parent' was once
         held here and retired, since any committer can satisfy it and it
         refused an honest re-ship on top of a message-only commit; a
         tandem relabel to another ancestor WHOSE TREE CARRIES OTHER BYTES
         of the ship script, with that commit's own tree, fails by name on
         the blob (a same-script ancestor is the documented limit above),
         a relabel to a tree that contains the
         record fails by name, each planted on every record; absence of the
         head or the tree, a tree
         that is not the head's and a dirty tree each fail by name, planted
         on every record; a 40-hex head that resolves to nothing with the
         tree kept resolves BY TREE at the commit of HEAD's ancestry
         NEAREST HEAD carrying exactly the recorded tree -- the record's
         own head, or an equal-tree neighbour when the ship sat on a
         --no-ff merge commit (its tree is its second parent's) or an
         empty commit repeated the tree (the tree is what the law binds;
         the row's text names the head as no commit here -- never a pass
         on form; planted on a shared tree of the delivered history: a
         record labelled with the farther commit resolves by head there
         and, its head zeroed, by tree at the nearer -- a predicate
         reading 'at the record's own head' once failed an honest re-ship
         on top of a merge commit) and with the tree gone too is the
         named skip for that record; a shipped RECEIPT's producer head names the tree
         the measurement ran from and is resolved as a commit of that tree
         (its own row; the receipt's identity is its pin sha and the
         PROVENANCE row bound to its bytes), its other predicates -- the
         head's form, a clean tree, the engine pins, no host -- the row
         beside it); the repository states (`_v36_repo_state`, decided on
         the PACKAGE'S OWN history, never on a repository that merely
         encloses or tracks it): 'repo' only when git reads a repository
         above the package that tracks the package's own files AND at least
         one shipped record's recorded head resolves in it to a commit of
         the recorded tree carrying the ship script's bytes the record
         names -- by head, or BY TREE where a commit of HEAD's ancestry
         carries exactly the recorded tree (a history whose commit messages
         were rewritten: the tree survives it; the commit nearest HEAD by
         the shortest parent path is named, `_v36_commit_depths` the one
         definition of depth) (`_v36_own_history_witness`:
         the delivered checkout, the one state in which the head rows are
         performed); inside 'repo' the rows are decided PER RECORD, never
         existentially over the records (`_v36_head_resolution`,
         `_v36_repo_cut`): a record whose head and tree no commit visible
         from HEAD carries in a SHALLOW clone (`git rev-parse
         --is-shallow-repository` true, the boundary from git's own shallow
         file) is a SKIPPED row by name for that record whose text states
         ONLY what was checked -- no visible commit is the head or carries
         the tree; whether a commit below the boundary carries either was
         not checked (`git fetch --unshallow` decides it) -- never 'the
         head lies below the boundary' (a fact no visible object supports)
         and never 'resolves to no commit in the delivered repository' (a
         --depth clone of the delivered history at any depth between the
         recorded heads once read 'repo' on the one head inside it and
         FAILED every row below its boundary: a hostile probe's
         shape); a record whose head and tree name NOTHING where git
         LISTED HEAD's ancestry to its root (`git rev-list HEAD` completed
         with no shallow file and no promisor: a full clone; a partial
         clone too, whose filter never omits a commit object -- the
         traversability CHECKED, never 'a full repository' assumed from
         the absence of a shallow file) is a FAIL by name for that record
         (a fabricated head/tree pair once read as a skip); a history git
         cannot traverse (an object store missing a parent with no shallow
         file: `git rev-list HEAD` stops with an error) is a cut named as
         a read error -- every record beyond the break the undecided skip
         'history not traversable: <git's error>', never a fail (13
         honest records once failed there); a repository whose HEAD
         commit object git cannot read is the 'unreadable' state, never
         'foreign'; a blob, a tree or a pin table git cannot serve (a
         PARTIAL clone -- a promisor remote, `--filter=blob:none` -- with
         its promisor unreachable, a tree below a shallow boundary, an
         object store git cannot open), and the ship commit where git
         cannot read the log or the log stops at a boundary, are
         undecidable legs: the row SKIPPED by name, a git read error named
         as a read error (never 'absent', never 'an uncommitted record',
         never 'a relabel'); a
         head that is a commit object but no ancestor of HEAD (a reworded
         commit message with the old object retained) resolves BY TREE with
         the row's text naming it; a fail row is reserved for a resolved
         tree that does not carry the ship script's bytes the record names,
         that carries the record itself or a pin table naming it, or whose
         pin table lacks the record's key -- and for a head of another
         tree (a relabel of one field, the shape no honest state produces);
         the resolution-plants row in a shallow clone names its
         undecidable legs (the tandem target or the ship commit may lie
         below the boundary) and is SKIPPED by name, a decided leg still
         held -- the head-and-tree-zeroed plant a FAIL by name where the
         history is whole and the named skip in a shallow clone; the
         producer heads of every shipped record and every head the
         certificate-fixture records carry (the emitting package's, a
         source receipt's producer, the scrub block's) are bound by their
         TREE beside the head and resolved the same way
         (`scripts/rebind_producer_heads.py` writes the trees; `--check` a
         no-op on the shipped tree); gate V38's shallow state builds a depth-limited clone
         of the delivered history in the gate (a bare clone of the run's
         toplevel, cloned again at a depth that keeps the nearest recorded
         head -- or equal-tree commit -- inside the boundary and every
         farther one below it; the depth is git's own cut, the shortest
         parent path from HEAD over every parent, never the commit count
         `rev-list --count` gives, which a merge inside the window
         inflates: the clone's visible commits are asserted equal to the
         commits at that depth, and the law is planted on a synthetic
         merged history whose first-parent commit sits one edge below the
         merge and five by count) and
         holds V36 there to every head row above the boundary a PASS row,
         every one below it the shallow skip, none fail; 'foreign' when a
         repository above tracks the package's files but carries no such
         history -- a git-archive copy vendored into someone else's
         repository, staged or committed, a repository initialised inside
         the unpacked package, a shallow clone cut below EVERY recorded
         head (one cut between them is 'repo' with the rows decided per
         record, above), a repository holding the package's commits as objects
         outside its HEAD's ancestry (a fetched, unmerged history; an
         orphan branch -- the witness holds the predicate the resolution
         performs, a commit of the recorded tree that is an ANCESTOR of
         that repository's HEAD, so such a copy is never read as 'repo'
         and failed on the ancestry it lacks) -- every head row then a
         SKIPPED row by name stating that
         the repository above the package does not carry the package's own
         history, that the head/tree provenance cannot be checked there
         and that the pin shas are the identity (the vendored copy once
         read state 'repo' and failed every head row on the foreign
         history as 'the delivered repository'); 'untracked' when a
         repository above does not track the package's files (a tarball
         unpacked inside a foreign checkout -- the tarball path, its skip
         saying so); 'unreadable' when a .git entry lies above the package
         but git could not read it (git off PATH, a repository git refuses,
         a broken GIT_DIR: named, never called 'no repository') -- unless
         that repository, read with the ownership check lifted for one
         read-only probe, tracks none of the package's files: an UNRELATED
         repository above an unpacked tarball reads 'tarball (an unrelated
         repository above the package could not be read: <why>)'; 'tarball'
         when no .git entry lies above; a partial clone of the package's
         OWN history whose recorded head is an ancestor with the recorded
         tree but whose ship-script blob git cannot SERVE (the promisor
         unreachable) witnesses 'repo' by ancestry and the per-record
         resolution names the unserved object as its undecided leg, never
         the vendored-copy text of 'foreign'; the state and every head row are
         READ through git discovery from the package directory through
         the ONE isolated invocation (`validate._git_isolated`, the
         'Provenance: git isolation' law below: every GIT_* variable but
         the discovery ceiling stripped, no user or host configuration
         read, no hook or fsmonitor program of any repository executed,
         git's ownership guard never lifted, read-only commands under
         --no-optional-locks), so an exported GIT_DIR never makes the gate
         describe another repository as the package's own and a repository
         ABOVE the package that git refuses on ownership is 'tarball' --
         not ours, nothing of it read or executed; in every state
         but 'repo' the head
         resolution and the resolution plants are SKIPPED rows by name
         (never a pass on form, never a 'fail' carrying the skip's text),
         the
         recorded head and tree are 40 hex by form, and the value a
         tarball user quotes is the delivered files' tree sha of its own
         row (a PASS row in every state, computed from the files with no
         git read); gate V38 runs this gate on a copy of the delivered
         files in every off-history state as the control; the
         verifier's coverage matrix
         (`pins/verifier_coverage/COVERAGE_MATRIX.json`, gate V37) and the
         pinned-notes scrub record (`pins/pinned_notes_scrub/SCRUB.json`)
         and the staged GM certificate record
         (`pins/verifier_coverage/GM_STAGED_CERTIFICATE.json`, pin
         `gm_staged_certificate`, shipped by `scripts/ship_gm_staged_fixture.py`)
         are held under the same law as the five measurement records
         (`V36_PRODUCER_RECORDS`: eight records); a head a rewrite orphaned is re-bound to
         the commit of the same tree by `scripts/rebind_producer_heads.py`,
         the re-bind recorded beside it (`head_rebind`); the superseded
         heads a record so declares (`head_rebind.from`,
         `head_rebind_before_scrub.from`, `from_producer_git_head`) are the
         record of the re-bind -- not a hit of any scan on the record (the
         ONE text rule has no hash class) and backing NOTHING: the
         source/doc scan's recorded-heads set excludes them, so a shipped
         source or doc citing a superseded head is a commit hash no record
         backs (planted); the delivered files' tree sha
         by the ONE definition `lanes._pins.package_tree_sha` (git's blob
         and tree hashing recomputed from the files, the run by-products
         and caches excluded; `python3 -m phyloexact.validate --tree-sha`
         prints it for a tarball) equal to git's own tree of the package at
         HEAD on a clean checkout -- nothing shipped can name the tree
         that contains it, so no record carries this value; the bytecode
         law of the pin layer (`lanes._pins`: a pinned module is EXECUTED
         from the bytes that were hashed -- `load_pinned` compiles the
         verified source bytes itself, every module under the pins tree
         imports through the pin layer's finder and `PinSourceLoader` with
         no bytecode cache read or written and a pinned file held to its
         authority as it is imported, the R3 estimator package, the
         spectral kit and the K2P engine's x0 machinery (its own pin,
         `r1_engine_x0_common`, which the engine imports under the GENERIC
         name `common`: the pin layer binds that import PRIVATELY --
         `load_pinned(..., private_imports=('common',))` sets the session's
         module of that name aside while the engine executes, registers the
         engine's under `phyloexact_pin_r1_engine_x0_common` and withdraws
         the x0 directory from `sys.path`, so a user's `common` is neither
         shadowed nor handed to the engine; the estimator package keeps its
         documented top-level name `certified_evidence`, and a FOREIGN
         module already imported under that name makes the estimator lanes
         refuse by name) included; EVERY pin-table module wherever
         it lives is governed the same way BY KEY -- the five lane
         modules under `phyloexact/lanes/` whose sha is the sole engine
         identity of their certificates (gm, r0_general, adequacy,
         free_r2, jcr_r2) import as package submodules and still execute
         through `PinSourceLoader` (`lanes/__init__` imports `_pins`
         first) with numba's cache directory redirected while the body
         runs; the identity of such a module is held on the LIVE object
         (`hold_live_module` on every `pin_path` / `pin_sha256` /
         `engine_id`: a module of that name executed by another loader,
         from a bytecode cache, or from a file other than the one the pin
         resolves to refuses by name, and a private record of the modules
         the loader executed, keyed by object identity, is read beside the
         attributes -- so the verifier's identity row and the lanes'
         identity blocks decide on the object that RAN, never on the disk
         bytes alone: the JC+R R2 producer holds its lane through
         `pin_path` before any compute and carries the pin layer's
         verified sha of the live module, never its own re-read of the
         disk, refusing by name under a standard-loaded lane); the WHOLE
         package under the law: the finder governs every module under the
         package directory (`lanes._pins.package_root`: every phyloexact.*
         module, pinned or not -- the lanes' computational helpers zoo,
         _fastzoo, r0, r1, r2, r3, jcr, _pool, saturated, the verifier,
         the front door, hill and quintet), each compiled from its source
         bytes by `PinSourceLoader` with caching off while its body runs
         and numba's cache directory redirected at decoration time, so no
         .pyc and no .nbi / .nbc beside any package source is ever executed
         or hit (a stale .pyc beside the unpinned zoo.py once moved the
         adequacy lane's emitted R3 table with every identity row green;
         a stale numba cache beside _fastzoo.py once moved the free-κ R3
         point); a SOURCELESS module under a governed directory -- a
         legacy .pyc or an extension module as a FILE (`<name>.pyc`) or
         as a PACKAGE (`<name>/__init__.pyc` with no `__init__.py`) -- is
         refused by name at import, and the '' sys.path entry (the
         interpreter's cwd: `python -c`, the REPL) is read as the current
         directory exactly as the standard PathFinder reads it -- the
         finder governs the package directory, the pins tree, the
         bundle's own scripts/ and examples/ trees, and the bundle root
         AS ONE DIRECTORY: its own top level (the directory a PYTHONPATH
         install puts on sys.path, or the cwd when the battery runs
         there), never its unrelated subtrees -- a virtual environment
         created INSIDE the unpacked directory keeps its site-packages'
         extension modules importable (governing the whole tree once
         refused numpy's own .so modules there; probed: numpy imported
         from a .venv inside the bundle after phyloexact, gate V5 green)
         while a sourceless file planted at the top level is refused --
         so the standard FileFinder never serves such a file from them (a
         planted
         plantmod.pyc and plantmod/__init__.pyc under the K2P engine's x0
         directory, and a flint.pyc / flint/__init__.pyc at the bundle
         root reached through PYTHONPATH or through the '' entry, once
         executed past the pin layer; gate V36 plants the file form, the
         package form and the '' entry); every comparison and key of the
         pin layer is the CANONICAL spelling (`os.path.realpath` on both
         sides: `lanes._pins._canon` -- the governed roots, the pinned-file
         table, the finder's candidates incl. the '' entry's cwd, the
         live-module records), so a governed tree reached through a
         SYMLINKED spelling is governed under either (a pin root
         registered as /var/... while the cwd read /private/var/... --
         macOS temporary directories are symlinks -- once let the
         sourceless .pyc run; gate V36 plants the pin root through a
         symlink and the directory through its real path, and the
         reverse: refused both ways) -- and the UNION law: a path is
         governed when EITHER its canonical spelling OR its spelling as
         given lies under a root (the roots kept in both spellings; a
         symlink planted inside a governed tree pointing out is governed
         under its governed spelling), never less strict than either; the
         environment's pin root is made absolute ONCE at its first read,
         like the override; the bundle root's OWN TOP LEVEL is scanned on
         the filesystem at import: any bytecode / extension-suffix FILE
         there, and any module or directory there SHADOWING a standard-
         library module name (`sys.stdlib_module_names`: a planted
         `tempfile.pyc`, an `encodings/` package -- the latter imported by
         Py_Initialize itself when the root is on PYTHONPATH, before any
         package code) makes `import phyloexact` refuse by name -- the
         in-process arm: the package cannot un-run what the interpreter
         already imported, so it refuses to run beside it, and the witness
         of record is the tree sha hashed outside the interpreter, which
         such a file changes (probed: both plants ran before the package and
         both were refused by name; the package ships no top-level module:
         markdown, pyproject.toml and the four trees); the interpreter's
         STARTUP HOOK (`sitecustomize`
         / `usercustomize`) under a governed root makes `import phyloexact`
         refuse by name, decided on the FILESYSTEM first (a hook file -- .py,
         any bytecode / extension suffix, or a package directory -- under
         any governed root that is a sys.path entry, whatever sys.modules
         says: a hook that erases its own traces is refused the same) and
         on sys.modules second (site.py runs it from the bundle root before
         any package code: the package cannot un-run it, so it refuses to
         run beside it; gate V36 plants a sitecustomize.pyc and a
         self-erasing one at the staged bundle root in a fresh interpreter,
         the control showing the hook ran; the LIMIT, stated: a startup hook
         that ran can subvert any in-process check including `--tree-sha`,
         so the witness against a planted hook is the tree of the delivered
         files hashed OUTSIDE that interpreter -- `git rev-parse
         HEAD:<package>` or an independent listing); and NO file
         suffix is excluded from the tree of the delivered files
         (`__pycache__` is excluded by name, where an honest interpreter
         writes its bytecode; the pin layer's own caches live outside the
         tree), so a stray sourceless file planted anywhere under a
         governed root CHANGES the tree sha (a planted sitecustomize.pyc
         once ran with the tree identity pristine because '.pyc' was
         excluded); a sourceless module elsewhere on sys.path is the
         host's own trust, outside the package's governance; the private
         bytecode-cache directory each process
         creates is removed at interpreter exit and the lanes' scratch
         directory is per user (mode 0700, `$PHYLOEXACT_WORK_DIR`
         overrides it); the identity of the delivered code is the source bytes
         actually compiled -- `package_tree_sha` hashes them, and
         `__pycache__` is never part of the tree and can never be part of
         the identity; the boundary, a documented limit: the package entry
         `phyloexact/__init__.py` (which imports the pin layer FIRST),
         `lanes/__init__.py` and `lanes/_pins.py` execute before the finder
         exists and host the law -- the code that installs the finder is
         loaded by the standard loader, whose trust in an mtime/size-matched
         cache is the interpreter's own, so a stale .pyc beside one of THEM
         is outside what an in-process pin layer can hold (a hostile construction: a stale .pyc beside
         `lanes/__init__.py` whose prelude relabels a lane or the R3
         estimator package before the finder exists; no gate holds it, the
         reason being that no code of the package runs before those three
         modules); an installation that must exclude it runs the battery
         on a git-archive copy (no `__pycache__` ships) or with the
         interpreter's bytecode writing off; every other module of the
         package is governed; the package's
         BY-PATH loads, which no import statement reaches the finder for,
         execute through the same loader: the quintet subpackage's
         vendored exact-register engine (`quintet._load_file_module`, the
         very bytes compiled held to its PROVENANCE table by file name, an
         edited or unlisted vendored file refused by name at load) and the
         shipped example plug-ins and the ship / scrub scripts the gates
         read their rules from (`validate._load_source_module`) -- a load
         through the standard source loader once read a matching stale
         .pyc beside a vendored source at call time, outside any pin load,
         and wrote one; and bytecode caching is off for the whole
         interpreter while a pin load runs)
         held by plants: a stale
         `__pycache__` .pyc beside a staged copy of the pinned enclosure
         engine and beside the R3 package's `prior.py` (header = the
         source's mtime and size, code from a tampered source) is never
         executed -- the source's behaviour is served, `__cached__` is
         None, nothing is written beside the source -- while the standard
         source loader (the control) executes the plant, and an edited
         pinned R3 source refuses at import by name; the same plant beside
         a pin-table LANE MODULE (a staged copy of the whole package in
         fresh interpreters: `r0_general.py` with both folded canons
         rewritten to the raw canon, a marker beside `adequacy.py`) is
         never executed by the governed import (the 6-taxon R0 orders
         6 / 12 / 36, the engine sha the pin) while the standard loader
         with the live-object law off (the control) executes it (6 / 6 / 6)
         and the control's certificate FAILS BY NAME in the governed tree
         on the brute-force stabilizer rows with the honest one verifying,
         and a standard-loaded lane module is refused by `engine_id` and
         by the honest certificate's identity row naming the loader; a
         stale numba `.nbi` / `.nbc` beside the GM lane's `gm.py` (built
         from a source with one constant of `_splitmix64` changed, the
         source restored with the tampered file's stamp) is hit by the
         standard import (the control) and never by the governed one (the
         cache under the private directory, the honest value; a SKIPPED
         row without numba); the whole-package law: a stale .pyc beside
         the UNPINNED `zoo.py` (`hky_params_from_u` with kappa doubled) in
         a staged copy never executed by the governed import -- the pinned
         adequacy lane's R3 table the source's -- while the standard loader
         (the control) executes it and the control's certificate is
         refused by name in the governed tree on the importance-sampling
         re-run row; the JC+R R2 producer under a standard-loaded lane (the
         finder lifted before the lane's import) refusing by name before
         any compute, no certificate issued (with python-flint; a SKIPPED
         row without); the by-path loads: a stale .pyc beside the quintet
         engine's vendored `qe_dyadic.py` (its rounding mantissa
         `MANT_DEFAULT` changed, a tamper mark) and beside the shipped
         `examples/covarion_plugin.py` never executed by the governed loads
         (the source's constant, no mark, the pin layer's loader) while the
         standard loader executes them, and the vendored source EDITED
         refused by name at load; the K2P engine's chained load of its x0
         machinery under a staged pin root imports `x0/common.py` through
         the finder under its own pin key, and an edited copy there
         refuses the engine's import by name; every receipt row's shipped sha
         equal to the shipped receipt's bytes and its producer block equal
         to that receipt's own (a row with its head deleted fails), the
         r2_measure record's carried rows re-scanned and the scan
         recorded; EVERY pinned record the gate reads and the two shipped
         run logs scanned with the verifier's ONE text rule
         (`phyloexact.textscan.record_text_scan` -- HYGIENE, not a proof
         of absence: the rule names the CLASSES it scans for and is held to
         them; a string outside its classes -- a Unicode look-alike
         separator, a path broken by spaces, a doubly percent-encoded
         path, a bare user name, a host name outside the rule's patterns --
         passes it, and no gate claims the records carry no identifier at
         all; what the gate proves is that no string of the named classes
         survives in the shipped bytes; on the raw bytes and on
         every decoded string of the parsed record -- a JSON '\/' escape
         resolved, percent-encoding and backslash separators normalised --
         a fragment found anywhere in a string: no rooted path fragment,
         string or token, no run-tree citation `runs/<name>` -- with or
         without a trailing '/' -- behind any
         prefix ('./', '../', '/', '$HOME/', '~user/'), no dot- or
         home-relative path, no producing-host root or run-tree name, no producing-host
         name, no host-process fragment (a process id, a control-group
         leaf, a processor list -- the shipped run logs once carried them;
         `scripts/ship_run_logs.py --rescrub` removed them, the re-scrub
         recorded); the scan set every pinned record the gate reads, the
         three R3 calibration tables and every JSON file under the pinned
         R3 package (the case manifests included: the K2P tables once
         carried the producing campaign's run-tree citations, scrubbed by
         `scripts/scrub_r3_calibration_citations.py` with the scrub
         recorded in each table); the shipped ship rule `scripts/ship_r2_receipts.py
         rooted_in_text` held to that function by identity and to it on
         probe strings, the ship scripts' --recheck modes calling the same
         function; a planted host path, a planted run-tree citation and
         the hostile variants -- a './'-prefixed citation, a JSON-escaped
         host path in prose, '$HOME/' and '~user/' forms, a '../' chain, a
         percent-encoded path, a producing-host name with a rooted token in a
         run-log line -- each found by class); every vendored .py and .md
         under `pins/` -- the pinned engines, their notes and the R3
         package's sources -- scanned with the same ONE text rule (a .py's
         '#!' interpreter line excluded): the vendored 'third-party record'
         exemption ended; a file that keeps a hit is listed BY NAME in
         `V36_PINNED_TEXT_EXEMPT` with the reason and its exact hits, any
         other hit in it failing by name (the one entry:
         `pins/phylo_r2_enclosure/RIGOR_V3.md`, whose sha is the
         `rigor_doc.sha256` of every leg of the shipped R2 measurement
         receipts and so is frozen with the measurements; its one hit the
         unit token '/s' of a slope); the sha-pinned engine notes are
         FROZEN MEASURED RECORDS of the producing campaigns and are exempt
         from the documentation rule that no shipped doc carries a timing,
         wall, core or memory figure: `pins/phylo_r2_enclosure/RIGOR_V3.md`
         and `RIGOR_V2.md`, `pins/phylo_k2p_engine/ENGINE.md`,
         `pins/phylo_jcr_engine/ENGINE.md` and the quintet engine's
         vendored notes `phyloexact/quintet/_vendor/ENGINE.md`, `MATH.md`
         and `PORT.md` keep the walls, core counts and durations their
         campaigns recorded (a note bound by sha to shipped receipts, to the
         pin table or to the vendored PROVENANCE table is a record, not
         documentation; GUIDE.md, SPEC.md, GATES.md and MODELS.md carry
         none); the notes and engines that could be
         scrubbed were, by `scripts/scrub_pinned_notes.py` (the sibling-tree
         citations and the producing runs' host-size and timing claims out
         of `RIGOR.md` and the K2P `ENGINE.md`, the R3 README's sibling
         citations replaced by bundle paths, the live sibling / environment
         sys.path fallbacks out of the K2P engine and the spectral kit --
         a pinned engine imports through the pin layer only), the scrub
         recorded in `pins/pinned_notes_scrub/SCRUB.json` (each file's sha
         before and after, each removed span by sha256 with its
         replacement and class, the re-pinned keys; these are notes and
         engines, not measurement records, so re-pinning them is allowed
         and stated) and the record held to the tree (every listed file
         shipped with its sha256_after, every re-pinned authority that
         sha, every replacement present and no removed span, the frozen
         file the exemption table's; three plants by name); the shipped
         sources and docs scanned for a development commit hash no shipped
         record backs and for an old-code battery-count claim (five
         plants found by name; a receipt-backed hash not a hit); and the
         paper-parity record
         (`pins/parity/PROVENANCE.json`) itself pinned and bound by
         computed shas only -- its producer `scripts/make_parity_pins.py`
         and its scrub `scripts/scrub_parity_banks.py` shipped and bound
         by sha, every listed file's sha recomputed from the shipped
         bytes, the scrub re-run as a no-op, with a zeroed producer sha,
         a fabricated producer name and a tandem bank-and-sha edit each
         refused by name -- and the certified table's record
         (`pins/certified_table/PROVENANCE.json`) likewise pinned, its
         listed files' shas recomputed, its producer bound to the shipped
         vendoring script the verifier names for it
         (`scripts/vendor_certified_table.py`: the name and its sha; a
         zeroed sha, the bare name and another shipped script with its
         own sha each fail)
         and a tandem table-and-sha edit
         refused by name; the five shipped R3 calibration tables (JC v1
         and v2; K2P v1, its v1.1 addendum and v2; the current table of
         each lane carrying the estimator modules' shas in its provenance)
         pinned with a sha authority and
         read through the pin layer only, every summary recomputed from
         the table's own runs and every tolerance at or above the
         recomputed max deviation, a planted tolerance edit refused by
         name at the pin layer, at production and at verification; both
         records are read through the pin layer
         only: on a pin failure the record's leg fails by name and no
         further leg runs on its bytes (a planted corrupt record served
         under a pin root emits exactly that one failing check); this SPEC's V36 entry, the module docstring's gate catalog and
         `MODELS.md`'s JC+R ladder table bound to what the gate runs and
         to the shipped ladder receipt; the certificate-format window (a
         GENUINE format-0.1.0 certificate of every kind in the table -- R3, R0,
         adequacy-check, prior-predictive, pail-marginal, pail-row, emitted
         by a format-0.1.0 package through its own front door and shipped under
         pins/cert_format_0_1_0 with its PROVENANCE bound to the emitting
         head -- refused BY NAME as a version gap as the ONLY failed check,
         without the dataset, with it and after a JSON round trip; the
         engine-bound window on a genuine format-0.1.0 JC+R enclosure certificate
         (cut from a ladder receipt a 0.1.0-labelled package emitted,
         no split digest, sha-pinned with its emitting head in the same
         PROVENANCE) refused on the gap naming the engine identity as the
         only failed check in every mode and failing the digest check by
         name once relabelled current, its PROVENANCE source block checked
         by object (that earlier ladder receipt named with its sha as
         not shipped, the shipped ladder bound as its successor by the
         sha of the shipped bytes and the pin table, the field-level
         differences between the fixture and the successor's certificate
         recomputed and equal to the recorded list; three plants fail);
         the format-0.1.0 R3 fixture stated for
         what it proves (the label triggers the gap; relabelled current
         and relabelled 0.2.0 its identity row passes identically with the
         four unrecorded modules named as informational, while a recorded
         module sha nulled fails by name; the R3 entry resting on the
         version table); the same on current-format
         certificates with the version string rewritten; the version
         grammar (non-ASCII digits, leading zeros, a superscript refused on
         the window check by name); an unchanged-format R1 certificate at
         that version still verifying with verdicts identical row for row
         under either label (the label is informational); no unpinned
         importable module under the pin root (every `.py` under `pins/` a
         single-file pin or inside a pinned directory); a later-package
         certificate refused
         by name; the previous adequacy module version naming the gap; the
         re-emitted ladder receipt's certificates carrying the split digest
         with the value recompute performed inside its envelope and a named
         skip stating the limit beyond);
         `MODELS.md`'s HKY85 ML-point interval bound to the 5-min
         receipt's leg; the long-run assembly receipts
         (`pins/r2_measure/R2_MEASURE_long_assembly_12site.json` and
         `R2_MEASURE_long_assembly_trnaq.json`: the exact assembly of a
         long checkpointed v3 run at the engine's own GTR+Γ4 point, on the
         12-site fixture and on the pinned tRNA-Gln quartet, emitted by
         `scripts/ship_long_run_assembly.py`) each read through the pin
         layer with a planted edit refused by name, its producer block (a
         committed CLEAN head, the engine and rigor-doc pins, the
         assembly facts -- source checkpoint sha and line count, replay
         wall, memory peak, no orphan dropped -- no host name, no rooted
         path, no ship-host core count), its one leg bound to its
         embedded certificate (two-sided R2 at the pinned engine's own
         point, verified with the dataset, without it and after a JSON
         round trip, the lane derived as stage-2 v3, the containment
         cross-check the verifier's named skip), the certificate's wall
         bound to the ROUND it belongs to -- the run log's last printed
         round: its round, leaves and wall recorded in the certificate's
         `wall_seconds_round` and in the receipt's `run_log.last_round`,
         beside the assembled leaf count (`node_count.leaves`, the
         checkpoint's), assembled >= that round's leaves; never the wall
         alone -- the run block's entry the run log's own RESUME text
         carrying the record's tag (a typed placeholder fails), its
         launch script null BY NAME (on no record; a typed name fails),
         its procs and wall the run log's with their sources named, the
         run log's printed engine pins prefixes of the pin table's shas
         (recomputed), the run's clock on NO shipped object (the run log
         prints no minutes budget; the assembly record carries no run
         block): `run.minutes` null, `minutes_on_record` false, the
         certificate's `budget_minutes` null with its source naming 'no
         record' -- a typed clock is refused whatever the record's own
         flag says (the flag backs nothing; a typed clock with the flag
         flipped in tandem once passed), five planted receipts (the run
         block typed, a last printed round past the assembly, the wall
         without its round, foreign printed pins, a typed clock with the
         flag flipped) each FAILING the same binding function by
         name; the run log each receipt names SHIPPED under its own pin
         (`pins/r2_measure/run_gtrg12.log`, `run_trnaq.log`, scrubbed of
         rooted paths and the host name by `scripts/ship_run_logs.py`
         with the scrub recorded in `pins/r2_measure/RUN_LOGS.json`, that
         record bound to its ship script by the verifier's table) and
         RE-PARSED from the served bytes: the last [round] line's round,
         leaves and wall == `wall_seconds_round` == `run_log.last_round`
         == `wall_seconds`, the JOINED procs / tag, the RESUME entry and
         the printed pins == the `run_log` block, the line count ==
         `run_log.lines`, the receipt's `log_sha256` == the run-log
         record's received sha (the two records agree on the received
         log; the received bytes are on no shipped object), the [round]
         lines monotone, the assembled leaf count `node_count.leaves` ==
         the verifier's own constant (`V36_LONG_ASSEMBLY_LEAVES`: the
         checkpoint is on no shipped object) and ≥ the log's last-round
         leaves, the last [round] line's round and leaves and the count of
         [round] lines == the verifier's own constants
         (`V36_LONG_LAST_ROUND`: the log's identity; the wall on that line
         stays the receipt's own measured value, bound only to the
         receipt's fields, never to a constant), exactly one JOINED and
         one CELLS_LOG RESUME line, the run-log record's own row for the
         log (its facts block, line count, byte count, receipt pin key and
         recorded text scan) == the re-parse, the log's text clean under
         the one text rule -- with the tandem relabel of the wall's round
         to the assembled count, the wall := the receipt's own wall + 1,
         the assembled count relabelled down, a log-identity edit, an edit
         of the shipped log's bytes, and three tandem plants on the bytes
         (the log truncated after its first [round] line with the receipt
         and the record's row following it, a second JOINED and RESUME
         line appended, the record's row falsified) each FAILING by name;
         and `MODELS.md`
         / `GUIDE.md` quoting each receipt's interval and width; at N=30, m=13 (inside the JC gate's recompute
         ceiling, outside the pair envelope) the honest JC gate verifies
         with the recompute performed while the same value consistently
         relabelled as a K2P mech / rect pair value is refused by name
    V37  Verifier coverage (`phyloexact.coverage`, `phyloexact.plants`;
         the shipped matrix `pins/verifier_coverage/COVERAGE_MATRIX.json`,
         emitted by `scripts/ship_coverage_matrix.py` and pinned): every
         check row `verify.py` can emit is enumerated from the source by
         AST -- a row is one emission of a report row, its key the
         emitting function plus the text template with every format
         field normalised -- and classified AT its emit site (`kind=`:
         `value`, or the NOT-VALUE classes `structure`, `refusal`,
         `skip`, `info`, `aggregate`); an unclassifiable site is
         UNCLASSIFIED and fails (never guessed); the shipped matrix must
         equal the live enumeration and the plant registry (every row,
         every plant, every fixture, the declared unreachable rows; any
         drift fails by name); every plant is run -- a deterministic
         mutation of an honest certificate (a front-door certificate on a
         small dataset, or a shipped receipt's embedded certificate read
         through the pin layer) verified with the plant's own arguments
         -- and must FAIL exactly its expected rows by name (the flip set
         equal to the target rows plus the explained extras plus the
         twin's declared failures, the target VALUE rows failed at a
         value-class emit site, the failure fragment carried by one of
         the plant's OWN failing rows where the plant names one -- the
         gate states how many plants name one; the rest are held by the
         flip-set equality alone) while its POSITIVE TWIN holds the twin
         law: every target row reads 'pass' on the unmutated fixture, or
         on the twin fixture the plant names for that row (`Plant.twin`:
         the withheld-law rows on the R3/R3 compound, the one-sided JC+R
         containment on a low-precision JC+R fixture, the free-parameter
         row on the free-κ lane, the pair envelope on the K2P pair
         certificate); a row whose emit sites have no pass arm is absent
         or skipped there (read from the enumeration); a row only the
         mutated path reaches is DECLARED with its reason
         (`Plant.twin_absent`); a fixture whose honest verification fails
         rows the package cannot pass declares them (`Plant.twin_fails`:
         the GM lane's three calibration rows -- the package ships no GM
         calibration table) and the honest twin fails exactly those; a
         twin fixture this install cannot build is the plant's twin check
         NOT RUN by name, a SKIPPED row; every VALUE row must be planted:
         the plants whose fixtures need a capability class this install
         lacks (python-flint; the fork start method for the zoo v3 and
         free-κ routes, whose fixtures the front door would refuse by name
         under any other start method; numba for the kit and for the
         LIVE staged-GM construction `r3_gm_staged`, the front door's GM
         route under a staged record, which plants one row) are NOT RUN --
         ONE SKIPPED row PER
         PLANT naming its fixture and every missing class with its
         unlock, counted in the gate's skipped legs and on the OVERALL
         line, never a pass row standing in -- and a VALUE row planted
         only by plants not run here is a SKIPPED row naming the rows
         and the classes that unlock them (its coverage is NOT verified
         on this install), never a pass; the rows no host of this package
         reaches declared by name in the matrix with the reason (the
         spectral farm's GPU re-run row: a CUDA host; the R3 lane's
         current-calibration row: its fail arm needs an older shipped
         table with laxer tolerances than the current one, and the one
         lane shipping two tables ships them identical); the GM
         lane's RECORD row is reached by every GM-labelled certificate on
         every host and is planted on EVERY install by the PINNED record
         fixture `r3_gm_pinned` (the shipped
         `pins/verifier_coverage/GM_STAGED_CERTIFICATE.json`, needs no
         numba: five plants, one per arm the row names -- point !=
         replicate_mean, seed_replicate_sd != replicate_sd,
         budget_particles != budget, the seeds through the guarded parser);
         the NOT-VALUE rows are listed with their
         reasons and the per-plant flip sets are written beside the
         report (`VERIFIER_COVERAGE_RESULTS.json`); a host refusal inside
         the registry (a fixture build or a plant's verification: the
         verifier's ONE exhaustion class) propagates and is named as the
         verifier's resource exhaustion -- the gate fails by name, never a
         plant's FAIL or a fixture's refusal; the matrix's producer block
         held under gate V36's ONE head law (`_v36_ship_provenance_binding`
         on `verifier_coverage_matrix`: the ship script by name and sha,
         the head RECORDED with its tree through `scripts/_producer.git_info`
         and RESOLVED with the ship script's blob at that tree and its pin
         key in the pin table there, a clean tree -- the head law's
         provenance binding; off the package's own history a SKIPPED row
         by name; a deadbeef or
         all-zero head, a deleted tree and a dirty flag planted -- a
         40-hex form alone once passed here); and (e) the battery's skip
         law on simulated reduced hosts (fresh interpreters: python-flint
         masked on the gates V4, V9, V16, V28, V29, V30, V31, V32, V34 and
         V36;
         numba masked on the gates V8, V16 and V17; the `spawn` start
         method forced before the package import on the gates V9, V10,
         V11, V28, V29, V36 and V37 -- on a host whose own method is fork):
         the OVERALL count ==
         n_skipped_legs == the rows of status 'skipped', every such row ok
         null, no PASS row standing in for a skipped leg, every
         flint-fixture leg and partial-leg row of the certificate verifier
         and every flint-fixture row of the topology sum a skipped row,
         the K2P bit-identity leg a skipped row, every tag of each
         gate's own flint-leg list a skipped row (rows counted per leg),
         and under `spawn` the certificate verifier's tally passing with
         (s8) its one skipped leg, every fork-only leg of the gates V10,
         V11, V28, V29 and V36 a skipped row naming the class and the start
         method with the v1 forms performed, and the inner coverage gate passing
         with its fork-route fixtures NOT RUN by name and its per-class
         claim naming the rows only under fork -- ONE row per simulation
         (on a host whose OWN start method is spawn the `spawn` cell is
         not simulated: the law is READ OFF THE RUN'S OWN ROWS of the
         spawn gate list, already emitted, as a pass / fail row 'read on
         this host's own spawn run' -- a SKIPPED row only when those gates
         were not selected; no row's title matches the stand-in shapes
         the law polices) -- these
         the expectations on an install WITH python-flint; the law is CONDITIONAL on the
         install's capability vector (python-flint × numba × start
         method) and names the vector it was read under: on an install
         WITHOUT python-flint every fork-only leg is an R2 route skipped
         BY THE FLINT CLASS first, so the `spawn` simulation expects each
         such leg (V9 (s8), V10 (d), V11 (g), V28 (f'), every V29 fork leg
         with (c0) and (c''), every V36 fork route with the v1 routes) as
         a skipped row naming python-flint (V28 (f') both classes), the
         inner coverage gate's fork-route fixtures NOT RUN naming BOTH
         classes and its per-class claim naming 'flint + fork' (the
         flint-present expectations once failed an honest no-flint venv)
    V38  The tarball path as a gate-level control in every off-history
         state: the delivered files copied (the run by-products and every
         cache left out; the copy's tree sha by
         `lanes._pins.package_tree_sha` equal to the delivered package's --
         a git-archive copy in effect) into a fresh temporary directory,
         and gate V36 run on the copy in a fresh interpreter from a foreign
         cwd with this run's capability mask carried in FOUR states
         (`V38_STATES`): a plain directory; inside a foreign repository
         built for the gate (git init + an empty commit) with the copy
         untracked, then staged (git add, no commit), then committed --
         each report read back and held to: OVERALL PASS; every
         head-resolution row (one per shipped receipt and per producer
         record -- nine and eight as shipped, the counts held to the
         verifier's tables -- and their
         resolution-plants rows) status 'skipped' with ok null and the
         skip's text naming THAT state, none 'fail' (a copy whose
         receipt rows 'fail' carrying the skip's text is caught here;
         another: a vendored copy failing every head row on a
         foreign history), none 'pass'; no other row 'fail'; the copy's
         tree-sha row a PASS row carrying the value this tree computes,
         the state the copy read the one built (the plain copy reads
         'tarball', or 'unreadable' where a .git git cannot read lies above
         the temp dir, the state got reported) -- every construction and
         inner interpreter runs under the gate's OWN environment
         (`_v38_env`: EVERY `GIT_*` variable of the caller stripped --
         with `GIT_DIR` exported the gate's `git init` / `commit` once
         wrote commits into the host's repository, and a hooks path
         injected through `GIT_CONFIG_COUNT` failed the honest package --
         then GIT_CONFIG_GLOBAL=/dev/null, GIT_CONFIG_NOSYSTEM=1,
         commit.gpgsign=false, core.hooksPath the null device with
         `--no-verify` on every commit and `--template=` on every init /
         clone, GIT_CEILING_DIRECTORIES = the scratch parent, and for the
         git subprocesses HOME = a scratch home under the work directory),
         so a global signing configuration or hook, a hostile git
         environment, and a readable checkout above the temporary
         directory (a stray .git in the temp root) no longer touch the
         honest package (each once did); this run's own state held
         beside them (in the package's checkout every shipped record's
         head resolution performed and passing, off it the named skip); an
         inner interpreter that reaches the gate's ONE ceiling
         (`V38_INNER_TIMEOUT_S`) an EXHAUSTION row by name, the gate
         failing, that state's other legs SKIPPED naming it; on a host
         where git cannot be run the three foreign-repository states are
         SKIPPED rows by name (their copies not built, their interpreters
         not launched, the plain-directory state run) and that route is
         planted (the committed state built with a git executable that
         does not exist reads rc None naming the exception with no copy
         built; one that runs and refuses git's arguments reads its
         non-zero rc, the build's failure by name); a git that ran and
         failed, or did not answer within its call ceiling, fails the
         copies row by name; and, in the package's own checkout, the
         fetched-history construction (a foreign repository built for the
         gate that fetches the package's own history unmerged, the copy
         committed at the package's own relative path) is read by a fresh
         interpreter as 'foreign' with the reason naming the heads present
         as objects outside HEAD's ancestry, every shipped record's
         recorded head a commit object of that repository and none an
         ancestor of its HEAD (the construction asserted), the witness
         None and the first producer record's resolution the named skip
         -- off the package's own checkout that leg is SKIPPED by name;
         in a PARTIAL clone (a promisor remote) the shallow state and the
         fetched-history leg are SKIPPED by name too (the constructions
         pack a history the clone does not hold; a full clone performs
         them), never a failure of the honest package
         (no history to fetch)

Coverage (what gate V37 proves, and what it does not).  Proven: every
VALUE-class check row of `verify.py` -- a row that decides on a recomputed,
reproduced or recounted quantity against the certificate's claim, or that
binds a certificate field to something the verifier derives (an engine
identity from the pin table, a lane's exact label, a hash, a count, an
arithmetic identity) -- has at least one planted-defect control in
`phyloexact.plants` that makes exactly that row fail by name on a mutated
honest certificate, with the unmutated certificate verifying; the
enumeration of rows is exact and repeatable (the matrix is re-derived
from the source at every run and compared); every NOT-VALUE row is listed
with its reason (a structural presence / type / parse check, a refusal by
name of a certificate no shipped route emits, a named skip, an
informational row, an aggregate of an embedded leg's report).  Stated per
capability class: the plants whose fixtures are live R2 certificates run
only with python-flint and are NOT RUN by name without it, so the coverage
claim without python-flint is the claim over the rows the pinned R2
fixtures and the flint-free lanes reach; the plants whose fixtures drive a
fork-inherited worker pool (the zoo v3 box path: `cmp_r2_zoo`,
`r2_v3_one_sided_jc`; the free-κ lane: `r2_free`, `r2_free_n3`,
`cmp_r2_free`) run only under the fork start method and are NOT RUN by
name under any other (the class and the unlock named; the front door is
never entered), so a spawn host's claim reads 'every VALUE row reachable
without fork is planted; the rows only under fork are named' (the
free-κ rows and the v3 one-sided containment row); the kit's rows need
numba the same way; the spectral farm's GPU re-run
row is reachable only on a CUDA host and is declared unreachable by name,
as is the R3 current-calibration row's fail arm (degenerate at this head:
the two shipped K2P tables carry identical tolerances); the GM lane's
RECORD row (its record bound by the lane's rules) is reached on every
install by the pinned GM record fixture, and its point row is the named
refusal in this release (no re-run diagnostics row exists), with gate
V17 (d) planting both under a staged synthetic record.
Not proven: that a row can fail in every one of its emit arms (a row with
several value-class emit sites is covered when a plant fails it at one of
them; the unhit arms are named in the report); that a plant's mutation is
the only defect that flips its rows (the flip set is held exact, the
mutation is one witness); anything about rows the verifier does not emit
(a field the verifier never reads is outside the enumeration by
construction); and the correctness of the verifier's verdict on an honest
certificate beyond the honest fixtures the plants are built on.
Output: `VALIDATION_REPORT.json` (per-gate PASS/FAIL + walls + capability
snapshot), written into the current working directory unless `--report`
names a path; the path is checked WRITABLE before any gate runs (a
read-only location is refused by name up front, exit 2); the report is
RFC 8259 JSON (an infinite float in a row's info spelled `"inf"` /
`"-inf"`). ANY FAIL ⇒ nonzero exit. The report is the package's warrant.
The battery writes NOTHING into the package tree: every plant, staged
copy and scratch file lives under the run's own temporary directory (any
`$TMPDIR`, a non-ASCII path included; a staged copy of a read-only tree is
made writable for the leg that edits it), so a read-only package tree
passes from a writable working directory and concurrent runs on one tree
do not interfere.  `gates=` / `--gates` take one comma-separated string
or a list; `px.validate` stays callable after the suite module is
imported (the module itself is callable with the same signature).
`GUIDE.md` gives the run command; `GATES.md` is the gate list of record.

## Not built

- R0 walls (exact, stated in the certificate): the taxon ceiling
  `router.R0_N_TAXA_MAX` = 32 (px.decidability, px.compare and a forced
  `register='R0'` refuse a larger taxon set by name; the verifier
  recomputes the stabilizer chains only inside it); the full topology set is
  listed only for n ≤ 7 (945 topologies); beyond, one requested topology's
  orbit is listed up to `ORBIT_MAX` = 20,000 members and refused by name
  past it; group elements are listed only to order 720 (generators and the
  order always); a stabilizer or witness search past `NODE_BUDGET` =
  400,000 nodes is refused by name.
- The R1 exact engines are quartet-scoped: no exact evidence for n_taxa ≠ 4
  through `px.evidence`. Five-taxon work goes through `px.quintet`, where the
  exact register is window-scale only; full-locus adjudication is the A3
  certified-ML layer — a separately declared register (IEEE-754 with outward
  pads), weaker than R1, that must be reported as its own rung.
- R2 labels are measured, not declared: a stage-2 enclosure whose certified
  lower endpoint did not reach positive within its budget is 'R2-one-sided'
  and nothing may call it two-sided; one that closed is 'R2'. The pinned
  point (the engine's own for 'GTR+G'; the rationalized ML fit for the zoo;
  the pinned π of the free-κ models) is part of the model the certificate
  names. Free-parameter enclosures beyond κ (κ + π for HKY85, the 13 free
  parameters of GTR+Γ4) are refused by name with the cost wall by count
  and a GM enclosure with its own 2^63-box count, in `MODELS.md`.
- No certified multispecies-coalescent register: per-window products are
  not an MSC method, and the only MSC object in the package is the worked
  R3 plug-in `examples/msc_quartet_plugin.py` (a quartet likelihood
  integrated over the gene tree by declared quadrature; float-class, gate
  V35). No R1/R2 MSC claim can be made with this package; `MODELS.md`
  states the obstruction.
- No Dayhoff-6 recoding: it needs a six-state exact engine that does not
  exist. SR4 (four-state) is the supported amino-acid recoding.
- GM evidence beyond its validated tiers is fenced by
  `GM_CORRECTION_CONTRACT.md`: fit ladders remain licensed, evidence values
  do not, until a locus-scale referee exists.
- Not on PyPI, and no stand-alone wheel or sdist: the package runs from its
  source tree (the pinned bundle, the pages and the examples beside the
  package directory, bound by content).  Install with `pip install -e .`
  from this directory (editable) or put the directory on `sys.path`; a
  non-editable build is refused by name by the in-tree PEP 517 backend
  (`_build_backend.py`, `NonEditableBuildRefused`), and a package
  directory without the bundle beside it refuses at import by name
  (`lanes._pins.BundleLayoutError`).

## Experimental features

The package has a WARRANTED CORE and an EXPERIMENTAL set.  Experimental
means: served and tested by the battery, results labelled with their
register, but the interfaces may change, and certificate verification
across package versions is promised only for the core.  The experimental
set:

- the PAIL doors: `px.pail_evidence`, `px.pail_row`, `px.pail_aggregate`;
- `prior=` with a non-default prior, and `px.PlugIn` user models;
- the hill genome-scan command-line tools and APIs
  (`python -m phyloexact.hill.scan`, `.weights`, `.verify_cert`,
  `px.hill.sup_ceiling_partitioned`);
- `px.quintet.adjudicate`'s tuning options (`cap`, `total_budget`, `nstarts`);
- `px.check_adequacy`'s estimate (R3) route and `px.prior_predictive`;
- `dataset=` handed to `verify_certificate` as a path, a mapping or a
  superset (a `Dataset` object is core).

Everything else -- the exact and enclosure registers, the R3 estimates under
the default prior, the topology sum, compare / compare_models / grade_model,
R0 decidability, the verifier on a certificate with or without its Dataset
-- is the warranted core.  Known limitations and future work: ROADMAP.md at
the package root.
