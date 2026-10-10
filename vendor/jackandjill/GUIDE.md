# JaCK & Jill — exact and certified Bayesian evidence for phylogenetic models

Tool page: https://www.bootloops.ai/diagrams/jackjill.html

KIND: package (Python package `phyloexact`; `import phyloexact as px`). Jack is
the closed-form side (Jukes-Cantor and Kimura model classes, exact rational
evidence); Jill is everything else (certified enclosures, calibrated
estimators, model grading and adequacy); the package also carries the
large-scale rung (`px.hill`) and the exact quintet rung (`px.quintet`).

## Purpose

Register-honest, hardware-adaptive, self-certifying phylogenetic evidence.
Every number the package emits carries a (register, certificate) pair, and the
ladder only flows downhill:

| register | meaning | output |
|---|---|---|
| **R0** | decidability: tie/stabilizer theorems — claims about ALL methods and priors in the declared class | stabilizer group (generators + order) per register (raw / folded_k2p / folded), invariant classes, topology orbits or forced pairs, 4 ≤ n_taxa ≤ 32 |
| **R1** | exact: rational numbers, zero error (group-based models) | exact `Fraction` + denominator-bound check + engine id |
| **R2** | enclosure: rigorous intervals with proof (arb balls, exact rational assembly) | exact-rational interval endpoints + rigor reference + node count |
| **R3** | ESTIMATE: float Monte Carlo whose accuracy is MEASURED against R1 anchors on a calibration class; every result carries its replicate spread | point + label ('R3 estimate (float Monte Carlo), calibration class ...: measured max\|dev\| x3 = <tol> ...' or UNGRADED) + content-hashed calibration reference + budget/seed + replicates |

R3 output is an ESTIMATE: it never feeds an exact or enclosure (R0/R1/R2)
claim and is never called one; a quantity read off several legs (a Bayes
factor, a topology posterior, a PAIL delta, a model grade's gap) carries the
WEAKEST register of its legs whatever their order; forced registers never
silently downgrade — you get the register you asked for, or a **scope
certificate** naming the boundary that applies (theorem / envelope / measured
cost wall) and the smallest capability that would serve the request instead.

One further rung is graded, not shipped: R4 — established estimators
(thermodynamic integration, Lartillot & Philippe 2006; stepping-stone
sampling, Xie, Lewis, Fan, Kuo & Chen 2011; generalized stepping-stone, Fan,
Wu, Chen, Kuo & Lewis 2011; nested sampling, Skilling 2006, Maturana Russel et
al. 2019): consistent and widely used, but a single run does not certify its
own error; this package grades such runs against R1/R2 anchors rather than
shipping one. See Oaks et al. (2019) and Fourment et al. (2020) for reviews,
and 'References' at the end of this guide for the full citations.

## Quickstart

```python
import phyloexact as px
ds  = px.Dataset.from_fasta("quartet.fasta", taxa=["a", "b", "c", "d"])
                              # UTF-8 with or without a byte-order mark; a bare '>'
                              # header, text before the first header, duplicate
                              # names or unequal lengths are refused by name
rep = px.evidence(ds, topology="12|34", model="JC69", register="auto")
                              # topology: '12|34' | '13|24' | '14|23' in taxa order,
                              # or a Newick over the taxa names -- '((a,b),(c,d));'
                              # rooted or unrooted is the SAME request as '12|34'
                              # (same certificate, same number); branch lengths in
                              # the Newick are refused by name (a shape is asked for)
rep.value                     # exact Fraction (R1) or float logZ view (R2/R3)
rep.register                  # register actually delivered, e.g. 'R1'
rep.meta.get("r2_available")  # when auto stops at R3 for a model with an enclosure:
                              #   the R2 route and its shipped receipt, never silent
rep.certificate               # machine-checkable dict
px.decidability(ds)           # R0 certificate directly (4 <= n_taxa <= 32, router.R0_N_TAXA_MAX)
px.decidability(ds, label="chr1:w17")  # label= (also the second positional parameter): a window / run NAME carried
                              # in the certificate as 'label', informational, read by no check (a split key or a
                              # Newick there is refused by name: a topology is topology=)
px.decidability(ds8, topology="(a,(b,(c,(d,(e,(f,(g,h)))))));")  # + that topology's orbit
px.compare(ds, "13|24", "14|23", model="GTR+G")   # forced tie => R0, no arithmetic
px.compare(ds, "((a,b),(c,d));", "((a,c),b,d);")  # Newick over the taxa names == the split keys
px.compare(ds8, "(a,(b,(c,(d,(e,(f,(g,h)))))));",  # n up to 32: Newick topologies (two
           "(a,(c,(b,(d,(e,(f,(g,h)))))));", model="K2P")  # DIFFERENT unrooted trees -- '(a,(b,...' and
                                                  # '(b,(a,...' are the SAME unrooted tree and are
                                                  # refused by name as one topology twice); a tie by
                                                  # witness when the data's stabilizer maps one onto the
                                                  # other, else the untied pair computes under JC69 at
                                                  # R3 (other models refuse by name beyond four taxa)
px.evidence(ds5, "((a,b),(c,d),e);", "JC69", register="R3")  # the JC69 estimator lane serves
                                                  # any taxon count n >= 4 (canonical key '12|34|5'; fewer than four
                                                  # taxa is refused by name at every door: no unrooted tree exists)
px.compare_models(ds, "12|34", models=("K2P", "JC69"))  # exact between-model BF (two SPELLINGS of one model, e.g.
                              # ("JC69", "jc"), are refused by name -- identity by the parsed model, as pail_row reads it;
                              # the same string twice is the explicit self-comparison control, log BF 0 within error_nats)
px.grade_model(ds, rep)       # J3 misspecification meter (sup-ceiling headline)
px.check_adequacy(ds, "12|34", "JC69")  # J5 exact posterior-predictive checking
px.pail_row(ds, models=("K2P", "JC69"), register="R3")  # PAIL: tree-free model comparison (one register for
                                          # both models; under the default 'auto' each model runs at its OWN best
                                          # register and a K2P estimate beside an exact JC69 is refused by name --
                                          # pass register="R3" as here, or allow_mixed_registers=True)
px.hill.sup_ceiling_from_counts(counts)  # exact sup ceiling at alignment scale (integers of ~N log10 N digits, sub-quadratic arithmetic)
px.quintet.adjudicate("five_taxa.fasta")  # the ML quintet verdict (exact rank bound); as written the five FASTA records must be NAMED by
                                          # the seat labels H, OT, CO, RN, OG (refused by name otherwise; for any other record
                                          # names pass name_map, next example); default caps 25k/100k, one retry at 75k/300k
                                          # on a near-resolved ABSTAIN
px.quintet.adjudicate("my_five.fasta",    # arbitrary record names: map each seat label to its record
    name_map={"H": "taxonA", "OT": "taxonB", "CO": "taxonC",
              "RN": "taxonD", "OG": "taxonE"})  # seat -> fasta record
px.evidence(ds, "12|34", model="JC69", register="R3", mode="v2",
            prior=px.BetaPrior(2, 2))  # a stated Beta prior on the estimator's cube (SERVED, never graded: error_nats None)
                                      # (JC / K2P lanes; the certificate declares it; shapes must be finite, positive,
                                      # >= 1 and <= 1e6 -- None / nan / inf / 1e300 are refused BY NAME at construction)
rep = px.evidence(ds, "12|34", "JC69", register="R3", budget=100000)
rep.certificate["notes"][0]   # the R3 LABEL: 'R3 estimate (float Monte Carlo), calibration class <record>/<lane>/<mode>/
                              # rung <b>: measured max|dev| x3 = <tol> nats on the swept class (indicative accuracy measured
                              # on the calibration class, not a bound); replicate spread <s> nats over 4 internal replicates;
                              # error_nats = max(class tolerance, 3 x replicate spread) = <e>' -- or '..., UNGRADED (<cause>): ...'
rep.certificate["replicates"] # {'R': 4, 'logZ': [...], 'spread_nats': ...}: the run's independent internal replicates
px.verify_certificate(rep.certificate, dataset=ds)  # machine-check a certificate: the register
                              # certificates R0-R3 and every compound kind; the large-scale rung's
                              # own certificates (H2 sup ceiling, H3 weight sidecar) have their own
                              # checkers and are refused here BY NAME, not read as 're-emit';
                              # dataset= is a px.Dataset, a FASTA path, a {taxon: sequence} mapping
                              # or a counts mapping (counts as ints or the decimal-integer strings a
                              # CSV reader yields: the one count validator decides rows-vs-counts) --
                              # read under the alphabet the certificate RECORDS (dataset.alphabet; a
                              # certificate of an earlier package, which recorded none, is read as its
                              # producer read it: nucleotide letters, protein rows for a recoded
                              # request -- never by auto-detection) with the certificate's taxa
                              # SELECTED AND ORDERED FIRST, so the file in another record order, the
                              # superset the taxa were cut from (evidence(subset=), from_fasta(taxa=))
                              # -- even one whose OTHER records are ragged -- verifies the same
                              # certificate, and a counts mapping stands for the certificate's four taxa
                              # under the names it records; a taxon the data does not carry, or a Dataset
                              # read under another alphabet than an earlier certificate's producer used,
                              # is a DatasetArgumentError (a ValueError) naming the unlock, px.compare's
                              # result mapping or any other non-certificate a TypeError -- refusals of
                              # the argument, never a failed certificate; recompute= is 'auto' | True |
                              # False and strict= a bool
# two modes.  recompute='auto' (default): every value is recomputed inside the
# verifier's own envelopes (computed from the dataset and the certificate's
# LABEL, never from a cost field the certificate carries); beyond an envelope
# the value check is a NAMED skip ('UNVERIFIED beyond the recompute envelope')
# and ok can be True with the value unverified -- the skip says so; recompute=True
# closes it by re-running the lane up to the verifier's named ceiling.  The stage-2
# v1 box path (box_path='v1') has no exact reference: under 'auto' its value is the
# NAMED skip 'UNVERIFIED in this mode: the v1 box-path value is re-run only under
# recompute=True', and recompute=True REPRODUCES the pinned engine at the
# certificate's pinned point to the certificate's own round count (its leaf
# witness; the clock and the budget field are never read; the cost is capped by
# the ONE leaf ceiling the front door's v1 lane shares), the whole enclosure
# compared endpoint for endpoint, both endpoints, EXACTLY (tolerance 0: the
# reproduction is bit-deterministic).  The one
# exception is stated: an R3 point (or R3 adequacy pass) whose budget is above
# the reproduction ceiling FAILS by name under 'auto' (the budget is part of
# the claim -- its error bound is indexed by it), recompute=True reproduces it.
# strict=True is the mode with NO opt-out: ANY skipped check anywhere in the
# certificate tree (a value not recomputed, a dataset not given, recompute=False,
# an engine absent on this install -- in the certificate or inside any embedded
# leg of a compound) makes ok=False BY NAME ('strict mode ... value not verified',
# the skipped checks listed); a row typed INFORMATIONAL at its emit site (a check
# not applicable to the certificate's shape that leaves no value unverified: a
# non-R1/R1 comparison claims no exact ratio to recheck, a zero-site prior
# predictive names no dataset) is not a refusal, so honest R3/R3 comparisons,
# comparisons of stage-1 R2 legs, R0 and prior-predictive certificates verify
# under strict.  By design a certificate carrying a stage-2 v3 leg (its
# partition identity is declared, not re-run) or a free-kappa leg (its per-box
# bounds are read; the exact oracle runs only within its work ceiling, which
# the default partition exceeds on four or more sites) does NOT verify under
# strict on any install: those rows are values the verifier did not reproduce.
# The same holds for a user plug-in R3 point ('plugin:<name>': no shipped lane
# reproduces it; a shipped lane relabelled as a plug-in -- engine.zoo present,
# or <name> a shipped base label -- is refused by name) and for a stage-2 v1
# enclosure under recompute='auto' (reproduced only under recompute=True): a
# non-strict verification of these kinds binds their labels, containment and
# structure but not the value, so VALUE verification of a user plug-in, a
# stage-2 v3 or a v1-under-auto certificate REQUIRES strict=True (it refuses
# them by the named skip) or, for v1, recompute=True.
# Nor does ANY compound that reads a between-model or between-topology
# quantity off an UNGRADED R3 leg (a leg at a budget rung the seed-sweep
# record does not grade, on a lane / mode it does not sweep, or on a request
# outside its regime -- a caller prior included -- decided by the verifier
# from the pin-held record): a model comparison's log
# Bayes factor, a PAIL row's deltas, a PAIL marginal, a topology sum /
# posterior -- one law, strict refuses each by name (an ungraded float carries
# no error bound; the verifier's own error-bound row says which legs); nor an
# R3-adequacy table whose effective sample size lies below
# router.R3_ADEQUACY_ESS_MIN (its MC standard errors are not converged).
# An R3 point (and an R3-adequacy table) is a SEEDED REPRODUCTION under the
# ONE float law (SPEC 'The float law'): recomputed on the verifier's own
# build and held to a bound B the verifier DERIVES from the site count, the
# state count and the pairwise reduction depth of the budget (ceil(log2 n) +
# 16: B grows with log n, 1.4e-13 nats at budget 1e7, N = 1) -- never to a
# field the certificate carries about itself (the recorded capability
# snapshot is printed in the row, read by nothing; a 3e-10 relative nudge of
# an R3 POINT fails by name on every cell of the cross-build matrix, budgets
# from the floors to router.R3_BUDGET_MAX, the producing build included; for
# an R3-ADEQUACY table the bound is per row kind and RELATIVE to the site
# count -- 2B x |p| on a predictive, 2B(se + p) on an MC standard error, 4B on
# the ESS, with B linear in N (SPEC 'The float law') -- so what a given
# relative nudge shows depends on N and on the row: a nudge above the row's
# bound fails by name, one inside it verifies, by construction).
# DISCLOSURE facts are the VERIFIER's own rows (SPEC 'Verifier-stated
# disclosures'): whether an R3 leg is ungraded, whether an adequacy table's
# ESS is below the floor, which legs leave a compound without an error bound
# -- stated on every certificate from the shipped table / the verifier's own
# re-run; a certificate claim contradicting the fact fails by name, an absent
# claim changes nothing, and nothing is keyed on the recorded engine sha, the
# suite label or the notes.
# A consumer that must never accept an unverified value passes strict=True with
# the dataset (and recompute=True where the cost is acceptable).  A request
# the front door accepts verifies under recompute='auto' (strict=False), the
# precision ceilings and the budget floors being one constant each, shared by
# both -- with ONE exception by design: an R3 point OR a labeled R3 adequacy
# pass at a budget above the verifier's reproduction ceiling
# verify.RECOMPUTE_BUDGET_MAX = verify.RECOMPUTE_ADEQUACY_BUDGET_MAX (300000;
# the front door accepts up to router.R3_BUDGET_MAX) is refused by name under
# 'auto' and strict and reproduces only under recompute=True (you pay the cost).
# On a COMPOUND the report's n_skipped counts the named skips INSIDE its legs
# too (an R2 leg's value recompute skipped on a host without python-flint):
# ok True with n_skipped > 0 means a value somewhere in it was not verified
# here, and the aggregate row of that leg lists the skipped rows.
px.verify_certificate(rep.certificate, dataset=ds, strict=True)
# a certificate names the package version that emitted it (suite_version);
# the verifier reads certificates of every FORMAT it knows (SPEC, 'The
# certificate-format window': each kind's format is identified by the
# earliest suite version whose certificates of that kind this verifier
# reads; an R2 certificate's format is bound by the RECORDED engine identity
# -- the engine sha through the pin table, never the certificate's own
# label).  A certificate whose kind's format predates the window is refused
# BY NAME as a version gap ("re-emit"), never as a tamper -- the window is
# read before the schema, so the gap is the only failed check; a
# later-package or non-version suite_version ('phyloexact-X.Y.Z', ASCII
# decimal integers) is refused by name too; inside the window the label is
# purely INFORMATIONAL -- no row reads it for a verdict (an honest
# certificate relabelled to an earlier version inside the window verifies
# with verdicts identical row for row: gate V36)
px.capabilities()             # the import-time hardware/software probe
px.validate()                 # self-certification suite -> VALIDATION_REPORT.json (in the cwd;
                              # a read-only cwd is refused by name up front -- pass report=PATH)
px.validate(gates="V1,V24")    # a named subset: one comma string or a list; callable again after use
                              # (gates=24, 'v24', '24' and numpy integers all read as 'V24'; an
                              # unknown id is refused by name where the run starts)
```

THREAT MODEL (the verifier, `px.verify_certificate`).  The certificate
verifier serves honest use: it reproduces the certified quantity from the
dataset and the shipped engines and it catches honest mistakes and
accidental corruption of a certificate, a receipt or an install. It is not
designed as a security boundary against a deliberate forger who can write to
the certificate, the receipts, the repository or the interpreter's
environment; the structural rules above (no verdict keyed on a field the
certificate carries about itself; reproduction exact or within a derived
bound; every skip named) are the design discipline that keeps honest
verification meaningful, not a claim of tamper-proofness. The same scope
holds for the HILL sidecar checkers (`python -m phyloexact.hill.verify_cert`
and the H2 ceiling re-check): they bind a scan's outputs to the caller's own
witness and catch honest corruption; they are not a boundary against a
writer of both files.


Certificates of an earlier FORMAT (the honest-use requirement: a
certificate a previous version of this package emitted must keep verifying
while its kind's format is unchanged).  A certificate inside the window
verifies under this verifier exactly as a freshly emitted one does, in
EVERY `dataset=` form (the Dataset, the FASTA path, the rows / counts
mapping, a reordered mapping, a superset with a ragged extra record): an
engine sha the pin table has since superseded by a text-only or non-value
code change is ACCEPTED through the pin table's append-only history with
the verdict naming it ('verified against superseded pin <sha>, superseded
<date> by a <class> change'), never 'tampered'; a displayed text an earlier
format spelled differently (a stage-2 v1 box-path certificate's refusal
note inside `method` rather than `notes`; a compound's own dataset block in
the supplied-rows form) is read under the field set it carries, never off
the suite label; an R3-adequacy table verifies in the frame it was produced
in (the reproduction row says which frame reproduced it).  The strict /
`recompute=True` rules are the same as for a fresh certificate: an
enclosure kind's flint-only rows are named skips without python-flint,
which strict refuses by design; a box-path value or an exact adequacy
window above the automatic recomputation ceiling reproduces under
`recompute=True` only, so its strict verdict needs it; a free-kappa R2
certificate verifies non-strict and is refused under strict by design (its
per-box bounds are read, not reproduced).  A certificate whose kind's
format CHANGED since it was emitted must be RE-EMITTED: it is refused BY
NAME on the version-window row (the only failed check; never a tamper) --
a model-comparison or model-grade compound of a format before the
proper-prior headline, and EVERY R3 point of a format before the current
estimator (multi-start pilot over the modes and their symmetric images, a
deterministic mixture proposal, a replicated importance stage whose spread
every certificate carries), with every compound embedding one (a topology
sum, a PAIL row, a model comparison with an R3 leg: the leg's window row is
carried up to the compound's aggregate row by name).  In a COMPOUND over
such legs the failed rows are exactly the legs' aggregate rows; the
compound's own rows that would READ the legs' grading (per-leg and
propagated error bounds, the error-bound disclosure) are ONE informational
row naming the window -- never a mismatch against this package's
calibration record.  Legacy-format fixture certificates of both cases ship
under `pins/cert_format_0_1_0` and `pins/cert_format_0_2_0` (sha-pinned,
with provenance records) and gate V36 holds the verifier to exactly these
verdicts on every install.

`BetaPrior` is `certified_evidence.BetaPrior` from the pinned estimator
package, exported as `px.BetaPrior` (resolved through the pin layer on
first access; `px.lanes.r3._ce().BetaPrior` is the same class); `prior=`
is an R3 option of the
JC and K2P lanes at estimator mode `v2` and is refused by name anywhere
else -- at mode `'survey'` too (the lockstep quartet engine, JC-only,
integrates the banked uniform prior only) -- the certificate's prior
string then describes that prior with its exact parameters
(`prior_parameters`), and the verifier reproduces the point under it.
`mode=` is one of the pinned estimator's served modes (`'v1'`, `'v2'`,
`'survey'`); a survey certificate's estimator record carries the survey
engine's own form (topology, taxa, tree; no model key), and the verifier
binds each record by its mode's form. On an n-taxon JC69 request the prior is broadcast to the estimator's own dimension, one coordinate per edge of the unrooted tree (2n-3: 5 on a quartet, 7 on five taxa), and the certificate records exactly those parameters; on a PAIL marginal or row, a model comparison or a grade, a K2P leg under `prior=` keeps the mech domain's total prior mass (2/3)^5 (the Beta density is proper on the estimator's cube; the domain's Lebesgue measure is not), the rule every compound and the verifier share.

Models: `'JC69'`, `'JC-SR4'` (amino-acid rows SR4-recoded on entry; the
certificate's `N_used` is the recoded rows' usable-site count, with the
recoded sha recorded),
`'JC+R'`/`'JC+R<r>'` (integer-rate JC mixtures, exact at micro scale within a
measured envelope and certified enclosures to N ≤ 75 at r = 2 — see
`MODELS.md`), `'K2P'`
(mech domain default), `'K2P-rect'` (explicit opt-in; unphysical certification
rectangle, Z may legitimately be negative), `'K2P-gate'` (JC-projection),
`'K3ST'` (three-substitution-type; exact at micro scale, N ≤ 5 measured, on
the physical domain by default) and `'K3ST-rect'` (explicit opt-in
rectangle),
`'GTR+G'`, `'HKY85'`, `'GTR+Gamma4-Yang'`, `'HKY85-free-kappa'` /
`'HKY85-free-kappa-mlpi'` (the free-κ R2 enclosure, π = 1/4 or the ML
point; R3 runs the plug-in of the same model), `'GM'` (general Markov;
its R3 route is WITHHELD in this release -- refused by name, see below),
or `px.PlugIn(loglik_fn, d, name=...)` (the name rides the certificate's
model line as `plugin:<name>` and must be the plug-in's OWN: a shipped
lane's label such as `'HKY85'` or `'JC69'`, a name whose first word is one
(`'K2P +I'`), or an empty / blank-padded name is refused BY NAME at
`px.PlugIn(...)` itself -- the rule the verifier applies to that line, so
every name the constructor accepts verifies; `'my HKY85'`, `'K2P+I'`,
`'covarion-JC'` are fine).
Three worked, tested R3 plug-ins ship under `examples/` — a two-state
covarion switch on JC69, a two-profile CAT mixture, and a multispecies-
coalescent quartet likelihood integrated over the gene tree by quadrature —
each a `px.PlugIn` with its declared priors, its reduction identities and
its pilot receipt (`pins/frontier_measure/FRONTIER_PILOTS.json`, checked by
gate V36; `MODELS.md`, gate V35); run one with
`python3 examples/covarion_plugin.py`.
`MODELS.md` is the model registry contract; `SPEC.md` is the package spec;
`AMBIGUITIES.md` records every conservative reading taken where the spec is
ambiguous; `GM_CORRECTION_CONTRACT.md` is the GM lane's binding validity
envelope.

## Datasets: the one reader, alphabets, record order, JSON

ONE READER.  Every FASTA the package reads -- `px.Dataset.from_fasta`, the
quintet front door `px.quintet.adjudicate`, the large-scale rung's
`px.hill.ceiling.pattern_counts_from_fasta` -- goes through one parser
(`phyloexact/fastaio.py`): UTF-8 with or without a byte-order mark; a bare
`>` header, text before the first header, a record NAME that occurs twice
(the second record would otherwise silently replace the first) and a file
with no records are refused BY NAME, whitespace of every kind inside a
sequence line (spaces, tabs) is dropped, and sequences are upper-cased.
`from_fasta(path, taxa=[...])` applies the `taxa=` subset BEFORE the
equal-length check (a ragged record outside the subset does not abort the
read), names a missing taxon together with the records the file does hold
(`MissingTaxaError`, a `ValueError` that is also a `KeyError`), and names
the records and lengths of an unequal-length set.  ONE COUNT VALIDATOR
(`fastaio.count_value`) reads every pattern count the package accepts --
`Dataset.from_counts`, the large-scale rung's `px.hill.sup_ceiling_from_counts`:
an int, an integral float / Fraction / Decimal (`10.0`), or a decimal-integer
STRING as a CSV reader hands it (`'10'`, `' 2 '`) is the integer; a
fractional (`2.5`), negative, boolean or non-numeric count is refused BY
NAME, never truncated.  ONE KEY NORMALISER (`fastaio.merge_count_keys`, re-exported by `dataset`)
reads the keys at both doors: `Dataset.from_counts` and
`px.hill.sup_ceiling_from_counts` SUM the counts of keys that coincide
after normalisation (`'AAAA'` and `'aaaa'`, `'ACGU'` and `'ACGT'` on a
nucleotide quadruple table; case only on the hill door's general pattern
tables): two spellings of one pattern are one pattern at every door, never
an overwrite and never two rows of one ceiling.  A table is a NUCLEOTIDE
QUADRUPLE table only when EVERY key is four plain A/C/G/T(U) letters: ONE
key carrying a gap or an ambiguity code (`'AA-A'`, `'AAAN'`) is refused by
name at `Dataset.from_counts` and makes the whole table a general pattern
table at the hill door (every key a row, case-folded only -- `'ACGU'` and
`'ACGT'` are then two rows and the odd key a ninth site), so drop such keys
(their columns are missing data under the convention) before the call; and `from_counts`' `taxa=`
(like `from_rows` / `from_fasta`) refuses a list naming one taxon twice.

ALPHABETS.  A sequences dataset carries an `alphabet`, `'nucleotide'` or
`'protein'`, detected from the letters (a letter outside the IUPAC
nucleotide set `ACGTUNRYKMSWBDHV` and the gap characters makes the rows
protein) or stated by the caller (`from_fasta(..., alphabet='protein')`,
`from_rows(..., alphabet=...)`) -- state it for a peptide that happens to
use nucleotide letters only, and for a nucleotide file carrying a stray
NON-letter (a digit, a pasted position marker): detection reads any
character outside the IUPAC nucleotide set and the gap characters as
'protein' (the rows then have no usable SR4 site and a nucleotide model
refuses them by name as protein rows), while the large-scale rung's FASTA
door under its declared nucleotide alphabet drops that column as missing
data -- `alphabet='nucleotide'` stated at `from_fasta` / `from_rows` gives
the Dataset door the same reading (the digit's column dropped, `N` the
usable count).  The certificate RECORDS the reading in its dataset block
(`dataset.alphabet`: 'nucleotide' | 'protein', declared or detected) and
`dataset_sha256` carries it where it changes the dataset (SPEC, THE DATASET
HASH: a protein dataset's hash input has an `alphabet` line, a nucleotide
dataset's the bare form), so `px.verify_certificate(cert, dataset=<path or
mapping>)` re-reads the file under the recorded alphabet and reproduces the
certificate's N; a Dataset object read under the other alphabet fails the
'dataset block alphabet' row by name, and a certificate whose recorded
alphabet contradicts its own rows (the rows reproduce `dataset_sha256` only
when read under the other alphabet) fails a row that says exactly that.
Normalisation is keyed on the alphabet: `U`
is uracil and becomes `T` in NUCLEOTIDE rows only; in PROTEIN rows `U` is
selenocysteine and is kept (the SR4 recoding then treats it as it treats
any residue outside the four SR4 groups: not a usable site), so `'JC-SR4'`
never sees a selenocysteine rewritten into a threonine.  The large-scale
rung's doors (`px.hill.pattern_counts(..., alphabet=...)`, the FASTA and
partitioned ceiling doors) pass their declared alphabet through ONE gate
(`hill.ceiling.normalize_alphabet`): under a NUCLEOTIDE alphabet -- every
declared letter an IUPAC nucleotide letter -- uracil and thymine are ONE
state, so the rows' `U` is read as `T` AND a declared `U` admits `T`:
`alphabet=b'ACGU'`, `b'ACGT'`, `b'ACGTU'` and `b'acgu'` (lower case is
normalised) all count the same columns of an RNA alignment and give the
DNA-spelled alignment's ceiling exactly.  The argument takes the SAME two
vocabularies the Dataset door knows and keeps them apart: a STRING is an
alphabet NAME -- `'nucleotide'` (also `'dna'`, `'rna'`, and the bases
spelled out `'ACGT'` / `'ACGU'`: the four bases, U read as T) or `'protein'`
(also `'aa'`, `'amino'`: the twenty amino-acid letters); the Dataset doors
(`from_fasta` / `from_rows`, `alphabet=`) accept exactly the same names
(one table, `dataset.ALPHABET_NAMES`), so
`pattern_counts_from_fasta(p, alphabet='nucleotide')` counts exactly the
columns `Dataset.from_fasta(p, alphabet='nucleotide')` counts, and an
unknown name is refused by name -- while an explicit STATE SET is spelled
as bytes (`b'ACGT'`), a set, a list or a tuple of letters (never a word:
`'DNA'` is the name, not the three states D, N, A); the certificate's
convention block records the declaration (`alphabet_declared`), the states
used and `U_folded_to_T` from the decision actually taken; under a protein
alphabet `U` stays selenocysteine; a declared state must be a LETTER (a gap
`-` or a stop `*` declared as a state is refused by name: gaps are the
missing-data convention's, not an alphabet's).
An alignment with NO usable column (every column dropped
under the missing-data convention) is refused BY NAME at `px.hill.
sup_ceiling` exactly as an empty count table is at `px.hill.
sup_ceiling_from_counts` ('no usable site, so no ceiling is certified (an
empty-product Z = 1 is never emitted)') and as the evidence doors refuse it.
`px.hill.sup_ceiling_partitioned` VALIDATES its `parts` by name (a range or
index past the alignment's columns, a repeated index, OVERLAPPING parts --
a column scored twice is no ceiling -- each a `ValueError` naming the part;
columns may be left unselected; an index or a range bound is any true
integer -- numpy integers from `np.where` / `np.arange` included, read by
the package's ONE integer reader `hill.ceiling.as_index`, the same reader
`seed=` and `px.validate(gates=)` use -- while a float or a bool is refused;
`parts` may be any iterable of the pairs, a generator / `zip` / `map`
included: it is materialized once), lets a part with no usable column under
the convention contribute the factor 1 with `N_used` 0 stated in its row
(the pooled and the partitioned doors then agree), and refuses only an
alignment with no usable column in ANY part.
THE ALPHABET LAW HAS ONE GATE
(`px.alphabet_gate`, `dataset.alphabet_gate`) and EVERY door that reads site
patterns passes through it -- `px.evidence`, `px.compare`,
`px.compare_models`, `px.decidability`, `px.pail_evidence`, `px.pail_row`,
`px.check_adequacy` (a Dataset, a counts mapping or a FASTA path alike: the
path door IS the Dataset door), `px.grade_model` -- with the dataset's own
pattern accessors (`raw_pattern_counts`, `fold_counts`, `stats`) as the
backstop: a PROTEIN dataset has NO nucleotide site patterns (its A / C / G
/ T letters are Ala / Cys / Gly / Thr; `ds.N` is 0 and its length is
`ds.L`), so every nucleotide model, the R0 tie statement
(`px.decidability(ds)`) and the saturated references REFUSE it BY NAME
(`px.AlphabetError`), and a recoded model (`'JC-SR4'`) recodes it on entry
-- `px.decidability(ds, model='JC-SR4')` states the R0 ties of the
SR4-recoded rows, the same rows `px.compare(..., model='JC-SR4')` computes
on, so a tie it certifies is never contradicted by that comparison.
`'JC-SR4'` refuses a nucleotide dataset by name (pass `alphabet='protein'`
when detection cannot tell).  The recoder is public: `px.recode_sr4(ds)`
returns the SR4-recoded rows (AGNPST|CHWY|DEKQR|FILMV -> ACGT) as a
nucleotide Dataset -- the route to a door that serves no recoded label
(`px.check_adequacy(px.recode_sr4(ds), topology, 'JC69')`, the adequacy of
JC69 on the recoded rows, whose sha256 the table then carries; every door
that serves no recoded label -- `px.check_adequacy` on every register,
`px.grade_model` -- names this recoder in its refusal).  `px.check_adequacy`
is QUARTET-ONLY on every register (its routes condition on the 4-taxon
site-pattern classes): a dataset of another taxon count is refused BY NAME
before any lane runs, with the unlock `taxa=[four of its taxa names]` (the
rows re-read for exactly those four; a Newick over them or a split key then
names the topology).

RECORD ORDER.  The number never depends on the order of the records in
the file.  The exact registers are order-free by construction (the
sufficient statistic is a multiset of site patterns); the R3 estimator
lanes (JC69 at every mode, K2P, the zoo plug-ins, the H1 window scan) run
in ONE canonical frame -- taxa sorted by name, the topology re-expressed
in that frame -- so the same labelled quartet in any record order gives
the same certificate bytes for logZ at the same seed and budget (gate V5
holds four record orders to identical logZ; a COUNTS dataset of the same alignment --
`Dataset.from_counts(ds.raw_pattern_counts(...))` -- hands the estimator its
15-class fold vector where a sequences dataset hands its rows, so the two
spellings of one alignment can differ in the last bits of the estimate at
the default mode: one alignment, two floating-point summation orders, both
inside the stated error figure); the labeled (R3) ADEQUACY
route runs in the same frame (`lanes.r3.adequacy_r3_canonical`, the one
function the producer and the verifier's seeded re-run call): its
site-pattern table, MC standard errors, ESS and discrepancy D are the same
numbers in every record order (gate V14), the table's pattern strings
expressed back in the caller's split-reading order.  The certificate's
`taxa` list and topology key stay in the caller's frame; the canonical
frame is internal.

JSON CONVENTIONS.  Every certificate and report the package's front doors
write, and the battery's `VALIDATION_REPORT.json`, is RFC 8259 JSON that
any standard reader parses: exact rationals are decimal strings (`"num"` /
`"den"`, or `"p/q"`); an infinite float view is the string `"inf"` /
`"-inf"` (no `Infinity` token; seven PINNED files shipped byte for byte from
earlier arithmetic do carry bare `Infinity` tokens (and `-Infinity`; one a
`NaN`), none of them RFC 8259 -- the two measurement receipts under
`pins/r2_measure/`, three of the legacy-format certificate fixtures under
`pins/cert_format_0_2_0/` (the two stage-2 v1 box-path certificates and the
free-kappa certificate),
`pins/phylo_r2_enclosure/GATE_RESULTS_V3.json`, and (`NaN`)
`pins/parity/banks/FINAL_TABLE.json` -- read them with Python's
`json`, which accepts the tokens; and the measurement instrument
`scripts/r2_measure.py`, whose shipped bytes those receipts bind, writes
its OWN wrapper fields `interval` / `width_nats` of a one-sided leg with the
same bare tokens when re-run -- the certificate it embeds is RFC 8259; read a
re-measured receipt with Python's `json` too); an INTEGER above 2^53 in magnitude
(an R0 certificate's `n_topologies` = (2n-5)!! from n = 18 on, a
stabilizer order) is written as a decimal STRING so a float-only JSON
reader cannot round it -- the verifier reads the string or a bare integer
alike and compares as integers.  Exact integers are written at any
length in sub-quadratic time (`phyloexact/bigint.py`: divide and conquer
in exact decimal arithmetic; the interpreter's int-to-str digit limit is
never in play), so the large-scale rung's sup ceiling at 10^6 sites (a
6-million-digit denominator) is written as readily as a quartet's.  ONE
digit ceiling governs what a CERTIFICATE may carry: `px.verify_certificate`
parses at most `certs.CERT_RATIONAL_DIGITS_MAX` (200000) digits per integer
and refuses a longer one by name, and the producers share the constant --
`px.grade_model`, whose exact saturated references carry about N log10 N
digits, REFUSES BY NAME an alignment whose references would exceed it
(above `certs.digit_ceiling_sites()` = 43150 sites; the refusal names the
predicted digit count and the route that serves the ceiling at that scale,
`px.hill.sup_ceiling_from_counts`, whose checker is the recomputation)
rather than emit a certificate the verifier would refuse to parse.

## The R0 register for any taxon count up to 32

`px.decidability(ds, topology=None)` computes, for every dataset with at
least four and at most `router.R0_N_TAXA_MAX` = 32 taxa (a larger set is
refused by name naming the ceiling: the verifier recomputes the stabilizer
chains only inside it), the stabilizer of the site-pattern multiset under taxon
permutations in three registers — `raw` (no base relabelling: ties hold for
every leaf-exchangeable model, GTR, CAT and K3ST included), `folded_k2p`
(columns identified up to the ts/tv-preserving base relabellings D4:
K2P-class models, JC69 included; not K3ST, whose two transversion rates
D4 exchanges) and `folded` (up to all 24 base relabellings:
JC / Neyman-k) — each a subgroup of the next. The stabilizer chain is
computed by invariant refinement and partition backtracking (the
partition-backtrack scheme of Leon 1991 and the individualization–refinement
of McKay's nauty, McKay & Piperno 2014, specialized to multiset stabilizers);
S_n is never enumerated. Two topologies in one orbit of
a register's group have identical evidence under every model and prior in
that register's class: a theorem, no arithmetic. The certificate carries
each group as generators + order (elements listed up to order 720), the
chain identity |G| = Π(orbit sizes) it was found through, the taxon
invariant classes that confined the search, and the topology orbits: every
orbit explicitly for n ≤ 7 (3, 15, 105, 945 topologies), with the counted
identity |orbit| · |Stab_G(T)| = |G| per orbit and, at n ≤ 5, the forced
pairs in the shipped quartet / quintet keys; for n ≥ 8 the full set is
refused by name and `topology=` (a Newick string over the taxa names)
returns that topology's orbit, refused by name past `ORBIT_MAX` (the
certificate then states a proven lower bound on the orbit size). The
search never enumerates S_n (a stabilizer chain by invariant refinement and
partition backtracking; the completeness argument is the module docstring
of `phyloexact/lanes/r0_general.py`), and a search past its node budget is
refused by name rather than answered partially, from every front door
(`px.decidability`, `px.compare`, `px.evidence`), naming the unlock
(`phyloexact.lanes.r0_general.NODE_BUDGET`, read at call time).  COST OF
VERIFICATION.  The verifier does not trust the recorded chain: it rebuilds
the stabilizer from the certificate's own generators (Schreier-Sims) and
re-derives every orbit, so verifying an R0 certificate of a highly
SYMMETRIC taxon set (many identical rows: a group of order n! / k) costs
far more than producing it -- the rebuild grows geometrically with the
number of identical rows (at n >= 15 with most rows identical it runs for
minutes where the producer ran for seconds); an ordinary alignment (all
rows distinct or nearly) verifies quickly at every n <= 32.  The cost is
bounded by the ceiling (n <= 32, the group's order printed on the
certificate) and is the verifier's to spend; no number depends on it.

`px.compare(ds, A, B, model=...)` accepts quartet keys, quintet keys or
Newick strings over the taxa names (4 ≤ n ≤ `router.R0_N_TAXA_MAX` = 32)
through the same topology front door as `px.evidence`
(`px.canonical_topology`: a rooted or unrooted Newick becomes the
canonical split / quintet key, so `'((a,b),(c,d));'`, `'((a,b),c,d);'`
and `'12|34'` are one argument; a Newick with branch lengths, a leaf that
is not a taxon, a leaf named twice, an omitted taxon or an unresolved tree
is a `ValueError` by name -- the topology argument names a shape, the
evidence integrates branch lengths under the prior and reads none), invokes
only the registers the model admits (JC: all three; K2P: raw and
`folded_k2p`; GTR / HKY / zoo: raw; GM: none — the class fence), and
returns the R0 verdict with the witness permutation when the pair is tied;
otherwise it computes both evidences and their log Bayes factor -- on four
taxa on whatever lane the model routes to, on five or more taxa on the JC69
R3 estimator lane (the ONE evidence lane serving any taxon count n >= 4:
pruning on the unrooted tree the canonical key names, a labeled float-class
estimate whose certificate verifies like a quartet's; a dataset with fewer
than four taxa is refused by name at EVERY door before any compute --
`px.evidence` with any topology spelling or `'all'`, `px.compare`,
`px.compare_models`, the PAIL doors, `px.check_adequacy`, `px.decidability`
-- since three taxa have one unrooted tree and no split to evaluate) and
refuses by name under any
other model (every R1 / R2 lane and every other R3 lane is a quartet lane;
five taxa: `px.quintet.adjudicate` ranks the 15 rooted shapes exactly
under its banked budget policy -- the default pass at cap 25000 evaluations
per rival / 100000 per call, ONE retry at 75000 / 300000 iff that pass
ABSTAINS with two to four surviving rivals, the report's `policy` block
recording the caps used; `cap=` / `total_budget=` run that single pass. `cap=`, `total_budget=`, `nstarts=` and `seed=` are integers read by the package's one integer reader (an int or a numpy integer; a float such as `2000.5` or `2000.0`, `True` or `'2000'` is refused BY NAME before anything runs, as is an unknown keyword).
An ABSTAIN is read off the report: a rival on status `BUDGET` ran out of
box evaluations (not out of likelihood), and a long or strongly resolved
locus where every exclusion needs more than the cap's evaluations ABSTAINs
under the DEFAULT caps with many rivals on `BUDGET` -- the retry does not
fire above four survivors -- while a larger single pass (`cap=200000,
total_budget=1500000`, say) certifies it; the knob is the caller's, the
report's `box_evals_total` and per-rival `evals` say what was spent. With
`name_map=` the report adds `leader_newick_named` and
`surviving_newick_named` (the verdict's trees in the caller's record names)
beside the seat-labelled `leader_newick`; the report's `gap_policy` block
states the rung's missing-data convention -- a gap / N / ambiguity code is
MARGINALISED per tip and its column COUNTS in `L`, where the quartet doors
and the R0 statement DROP such a column -- with both column counts, so an
R0 forced tie on the dropped-column reading and the rung's ML ranking on
every column are read as answers to different questions, never as a
contradiction (MODELS.md, 'Missing data'); a quartet of the taxa: `subset=`); `subset=` and every `taxa=` take an ORDERED sequence -- a list, a tuple, a numpy array of names, a dict's keys -- because the split key `'12|34'` is read in that order; a `set` or `frozenset` is refused BY NAME (its iteration order is the interpreter's string-hash order, so the same call would name a different tree from run to run);
`register='R0'`
forced on a pair the stabilizer does not tie is refused by name, since R0
carries no evidence values.  A RECODED model (`JC-SR4`) decides the tie on
the SR4-recoded rows -- the rows both evidences are about, never the
amino-acid rows' accidental A/C/G/T columns -- and the R0 certificate
discloses the recoding (`dataset.recoding`; the verifier recodes the
supplied rows itself); every recoded route recodes BEFORE any site count
is read, so an amino-acid alignment with no all-ACGT column computes. A forced-tie verdict embeds the witness in the R0
certificate it returns (the `forced_tie` block: register, the two
topologies, the witness, the model compared). `px.verify_certificate`
recomputes every claim of an R0 certificate from its own fields
(Schreier–Sims closure of the generators with the chain orbit sizes
recomputed, every orbit re-closed, the orbit-stabilizer identity checked as
arithmetic on every row and |Stab_G(T)| recounted over the group enumerated
from the generators up to `GROUP_ENUM_MAX` — a named skip beyond it — pairs
against orbits, a refused orbit's proven lower bound recomputed, the witness
a group element carrying A to B under a register the compared model admits,
and every label — model, prior, base group, register statement, invariant
description, action convention, refusal texts — bound by exact equality to
the lane's constants) and, with the dataset, recounts every generator and
the witness, recomputes the invariant classes, brute-forces S_n at n ≤ 6,
re-searches at n ≥ 7 and re-runs the pinned quartet / quintet engine at
n = 4, 5; run summaries (`search_nodes`, `wall_seconds`) are named as
unverified. Gate V33 plants the groups and the tampers.

## The R2 register: what it needs and what it delivers

R2 (certified enclosures, arb ball arithmetic) needs `python-flint`
(`pip install python-flint`); without it every `register="R2"` request
refuses by name and says so. With it: JC69 quartets deliver two-sided
enclosures by the stage-1 tensor Gauss–Legendre identity (widths 1e-35
nats; the node grid has ceil((N+1)/2)^5 points, so the wall grows with the
fifth power of the site count -- short quartets are quick, the top of the
lane's envelope N <= `router.R2_JC_N_MAX` is not; no wall figure is quoted
without a receipt); the JC+R integer-rate mixtures (`'JC+R'`, `'JC+R<r>'`)
deliver two-sided enclosures by the same identity extended with the exact
Dirichlet weight integral (`lanes.jcr_r2`, rigor note
`phyloexact/lanes/RIGOR_JCR_R2.md`: tensor-GL with ⌈(rN+1)/2⌉ nodes per
branch axis, the weight simplex in stick-breaking coordinates, the last
stick integrated exactly in `arb_poly`), well beyond the exact micro
register (N ≤ 8 at r = 2): ask by name (`register="R2"`) or with
`target="enclosure"`, any r within the grid envelope N ≤ 75 at r = 2,
N ≤ 28 at r = 3, N ≤ 15 at r = 4 (the refusal beyond it names N, r, the
grid and the cutoff). Measured on prefixes of the tRNA-Gln quartet
(the shipped receipt `pins/jcr_r2_measure/JCR_R2_MEASURE_ladder.json`,
sha-pinned in `lanes/_pins.py`, emitted by `scripts/jcr_r2_measure.py` on
the committed package with its PRODUCER block and shipped by
`scripts/ship_r2_receipts.py`; gate V36 reads it through the pin layer
and verifies every certificate it embeds; the full table is in
`MODELS.md`): r = 2 at N = 30 (relative width 9.5e-33, certified
ln Z −138.22814242700615577796715969399445 ± 9.53e-33); r = 3 at
N = 16 (1.6e-35); r = 4 at N = 8 (4.1e-36); r = 1 at N = 68, the full
quartet (1.8e-35); the exact micro value is
contained wherever that register reaches (r = 2 at N = 8, r = 1 at
N = 14) and r = 1 reproduces the JC69 stage-1 enclosure endpoint for
endpoint. The cost is the branch grid, (N+1)^5 points at r = 2, so a
tRNA-size window at r = 2 is a multi-process run rather than an
interactive one; the battery's parity tier (`--parity`, gate V32) runs
r = 2 at N = 60 and on the full tRNA-Gln quartet (N = 68) and r = 3 at
N = 16 live, with their widths printed. GTR+Γ4 at the engine's pinned point, and the zoo models
HKY85 and GTR+Γ4-Yang at the rationalized maximum-likelihood point of
their substitution parameters (`lanes.zoo_r2`, fit → exact rational
point → certified subdivision over the five branch lengths), deliver
stage-2 enclosures by the v3 box path (`lanes.r2v3` driving the
sha-pinned `pins/phylo_r2_enclosure/enclosure_v3.py`: second-order
centered forms integrated exactly per axis, log-u charts on deep columns,
corner-monotone positivity, and the exact-Fraction partition identity
checked at assembly; `RIGOR_V3.md` beside it). Every stage-2 route (HKY85
by either box path, GTR+G, GTR+G4-Yang, a caller `pinned_point=` -- the JC
limit included -- and their legs inside `px.compare_models`) integrates the
USABLE columns only, by the package's one missing-data convention: a column
carrying a gap or an IUPAC ambiguity code in any row is dropped and the
certificate's `dataset.N_used` states the count, exactly as the stage-1,
free-kappa, exact and estimator lanes do. The label follows what the
computation closed within its budget (`minutes=`, `procs=`): `R2` when
the certified lower endpoint is positive, `R2-one-sided` (a certified
upper bound) when it is not; the certificate records the budget, the
pinned point, the box path and the partition gate. Read `rep.interval`
(ln Z_lo, ln Z_hi), `rep.width`, `rep.error_nats` and `rep.one_sided` on the
report: the interval's floats are DIRECTED views of the certificate's EXACT
endpoints (`phyloexact.logview`: high-precision decimal logarithms, the
lower double moved toward -inf and the upper toward +inf, each within two
ulps of the true logarithm), so `lo <= ln Z_lo <= ln Z <= ln Z_hi <= hi`
holds for the floats ALWAYS, and `rep.error_nats` is that float interval's
width (so `|x - ln Z| <= error_nats` for every x in it); the exact endpoints
are `certificate["enclosure"]["Z_lo"]` / `["Z_hi"]`, and the certificate's
own `logZ_lo_float` / `logZ_hi_float` are the same directed views (a
certificate an earlier package wrote carries libm views, ulps inside on
either side: the verifier names them on an informational row and the
report's interval is directed from the exact endpoints regardless). An R1
report's `.interval` is `(ln_down(Z), ln_up(Z))`, at most two ulps wide,
enclosing the exact ln Z, and its `.logZ` is the double nearest the exact
ln Z (`ln_nearest`), inside that pair; a topology sum's `.interval` and
`.logZ` obey the same laws on the exact interval sum / exact total.
The box path is a keyword of `px.evidence`: `box_path="v3"` (the
default, above) or `box_path="v1"` — the plain matrix-exponential
subdivision of the sha-pinned `enclosure.py`, start-method neutral, no
partition gate (the certificate says `box_path: "v1"`); it applies to
the stage-2 models (`'GTR+G'`, `'HKY85'`, `'GTR+G4-Yang'` at
`register="R2"`) and any other value, or `"v1"` on a request the router
does not serve at stage 2, is a `ValueError` by name. `verbose=False`
(the default) captures the pinned engines' progress chatter into a log
under the package scratch directory (kept with
`PHYLOEXACT_KEEP_R2_LOGS=1`, else removed after assembly) so a library
call prints nothing; `verbose=True` leaves stdout alone.
The zoo's R2 route also takes a point the caller pins instead of the
ML fit: `px.evidence(ds, "12|34", model="HKY85", register="R2",
pinned_point={"kappa": "1", "pi": ["1/4", "1/4", "1/4", "1/4"]})` (for
`'GTR+G4-Yang'`: `{"s": [six rationals], "pi": [...], "alpha": "..."}`;
ints, Fractions and `"a/b"` strings, exact; refused by name on any other
route or with a malformed point). The certificate's `pinned_point` block
then says `pinned_by: "caller"` and carries no `ml_fit`; the model
description names the point and who pinned it. One caller-pinned point is
one model for every topology, so `topology="all"` with a zoo model at R2
delivers under `pinned_point=` (the fitted case stays refused by name:
three ML points would be three models). A point pinned AT the JC limit
(κ = 1, π = 1/4) has an exact reference, and `px.verify_certificate` runs
the containment cross-check against the exact JC69 value there.
The measurements of record ship under `pins/r2_measure/` (sha-pinned
receipts emitted by `scripts/r2_measure.py`, and the long-run assembly
receipts by `scripts/ship_long_run_assembly.py`, on the committed package,
each with its PRODUCER block: git head, branch, a clean-tree flag with
the dirty file list when any, engine pins, dataset counts and sha,
stamps, the platform string -- never the producing host's name; gate V36
reads them through the pin layer, checks the producer block and every
leg's summary against its embedded certificate, and verifies every
certificate they embed, the JC-limit leg's included): on the battery's
12-site quartet, at the first receipt's budget, the HKY85 form at its JC
limit (κ = 1, π = 1/4, pinned by the script through `pinned_point=`)
closes two-sided and contains the exact JC69 value and the HKY85 pinned
point closes two-sided as well, while the GTR+Γ4-Yang pinned point
(NCAT = 4) and the engine's own GTR+Γ4 point are one-sided; at the
second receipt's smaller budget only the JC limit closes (still
containing the exact value) and the other three are one-sided. The leaf
count a run reaches, recorded in every receipt, is the objective record
of what the host delivered, and the label law reports whatever closed. The third receipt
(`R2_MEASURE_long_assembly_12site.json`, emitted by
`scripts/ship_long_run_assembly.py` from the exact assembly of a long
checkpointed run of the same v3 box path on the same 12-site fixture at
the engine's own GTR+Γ4 point) closes that point two-sided: ln Z in
[−47.684, −47.537], width 0.147 nats, the partition identity passed at
assembly with deficit 0; its one leg is a certificate the verifier checks
like any other, and the replay's recorded facts stay inside the receipt. On the tRNA-Gln quartet the pinned
engine's own record (`RIGOR_V3.md` §4) has the JC point two-sided at
0.047 nats and the GTR+Γ4 pinned point one-sided at that record's
budget; the fourth receipt (`R2_MEASURE_long_assembly_trnaq.json`,
emitted by the same script from the exact assembly of a long
checkpointed run of the v3 box path on the pinned tRNA-Gln quartet at the
engine's own GTR+Γ4 point) closes that point two-sided on the tRNA-Gln
quartet: ln Z in [−255.837, −255.636], width 0.200 nats, the partition
identity passed at assembly with deficit 0; its one leg is a certificate
the verifier checks like any other, and the replay's recorded facts stay
inside the receipt. A pinned point
with a repeated eigenvalue (where v3's spectral certification does not
apply -- an F81-type point, equal exchangeabilities with unequal
frequencies, is the battery's specimen) falls back by name to the v1 box
path (`enclosure.py`, the plain matrix-exponential subdivision; the
certificate says so in `box_path` and names the refusal in `notes` --
an earlier certificate format wrote it inside `method`, and the verifier
binds either spelling);
the JC point itself runs v3's own JC chart. The v3 engine drives a
fork-started worker pool; under any other start method (macOS defaults
to `spawn`) the v3 lane refuses by name before the zoo's ML fit runs —
the unlock is `box_path="v1"` — and the battery records the refusal as
its named check, every v3-only leg as a skipped row naming the class
`fork` and the start method, and performs the v1 forms (the start method
is a capability class of the probe: `px.capabilities()["fork"]`, the
method itself in `"start_method"`, read without fixing it).
**κ free (the free-parameter register, gate V34)**: `px.evidence(ds,
"12|34", model="HKY85-free-kappa", register="R2", minutes=..., procs=...,
n_kappa=16)` encloses the integral over κ (declared LogNormal prior) AND
the five branch lengths with π = 1/4 (`'HKY85-free-kappa-mlpi'`: π at the
rationalized ML point). The lane (`lanes/free_r2.py`, rigor note
`lanes/RIGOR_FREE_KAPPA.md`) tiles [0, ∞) into κ-boxes with exact rational
endpoints, encloses Z(κ) uniformly on each box by driving the pinned v3
per-box forms with κ-interval closed-form HKY85 transition balls, bounds
each box's prior mass as an arb ball, and sums Σ m_lo Z_lo ≤ Z ≤ Σ m_hi
Z_hi in exact rationals; the label follows the lower endpoint. Read
`rep.certificate["theta_partition"]` for the per-box legs (exact
endpoints, masses, Z bounds, leaf counts, u-partition gates). The lane
drives a fork-started worker pool: under any other start method (macOS
defaults to `spawn`) the free-κ R2 route refuses by name before any
compute; the unlock is `multiprocessing.set_start_method('fork', force=True)`
before the call (`force=True`: a refusal's own read of the start method may
already have fixed the context, and a bare `set_start_method` then raises
"context has already been set") — `box_path="v1"` (the zoo v3 lane's unlock
above) is refused by
name on this route, which has no box path of its own. The lane's own pins
(`free_r2_lane`, `free_r2_rigor`) and the v3 engine pins are checked
before any compute, so an edited lane refuses at the pin layer (at the
lane entry the pins are checked before the python-flint refusal; the front
door's router refuses a well-formed R2 request naming python-flint before
the lane is entered, so on a host without python-flint an edited lane is
refused at the pin layer only once python-flint is installed). The verifier
recomputes the tiling, the masses and the total from them, and the
certificate's engine identity is the lane's own pin (`free_r2_lane`: the
sha of `lanes/free_r2.py` from the shipped pin table; the pinned v3
engine it drove is bound beside it). Gate V34 checks the lane against
exact oracles — the closed-form Z(κ) at a rational κ (termwise
integration, tiny site counts) at a non-uniform π, and the exact JC69
value at the JC limit — and the transition layer on boxes where its sign
test decides the branch, with planted defects failing that leg. The
width of a κ-box's enclosure has a floor — the variation of Z(κ) across
the box — so closing the free integral is many 5-cube runs, one per
κ-box, and the lane splits κ adaptively where a box's u-refinement
stalls; no measured width or wall for this lane is quoted here (none
ships as a receipt under `pins/`; the gate prints its widths in the
validation report). κ + π free (`'HKY85-free'`) and GTR+Γ4 free
(`'GTR+G4-Yang-free'`) are refused by name with the cost wall by count
(MODELS.md, "Free-parameter R2"); `'HKY85-free-kappa-mlpi'` on data
lacking a base refuses by name -- and so do the zoo models `'HKY85'` /
`'GTR+G4-Yang'` at register `'R2'` WITHOUT a caller point (their enclosure is
pinned at the rationalized ML point, and an absent base's ML frequency is 0,
not a positive simplex point: `RegisterUnavailable` naming the base, the
unlock `pinned_point=` or data in which every base occurs, before the fit);
`'HKY85-free-kappa-mlpi'` is ONE model per topology only: `topology="all"`,
`px.pail_evidence`, `px.pail_row` and `px.compare` across two topologies
refuse it BY NAME before any leg computes (pi is fitted at EACH topology's
own ML point, so the legs would be different models and no posterior over
topologies, PAIL marginal or cross-topology Bayes factor exists across them --
the same law as the zoo models' fitted R2 point; the unlocks:
`'HKY85-free-kappa'` with pi = 1/4 on every leg, ONE caller-pinned point for
every leg, or the mlpi model on one topology at a time, three pinned-pi
results read side by side); and `n_kappa=` (a positive int up to
the named ceiling `lanes.free_r2.N_KAPPA_MAX`) is accepted on the free-κ
R2 route only; both of those preflights run
BEFORE the python-flint refusal (a malformed argument or an unusable
dataset is named with or without python-flint; a well-formed request
without it refuses naming python-flint).
`px.verify_certificate` enforces the label law on every R2 certificate
(register and flag derived from the certified lower endpoint -- the
stage-1 JC producer labels by measurement too, so a low arb precision
whose lower endpoint is not positive ships as `R2-one-sided`; box path
bound to the pinned engine; partition identity re-read on the v3 path;
the stage-1 model label exactly `JC69` or `JC-SR4`, the containment
recomputed on the SR4-recoded rows for the latter) and runs the exact
containment cross-check wherever an exact reference exists (stage-1,
and a zoo point pinned at the JC limit); a narrower enclosure that still
contains the reference is not detectable, and no exact reference reaches
the v3 spectral path away from the JC point — both are stated limits,
not hidden ones. The same stage-1 enclosure backs `px.check_adequacy(...,
register="R2")`, the enclosure adequacy register (see the rungs below).
`register="auto"` does not spend the R2 budget
unasked: it delivers R1 where an exact register exists inside its MEASURED
auto envelope and the R3 ESTIMATE otherwise, LABELLED R3 with the exact
route's wall noted on the certificate (K2P beyond its exact pair-mode
envelope; JC69 beyond the CPU exact cutoff N = 150, the GPU envelope's
pocket m in [100, 250] without a CUDA card included, and -- inside N <= 150
-- a mixed-site count m beyond the CPU lane's measured auto envelope, next
paragraph); only a FORCED `register="R1"` is refused at the N / card walls,
and a forced `register="R1"` or `target="exact"` runs the CPU exact lane at
any m inside N <= 150.  Ask for R2 by name or pass `target="enclosure"`,
which every front door reads the same way for every model: the certified
enclosure is delivered BY NAME even inside the exact envelope (JC69 and JC+R
alike; `px.compare_models(..., target="enclosure")` makes R2 the ONLY shared
register it admits), and a model with no enclosure lane (K2P, K3ST), or a
host without python-flint, refuses the hint by name on every door --
`px.compare_models` included -- instead of answering with another register.
`target=` accepts exactly `'enclosure'` / `'rigorous'` / `'certified'` (the
enclosure by name) and `'exact'` (an EXACT register by name under `auto`:
the CPU exact JC69 lane at any m inside N <= 150, K2P inside its pair-mode
envelope, K3ST / JC+R inside their fences); any other value is refused BY
NAME, never ignored, and an `'exact'` hint no exact register can honour --
a model with none (HKY85, GTR+G, GTR+G4-Yang, a plug-in), a request past
the exact lane's walls (JC69 at N > 150, K2P beyond its envelope), five
taxa -- is REFUSED BY NAME with the reason on every door (`px.evidence`,
`topology="all"`, `px.compare`, `px.compare_models`, `px.pail_evidence`,
`px.pail_row`: `RegisterUnavailable`), never answered with an estimate.
A hint names what `auto` should reach for: with a FORCED register the pair
is either redundant (`register="R1"` with `'exact'`, `register="R2"` with an
enclosure word -- accepted, the register decides) or contradictory
(`register="R3"` with `'exact'`, `register="R1"` with `'enclosure'`, ...) and
then refused BY NAME (`ValueError`), never one of the two silently winning.
The same holds for `mode=`: it selects the JC69 / JC-SR4 / K2P estimator's
mode and is refused by name on any other route (an exact or enclosure
lane, an R3 plug-in lane) when ONE evidence is requested, never ignored; on a
COMPOUND request (`topology="all"`, `px.compare`, `px.compare_models`, the
PAIL doors) the mode applies to every leg that lands on an estimator lane
with modes and is not applied on a leg whose lane has none -- that leg's
notes say so by name (`mode='v2' ... not applied on this leg`), so
`px.compare_models(ds, "12|34", models=("HKY85", "JC69"), register="R3",
mode="v2")` runs the JC69 leg in mode v2 and the HKY85 plug-in leg as it is.
COST UNDER AUTO.  The CPU exact JC69 lane's cost grows with the mixed sites
m AND with N (the constant columns enter its cone): its `auto` envelope is
MEASURED -- `scripts/jc_cpu_measure.py` times saturated synthetic quartets
(the cost corner of each (N, m) cell) over a grid of N and a ladder of m and
ships the receipt `pins/frontier_measure/JC_CPU_MEASURE.json` (sha-pinned;
gate V36 re-derives the table from its rows), and `router.JC_AUTO_ENVELOPE`
is the table read off it: per grid N the largest m whose every cell up to it
completed within `router.JC_AUTO_SECONDS_BUDGET` = 480 s per call on the
reference host class -- a budget above the pinned tRNA-Gln quartet's own
measured exact wall (the receipt's trnaq row, N = 68 with m = 25; gate V36
holds that row inside the budget and its route exact), so that quartet
stays exact under `auto`.  As shipped the table reads {32: 25, 48: 25, 68: 25, 100: 20, 150: 10} (N -> m_max; a
request uses the row of the smallest grid N at or above its own N).  Outside
it `auto` delivers the R3 estimate in seconds with the route note naming N,
m, the row's m_max and the measured wall of the nearest saturated cell; the
K2P pair lane keeps its own measured (N, m, N_B) envelope (its pinned staged
cost form quoted in every refusal; a 24-site quartet at m = 6 is
minutes-to-hours of CPU, and K2P's `auto` has NO seconds budget of the JC69
kind: inside the pair-mode envelope `auto` IS the exact lane, so the
Quickstart's `px.compare_models(ds, "12|34", models=("K2P", "JC69"))` and
`px.pail_row(ds, models=("K2P", "JC69"))` on a 20-30-site quartet with a
handful of mixed sites can run for minutes to hours while `register="R3"`
returns the graded K2P estimate at once).  `px.check_adequacy`'s `auto`
takes the SAME router decision as every other door (one call site): the
exact adequacy route (1 + n_classes exact evidences) is embarked on only
where the router's `auto` decision for ONE evidence at the data's (N, m) is
the exact register; outside the measured envelope it delivers the LABELED
R3 adequacy table with the router's route note carried verbatim plus its
own (`register="R1"` forces the exact route, `register="R2"` the enclosure
route where served).  For an interactive first look pass `register="R3"`; for
the exact number at any cost, the exact register by name.

## When to use

Any phylogenetic evidence / Bayes-factor job where the number must carry its
guarantee: quartet censuses, model comparison and adequacy checking on
alignments, presence questions on trees, certified quintet adjudication,
impossibility grading of published likelihood tables. The package runs on what
it can or what it must: a capability probe at import (cores, python-flint,
torch/CUDA) routes each request, the probe snapshot rides in every
certificate, and a missing capability is a named refusal with the unlock
spelled out — never a silent downgrade.

Not for: certified trees (the H3 layer certifies INPUT files, never tree
correctness); MSC claims from per-window products; full-locus exact quintet
claims (the exact quintet register is window-scale only — the production
quintet rung is the A3 certified-ML layer, an IEEE-754-with-outward-pads
register that is weaker than R1 and must be declared as its own rung).

## Evidence summed over topologies (`topology="all"`)

`px.evidence(ds, topology="all", model=..., register=...)` returns the total
marginal likelihood Z_total = sum_T prior(T) Z_T over every unrooted
topology of the taxon set — the quantity a stepping-stone run (Xie et al.
2011) marginalizes over trees to estimate — together with the posterior topology probabilities
P(T | data) = prior(T) Z_T / Z_total. The enumerable set is the
three unrooted quartet topologies (`12|34`, `13|24`, `14|23`); the prior is
uniform unless `topology_prior={topology: weight}` is given (ints, Fractions
and "a/b" strings are exact; a float is read as the decimal typed, so `0.3`
is 3/10). `topology_prior` on a single-topology call is a `ValueError`.

The report is a `TopologySumReport`:

- `.register` — the claim register: the weakest any leg delivered; a
  one-sided leg (or a leg enclosure whose lower endpoint is not positive)
  makes an R2 sum `R2-one-sided`. Such a leg enters the sum with Z_lo = 0,
  so the sum's lower endpoint is the certified legs' share of it (and 0,
  i.e. ln Z_lo = -inf, only when every leg is one-sided); that topology's
  certified posterior lower bound is 0.
- `.value` — R1: the exact Fraction Z_total; R2 and R3: the float ln Z_total
  (at R2 the midpoint of the certified interval, or its upper endpoint when
  one-sided). `.ln_Z_total` / `.logZ` is always the float view: at R1 the
  double NEAREST the exact logarithm (`phyloexact.logview.ln_nearest`,
  correctly rounded; it lies inside `.interval`), at R2 the interval's view,
  at R3 the point.  The same holds for a single topology's `EvidenceReport`
  (`.value` the exact Fraction at R1, `.logZ` its nearest double inside
  `.interval`) and for `px.compare`'s `log_bf` on two exact legs (the
  nearest double of ln `bf_exact`).
- `.interval` — R2: the certified `(ln Z_lo, ln Z_hi)` as DIRECTED float
  views of the exact interval sum (`lo <= ln Z_total_lo`, `ln Z_total_hi <=
  hi`: the floats enclose what the exact pair encloses; lower `-inf` when
  every leg is one-sided); R1: `(ln_down(Z), ln_up(Z))`, at most two ulps
  wide around the exact ln Z_total; R3: `None`.  In the
  CERTIFICATE an infinite view (`summary.ln_Z_total_lo`, a leg's
  `enclosure.logZ_lo_float`, a propagated `error_nats`) is spelled as the
  JSON string `"-inf"` / `"inf"` -- RFC 8259 JSON has no infinity literal,
  so every certificate this package writes parses under any standard JSON
  reader; the Python report properties give the float, and the verifier
  reads the string and a legacy real infinity (certificates written before
  this convention, after a Python `json` round trip) alike.
- `.posterior` — R1: exact Fractions P(T); R3: floats; R2: `(P_lo, P_hi)`
  certified bounds per topology as OUTWARD-rounded float views (they
  enclose the exact posterior; the exact rationals are
  `certificate["summary"]["per_topology"][T]["posterior_bounds"]`), the
  sharp form P_lo(T) = a_lo(T) / (a_lo(T) + sum_{S != T} a_hi(S)) with
  a = prior · Z (never above 1).
- `.winner` — R1/R3: the posterior mode; R2: the topology whose certified
  lower bound exceeds every rival's upper bound, else `None`.
- `.error_nats` — R2: the width of the directed float interval (so every
  float in `.interval`, `.value` included, is within it of ln Z_total); R3
  (or mixed): the propagated ESTIMATE error, the largest leg error figure
  (each leg's max(class tolerance MEASURED by the seed-sweep record at its
  lane, mode and budget rung, 3 x its replicate spread): indicative accuracy
  on the calibration class, not a bound; ln-sum-exp is 1-Lipschitz in the
  sup norm of the leg logs); `None` when any leg is ungraded; R1: `0.0`.  A
  single `EvidenceReport` carries the same attribute (R3: the estimate's
  error figure or `None`; R2: its directed interval's width; R1: 0.0), and
  so do `px.compare` (`error_nats` / `label` in its result: the legs'
  figures summed, the claim register the WEAKEST leg's in either argument
  order) and `px.compare_models` (`comparison.error_nats`, `.error_nats` on
  the report; on two two-sided R2 legs its `log_bf_A_over_B` headline is the
  nearest-double view INSIDE the certified `bf_interval_A_over_B` it is
  labelled by, not the float difference of the legs' midpoint views).  The
  verifier recomputes every such figure from the legs (R2: the full interval
  width); a compound from an earlier producer that stored HALF widths is
  recognised by VALUE against the legs' certified endpoints and says so on
  an informational row -- never keyed on the suite label.
- `.per_topology` — the three `EvidenceReport`s; `.certificate` — a compound
  certificate of kind `topology-sum` embedding every leg.

`px.verify_certificate` on the compound kind re-verifies every leg, requires
the legs to share the compound's dataset sha, taxa, model and parameter
prior, derives the claim register and one-sidedness from the legs (never
from the summary), and recomputes the sum, the posteriors (or their bounds),
the winner and the R3 error bound from the legs' own fields; gate V28 plants
each of these classes and a tamper battery. The same standard now covers
every compound kind the package emits: `model-comparison`, `model-grade`,
`topology-sum`, `adequacy-check` (both routes: the exact table recomputed
from the embedded evidence digests, each bound to the pinned engine and
rechecked, with the summarized evidences recomputed live from the dataset
inside measured ceilings; the labeled R3 route's importance-sampling pass
re-run from its budget and seed), `prior-predictive` (every one-site
evidence recomputed live; the prior's total mass bound to the model),
`pail-marginal` and `pail-row` (every per-topology leg re-verified, the
cross-leg identity of dataset sha / taxa / model / prior enforced, Zbar,
the Deltas, winners, ties and the propagated errors recomputed from the
legs -- the errors from the SHIPPED calibration tables, never the legs'
copies); gate V31 plants a tamper battery per kind. A standalone
`misspec-gap` certificate and any kind the dispatch does not name are
refused by name. Five-taxon data are refused by
name to the quintet rung, whose 15 rooted shapes are its own register;
larger taxon sets are refused by name because no shipped engine enumerates
their topologies — the refusal states the two routes (`subset=` four taxa
or `px.quintet` for five; beyond that a fixed-topology comparison or Chib's
identity with an externally estimated posterior topology probability,
neither certified over the full topology set). `px.pail_evidence` is the
same sum at the uniform prior (V28 asserts the two routes agree to the exact
Fraction), and the vendored eighteen-locus PAIL demonstration
(`pins/pail_demo`, sha-pinned) reproduces its archived exact legs and sums
(one locus in the default battery, all eighteen under `--parity`).

## The rungs beyond quartet evidence

- `px.grade_model` — J3 misspecification meter: exact sup-ceiling gap in
  nats/site against saturated references (theorem-grade ceiling; both
  Dirichlet conventions quoted as declared references, sign part of the
  result).
- `px.check_adequacy` — J5 exact/certified posterior-predictive checking on
  the model's pattern sufficient statistics; sum-to-one is checked as a
  Fraction identity.  It takes the ONE topology front door (the split key
  or a Newick over the dataset's taxa names; pattern counts take the keys
  only, refused by name otherwise).  The exact routes (`'R1'`, `'R2'`)
  tabulate the model's FOLD classes and report the discrepancy as
  `D_nats_per_site` (on the exact `'R1'` route that field and the two
  log-losses per site are plain libm views of the EXACT backing ratio the
  certificate carries -- `log(num) - log(den)` of integers thousands of
  digits long, good to ~1e-14 nats/site, NOT correctly rounded: they can sit
  a few 1e-15 outside the certified `'R2'` interval for the same data while
  the exact backing lies inside it; the verifier binds the backing, and a
  reader who wants the last digit reads the backing, not the view); the
  labeled `'R3'` route tabulates RAW SITE-PATTERN
  classes -- a finer class system, whose predictive-vs-saturated gap is a
  DIFFERENT, larger statistic -- and reports it under its own names
  (`D_site_pattern_nats_per_site`, `saturated_site_pattern_logloss_per_site`,
  `predictive_site_pattern_logloss_per_site`, `classes: 'site-pattern'`),
  never under the fold-class names: one name, one statistic. `register='R2'` (JC69 quartets, python-flint) delivers
  the same table with CERTIFIED exact-rational interval bounds in place of
  the exact rationals: the sixteen evidences Z(n) and Z(n+e_k) are enclosed
  by the stage-1 tensor Gauss–Legendre enclosure and every predictive
  probability, residual and the discrepancy D is propagated by outward
  interval arithmetic (the sum identity Σp_k = 1 sharpens the bounds and
  gates the legs' consistency; D's float bounds go through an arb ball of
  the log). Its envelope lies INSIDE the JC69 exact envelope: the stage-1
  wall applies to the N+1 legs, so N ≤ 149, and the exact route (`'R1'`)
  is routable at every such N — the R2 register is a choice of cost
  (sixteen arb quadratures in place of sixteen exact evaluations), not of
  reach. The certificate (kind `adequacy-check`, register `R2-adequacy`)
  embeds all sixteen leg enclosures with their exact endpoints, the rigor
  doc and engine shas, and one sentence stating what is certified;
  `px.verify_certificate` binds the label EXACTLY (`'JC69'`, the only
  label the route emits), recomputes the whole table from the legs, checks
  every float view outward, and — with the dataset, cheap by default up to
  N = 12 — re-runs the enclosures and checks the exact R1 values inside
  every bound (gate V30 records the certified widths on its fixtures in
  the validation report). `cache_dir=` checkpoints every completed leg
  (a re-run after an interruption reuses them); `budget=`, `seed=` and
  `workers=` are refused by name on this route. Every other model,
  SR4-recoded input, a missing python-flint, the stage-1 wall and a leg
  whose lower endpoint does not close at the requested `prec=` are
  refused by name — the exact route (`'R1'`) and the labeled float route
  (`'R3'`) stay as they were, and `'auto'` never spends the R2 budget
  unasked.
- `px.pail_evidence` / `px.pail_row` / `px.pail_aggregate` — PAIL: tree-free
  model selection by evidence marginalized over the three quartet topologies
  under a uniform prior; no guide tree is ever chosen.  `pail_row`'s flat row
  (`PailRowReport.row`) names its `model_order` as a list, and
  `pail_aggregate(rows)` reads the FIRST (strictness) and LAST (reference)
  model from that list, never from a mapping's key order -- rows saved as
  JSON with sorted keys aggregate the same; rows from an earlier producer
  (no `model_order`) need `labels=[first, ..., reference]`, refused by name
  otherwise.  Exact marginals print `ln_Zbar` as the nearest double of the
  exact Zbar (the view `EvidenceReport.logZ` prints).
- `px.hill` — the large-scale rung: H1 window-scan engine (crash-safe jsonl,
  R0 + ceiling + R3 posterior per window), H2 exact sup ceilings for ANY
  alignment plus the zero-data impossibility grader for published
  IQ-TREE/PAUP*/MrBayes tables (convention audit before any impossibility
  claim), H3 certified weight files for wASTRAL/wQFM with verifiable sidecar
  certificates (the sidecar verifier binds the weight values to a scan
  output THE CALLER supplies -- `--scan PATH` or `--manifest PATH` (the
  MANIFEST.json `px.hill.scan` writes: `outputs.scan_out_jsonl`,
  `outputs.scan_out_sha256`, `source.taxa`), never a path the sidecar
  records for itself -- re-rendering every line from those rows byte for
  byte under the LEAF NAMES the caller holds (`--taxa A,B,C,D` in the
  scan's taxon order, else the manifest's `source.taxa`, else per-row taxa
  the scan rows carry; the sidecar's `taxa_default` must equal them), the
  weight file itself being the one YOU hold (the sidecar's sibling, or
  `--weights PATH`; the sidecar's recorded `output.path` is never opened),
  so a weight file edited together with its recorded sha, pointed at a
  doctored copy of the scan, re-rendered under a permuted `taxa_default`,
  or a lone sidecar naming a file elsewhere fails (or cannot verify) by name; with `--scan` AND `--manifest` the manifest's recorded scan sha
  must exist and equal the `--scan` file's and `--taxa` must equal its
  `source.taxa` (a doctored scan handed beside a pinned manifest fails by
  name); a `--manifest` is bound BY ITS BYTES -- the sidecar records the
  manifest's sha256 as `px.hill.scan` wrote it, so a manifest re-serialised
  (re-indented, keys re-ordered) is another file and the binding fails by
  name, while the sidecar certificate itself is read as JSON and may be
  re-serialised freely; without a caller witness the verdict is `FORMAT-VERIFIED (no
  value witness supplied)`, exit 3; with a witness but no caller-held taxa
  the value binding is NOT performed and the verdict says so
  (`FORMAT-VERIFIED (no caller-held taxa: value binding NOT performed,
  ...)`, exit 4) -- never `VERIFIED`:
  `python -m phyloexact.hill.verify_cert OUT.certificate.json --manifest
  MANIFEST.json` or `--scan scan_out.jsonl --taxa A,B,C,D`), H4 the large-m
  GPU bench runner (refuses by name off-device).  The scan's rows mode
  (`python -m phyloexact.hill.scan --rows windows.json --out DIR`) refuses a
  malformed window PER WINDOW: a ragged window, three rows, a mapping missing
  a taxon or rows that are not sequence strings become a `status: refused`
  row (`refusal.name` CorruptWindow, the reason by name) in `scan_out.jsonl`
  while every well-formed window is scored, the MANIFEST is written and the
  run exits 0 with the refused count printed -- one bad window never costs
  the scan; a rows FILE of the wrong top-level shape (a list, no `taxa`, a
  `taxa` that is not four names) is refused by name before anything is
  scanned; `--budget` goes through the package's ONE R3 budget law
  (`router.check_r3_budget` with the survey engine's floor): a budget below
  that floor or above `R3_BUDGET_MAX` is refused by name before any output
  is written.  The rows pass through the package's ONE nucleotide
  normalisation (`dataset._norm_seq`: upper-cased, U read as T) before the
  column law (ACGT scored; a column with a gap / missing / IUPAC-ambiguity
  letter -- exactly the Dataset door's drop set, `-.?~*` and the IUPAC codes
  beyond ACGT -- dropped and counted in the row's `dropped`): an RNA-spelled
  window is the DNA window -- the same N, ceiling and posterior
  `Dataset.from_rows` and `px.hill.pattern_counts` give it -- and the
  MANIFEST's `source.normalisation` says so.  A window that is PROVABLY TIED
  -- its own R0 block lists all three topology pairs as forced ties (a
  conserved window, an xxxy-only window), or the estimate's top margin is
  exactly 0 -- gets `status: tied`, `r3.winner: null` and `r3.tie.reason`:
  no winner is named where none exists, and the H3 weight emitters
  (`python -m phyloexact.hill.weights`, wASTRAL and wQFM alike) SKIP such a
  window BY NAME (it carries no topological information; the sidecar lists
  it under `skipped`) instead of writing an arbitrary topology at support
  1/3; the run's summary and the MANIFEST count the tied windows.  A TWO-way
  tie is treated the same way: when the estimate's argmax lies inside a pair
  the window's own R0 block lists as a forced tie (the exact posterior gives
  the pair equal mass; the third topology may still be excluded), the row is
  `tied`, names the pair, and the emitters skip it.  Identical windows --
  the same rows in any record order or U/T/case spelling -- are estimated
  ONCE per chunk and share the estimate, so they always carry the same
  posterior, winner and status.  The fold-counts mode (`--windows`) reads an
  (nw, 15) `.npy` array whose COLUMNS are in the one public order
  `px.FOLD_LABELS` (the keys of `Dataset.fold_counts()`; `--help` prints
  them and the MANIFEST records `source.column_order`), or a `.json` list of
  `{fold label: count}` mappings whose labels are checked by name.  Re-using
  an `--out` directory: a row already in `scan_out.jsonl` is kept (resume)
  only when its recorded `counts_sha256` is the current input's window; a
  directory holding another input's rows is refused BY NAME before anything
  is written (`--force-rescan` discards them).
  Certificates and scan rows carry the pinned files' paths BUNDLE-RELATIVE
  (`pins/...`), the sha beside each path being the authority.
- `px.quintet` — the exact quintet engine (certified marginal-likelihood
  enclosures for the 15 rooted five-lineage topologies; exact-integer
  butterfly values, outward-rounded dyadics, abstention-first) and the A3
  certified-ML production layer with the compiled `fastbnb` hot loop.
  The vendored `fastbnb.so` is sha-pinned (gate V23a) and built for
  x86-64-v3 (AVX2); where it cannot load or run — non-x86-64 boxes, or
  x86-64 CPUs without AVX2, refused by a named architecture check — the
  prototype path runs and the battery adjudicates against the prototype
  bank, so validation stays green with no rebuild.  Never rebuild the
  vendored `.so` in place (the pin would then fail by design); for a
  compiled path on such a machine, build with `build_fastbnb.sh OUT.so`
  to a writable path, setting `FASTBNB_MARCH=native` (or the target's
  `-march` name) in the environment on a CPU without AVX2 or a non-x86-64
  box (the script's default target is `x86-64-v3`) — the
  `-ffp-contract=off` / no-fast-math flags are load-bearing — point
  `$PHYLOEXACT_FASTBNB_SO` at it, and re-run
  validate: V23(d) re-adjudicates the loaded library against the pinned
  fixture banks while the vendored bytes keep their pin.

  Provenance of the quintet rung. The vendored engine was written
  independently of this package's other quartet code (so that it can serve as
  a cross-check); the mathematics is standard — Felsenstein pruning with
  symbolic edge variables — and the need for certification is the
  multiple-maxima phenomenon documented analytically by Yang (2000, Proc. R.
  Soc. B 267:109), Chor, Hendy, Holland & Penny (2000, Mol. Biol. Evol.
  17:1529) and Chor, Hendy & Snir (2006, Mol. Biol. Evol. 23:626). Likelihoods
  throughout the package are computed by Felsenstein's pruning algorithm
  (Felsenstein 1973, Syst. Zool. 22:240; 1981, J. Mol. Evol. 17:368). The
  final measured results quoted in `phyloexact/quintet/_vendor/MATH.md` (§2,
  §4) are on 10 five-taxon UCE loci drawn from the avian dataset of Zhao,
  Thom, Faircloth et al., Syst. Biol. 75 (2026) 712,
  doi:10.1093/sysbio/syaf080 (single-threaded); the alignments are theirs and
  are obtained from their data release — only the branch-and-bound statistics
  are quoted here. The compiled path's rounding-error budget (`PORT.md`) rests
  on the recursive-summation bound of N. J. Higham, *Accuracy and Stability of
  Numerical Algorithms*, 2nd ed., SIAM 2002, §4.2–4.3.

## Calibration records (the R3 register's backing)

R3 is an ESTIMATE register: a float Monte Carlo number whose accuracy is
MEASURED on a calibration class and whose every result carries the spread of
its own internal replicates.  It is never labelled with the exact registers' vocabulary:
its certificate's FIRST note is the label `R3 estimate (float Monte Carlo),
calibration class <record>/<lane>/<mode>/rung <b>: measured max|dev| x3 =
<tol> nats on the swept class (indicative accuracy measured on the
calibration class, not a bound); replicate spread <s> nats over <R> internal
replicates; error_nats = max(class tolerance, 3 x replicate spread) = <e>`
-- or `R3 estimate (float Monte Carlo), UNGRADED (<cause>): ...` -- built by
ONE function (`lanes.r3.estimate_label`) from the pin-held record, the regime
verdict and the run's replicates, and REBUILT by the verifier, which holds
the certificate's label to the one the record licenses (equality with the
dataset; never relabelled upward).  Every estimate embeds a content-hashed
reference to the calibration table of its lane.  The shipped tables are pins
(`lanes/_pins.py`: `r3_calibration_table_v2` and `r3_calibration_table_k2p_v2`
banked ON THE SHIPPED ESTIMATOR by `scripts/r3_bank_calibration.py`; the
previous estimator's `r3_calibration_table`, `r3_calibration_table_k2p`,
`r3_calibration_table_k2p_v1_1` kept as its record), opened only through the
pin layer at production and at verification: a table edited on disk refuses
by name, and `px.verify_certificate` binds a certificate's calibration sha to
the pin table's authority for the lane's table, never to a file the
certificate itself names.  What ships:

- **THE ESTIMATOR.**  Multi-start defensive mixture importance sampling
  (`pins/phylo_r3_package/certified_evidence/engine.py`): the pilot runs
  `PILOT_CHAINS` = 4 random-walk chains from dispersed starts; every chain's
  sample AND its images under the quartet tree's automorphisms (swap inside
  a cherry, exchange of the cherries: `engine.quartet_symmetries`) are
  candidate modes, scored, de-duplicated and turned into proposal components
  (product-Beta at mode `v1`, Beta-marginal Gaussian copula at `v2`); the
  importance stage is a deterministic mixture over them in `REPLICATES` = 4
  independent scrambled-Sobol replicates whose pooled mean is the point and
  whose max - min is `replicates.spread_nats`.  Why: a quartet whose two row
  pairs are identical or near-identical, scored on the topology that
  separates them, has a branch-length integrand with two modes that are
  images of each other under those automorphisms; a single pilot chain and a
  single fitted proposal (the previous estimator) found one and read ln 2
  low at every budget the record graded.  The mixture proposes from every
  image of every mode it finds, so no image is missed; the seed-sweep record
  below carries that family of quartets on both topologies.
- **JC (default table `v2`, `calibration_v2`)**: a SYNTHETIC calibration
  record — 6 simulated JC quartet cases, exact anchors computed live by the
  shipped R1 engine, budgets 10000 / 100000 x seeds 1..4 banked on the v1
  mode of this estimator, tolerances derived by the table's stated rule
  (its `provenance.engine` block names the sha256 of every estimator module
  it was banked on). It grades the estimator's machinery; for production
  error bars on your own data class, re-calibrate against your own exact
  anchors and cut a new version (`python -m certified_evidence.gate`, run
  with `pins/phylo_r3_package` as the working directory -- the estimator
  package is vendored there, not installed -- re-runs the grid against the
  default table: REPRO bit-for-bit at mode v1 on the banking build, ACCURACY
  in every mode; `--quick` runs the smallest budget at two seeds).
  THE MEASURED TOLERANCE.  The error figure an R3 point prints is NOT the
  estimator table's own anchor summary: it is read off the shipped
  SEED-SWEEP record (`pins/r3_calibration_sweep/R3_SEED_SWEEP.json`, pin
  `r3_seed_sweep`, record `R3-seed-sweep-v2`, written by
  `scripts/r3_seed_sweep.py` ON THIS ESTIMATOR): every estimator mode the
  front door serves, at every budget rung, over ten seeds per cell, on the
  pinned calibration cases, (JC69) saturated quartets up to N = 32, m = 9,
  and (both lanes) the SYMMETRIC-ROWS family -- quartets with identical or
  one-off row pairs, with and without constant columns, each scored on the
  topology that splits the pairs and on the one that joins them -- each run
  held against its exact R1 anchor, its replicate spread recorded beside
  its deviation.  A rung's printed CLASS TOLERANCE is 3 x the LARGEST
  |estimate - exact| measured there, rounded up (AMBIGUITIES A26): indicative
  accuracy measured on the calibration class, NOT a bound; a rung whose
  measured tolerance exceeds the record's usefulness bar (0.25 nats) is
  DROPPED -- a point at it is UNGRADED BY NAME with the measured numbers
  quoted.  As shipped: the JC69 lane's default mode `v1`: 10000 graded at 0.13, 100000 graded at 0.014; `v2`: 10000 DROPPED (3 x max|dev| = 0.55), 100000 graded at 0.016; `survey`: 10000 graded at 0.061, 100000 graded at 0.0098; the K2P rung `v1`: 100000 graded at 0.032, 500000 graded at 0.016; `v2`: 100000 graded at 0.11, 500000 graded at 0.019 (nats; record R3-seed-sweep-v2, 55 cases, 2680 runs over 10 seeds; regime JC N <= 32, m <= 9, K2P N <= 35, m <= 11) -- every number here is copied from
  that record, which `lanes.r3.sweep_tolerances` and the verifier both read
  through the pin layer.  A budget carries the class tolerance of the
  largest swept rung at or below it.  THE REPLICATE SPREAD.  Every R3
  certificate carries `replicates` (R, the replicate log-evidences, their
  spread); its error figure is `error_nats = max(class tolerance, 3 x
  replicate spread)`, and a run whose replicates disagree by MORE than the
  class tolerance is UNGRADED BY NAME (cause `replicates`: the estimate is
  unstable at that budget on that dataset -- raise the budget or use an
  exact register); the verifier reproduces the replicates in its seeded
  re-run (each under law F1's bound, the spread recomputed), so the spread
  that grades a point is a reproduced number, never a free claim.  The
  plug-in lanes (HKY85, GTR+Gamma4, GTR, free-kappa HKY, a user `PlugIn`)
  are NOT swept: their points carry no tolerance (UNGRADED by name; the
  R2 box path -- an enclosure -- is their graded route).
  THE REGIME.  A measured tolerance transfers only to requests of the data
  class the record swept, and every R3 certificate carries the verdict by
  name (`calibration.regime`: the declared regime -- the swept cases'
  taxon counts, largest site count N, largest mixed-site count m, the
  lane's DEFAULT prior only -- this request's own coordinates (with
  `caller_prior`), `inside` and the reasons).  A request OUTSIDE the regime
  (a longer or more saturated alignment than any swept case, a taxon count
  the record never swept -- every JC69 R3 request beyond four taxa in this
  release -- or ANY caller prior `prior=`: the record sweeps the default
  prior only, and concentrated shapes such as `px.BetaPrior(1000, 1)` or
  `px.BetaPrior(1e6, 1e6)` are measured nats low at graded budgets) is
  UNGRADED BY NAME whatever its budget: its label says `UNGRADED (regime)`
  with the cause, `rep.error_nats` is None, every compound reading it
  (topology sum, PAIL, model comparison, model grade) propagates no error
  figure from it and is refused under `strict=True` with the cause per leg
  (ONE rule: strict refuses a compound whose headline depends on an UNGRADED
  R3 leg -- a model grade's gap is such a headline: N x (gap_A - gap_B) of
  two grades is the log Bayes factor the model comparison prints; a graded
  estimate leg is admitted, its figure stated), and the verifier
  recomputes the verdict from the pin-held record and the dataset rather
  than reading the certificate's claim.  An endpoint-singular Beta prior
  (`px.BetaPrior` with a shape below 1) is refused by name at the front
  door (the cube-coordinate sampler does not resolve it), as is a shape
  that is not a finite positive number or exceeds `BetaPrior.SHAPE_MAX` =
  1e6 (at construction); shapes in [1, 1e6] are SERVED and ungraded.  To
  quote a figure on another data class or prior, re-measure: `python3
  scripts/r3_seed_sweep.py` is the instrument.
- **K2P** (`calibration_key='k2p-v2'`, `calibration_k2p_v2`): a SYNTHETIC
  record IS bundled — the 21 synthetic cases of the whole micro envelope (N
  <= 35, m <= 11) anchored to the shipped exact R1 K2P engine, budgets
  100000 / 500000 / 2500000 x seeds 1..4 banked on this estimator (the
  previous estimator's `k2p-v1` / `k2p-v1.1` tables stay shipped as its
  record). As with JC: it grades the machinery; re-calibrate against your
  own exact anchors for production error bars on your own data class.
- **GM**: the R3 route is NOT OFFERED in this release and the front door
  refuses it BY NAME on every install (`lanes.gm.RELEASE_OFFERS_GM_R3 =
  False`): a GM certificate would carry a point no verifier can check --
  a resampling particle estimator has no derivable cross-build
  reproduction bound (SPEC 'The float law'), and no calibration record is
  pinned (exact GM referees are external artifacts). The lane's kernels,
  reduction pins and record rules remain and are gated (V16 / V17); the
  verifier's GM branch refuses a GM point by name in every mode. The route
  returns with a pinned calibration record and a point-reproduction law;
  `GM_CORRECTION_CONTRACT.md` binds every use of the lane.

## Pinned data and integrity

Every reference artifact the package validates against is a **pin**: resolved
first from `$PHYLOEXACT_PIN_ROOT/<relpath>` (or `--pin-root` on the validate
CLI), then bundle-local (the `pins/` directories beside the package).
Single-file pins carry a recorded sha256 authority
(`phyloexact/lanes/_pins.py`); a mismatch raises `PinIntegrityError` no matter
which path served the bytes — corrupt data fails validate, it is never papered
over (gate V15 proves this with a planted one-byte corruption). Comments and
validation messages call such an artifact **pinned**: a recorded reference
artifact, sha-checked on use. Do not edit files under `pins/` or
`phyloexact/quintet/_vendor/`: their bytes are sha-pinned by the validation
suite — changes there make validation fail. (A locally rebuilt `fastbnb.so`
therefore lives OUTSIDE the tree and is selected with
`$PHYLOEXACT_FASTBNB_SO`; see the quintet rung above.)

Shipped fixtures are toy-scale with public provenance: the trnaq quartet
(Rfam RF00005-derived) and the hominoid mt-tRNA-Phe quintet (NCBI RefSeq
accessions in its provenance sidecar); everything else the battery consumes
is synthetic (`AMBIGUITIES.md` A29) — except the record sets below.

`pins/parity/` carries the paper-parity inventory
(`PAPER_PARITY_INVENTORY.json`: 66 rows over 57 distinct archived exact
values — tRNA quartet batteries, the RevBayes (Höhna et al. 2016) comparison
manifest cases, the lysozyme and RF00001 consensus rows, the hominoid quintet table) together with the
16 bank files and 24 datasets it names; its `PROVENANCE.json` records each
file's record-relative source name and sha256, and gate V26 verifies every
sha before reading a byte. The 24 datasets and three of the banks
(`FINAL_TABLE.json` and the two consensus result files) are byte-identical
to their records; 11 exact-value banks had one absolute `meta.fasta` path
replaced by a record-relative name and the RevBayes `MANIFEST.json` one
`source` field per case (the gate reads none of those fields;
`PROVENANCE.json` lists each replaced field and the original record's
sha256 as `record_sha256`), and the twelve tRNA / anchor-control banks then
had the producing host's name and load fields (`box`, `load_at_start`; in
the anchor-control bank also the host name inside `meta.source`) scrubbed
out -- `PROVENANCE.json`'s `scrub` block lists per bank the fields removed
and the sha256 before the scrub; every other leaf of every bank is the
record's. The inventory itself
drops three inert absolute-path fields of the record (listed under
`scrubbed_fields`). `pins/certified_table/` carries
the full certified benchmark table (`CERTIFIED_TABLE_FULL.md`) and its
machine-readable records (`BENCH_RESULTS_CERTIFIED.json`), byte-identical to
their source with sha256 provenance in its own `PROVENANCE.json`, checked by
the same gate; that record, like `pins/parity/PROVENANCE.json`, is itself a
pinned file (pins `certified_table_provenance` / `parity_provenance`) opened
through the pin layer only, so the rows' shas it lists are bound by the pin
table and a file edited in tandem with its recorded sha fails by name. `pins/phylo_r2_enclosure/` carries the stage-2 engine record
(the v1–v3 modules, their rigor documents and the v3 gate record); its
`PROVENANCE.json` records each file's shipped and record sha256 and keys
every vendoring edit by its line span in the record and the sha256 of the
removed span — never the removed text — with the replacement text beside it
(`scripts/vendor_r2_engine.py` replays the edits from the record and refuses
on any sha mismatch). The v2 and v3 modules carry comment- and
docstring-only edits and are proven code-identical to the record (AST equal
with docstrings stripped); the v3 gate record keeps every numeric value
byte-identical; the v1 module and its rigor document ship as the base package
adapted them, with that difference listed per hunk. `GATES.md` is the gate
list of record (number, tier, one-line
title), regenerated from the code with
`python3 -m phyloexact.validate --write-gates-md` (refused by name on a
read-only tree, nothing written) and held to it by gate V27.  The verifier's own coverage is on record in
`pins/verifier_coverage/COVERAGE_MATRIX.json`: every check row
`phyloexact/verify.py` can emit, enumerated from the source and classified
at its emit site, with the planted-defect control that makes each
value-class row fail by name (`phyloexact/plants.py`); gate V37 re-derives
the enumeration, holds the matrix to it and runs every plant.

## How to run the battery

Requirements: Python 3.10+ (the floor is exercised: the battery matrix
carries a Python 3.10 leg beside the 3.12 ones, and the verifier reads
its emit sites through a qualified-name shim where the interpreter's
code objects carry no `co_qualname`); required `numpy`, `scipy`,
`mpmath`, `sympy`; optional `python-flint` (R2 enclosures; a named
refusal when absent), `numba` (required by the spectral-kit CPU reference
engine and the GM lane's compiled kernel -- their gates and legs are named
skips without it, and the GM R3 route stays withheld regardless),
`torch`+CUDA (named skip).

INSTALL.  The package runs FROM ITS SOURCE TREE: the package directory,
the pinned bundle it verifies itself against (`pins/`), the pages and the
examples live side by side and are bound by content.  Two routes carry
the tree and both are supported: `pip install -e .` from this directory
(an EDITABLE install -- the environment points at the tree, nothing is
copied out of it, and the in-tree build backend removes the
`phyloexact.egg-info/` metadata setuptools writes while it builds and the
interpreter's bytecode cache of the backend module itself (`__pycache__/`
at the tree root, written when the build front end imports it), so the
tree and `--tree-sha` stay exactly as delivered), or no install at all:
this directory on `PYTHONPATH` / `sys.path` (the unpacked tarball,
anywhere; the only route for a READ-ONLY tree, since an editable install
must write its metadata).  A NON-EDITABLE build is refused BY NAME:
`pip install .` (without `-e`), `pip wheel`, `python -m build` stop with
`NonEditableBuildRefused` from the in-tree backend (`_build_backend.py`)
-- a stand-alone wheel would copy the package directory alone into
site-packages, without the bundle, and cannot work; and a package
directory copied alone refuses at `import phyloexact` by name
(`BundleLayoutError`: no `pins/` beside it) instead of dying later on a
missing pinned file.  A virtual environment created INSIDE the unpacked
directory (`python3 -m venv .venv` here) is a supported layout: a
directory carrying `pyvenv.cfg` is an installation by-product, excluded
from `--tree-sha` (the identity you quote stays the delivered one) and from
every copy of the delivered files the battery makes.  TWO MODULE NAMES the
package's pinned engines occupy: the R3 estimator package is imported under
its documented top-level name `certified_evidence` (the name its own gate
`python -m certified_evidence.gate` runs under); if your session has
ALREADY imported another module of that name, the estimator lanes refuse
by name (`BundleLayoutError`) rather than run against it.  The exact JC69 /
K2P engine's helper `common` is NOT one of them: the engine's own `import
common` is bound privately (registered as
`phyloexact_pin_r1_engine_x0_common`, the engine's directory withdrawn
from `sys.path` afterwards), so a `common.py` of yours -- imported before
or after -- is neither shadowed nor handed to the engine.  Then:

```sh
pip install numpy scipy mpmath sympy
pip install python-flint      # R2 (certified enclosures); without it R2 refuses by name
pip install -e .              # or: export PYTHONPATH=$PWD
python3 -m phyloexact.validate               # from ANY working directory you can write in
python3 -m phyloexact.validate --report /path/VALIDATION_REPORT.json   # or name the report path
```

The battery writes NOTHING into the package tree that the tree's identity
counts (the report and the by-products are excluded from `--tree-sha` and
from every gate that reads the tree): its warrant `VALIDATION_REPORT.json`
goes to the working directory -- even when that directory IS the package
tree -- or to `--report`; the by-products `PAPER_PARITY_RESULTS.json` /
`VERIFIER_COVERAGE_RESULTS.json` follow the report, except that a report
directory INSIDE the package tree sends them to a scratch directory under
`$TMPDIR` (named on stdout, in this section below); the report
path's writability is checked BEFORE any gate runs (a read-only location is refused by name up front,
never after the gates with a traceback in place of the warrant); every
plant, staged copy and scratch file goes under the run's own temporary
directory (`$TMPDIR`, any path -- a non-ASCII one included); a staged
copy of a read-only tree is made writable for the leg that edits it.  So
a read-only package tree (`chmod -R a-w`, a system install, a read-only
mount) passes the battery from a writable working directory, and two
runs of the battery on one tree from two working directories at the same
time both pass.

The copy of record is the outside reader's copy: a git-archive tarball
of this directory. Unpack it anywhere -- a plain directory, or vendored
into your own repository (untracked, staged or committed) -- and run the
battery there; it passes the whole battery in every such state. The
shipped receipts' and producer records' head-resolution rows of gate V36
(one per receipt and per producer record -- nine and eight as shipped; the
commit that carries each record's ship script, resolved
in the package's own git history) are then SKIPPED rows by name, each
stating that the repository above the package does not carry the
package's own history, that the head/tree provenance cannot be checked
there, and that the pin shas are the identity -- never a failure of an
honest copy. The value you quote for the copy is its tree sha:
`python3 -m phyloexact.validate --tree-sha` (git's own tree hashing
recomputed from the delivered files, caches excluded; equal to
`git rev-parse HEAD:<prefix>` on a clean checkout of the delivered
history, `<prefix>` being the package directory's path inside its
repository, or `git rev-parse 'HEAD^{tree}'` when the package is the
repository root). In the package's own checkout the head rows are
performed and pass. A partial-depth clone of the delivered history
(`git clone --depth N`, a CI-style clone) is the package's own checkout
too once its window reaches a shipped record's head (the newest record
sits a few commits below the tip, so a `--depth 1` to `--depth 3` clone
holds none: it reads as a repository that does not carry the package's
own history and every head row is the vendored-copy SKIPPED row by name,
never a failure): the head rows of the records whose heads lie inside the
clone are performed and pass, and the rows of the records below the
shallow boundary are SKIPPED rows by name stating only what was checked
(no visible commit is the head or carries the tree; what lies below the
boundary was not checked; `git fetch --unshallow` decides it) -- never a
failure.  A linked worktree (`git worktree add`) of a shallow clone passes
too: gate V38's two constructions that clone the checkout (the shallow
state, the fetched-history leg) are SKIPPED there by name, because git's
local transport reads the worktree's own git dir for the shallow boundary
and would lose it -- the shallow clone's main checkout or a full clone
performs them; a history with a commit message reworded reads per record too
(the reworded commit resolves by its tree -- at the commit nearest the
tip carrying it, so a record shipped on top of a `--no-ff` merge commit
resolves at that merge or at the lane commit whose tree it carries
alike), and a record whose head and tree name nothing where the history
is whole FAILS by name. A PARTIAL clone (`git clone --filter=blob:none`
or `tree:0`): V36's head rows read per record (an object the clone does
not hold is a SKIPPED row by name for that record: the readers run with
lazy fetch off (`GIT_NO_LAZY_FETCH=1`, git from the 2024-05 maintenance
releases on) and every transport refused per protocol on the command line
(`protocol.<name>.allow=never` for file / ext / git / ssh / http / https,
the keys a repository's own configuration could otherwise set more
specifically than `protocol.allow`), so NOTHING is fetched from
the promisor and nothing is written into the clone's object store -- a
promisor whose upload-pack is a program is never run, on either leg
alone), and gate V38's
shallow-state and fetched-history constructions are SKIPPED by name
there (they pack a history the clone does not hold) -- the battery
passes, but those two controls are performed only from a full clone.
Gate V38 runs V36 on a copy in each of the off-history states and on a
depth-limited clone of the delivered history as the control, every
construction under its own git environment (no global or system git
configuration, repository discovery ceiled at the scratch parent), so a
signing hook or a stray checkout above the temporary directory does
not touch the verdict.  Every git command the battery -- and the shipped
producer / ship scripts (`scripts/_producer.py`) -- runs is ONE isolated
PLUMBING invocation (SPEC 'Provenance: git isolation': a scratch HOME,
`GIT_*` stripped, every program-valued configuration key neutralised on
the command line; `rev-parse` / `cat-file` / `rev-list` / `merge-base` /
`config --get` and an `ls-files --error-unmatch --cached` index lookup only
(no other `ls-files` option: `-m` and the other worktree-comparing forms,
which reach a repository's clean filter driver, are refused by name),
never `status` / `log` / `diff`; lazy fetch off and every transport
refused per protocol, so a partial clone's promisor is never contacted;
'partial / promisor' is decided as git itself decides it -- a promisor
flag git's boolean parser reads true, any partial-clone filter, the
partial-clone extension, or a promisor packfile -- and the battery's own
history constructions never run a transport against a checkout not so
proved, fetching only from a bare clone the helper wrote; no git version
floor is needed for that: an older git that cannot read the flag reports
the checkout partial, the named skip, never whole),
and 'dirty' is decided by
object -- the delivered files' tree sha against HEAD's committed subtree
-- so no program a repository's `.git/config` names (hook, fsmonitor, gpg
program, filter driver, upload-pack) is ever executed; the plumbing-only
rule is ENFORCED inside the helper (a `status` / `diff` / `log` request
raises `GitSubcommandRefused` before git runs, the subcommand must be the
first token of the caller's vector (a leading `-C` / `--namespace` /
`--config-env=` or any dash token is refused, so no porcelain rides
behind an allowed plumbing name), and so is a plumbing
OPTION outside its allow-list refused -- `cat-file --filters` / `--textconv`, the
modes that run a repository's filter and textconv driver programs, and
`--batch*` / `--path=` / `--use-mailmap`; `ls-files -m` or any option
beside the admitted `--error-unmatch --cached` (the worktree comparison
that runs a clean filter driver) -- so `.gitattributes` filter and
textconv drivers are unreachable) and every transport is refused for a
reader by `GIT_ALLOW_PROTOCOL` set empty as well as per protocol; the ship
scripts' producer block refuses by name unless the repository beside the
package is the package's OWN history in a clean state (a package copied
or committed into a foreign repository records no head); the two
measurement scripts read git through the same helper, and gate V36 binds
EVERY shipped receipt's measurement script to its blob at the producing
head unconditionally: identical bytes, or -- where the shipped bytes
differ -- a declared `script_rebind` block held by object (the change
stayed inside the git helpers `_git` / `git_info`, the verifier's CONSTANT
exempt set, never a list the record names, and those helpers equal the
verifier's canonical delegation text); a script that differs from its
producing blob with no block declared fails by name.  The delivered
history is a development history:
its earlier commit messages (before the commit identity was fixed to
`phyloexact@localhost`) name the development hosts, virtual environments
and working directories the package was built and measured on. Those are
commit metadata, not package content -- the tarball ships no history, no
gate, record or certificate reads a commit message, and every shipped
record is bound to a commit by its TREE (the delivered files), never by
its message; the history is kept as delivered rather than rewritten.
The `package_git_dirty: false` field of a shipped record is the
producer's DECLARATION (the ship scripts refuse to emit on a dirty tree),
held by form; it is not derivable from the shipped bytes -- the recorded
tree sha is what binds them. Every Python source the package parses and an interpreter also executes -- a governed module at import, a receipt's measurement script and its historical blob, the shipped modules the gates read by AST -- is decoded exactly as the import system decodes it (BOM, PEP 263 cookie), and a declared source encoding other than utf-8 is refused by name (`SourceEncodingRefused`): under a cookie naming another codec the interpreter would execute text a utf-8 reading never shows.

All 38 gates run green from a fresh clone, no GPU, no external data, in
a four-package venv (numpy, scipy, mpmath, sympy — the R2 legs then
appear as named skips) and in the same venv plus python-flint (the R2
legs run), on
any dependency versions the floors admit (the one version-sensitive check,
V23's fast-path fixture-bank bit-match, is hard on the scipy the banks were
cut with — `validate.V23_BANKED_SCIPY` — and a named advisory on any
other). The default battery is bounded and needs no GPU or external
data: gates V1–V25 and V27–V38 are code-checks — exact-arithmetic
identities on the shipped fixtures (mathematical known answers or values
computed live), tamper batteries that must fire, refusals that must name
their reason, the coverage gate V37 (every value-class verifier row
planted, the plants not run on an install counted as skipped legs) and
the tarball-path gate V38 — and a missing optional engine is a named
skip or a named refusal check, never a failure. Gate V26, the paper-parity sweep, runs
only its default legs: both pin sets sha-verified, the three-class tally
from the inventory object, every scope-certified row (forced-R1 refusal
by name, `auto` delivering a labeled R3) and the `px.compare` R0 tie; it
prints a named tier-exclusion line for the exact R1 rows (a declared
contract, not a skip). Those rows are the `parity` tier:
`python3 -m phyloexact.validate --parity` re-runs the exact R1 engine on
the inventory's fast-tier rows (m up to 33) and the `px.compare` computed
pair, and `--parity --full` runs every inventory row (m up to 59).
`--parity` also runs V28's eighteen-locus demonstration sweep and its
tRNA-Gln sum, V29's JC-limit containment and the zoo and GTR+Γ4
enclosures at the receipts' budget (the process count capped by the
capability probe's cgroup-aware core count and printed in the check
detail), V30's R2 adequacy on a longer tRNA-Gln prefix against the exact
R1 check, V32's larger JC+R windows, V34's free-κ enclosures of the
12-site fixture at the parity leaves budget (no clock), and V36's live
legs on those paths. V36's receipt legs
and its farm-shaped certificate need neither python-flint nor a GPU: the
receipts are verified on every install, the spectral farm's certificate
is produced through the kit's CPU reference engine (the GPU entry is a
named skip naming CUDA), and the GM lane is a named skip naming the
release's refusal (its R3 route is withheld). `--gates V26` runs one gate alone, `--gates V1,V6` any
subset. Walls are printed by the battery at run time and recorded in its
report; they depend on the host and are not part of this guide.
Any FAIL is a nonzero exit; the JSON report (`VALIDATION_REPORT.json`) is
the package's warrant; V26's per-row verdicts (`PAPER_PARITY_RESULTS.json`)
and V37's per-plant flip sets (`VERIFIER_COVERAGE_RESULTS.json`) land
beside it. The report goes to the current working directory by default
and `--report PATH` moves it; the two by-products follow the report --
unless the report directory lies INSIDE the package tree, in which case
they are written to a scratch directory under the temporary directory
(`$TMPDIR` honoured), named on stdout, instead, so the delivered files'
tree never carries a run's by-product; that scratch directory PERSISTS
after the run when a by-product was written into it (it is removed only
when empty) -- delete it, or point `--report` outside the package tree.
A direct call of the parity gate outside `validate.run()` writes its
verdict file into a fresh private directory of its own (never a fixed
name in the shared temporary directory) and names it.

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

## References

The prior work this package builds on, cited by the README's 'Prior work and
acknowledgments', by `MODELS.md` and by `phyloexact/hill/conventions.md`.
Entries with a DOI were re-resolved at CrossRef on 2026-09-29; the others were
checked against zbMATH Open or PubMed where a record exists.

### Phylogenetic models and theory

- R1 Jukes T. H., Cantor C. R. (1969) Evolution of protein molecules. In Munro H. N. (ed.), Mammalian Protein Metabolism, Vol. III, Academic Press, New York, 21–132. doi:10.1016/B978-1-4832-3211-9.50009-7
- R2 Kimura M. (1980) J. Mol. Evol. 16:111–120. doi:10.1007/BF01731581
- R3 Kimura M. (1981) Proc. Natl. Acad. Sci. USA 78:454–458. doi:10.1073/pnas.78.1.454
- R4 Felsenstein J. (1973) Syst. Zool. 22:240–249. doi:10.2307/2412304
- R5 Felsenstein J. (1981) J. Mol. Evol. 17:368–376. doi:10.1007/BF01734359
- R6 Hasegawa M., Kishino H., Yano T. (1985) J. Mol. Evol. 22:160–174. doi:10.1007/BF02101694
- R7 Tavaré S. (1986) Some probabilistic and statistical problems in the analysis of DNA sequences. In: Some Mathematical Questions in Biology — DNA Sequence Analysis (Proc. 18th Annu. Symp., New York 1984), Lectures on Mathematics in the Life Sciences 17, AMS, 57–86.
- R8 Yang Z. (1994) J. Mol. Evol. 39:306–314. doi:10.1007/BF00160154
- R9 Barry D., Hartigan J. A. (1987) Stat. Sci. 2:191–207 (with discussion, –210). doi:10.1214/ss/1177013353
- R10 Chang J. T. (1996) Math. Biosci. 137:51–73. doi:10.1016/S0025-5564(96)00075-2
- R11 Allman E. S., Rhodes J. A. (2003) Math. Biosci. 186:113–144. doi:10.1016/j.mbs.2003.08.004
- R12 Allman E. S., Rhodes J. A. (2008) Math. Biosci. 211:18–33. doi:10.1016/j.mbs.2007.09.001
- R13 Tuffley C., Steel M. (1998) Math. Biosci. 147:63–91. doi:10.1016/S0025-5564(97)00081-3
- R14 Lartillot N., Philippe H. (2004) Mol. Biol. Evol. 21:1095–1109. doi:10.1093/molbev/msh112
- R15 Rannala B., Yang Z. (2003) Genetics 164:1645–1656. doi:10.1093/genetics/164.4.1645
- R16 Hendy M. D., Penny D. (1989) Syst. Zool. 38:297–309. doi:10.2307/2992396
- R17 Hendy M. D., Penny D. (1993) J. Classif. 10:5–24. doi:10.1007/BF02638451
- R18 Székely L. A., Steel M. A., Erdős P. L. (1993) Adv. Appl. Math. 14:200–216. doi:10.1006/aama.1993.1011
- R19 Evans S. N., Speed T. P. (1993) Ann. Stat. 21:355–377. doi:10.1214/aos/1176349030
- R20 Cavender J. A., Felsenstein J. (1987) J. Classif. 4:57–71. doi:10.1007/BF01890075
- R21 Lake J. A. (1987) Mol. Biol. Evol. 4:167–191. doi:10.1093/oxfordjournals.molbev.a040433
- R22 Sturmfels B., Sullivant S. (2005) J. Comput. Biol. 12:204–228. doi:10.1089/cmb.2005.12.204
- R23 Pachter L., Sturmfels B. (eds.) (2005) Algebraic Statistics for Computational Biology, Cambridge University Press. doi:10.1017/CBO9780511610684
- R24 Semple C., Steel M. (2003) Phylogenetics, Oxford University Press. doi:10.1093/oso/9780198509424.001.0001
- R25 Steel M. (2016) Phylogeny: Discrete and Random Processes in Evolution, SIAM. doi:10.1137/1.9781611974485
- R26 Yang Z. (2000) Proc. R. Soc. B 267:109–116. doi:10.1098/rspb.2000.0974
- R27 Chor B., Hendy M. D., Holland B. R., Penny D. (2000) Mol. Biol. Evol. 17:1529–1541. doi:10.1093/oxfordjournals.molbev.a026252
- R28 Chor B., Hendy M. D., Snir S. (2006) Mol. Biol. Evol. 23:626–632. doi:10.1093/molbev/msj069
- R29 Goldman N. (1993) J. Mol. Evol. 36:182–198. doi:10.1007/BF00166252
- R30 Bollback J. P. (2002) Mol. Biol. Evol. 19:1171–1180. doi:10.1093/oxfordjournals.molbev.a004175
- R31 Lewis P. O. (2001) Syst. Biol. 50:913–925. doi:10.1080/106351501753462876

### Marginal likelihood / model selection

- R32 Lartillot N., Philippe H. (2006) Syst. Biol. 55:195–207. doi:10.1080/10635150500433722
- R33 Xie W., Lewis P. O., Fan Y., Kuo L., Chen M.-H. (2011) Syst. Biol. 60:150–160. doi:10.1093/sysbio/syq085
- R34 Fan Y., Wu R., Chen M.-H., Kuo L., Lewis P. O. (2011) Mol. Biol. Evol. 28:523–532. doi:10.1093/molbev/msq224
- R35 Skilling J. (2006) Bayesian Anal. 1(4):833–859. doi:10.1214/06-BA127
- R36 Maturana Russel P., Brewer B. J., Klaere S., Bouckaert R. R. (2019) Syst. Biol. 68:219–233. doi:10.1093/sysbio/syy050
- R37 Oaks J. R., Cobb K. A., Minin V. N., Leaché A. D. (2019) Syst. Biol. 68:681–697. doi:10.1093/sysbio/syz003
- R38 Fourment M., Magee A. F., Whidden C., Bilge A., Matsen F. A. IV, Minin V. N. (2020) Syst. Biol. 69:209–220. doi:10.1093/sysbio/syz046
- R39 Posada D., Crandall K. A. (1998) Bioinformatics 14:817–818. doi:10.1093/bioinformatics/14.9.817
- R40 Lanfear R., Frandsen P. B., Wright A. M., Senfeld T., Calcott B. (2017) Mol. Biol. Evol. 34:772–773. doi:10.1093/molbev/msw260
- R41 Kalyaanamoorthy S., Minh B. Q., Wong T. K. F., von Haeseler A., Jermiin L. S. (2017) Nat. Methods 14:587–589. doi:10.1038/nmeth.4285

### Software whose conventions/outputs/inputs are handled

- R42 Minh B. Q., Schmidt H. A., Chernomor O., Schrempf D., Woodhams M. D., von Haeseler A., Lanfear R. (2020) Mol. Biol. Evol. 37:1530–1534. doi:10.1093/molbev/msaa015
- R43 Nguyen L.-T., Schmidt H. A., von Haeseler A., Minh B. Q. (2015) Mol. Biol. Evol. 32:268–274. doi:10.1093/molbev/msu300
- R44 Stamatakis A. (2014) Bioinformatics 30:1312–1313. doi:10.1093/bioinformatics/btu033
- R45 Kozlov A. M., Darriba D., Flouri T., Morel B., Stamatakis A. (2019) Bioinformatics 35:4453–4455. doi:10.1093/bioinformatics/btz305
- R46 Swofford D. L. PAUP*: Phylogenetic Analysis Using Parsimony (*and Other Methods), Version 4.
- R47 Ronquist F., Teslenko M., van der Mark P., Ayres D. L., Darling A., Höhna S., Larget B., Liu L., Suchard M. A., Huelsenbeck J. P. (2012) Syst. Biol. 61:539–542. doi:10.1093/sysbio/sys029
- R48 Bouckaert R., Vaughan T. G., Barido-Sottani J., Duchêne S., Fourment M., Gavryushkina A., et al. (2019) PLoS Comput. Biol. 15:e1006650. doi:10.1371/journal.pcbi.1006650
- R49 Suchard M. A., Lemey P., Baele G., Ayres D. L., Drummond A. J., Rambaut A. (2018) Virus Evol. 4:vey016. doi:10.1093/ve/vey016
- R50 Barido-Sottani J., Bošková V., du Plessis L., Kühnert D., Magnus C., Mitov V., Müller N. F., et al. (2018) Syst. Biol. 67:170–174. doi:10.1093/sysbio/syx060
- R51 Fourment M., Holmes E. C. (2014) BMC Evol. Biol. 14:163. doi:10.1186/s12862-014-0163-6
- R52 Höhna S., Landis M. J., Heath T. A., Boussau B., Lartillot N., Moore B. R., Huelsenbeck J. P., Ronquist F. (2016) Syst. Biol. 65:726–736. doi:10.1093/sysbio/syw021
- R53 Lartillot N., Lepage T., Blanquart S. (2009) Bioinformatics 25:2286–2288. doi:10.1093/bioinformatics/btp368
- R54 Yang Z. (2007) Mol. Biol. Evol. 24:1586–1591. doi:10.1093/molbev/msm088
- R55 Zhang C., Mirarab S. (2022) Mol. Biol. Evol. 39(12):msac215. doi:10.1093/molbev/msac215
- R56 Mahbub M., Wahab Z., Reaz R., Rahman M. S., Bayzid M. S. (2021) Bioinformatics 37:3734–3743. doi:10.1093/bioinformatics/btab428

### Numerics and algorithms

- R57 Johansson F. (2017) IEEE Trans. Comput. 66:1281–1292. doi:10.1109/TC.2017.2690633 (Arb)
- R58 Hart W. B. (2010) In: Fukuda K., van der Hoeven J., Joswig M., Takayama N. (eds.), Mathematical Software – ICMS 2010, LNCS 6327, Springer, 88–91. doi:10.1007/978-3-642-15582-6_18 (FLINT)
- R59 Higham N. J. (2002) Accuracy and Stability of Numerical Algorithms, 2nd ed., SIAM. doi:10.1137/1.9780898718027
- R60 Moore R. E., Kearfott R. B., Cloud M. J. (2009) Introduction to Interval Analysis, SIAM. doi:10.1137/1.9780898717716; Tucker W. (2011) Validated Numerics: A Short Introduction to Rigorous Computations, Princeton University Press. doi:10.1515/9781400838974
- R61 Sobol' I. M. (1967) USSR Comput. Math. Math. Phys. 7(4):86–112. doi:10.1016/0041-5553(67)90144-9; Joe S., Kuo F. Y. (2008) SIAM J. Sci. Comput. 30:2635–2654. doi:10.1137/070709359; Roy P. T., Owen A. B., Balandat M., Haberland M. (2023) J. Open Source Softw. 8(84):5309. doi:10.21105/joss.05309
- R62 Veach E., Guibas L. J. (1995) Proc. SIGGRAPH '95, ACM, 419–428. doi:10.1145/218380.218498; Hesterberg T. (1995) Technometrics 37:185–194. doi:10.1080/00401706.1995.10484303; Owen A., Zhou Y. (2000) J. Am. Stat. Assoc. 95:135–143. doi:10.1080/01621459.2000.10473909
- R63 Del Moral P., Doucet A., Jasra A. (2006) J. R. Stat. Soc. B 68:411–436. doi:10.1111/j.1467-9868.2006.00553.x; Neal R. M. (2001) Stat. Comput. 11:125–139. doi:10.1023/A:1008923215028
- R64 Leon J. S. (1991) J. Symb. Comput. 12:533–583. doi:10.1016/S0747-7171(08)80103-4; McKay B. D., Piperno A. (2014) J. Symb. Comput. 60:94–112. doi:10.1016/j.jsc.2013.09.003
- R65 Susko E., Roger A. J. (2007) Mol. Biol. Evol. 24:2139–2150. doi:10.1093/molbev/msm144; Kosiol C., Goldman N., Buttimore N. H. (2004) J. Theor. Biol. 228:97–106. doi:10.1016/j.jtbi.2003.12.010; Dayhoff M. O., Schwartz R. M., Orcutt B. C. (1978) A model of evolutionary change in proteins. In Dayhoff M. O. (ed.), Atlas of Protein Sequence and Structure, Vol. 5, Suppl. 3, National Biomedical Research Foundation, Washington DC, 345–352.

### Data

- R66 O'Leary N. A., Wright M. W., Brister J. R., Ciufo S., Haddad D., McVeigh R., et al. (2016) Nucleic Acids Res. 44:D733–D745. doi:10.1093/nar/gkv1189 (RefSeq)
- R67 Kalvari I., Nawrocki E. P., Ontiveros-Palacios N., Argasinska J., Lamkiewicz K., Marz M., et al. (2021) Nucleic Acids Res. 49:D192–D200. doi:10.1093/nar/gkaa1047 (Rfam 14)
- R68 Messier W., Stewart C.-B. (1997) Nature 385:151–154. doi:10.1038/385151a0
- R69 Zhao M., Thom G., Faircloth B. C., Andersen M. J., Barker F. K., Benz B. W., Braun M. J., Bravo G. A., et al. (2026) Syst. Biol. 75(4):712–734. doi:10.1093/sysbio/syaf080 (online 2025-11-08; print 2026-06-12)
