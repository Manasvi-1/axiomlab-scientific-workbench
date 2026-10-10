# H2 convention checklist — per-package audit rows (the grader's gate)

Binding fence: **convention audit before ANY
impossibility claim.** grader.py reads this file; a package whose section
does not carry `STATUS=pinned` gets verdict
`SCOPE CERTIFICATE — convention-unaudited: <package>` — arithmetic flags may still be
reported (raw number comparisons under stated assumptions), but no
impossibility claim is ever made for an unaudited package.

Pinning a row is manual audit work: read the package's source/manual, fix each
convention in writing with a chapter-and-verse citation, and add a
fixed-point evaluation where possible. A row is never assumed pinned.
Current state: iqtree PINNED (source tag v2.3.6 + 11 verification runs,
38/38 comparison checks); all other rows unaudited.

**References for the audited programs** (full list with the same entries:
GUIDE.md, 'References'):

- IQ-TREE 2: Minh B. Q., Schmidt H. A., Chernomor O., Schrempf D., Woodhams M. D., von Haeseler A., Lanfear R. (2020) Mol. Biol. Evol. 37:1530–1534. doi:10.1093/molbev/msaa015
- IQ-TREE: Nguyen L.-T., Schmidt H. A., von Haeseler A., Minh B. Q. (2015) Mol. Biol. Evol. 32:268–274. doi:10.1093/molbev/msu300
- RAxML: Stamatakis A. (2014) Bioinformatics 30:1312–1313. doi:10.1093/bioinformatics/btu033
- RAxML-NG: Kozlov A. M., Darriba D., Flouri T., Morel B., Stamatakis A. (2019) Bioinformatics 35:4453–4455. doi:10.1093/bioinformatics/btz305
- PAUP* 4: Swofford D. L. PAUP*: Phylogenetic Analysis Using Parsimony (*and Other Methods), Version 4.
- MrBayes 3.2: Ronquist F., Teslenko M., van der Mark P., Ayres D. L., Darling A., Höhna S., Larget B., Liu L., Suchard M. A., Huelsenbeck J. P. (2012) Syst. Biol. 61:539–542. doi:10.1093/sysbio/sys029
- BEAST 2.5: Bouckaert R., Vaughan T. G., Barido-Sottani J., Duchêne S., Fourment M., Gavryushkina A., et al. (2019) PLoS Comput. Biol. 15:e1006650. doi:10.1371/journal.pcbi.1006650
- BEAST 1.10: Suchard M. A., Lemey P., Baele G., Ayres D. L., Drummond A. J., Rambaut A. (2018) Virus Evol. 4:vey016. doi:10.1093/ve/vey016
- physher: Fourment M., Holmes E. C. (2014) BMC Evol. Biol. 14:163. doi:10.1186/s12862-014-0163-6
- ASTER / wASTRAL: Zhang C., Mirarab S. (2022) Mol. Biol. Evol. 39(12):msac215. doi:10.1093/molbev/msac215
- wQFM: Mahbub M., Wahab Z., Reaz R., Rahman M. S., Bayzid M. S. (2021) Bioinformatics 37:3734–3743. doi:10.1093/bioinformatics/btab428
- Mkv / ascertainment conditioning: Lewis P. O. (2001) Syst. Biol. 50:913–925. doi:10.1080/106351501753462876
- unconstrained log-likelihood: Goldman N. (1993) J. Mol. Evol. 36:182–198. doi:10.1007/BF00166252

Checklist items per package (what "pinned" must answer, in writing):

1. **lnL definition** — natural log? ordered product of per-site pattern
   probabilities? any multinomial coefficient? printed sign (`-ln L`
   positive vs `Ln likelihood` negative)?
2. **N definition** — sites counted before/after removing constant or
   duplicate columns? codon units (N in codons vs nucleotides)? does the
   printed N match the likelihood product length?
3. **K definition** — "distinct site patterns": computed on which site set?
   do gap/ambiguity characters distinguish patterns?
4. **Missing data** — gappy sites scored by marginalizing missing taxa?
   (If yes, checks (i)/(ii) are NOT theorems on gappy data — the
   mask-stratification effect, ceiling.py docstring.)
5. **+I handling** — invariant-site mixture: any site-level conditioning or
   renormalization beyond a plain mixture? (plain mixture keeps all
   ceilings valid)
6. **Ascertainment / Mkv** — +ASC or Lewis (2001, Syst. Biol. 50:913)
   Mkv/ascertainment conditioning: which
   correction, applied to which sites, is the printed lnL conditional?
7. **Codon / partition units** — per-partition lnL scaling, linked vs
   unlinked branch lengths, is the printed total the sum of partition
   lnLs on a common site unit?
8. **Unconstrained lnL** — formula (sum n_k ln(n_k/N)?), same pattern
   definition as the tree lnL, same site set?
9. **Marginal likelihood** — estimator (HM / SS / PS), nats, temperature-1
   endpoint, same data and likelihood convention as lnL_ML?

---

## iqtree
STATUS=pinned
Pinned against source tag v2.3.6 (github.com/iqtree/iqtree2;
local binary "IQ-TREE multicore version 2.3.6 ... built Aug 1 2024").
Every reading below was checked verbatim against the v2.3.6 source (the
cited file/line anchors are stable format strings in
main/phyloanalysis.cpp, the report writer) and verified by 11 runs of
that binary on constructed trap-case alignments covering gap and
ambiguity characters, duplicate sequences and columns, +I, +ASC,
partitions, and codon models. An independent recomputation of N, K, and
the unconstrained lnL from the raw alignments (the ceiling.py
conventions) matched the 11 reports on all 38 comparison checks.
Items below are the pinned readings.

1. **lnL definition** — natural log; `tree_lh = sum_k n_k ln L_k` over
   distinct site patterns (phylokernelnew.h ~L3066), i.e. the ordered-data
   product over sites, NO multinomial coefficient; printed NEGATIVE with
   4 decimals ("Log-likelihood of the tree:", phyloanalysis.cpp L759).
2. **N definition** — `getNSite()` = ALL alignment columns (constant,
   duplicate, gappy, even all-gap columns — verified empirically on an
   alignment with an all-gap column); T includes removed identical
   duplicates (`getNSeq()+nremoved_seqs`, phyloanalysis.cpp L141). N is
   the exact likelihood-product length, in the printed unit: nucleotide /
   amino-acid / CODON (codon models count codons: a 60-nt codon-model
   run prints "20 codon sites"). Printed N matches the product length in
   every verification run.
3. **K definition** — `alignment.size()` = distinct ENCODED columns of
   the same N sites (phyloanalysis.cpp L163). All pure-missing chars
   (`- ? ~ . ! N X O` DNA; `- ? ~ . ! X * U O` protein) collapse to ONE
   unknown state; DNA `U`->T; partial-ambiguity codes (DNA RYWSKMBHDV,
   protein BZJ) are OWN states and DO distinguish patterns
   (buildStateMap, alignment.cpp L1347-1396). ceiling.py reproduces K
   EXACTLY on this convention in all verification cases incl. gaps,
   ambiguity, duplicates, codon (38/38). Duplicate-sequence removal is
   neutral for N/K/unconstrained (a duplicate row cannot change column
   distinctness; verified on a duplicate-sequence run).
4. **Missing data** — YES, marginalization: unknown-state leaf vector is
   all ones (computeTipPartialLikelihood, phylotreesse.cpp ~L287);
   ambiguity codes sum the compatible subset. => The gap-mask-STRATIFIED
   sup ceiling IS a theorem for IQ-TREE lnL (held in all 11 runs); the
   pooled unconstrained lnL is NOT a ceiling on gappy data — one gappy
   verification case is a real correct run with lnL -64.0944 >
   unconstrained -65.5227. Checks (i)/(ii) require the zero-gap
   precondition, exactly as coded.
5. **+I handling** — plain mixture: cat_prop=(1-p_invar)(/ncat),
   ptn_invar[ptn]=p_invar*pi(const_char) ADDED per site (rateinvar.h L77,
   rategammainvar.cpp L313, phylotreesse.cpp L549, phylokernelnew.h
   L2424); no conditioning/renormalization => all ceilings stay valid
   (verified on a +I run). Same for +G/+R (category reweighting inside
   one mixture).
6. **Ascertainment / Mkv** — `+ASC` = Lewis (2001, Syst. Biol. 50:913)
   Mkv/ascertainment conditioning:
   `tree_lh -= getNSite()*log(1-prob_const)` (phylokernelnew.h
   L3212-3221); doc: "+ASC will correct the likelihood conditioned on
   variable sites." Reported lnL is CONDITIONAL, inflated by
   -N ln(1-p_const) > 0 (verified at fixed tree on a +ASC run: constant
   per-site shift 0.75836 nats, total 15.1672 = N x shift).
   Ceiling/unconstrained comparisons are N/A under +ASC (both checks
   exclude it).
7. **Codon / partition units** — codon: N,K,lnL all in codon units (the
   two-integer check stays valid with the printed N,K). Partitions:
   printed total lnL is the joint sum; unconstrained = SUM of
   per-partition multinomials with per-partition patterns and N_p
   (SuperAlignment::computeUnconstrainedLogL, superalignment.cpp L1641;
   measured on identical data: -61.6073 partitioned vs -71.2824 pooled).
   TRAP: "(X% missing data)" in partitioned reports counts partition
   COVERAGE (computeMissingData L1650), not gap characters — never gap
   evidence.
8. **Unconstrained lnL** — `sum_k n_k(ln n_k - ln N)` over the SAME
   pattern definition and site set as the tree lnL
   (computeUnconstrainedLogL, alignment.cpp L5397) = ln of ceiling.py's
   sup ceiling prod(n_k/N)^{n_k} on the same convention; matched to
   print precision (<=5.2e-5 nats) on all 10 reports carrying it.
9. **Marginal likelihood** — none exists in `.iqtree` output; check (iii)
   structurally N/A for iqtree.

**Grader applicability under this pin** (which checks can ever claim):
- check (i) lnL<=unconstrained: applicable-True IFF per-sequence
  gap/ambiguity evidence shows 0.00% AND no +ASC. NOTE: that evidence
  lives in the .log (screen output), NOT in the `.iqtree` report — a bare
  `.iqtree` can never verify it (flags stay non-claimable scope
  certificates); concatenating the run's .log supplies it.
- check (ii) two-integer (N,K): applicable-True IFF zero-gap evidence AND
  unit in {nucleotide, amino-acid, codon} AND no +ASC.
- check (iii) marginal<=lnL: N/A always (no marginals in iqtree output).
- +ASC runs: (i) and (ii) both N/A (conditional likelihood, item 6).
- Gappy alignments: (i)/(ii) flags are scope certificates, never claims
  (item 4 is a theorem-level reason, not a formality: the gappy
  verification run fails (i) with no error by the package).

## raxml
STATUS=unaudited
Notes: RAxML/RAxML-NG print `Final LogLikelihood:`; pattern compression
("Alignment Patterns") definition unpinned; per-partition scaling unpinned.

## paup
STATUS=unaudited
Notes: sign trap — PAUP* prints `-ln L` as a positive number. Parser
captures both forms; nothing pinned.

## mrbayes
STATUS=unaudited
Notes: marginal-likelihood tables (arithmetic/harmonic mean, stepping-
stone) parsed best-effort; estimator semantics (item 9) unpinned.

## beast
STATUS=unaudited
Notes: BEAST 1/2 logZ via PS/SS in the .log/screen output; units and
temperature-endpoint conventions unpinned.

## physher
STATUS=unaudited
physher — Fourment & Holmes (2014), BMC Evol. Biol. 14:163; we thank
M. Fourment for physher, a reference implementation this rung relies on.
Notes: in our tests one published incomplete-gamma implementation (a
Lentz continued-fraction `gcf` loop) is defective for alpha >~ 3.4,
shifting category rates; cap third-party +Gamma reference values at
alpha <= 3 and arbitrate discretizations with mpmath. Version range and
receipt to be pinned before any audit claim names the program.

---

# Grader check (i) magnitude mode — spec note (v1.2 target; NOT in v1.1)

grader.py v1.1 implements check (i) as a pure impossibility test: the
report's own lnL_ML against its own unconstrained lnL, sign only. A
magnitude mode — grading the SIZE of the gap against a proved finite-N
headroom budget — is specified below but not built; v1.1 behavior is
unchanged until v1.2 implements it.

> check (i) magnitude mode (optional; default OFF — the zero-data
> impossibility behavior is unchanged). Active only for pinned packages.
> Computes G_obs = unconstrained lnL − lnL_ML from the report's own
> numbers and grades it against h_δ = mean + tail.
> - tail ε₊(N, K_p, δ): a proved concentration bound on G at confidence
>   1−δ for a fixed iid-site model over a pattern space of size K_p.
>   Config: `hl.delta` (default 0.05); `hl.tail_column` ∈
>   {`ambient` (default; K_p = the full pattern space B^T, unconditional
>   for positive iid-site models), `k_obs` (emits the condition
>   K_p ≤ K_obs verbatim in the certificate)}.
> - mean bound on E[G]: REQUIRED input certificate — exact enumeration
>   when B^T is enumerable, else Monte Carlo with a rigorous enclosure;
>   at small N where B^T is enumerable the exact route is required.
>   Absent a mean certificate the grader emits only the one-sided form:
>   "rejects every fixed iid-site model with E[G] ≤ G_obs − ε₊(δ)".
> - Verdict vocabulary: `GAP-EXCEEDS-HEADROOM(δ)` — "adequacy rejection of
>   the reported model, treated as fixed" (mandatory wording). The gap is
>   NEVER reported as a misfit magnitude: G_obs conflates model misfit
>   with finite-N overfitting headroom, and the report's two numbers do
>   not identify the split.
> - Applicability: inherits check (i)'s preconditions (no +ASC, zero-gap
>   evidence verified from the .log). Gap-evidenced files REFUSE magnitude
>   mode: the headroom bound is proved for ungapped data, and the
>   gap-mask-stratified extension it would need is not part of this
>   package. No cross-report or cross-N output (per-site gaps are not
>   comparable across N — the headroom term shrinks with N).
