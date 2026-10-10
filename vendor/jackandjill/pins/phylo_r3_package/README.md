# certified_evidence

The R3 ESTIMATOR for Bayesian tree evidence (marginal likelihood, fixed
topology): float Monte Carlo whose accuracy is MEASURED on a calibration
class, every result carrying its replicate spread. Pure numpy/scipy; the
calibration data and case inputs ship inside the package.

## The register law (read this first)

This suite emits numbers on a ladder of epistemic registers:

| register | what it is | this package? |
|---|---|---|
| R0 decidability | theorems about all methods/priors | no |
| R1 exact | rational numbers, zero error | no (anchors only) |
| R2 enclosure | rigorous intervals with proof | no (anchors only) |
| **R3 estimate** | **float Monte Carlo estimators, accuracy measured against R1/R2 anchors, replicate spread on every result** | **yes** |
| R4 the field | samplers with unknown error | graded, not shipped |

**Float-class law.** Everything this package returns is float-class:

1. An R3 number is an **ESTIMATE**: it never feeds an exact or enclosure
   (R0/R1/R2) claim and is never called one. If a claim needs exactness,
   it goes up the ladder, not through this package.
2. R3 accuracy is **MEASURED against exact/enclosure anchors** on a stated
   calibration class, never the reverse; the measured figure is indicative
   accuracy on that class, not a bound. The shipped calibration file is a
   table of deviations from R1-exact rational evidence values.
3. Every estimate carries `register='R3-estimate'`, **a `calibration_ref`**
   naming the versioned calibration file, **and its `replicate_spread`**
   (max - min of the run's independent internal replicates, nats): a run
   whose replicates disagree by more than the class tolerance is not a
   graded estimate. An estimate without its calibration reference is not
   a product of this package.
4. Any estimator change re-measures the record on the new bytes (a new
   calibration version banked on the changed estimator) and re-passes the
   **regression gate** before an estimate may carry the reference.

## Install / use in place

Runs in place (numpy + scipy required):

```bash
cd pins/phylo_r3_package                   # from the delivered package's root
python -c "import certified_evidence"       # gate 1
```

The package is vendored HERE and used in place; an editable install of it
(`pip install -e .` in this directory) would register a second top-level
`certified_evidence` beside the vendored one, which the pin layer of the
enclosing package refuses by name -- do not install it.

## API example

```python
from certified_evidence import Estimator, JC69, load_calibration

cal = load_calibration()                       # R3-cal-synth-v2 (the default table)
ds, tree, exact = cal.calibration_case(cal.case_ids[0])

est = Estimator(model=JC69(), mode='v2')       # v2 = copula components + scaled pilot (default)
res = est.evidence(ds, tree=tree, budget=100000, seed=1)

print(res.logZ)                                # the logZ ESTIMATE (pooled over the replicates)
print(res.register)                            # 'R3-estimate'
print(res.replicate_logZ, res.replicate_spread) # the internal replicates and their spread (nats)
print(res.calibration_ref)                     # version + truth-graded summary
print(f'dev vs R1-exact anchor: {res.logZ - exact:+.5f}')
print(res.certificate())                       # JSON-ready claim record
```

(Also shipped as `examples/readme_example.py`.)

Your own data:

```python
from certified_evidence import Dataset
ds = Dataset.from_fasta('my_quartet.fa')          # or .from_nexus / .from_rows
ds = Dataset.from_fold_counts(W)                  # 15-vector, quartets, JC-only
res = est.evidence(ds, tree='((a,b),c,d);', budget=100000, seed=0)
```

Columns containing non-ACGT symbols are dropped and counted in
`ds.dropped`. The model is JC69 in the x-parameterization: per-edge
`x_e ~ U[0,1]` iid (exactly an Exp(4/3) branch-length prior), uniform root;
`logZ = log E_x[P(data|x)]`; dimension = number of edges.

### Estimator modes

| mode | what | when |
|---|---|---|
| `'v2'` (default) | multi-start pilot (20% of budget, cap 400k, `engine.PILOT_CHAINS` dispersed chains) -> one Beta-marginal Gaussian-copula component per distinct mode, the tree's symmetric images of every mode included -> deterministic-mixture scrambled-Sobol RQMC-IS in `REPLICATES` independent scramblings | production estimates; supports Beta priors |
| `'v1'` | the same multi-start mixture with product-Beta components (pilot `min(50000, budget//5)`) | the repro path; what the calibration tables were banked on |
| `'survey'` | batched lockstep quartet engine: many fold-count windows simultaneously, the same multi-start + symmetric-image mixture per window | genome-scale scans |

**Why a mixture over symmetric images.** A quartet whose two row pairs are
identical or near-identical, scored on a topology that separates them, has a
branch-length integrand with two modes that are images of each other under
the tree's automorphisms (swap within a cherry, exchange of the cherries);
a single pilot chain finds one and a single fitted proposal then reads
ln 2 low. The pilot runs several dispersed chains AND proposes from every
automorphic image of every mode it finds (`engine.quartet_symmetries`), the
importance stage a deterministic mixture over the distinct components, so
the estimate covers every image whether or not a chain visited it.

```python
est = Estimator(mode='survey')
sr = est.survey(W_matrix, budget=20000, seed=0)   # W_matrix: (n_windows, 15)
sr.logZ['12|34']                                   # (n_windows,) per topology
```

### Plug-in likelihoods (arbitrary models)

```python
from certified_evidence import PlugInLoglik
model = PlugInLoglik(loglik=my_loglik, dim=8, name='GTR+G-quartet')
res = Estimator(model=model).evidence(None, budget=200000, seed=0)
```

`my_loglik` takes an `(n, d)` array of points in `[0,1]^d` and returns `(n,)`
log-likelihoods; you own the cube-to-parameter map and its Jacobian.

**Fold-shortcut caveat.** The built-in JC engine compresses alignments to
fold-class counts (per-eval cost independent of sequence length). That
compression is a sufficient statistic **only for base-symmetric models**
(JC69 / Neyman-k: equal exchange rates, uniform root). It is *not* valid for
K2P/HKY/GTR. The `Model.fold_symmetric` flag gates this: fold-count datasets
and the survey engine refuse models that don't declare it. Plug-in models get
no fold shortcut and no free calibration transfer — the shipped calibration
was measured on JC anchors; re-grade against R2 enclosure anchors before
leaning on plug-in error bars.

## K2P (first-class model)

`model=K2P()` is the second first-class model: per-edge (x_e, y_e) Kimura
two-parameter on the mech domain D = {0<x<1, 0<y<sqrt(x)} (the image of
alpha, beta, t > 0), uniform root, PURINE-FIRST base order (A,G,C,T).
Columns fold to the 36 D4-orbit classes (the u36 sufficient statistic for
ts/tv models with the D4 symmetry) — per-eval cost independent of sequence
length, ANY number of sites; the JC 15-fold is NOT sufficient for K2P, so
`fold_symmetric` stays False and fold-count datasets are refused.  Kernel:
`fastlik_k2p.py` (numba, mirrors the JC fastlik; numpy fallback bit-checked).
Cube prior transform (documented contract): x = ux^(2/3), y = uy*ux^(1/3)
pushes U[0,1]^2 to exactly the normalized mech prior (no Jacobian, no
rejection); the returned loglik carries + nedge*ln(2/3) so that
E_u[exp(loglik)] is the Lebesgue-convention evidence of the exact R1
engine (`pins/phylo_k2p_engine`; normalized = Z*(3/2)^nedge).

A K2P estimate carries a K2P calibration reference automatically
(`Model.calibration_key = 'k2p-v2'`); the JC table is never silently
substituted.  A SYNTHETIC K2P record IS bundled: `data/calibration_k2p_v2/`
(21 cases anchored to the shipped exact R1 K2P engine at
`pins/phylo_k2p_engine`, the whole micro envelope N<=35, banked on this
estimator), so `Estimator(model=K2P())` resolves out of the box; the
previous estimator's K2P tables (`data/calibration_k2p_v1/`, 19 cases
anchored to the shipped exact R1
K2P engine at `pins/phylo_k2p_engine`, calibrated through N<=32) with the
`k2p-v1.1` addendum at `data/calibration_k2p_v1_1/` (21 cases) stay
shipped as its record.
As with the JC table, the bundled record grades the estimator's
MACHINERY; for production error bars on your own data class,
re-calibrate against your own exact anchors and pass
`calibration=CalibrationTable(path)` explicitly.  Kernel validation:
phyloexact gate V16 (calibration-free identity legs).

## Calibration files are first-class objects

`certified_evidence/data/calibration_v2/calibration.json` is the versioned,
truth-graded error record of the estimator — banked runs, deviations from
R1-exact anchors, summary statistics, and gate tolerances derived from
them by the rule the table states.

The default table (`R3-cal-synth-v2`): 6 exact-graded synthetic JC69
quartet cases (d=5; simulated under JC69 itself with a seeded generator —
no biological data) x 2 budgets (1e4, 1e5 evals) x 4 seeds, the v1 mode of
this estimator, anchors computed live by the exact R1 engine; the table's
`provenance.engine` block records the sha256 of every estimator module it
was banked on.  The previous estimator's table (`R3-cal-synth-v1`,
`data/calibration_v1/`, same cases) stays shipped as that estimator's
record.  A record grades the estimator's machinery; for production error
bars on your own data class, re-calibrate against your own exact anchors
and cut a new calibration version from its gate report.

```python
cal = load_calibration('v2')
cal.summary(100000)          # recorded stats at the 1e5 tier
cal.banked(cal.case_ids[0], 10000, 3)   # one recorded cell
cal.tolerances               # the gate tolerances, recorded not ad hoc
```

## Regression gate (the estimator-change contract)

One command re-runs the 6 cases x 2 budgets x 4 seeds and diffs against
the shipped table:

```bash
python -m certified_evidence.gate                 # full gate, exit 0 = PASS
python -m certified_evidence.gate --quick         # smoke: the smallest budget of the table x 2 seeds
python -m certified_evidence.gate --mode v2       # accuracy-gate a new estimator
python -m certified_evidence.gate --report gate.json
```

Checks, with tolerances **banked in the calibration file**:

* **REPRO** (`--mode v1` only): per run, `|logZ - recorded| <= 1e-6`.
  The v1 path is deterministic given (seed, budget); in the recording
  environment the diff is exactly 0.0.
* **ACCURACY** (every mode): per run and per budget within the
  tolerances recorded in the calibration file (derived mechanically
  from the measured deviations).

Law: **any change to the estimator (engine.py, estimator.py, survey.py) is
banked anew: a *new* calibration version cut from the changed estimator's
own runs (REPRO then holds on it bit-for-bit on the banking build), the
accuracy gate re-passed; it never silently inherits the previous version
id, and the previous table stays shipped as the previous estimator's
record.**

## Prior sensitivity (Beta-family reweighting)

Evidence is computed for stated priors, and prior fragility is an output,
not an objection:

```python
from certified_evidence import BetaPrior, prior_sensitivity

pri = {'tight': BetaPrior(2.0, 1.0), 'loose': BetaPrior(0.7, 0.7)}
sens = prior_sensitivity(est, ds, tree, pri, budget=100000, seed=1)
sens['tight']['delta_vs_uniform']    # logZ shift vs the uniform prior
```

This is the R3 (float-class) path: each prior is a fresh v2 estimate with
the Beta log-density absorbed into pilot target and IS weights.

**Exact-ready for JC (documented hook).** For JC the evidence is a finite
lattice sum `Z = sum_u W_u * M_u` where the integer-atom lattice weights
`W_u` are *prior-independent*; only the moment table
`M_u = prod_e E[x_e^{u_e}]`, `E[x^u] = prod_k (a+k)/(a+b+k)`, changes with
the prior. `beta_moment` / `exact_moment_table` already compute exact
rational moments (`Fraction`); `exact_reweight(W_u, prior)` is the stub that
completes to an **R1-exact** prior-sensitivity statement the moment the R1
engine exports its lattice weights. Until then the float-class path above is
the product.

## Layout

```
certified_evidence/
  registers.py     register ladder + the float-class law
  dataset.py       Dataset (fasta/nexus/rows/fold-counts), fold classes
  models.py        Model interface; JC69 built-in; PlugInLoglik
  engine.py        v1/v2 estimator cores (multi-start mixture, symmetric images, replicated IS) + JC pruning
  estimator.py     Estimator front end -> EvidenceResult (+register, +cal ref)
  survey.py        batched lockstep quartet engine; stabilizer utilities
  prior.py         BetaPrior, prior_sensitivity, exact-ready moment machinery
  calibration.py   CalibrationTable / CalibrationRef, versioned loading
  gate.py          the regression gate runner
  data/calibration_v2/
    calibration.json   the default 6-case synthetic JC table + tolerances (this estimator)
    cases/             the 6 case inputs (nexus + newick)
  data/calibration_k2p_v2/   the K2P table on this estimator (21 cases)
  data/calibration_v1/, data/calibration_k2p_v1/, data/calibration_k2p_v1_1/
                     the previous estimator's tables (its record; same cases)
```

Per-case input sha256 authorities are recorded in `calibration.json`.
