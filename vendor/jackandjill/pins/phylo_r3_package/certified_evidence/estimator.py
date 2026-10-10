"""Estimator: the R3 evidence ESTIMATOR (float Monte Carlo, measured calibration).

Modes
-----
  'v2'      (default) multi-start pilot (20% of budget, cap 400k evals, over
            engine.PILOT_CHAINS dispersed chains) -> one Beta-marginal
            Gaussian-copula component per distinct mode, the tree's
            symmetric images of every mode included -> deterministic-mixture
            scrambled-Sobol RQMC-IS.  Supports Beta-family priors.
  'v1'      the same multi-start mixture with product-Beta components and
            pilot = min(50000, budget//5).  Uniform prior only.
  'survey'  batched lockstep quartet engine: many windows (fold-count
            15-vectors) estimated simultaneously per topology, the same
            multi-start + symmetric-image mixture per window.  JC-only.

REPLICATES.  Every evidence call runs its importance stage as REPLICATES
independent internal replicates (independent scramblings on disjoint
sub-seeds, the post-pilot budget split between them, one fitted mixture),
reports the pooled estimate as logZ, and carries the replicate
log-evidences and their SPREAD (max - min, nats) in the result and its
certificate: a run whose replicates disagree by more than the calibration
class's tolerance is not a graded estimate, and says so.

Every result carries register='R3-estimate' plus the calibration reference
of the shipped, versioned calibration file.  Register law: these are
ESTIMATES whose accuracy is measured against exact/enclosure anchors on a
stated class; they never feed, and are never called, an exact or enclosure
claim.
"""
from dataclasses import dataclass, field

import numpy as np

from . import engine
from .calibration import default_calibration, CalibrationRef
from .models import JC69, Model, PlugInLoglik
from .prior import BetaPrior
from .registers import REGISTER

MODES = ('v2', 'v1', 'survey')

REPLICATES = 4            # independent internal replicates of every evidence run's importance stage


def combine_replicates(lzs):
    """log of the MEAN of equal-size replicates' evidence estimates, and
    their spread (max - min of the replicate log-evidences, nats)."""
    lzs = np.asarray(lzs, dtype=float)
    from scipy.special import logsumexp
    return float(logsumexp(lzs) - np.log(len(lzs))), float(lzs.max() - lzs.min())


def replicate_spread(lzs):
    """max - min of the replicate log-evidences (nats); 0.0 for one."""
    lzs = [float(z) for z in lzs]
    return float(max(lzs) - min(lzs)) if lzs else 0.0


@dataclass
class EvidenceResult:
    logZ: float
    register: str
    calibration_ref: CalibrationRef
    mode: str
    budget: int
    n_evals: int
    seed: int
    model: str
    prior: str
    meta: dict = field(default_factory=dict)
    replicate_logZ: list = field(default_factory=list)
    replicate_spread: float = 0.0

    def certificate(self):
        """Machine-checkable claim record (JSON-ready)."""
        return dict(logZ=self.logZ, register=self.register,
                    calibration_version=self.calibration_ref.version,
                    calibration_path=self.calibration_ref.path,
                    calibration_summary=self.calibration_ref.summary,
                    estimator_mode=self.mode, budget=self.budget,
                    n_evals=self.n_evals, seed=self.seed, model=self.model,
                    prior=self.prior, meta=self.meta,
                    replicates=len(self.replicate_logZ),
                    replicate_logZ=[float(z) for z in self.replicate_logZ],
                    replicate_spread=float(self.replicate_spread))

    def __repr__(self):
        return (f'EvidenceResult(logZ={self.logZ:.6f} (ESTIMATE), '
                f"register='{self.register}', mode='{self.mode}', "
                f'n_evals={self.n_evals}, replicates={len(self.replicate_logZ)}, '
                f'replicate_spread={self.replicate_spread:.4f} nats, '
                f'calibration={self.calibration_ref.version})')


@dataclass
class SurveyResult:
    logZ: dict                    # topology -> (nw,) array
    register: str
    calibration_ref: CalibrationRef
    budget: int
    seed: int
    n_windows: int
    model: str = 'JC69'
    replicate_logZ: dict = field(default_factory=dict)     # topology -> (R, nw) array
    replicate_spread: dict = field(default_factory=dict)   # topology -> (nw,) array

    def __repr__(self):
        topos = ', '.join(self.logZ)
        return (f'SurveyResult({self.n_windows} windows x [{topos}] (ESTIMATES), '
                f"register='{self.register}', "
                f'calibration={self.calibration_ref.version})')


class Estimator:
    """certified_evidence estimator front end (an R3 ESTIMATOR: float Monte
    Carlo with measured calibration and a replicate spread on every result).

    Parameters
    ----------
    model : Model (default JC69()).  Use PlugInLoglik for arbitrary models.
    mode : 'v2' (default) | 'v1' | 'survey'
    calibration : CalibrationTable, defaults to the shipped table.
    """

    def __init__(self, model=None, mode='v2', calibration=None):
        self.model = model if model is not None else JC69()
        if not isinstance(self.model, Model):
            raise TypeError('model must be a certified_evidence Model')
        if mode not in MODES:
            raise ValueError(f'mode must be one of {MODES}')
        self.mode = mode
        if calibration is not None:
            self.calibration = calibration
        else:
            # models may declare their own calibration file (e.g. K2P ->
            # 'k2p-v1'); a declared key MUST resolve — no silent fallback
            # to a foreign model's calibration (register law).
            key = getattr(self.model, 'calibration_key', None)
            if key is None:
                self.calibration = default_calibration()
            else:
                from .calibration import load_calibration
                self.calibration = load_calibration(key)

    # ---------- single-case evidence ----------

    def evidence(self, dataset=None, tree=None, budget=100000, seed=0,
                 prior=None):
        """Estimate logZ = log E_prior[ P(data|x) ] for one dataset+tree.

        dataset : Dataset (may be None for PlugInLoglik models)
        tree    : newick string (or path semantics owned by the caller)
        prior   : BetaPrior or None (None = the banked uniform prior);
                  v2 only — v1 and survey are uniform-prior pipelines.
        Returns EvidenceResult (logZ = log-mean of REPLICATES replicates,
        replicate_logZ, replicate_spread).
        """
        if (dataset is not None and dataset.kind == 'fold_counts'
                and not self.model.fold_symmetric):
            raise ValueError(
                f'fold-count datasets require a base-symmetric model; '
                f'{self.model.name} does not declare fold_symmetric '
                f'(the fold class is not a sufficient statistic for it)')
        if self.mode == 'survey':
            return self._evidence_via_survey(dataset, tree, budget, seed)

        loglik_fn, d, meta = self.model.build_loglik(dataset, tree)
        meta = dict(meta)
        symmetries = tuple(meta.pop('symmetries', ()) or ())
        if prior is not None and not isinstance(prior, BetaPrior):
            raise TypeError('prior must be a BetaPrior')
        if prior is not None and prior.is_uniform:
            prior = None
        if prior is not None:
            prior = prior.broadcast(d)
        if self.mode == 'v1' and prior is not None:
            raise ValueError("mode='v1' is the uniform-prior pipeline; "
                             "use mode='v2' for Beta-family priors")

        if self.mode == 'v1':
            # defensive_mix: model-declared uniform stratum (K2P = 0.05;
            # JC declares nothing -> 0.0).  See engine.rqmc_is_mixture.
            lz, n_evals, ncomp, lzs = engine.estimate_v1(
                loglik_fn, d, budget, seed,
                defensive=getattr(self.model, 'defensive_mix', 0.0),
                symmetries=symmetries, replicates=REPLICATES)
        else:
            lz, n_evals, ncomp, lzs = engine.estimate_v2(
                loglik_fn, d, budget, seed,
                log_prior_fn=None if prior is None else prior.logpdf,
                symmetries=symmetries, replicates=REPLICATES)
        logZ, spread = float(lz), replicate_spread(lzs)
        meta['mixture_components'] = int(ncomp)
        meta['symmetric_images'] = len(symmetries)

        return EvidenceResult(
            logZ=logZ, register=REGISTER,
            calibration_ref=self.calibration.ref(), mode=self.mode,
            budget=int(budget), n_evals=int(n_evals), seed=int(seed),
            model=self.model.name,
            prior=repr(prior) if prior is not None else 'uniform (banked)',
            meta=dict(meta, tree=tree if isinstance(tree, str) else None),
            replicate_logZ=lzs, replicate_spread=spread)

    def _evidence_via_survey(self, dataset, tree, budget, seed):
        from .survey import quartet_topology
        if dataset is None or tree is None:
            raise ValueError("mode='survey' needs a quartet dataset + tree")
        if dataset.ntaxa != 4:
            raise ValueError("mode='survey' is the quartet engine (4 taxa)")
        W = dataset.fold_counts()
        topo = quartet_topology(tree, dataset.taxa)
        sr = self.survey(W[None, :], budget=budget, seed=seed,
                         topologies=(topo,))
        return EvidenceResult(
            logZ=float(sr.logZ[topo][0]), register=REGISTER,
            calibration_ref=self.calibration.ref(), mode='survey',
            budget=int(budget), n_evals=int(budget), seed=int(seed),
            model=self.model.name, prior='uniform (banked)',
            meta=dict(topology=topo, taxa=list(dataset.taxa),
                      tree=tree if isinstance(tree, str) else None),
            replicate_logZ=[float(z) for z in sr.replicate_logZ[topo][:, 0]],
            replicate_spread=float(sr.replicate_spread[topo][0]))

    # ---------- batched survey ----------

    def survey(self, fold_count_matrix, budget=20000, seed=0,
               topologies=('12|34', '13|24', '14|23')):
        """Lockstep evidence for many quartet windows at once.

        fold_count_matrix : (nw, 15) array of fold-class counts
        Returns SurveyResult with logZ[topology] of shape (nw,).
        JC-only (fold compression), uniform prior (banked spec).
        """
        if not self.model.fold_symmetric:
            raise ValueError('the survey engine folds columns to the 15 '
                             'quartet classes — base-symmetric models only')
        from .survey import SurveyEngine
        W = np.atleast_2d(np.asarray(fold_count_matrix, dtype=np.float64))
        eng = SurveyEngine(seed=seed, replicates=REPLICATES)
        res, rep = eng.run_replicated(W, budget=budget, topos=tuple(topologies))
        spread = {t: rep[t].max(axis=0) - rep[t].min(axis=0) for t in topologies}
        return SurveyResult(logZ=res, register=REGISTER,
                            calibration_ref=self.calibration.ref(),
                            budget=int(budget), seed=int(seed),
                            n_windows=W.shape[0],
                            replicate_logZ=rep, replicate_spread=spread)
