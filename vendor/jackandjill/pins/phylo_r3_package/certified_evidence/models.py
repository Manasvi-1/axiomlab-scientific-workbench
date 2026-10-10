"""Models: JC69 built-in + a plug-in log-likelihood interface.

THE FOLD SHORTCUT AND ITS LIMITS.  The built-in JC engine compresses an
alignment to fold-class counts (a column's likelihood depends only on its
equality pattern).  That compression is a sufficient statistic ONLY for
base-symmetric models — equal substitution rates between all base pairs and
a uniform root distribution (JC69, and Neyman k-state generally).  It is NOT
valid for K2P, HKY, GTR, or anything with unequal base frequencies or
ts/tv asymmetry.  ``fold_symmetric`` on the Model declares this; the
Estimator refuses fold-count datasets for models that don't set it.

Arbitrary models plug in through ``PlugInLoglik``: you own the likelihood
(any model, any engine — e.g. the R2 Arb-backed GTR+Gamma code), the package
owns the certified estimator on the unit cube.  Your callable must accept an
(n, d) array of points in [0,1]^d and return (n,) log-likelihood values; you
choose the (smooth, bijective) map from the cube to your parameter space and
fold its Jacobian into the callable.  The register is honest about this: a
plug-in model's estimates still carry the R3 calibration reference, and the
calibration was measured on JC anchors — re-grade against R2 enclosure
anchors before leaning on plug-in error bars (see README).
"""
import numpy as np

from .engine import TreeLik, quartet_symmetries
from .dataset import Dataset, CLASSES, _fold


class Model:
    """Interface: subclasses provide ``build_loglik(dataset, newick)``
    returning ``(loglik_fn, d, meta)`` with loglik_fn: (n,d)->(n,)."""

    name = 'model'
    fold_symmetric = False       # True ONLY for base-symmetric models

    def build_loglik(self, dataset, newick):
        raise NotImplementedError


class JC69(Model):
    """Jukes-Cantor 1969 in the x-parameterization: per-edge x_e in [0,1],
    P(same) = (1+3x)/4, P(diff) = (1-x)/4, uniform root.  A uniform prior on
    x_e is exactly an Exp(4/3) prior on branch length (x = exp(-4t/3)).
    Base-symmetric, so the fold shortcut applies."""

    name = 'JC69'
    fold_symmetric = True

    def build_loglik(self, dataset, newick):
        if dataset is None or newick is None:
            raise ValueError('JC69 needs a dataset and a newick tree')
        if dataset.kind == 'sequences':
            TL = TreeLik(newick, rows=dataset.rows)
        elif dataset.kind == 'fold_counts':
            TL = _fold_treelik(newick, dataset)
        else:
            raise ValueError(f'unknown dataset kind {dataset.kind!r}')
        meta = dict(model=self.name, ntaxa=len(TL.taxa), nsites=TL.nsites,
                    npatterns=int(TL.pats.shape[0]), taxa=list(TL.taxa))
        # the tree's automorphisms as cube-coordinate permutations: the
        # estimator proposes from every symmetric image of every mode
        meta['symmetries'] = quartet_symmetries(TL.edges)
        return TL.loglik, TL.nedge, meta


class PlugInLoglik(Model):
    """Arbitrary model via a user-supplied log-likelihood on the unit cube.

    Parameters
    ----------
    loglik : callable (n, d) array in [0,1]^d -> (n,) log-likelihoods
        Must include any Jacobian from your cube->parameter map, so that
        Z = E_{u~U[0,1]^d}[ exp(loglik(u)) ] is the evidence you mean.
    dim : int, the cube dimension d.
    name : str, label carried on results/certificates.
    """

    fold_symmetric = False

    def __init__(self, loglik, dim, name='plug-in'):
        if not callable(loglik):
            raise TypeError('loglik must be callable')
        self._loglik = loglik
        self.dim = int(dim)
        self.name = name

    def build_loglik(self, dataset, newick):
        meta = dict(model=self.name, plug_in=True)
        return self._loglik, self.dim, meta


def _fold_treelik(newick, dataset):
    """Build a TreeLik directly from a quartet fold-count vector: synthesize
    one column per universal fold class, then weight each of the engine's
    patterns by the matching class count (base-symmetric models only)."""
    rows = {t: ''.join('ACGT'[c[i]] for c in CLASSES)
            for i, t in enumerate(dataset.taxa)}
    TL = TreeLik(newick, rows=rows)
    if TL.pats.shape[0] != len(CLASSES):
        raise ValueError('fold-class synthesis failed (tree/taxa mismatch?)')
    # engine pattern j corresponds to fold class of its column read in the
    # dataset's taxa order
    order = [TL.leaf_idx[t] for t in dataset.taxa]
    w = np.zeros(len(CLASSES))
    from .dataset import CIDX
    for j in range(TL.pats.shape[0]):
        tup = _fold(tuple(int(TL.pats[j, oi]) for oi in order))
        w[j] = dataset.fold[CIDX[tup]]
    TL.w = w
    TL.nsites = int(w.sum())
    return TL
