"""Prior sensitivity: Beta-family prior reweighting.

STATS COMMITMENT (architecture doc): evidence is computed for STATED priors,
and prior-sensitivity is a first-class output, not an anecdote.  The banked
prior is x_e ~ U[0,1] iid (= Exp(4/3) on branch length).  This module lets
you recompute the same evidence under any product-Beta prior on x:

    Z(alpha, beta) = E_{x ~ prod Beta(a_e, b_e)}[ P(data|x) ]
                   = E_{x ~ U}[ P(data|x) * prod_e Beta pdf(x_e) ].

R3 path (implemented): the v2 estimator absorbs the Beta log-density into
both the pilot target and the IS weights — a per-prior re-estimate carrying
the usual calibration reference.

R1 path (exact-ready for JC, stubbed): for JC the evidence is a finite
lattice sum  Z = sum_u W_u * M_u(prior)  where the integer-atom lattice
weights W_u are PRIOR-INDEPENDENT and only the moment table changes:
    M_u = prod_e E[x_e^{u_e}],   E[x^u] = B(a+u, b) / B(a, b)
                                        = prod_{k=0}^{u-1} (a+k)/(a+b+k).
So under any Beta-family prior the evidence is EXACTLY recomputable from the
same W_u — prior fragility itself becomes an exact, certifiable number.
``beta_moment`` computes E[x^u] exactly (Fraction) for rational (a, b);
``exact_reweight`` is the hook awaiting the R1 lattice export.
"""
from fractions import Fraction

import numpy as np
from scipy.special import betaln


class BetaPrior:
    """Independent Beta(alpha_e, beta_e) prior on each of d cube coordinates.
    Scalars broadcast to all edges.  Beta(1,1) = the banked uniform prior."""

    # the admissible shape range: positive, finite, at most SHAPE_MAX (a shape
    # beyond it concentrates the prior within double resolution of a cube face:
    # no importance sampler on the cube resolves it, and its log-density
    # overflows the Beta normaliser's float arithmetic)
    SHAPE_MAX = 1.0e6

    def __init__(self, alpha, beta, d=None):
        try:
            a = np.atleast_1d(np.asarray(alpha, dtype=np.float64))
            b = np.atleast_1d(np.asarray(beta, dtype=np.float64))
        except (TypeError, ValueError):
            raise ValueError(f'Beta parameters must be numbers; got alpha={alpha!r}, beta={beta!r}') from None
        if d is not None:
            a = np.broadcast_to(a, (d,)).copy()
            b = np.broadcast_to(b, (d,)).copy()
        if a.shape != b.shape:
            raise ValueError('alpha/beta shape mismatch')
        if a.size == 0 or not (np.all(np.isfinite(a)) and np.all(np.isfinite(b))):
            raise ValueError(f'Beta parameters must be finite numbers (refused by name); got alpha={alpha!r}, beta={beta!r}')
        if (a <= 0).any() or (b <= 0).any():
            raise ValueError(f'Beta parameters must be positive (refused by name); got alpha={alpha!r}, beta={beta!r}')
        if (a > self.SHAPE_MAX).any() or (b > self.SHAPE_MAX).any():
            raise ValueError(f'Beta parameters above SHAPE_MAX = {self.SHAPE_MAX:g} refused by name (a shape that large '
                             f'concentrates the prior within double resolution of a cube face); got alpha={alpha!r}, beta={beta!r}')
        self.alpha, self.beta = a, b
        # keep exact copies when the inputs are exactly representable
        self._exact = None
        try:
            self._exact = ([Fraction(x) for x in np.atleast_1d(alpha)],
                           [Fraction(x) for x in np.atleast_1d(beta)])
        except (TypeError, ValueError, OverflowError):
            pass

    @classmethod
    def uniform(cls, d=1):
        return cls(1.0, 1.0, d=d)

    @property
    def is_uniform(self):
        return bool((self.alpha == 1.0).all() and (self.beta == 1.0).all())

    def broadcast(self, d):
        if self.alpha.size == d:
            return self
        if self.alpha.size == 1:
            return BetaPrior(float(self.alpha[0]), float(self.beta[0]), d=d)
        raise ValueError(f'prior has {self.alpha.size} components, need {d}')

    def logpdf(self, X):
        """(n, d) -> (n,) normalized log-density."""
        a, b = self.alpha[None, :], self.beta[None, :]
        return ((a - 1) * np.log(X) + (b - 1) * np.log1p(-X)
                - betaln(a, b)).sum(axis=1)

    def __repr__(self):
        if self.is_uniform:
            return f'BetaPrior(uniform, d={self.alpha.size})'
        return f'BetaPrior(alpha={self.alpha}, beta={self.beta})'


# ---------- R3 (float-class) prior sensitivity ----------

def prior_sensitivity(estimator, dataset, tree, priors, budget=100000,
                      seed=0):
    """Re-estimate the evidence under each named prior (v2 path) and report
    deltas against the banked uniform prior.

    priors : dict name -> BetaPrior.  A 'uniform' baseline is always run.
    Returns dict name -> {'logZ', 'delta_vs_uniform', 'result'}.
    """
    todo = {'uniform': None}
    for name, p in priors.items():
        if name != 'uniform':
            todo[name] = p
    out = {}
    for name, p in todo.items():
        res = estimator.evidence(dataset, tree=tree, budget=budget,
                                 seed=seed, prior=p)
        out[name] = dict(logZ=res.logZ, result=res)
    base = out['uniform']['logZ']
    for name in out:
        out[name]['delta_vs_uniform'] = out[name]['logZ'] - base
    return out


# ---------- R1 (exact-ready) machinery ----------

def beta_moment(alpha, beta, u):
    """E[x^u] under Beta(alpha, beta) for integer u >= 0, computed EXACTLY
    (Fraction) when alpha/beta are ints/Fractions, else float."""
    if u < 0 or int(u) != u:
        raise ValueError('u must be a nonnegative integer')
    try:
        a, b = Fraction(alpha), Fraction(beta)
        m = Fraction(1)
    except (TypeError, ValueError):
        a, b, m = float(alpha), float(beta), 1.0
    for k in range(int(u)):
        m *= (a + k) / (a + b + k)
    return m


def exact_moment_table(prior, U):
    """Moment table M_u = prod_e E[x_e^{u_e}] for multi-indices U
    (iterable of integer tuples).  Exact (Fraction) when the prior was built
    from rational parameters.  This is the ONLY prior-dependent object in the
    JC lattice representation Z = sum_u W_u M_u."""
    if prior._exact is not None:
        al, be = prior._exact
    else:
        al = [float(x) for x in prior.alpha]
        be = [float(x) for x in prior.beta]
    table = {}
    for u in U:
        u = tuple(int(k) for k in u)
        m = Fraction(1) if prior._exact is not None else 1.0
        for e, ue in enumerate(u):
            a_e = al[e] if len(al) > 1 else al[0]
            b_e = be[e] if len(be) > 1 else be[0]
            m *= beta_moment(a_e, b_e, ue)
        table[u] = m
    return table


def exact_reweight(lattice_weights, prior):
    """STUB — R1 hook.  Given the exported JC integer-atom lattice weights
    {u: W_u} for a case (prior-independent; produced by the R1 exact engine),
    return the EXACT evidence under a Beta-family prior:

        Z(prior) = sum_u W_u * M_u(prior),  M_u from exact_moment_table().

    The moment machinery above is implemented and exact; what is not wired
    up here is the lattice export from the R1 engine (rational W_u at
    calibration scale).  Until that lands, use prior_sensitivity() (R3,
    float-class, calibrated).  See ARCHITECTURE.md 'stats commitments' (1).
    """
    raise NotImplementedError(
        'exact Beta-prior reweighting awaits the R1 lattice export (W_u); '
        'the moment table side is ready — see exact_moment_table(). '
        'Float-class alternative: prior_sensitivity().')
