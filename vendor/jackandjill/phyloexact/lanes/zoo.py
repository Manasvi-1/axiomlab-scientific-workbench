"""Model-zoo lane: HKY85 and GTR+Gamma4 (Yang mean-category) as R3-register
models per the MODELS.md contract.

Both are quartet plug-in log-likelihoods over the UNIT CUBE with the prior
transform documented here (contract point 1: "else over the model's natural
parameter box with the prior transform documented").  They are R3/float-class
ONLY; the register declarations (contract point 2) live in ZOO_REGISTERS
below and are consumed by the router.

DECLARED PRIORS (contract: "the prior choice is declared, not hidden")
----------------------------------------------------------------------
Branch lengths (both models, 5 quartet edges):
    t_e ~ iid Exponential(rate 4/3)  [package standard, mean 3/4]
    cube transform  t_e = -(3/4) ln u_e   (u_e ~ U(0,1) <=> t_e ~ Exp(4/3))
HKY85 (d = 9 = 5 branches + kappa + 3 freq coordinates):
    kappa ~ LogNormal(mu=1.0, sigma=1.25) in ln-space -- the BEAST2 BEAUti
        default kappa prior ("broadly agrees with empirical evidence on the
        range of realistic ts/tv bias"; Taming-the-BEAST Prior-selection
        tutorial).  cube transform  kappa = exp(1.0 + 1.25 * ndtri(u)).
    (pi_A, pi_C, pi_G, pi_T) ~ Dirichlet(1,1,1,1) (flat) via exact
        stick-breaking: v1 = 1-(1-u1)^(1/3), v2 = 1-(1-u2)^(1/2), v3 = u3;
        pi = (v1, (1-v1)v2, (1-v1)(1-v2)v3, remainder).
GTR+Gamma4-Yang (d = 14 = 5 branches + 5 rate-simplex + 3 freq + alpha):
    exchangeabilities (s_AC, s_AG, s_AT, s_CG, s_CT, s_GT) ~
        Dirichlet(1,1,1,1,1,1) (flat; declared package choice, the contract's
        suggested family) via exact stick-breaking with Beta(1, 6-k) inverse
        CDFs  v_k = 1-(1-u_k)^(1/(6-k)).
    pi ~ Dirichlet(1,1,1,1) (flat), as HKY85.
    alpha ~ Exponential(mean 1) -- the BEAST2 default gammaShape prior
        (95% mass in [0.0253, 3.69]).  cube transform alpha = -ln(1-u).
        Numerical guard: alpha is clipped to [1e-6, 1e8] inside the
        discretization (prior mass outside < 1.1e-6; declared, not hidden).

MODEL CONVENTIONS (contract point 5, pinned)
--------------------------------------------
* Rate matrix Q_ij = s_ij * pi_j (i != j), normalized so the stationary
  substitution rate -sum_i pi_i Q_ii = 1 (branch lengths in expected
  substitutions/site).  HKY85 is the s = (1, kappa, 1, 1, kappa, 1) special
  case (transitions AG, CT weighted kappa).  State order A, C, G, T.
* Gamma4: Yang (1994) DISCRETE gamma, ncat=4 equal-weight categories,
  MEAN-category rates r_k = ncat * (I(alpha+1, alpha*q_k) -
  I(alpha+1, alpha*q_{k-1}))  with q_k the Gamma(alpha, rate alpha)
  quantiles at k/ncat and I the regularized lower incomplete gamma --
  identical to the pinned R2 lane's certified Yang rates (the standard
  "mean" site-model averaging convention).
* Quartet tree after the topology permutation (a,b,c,d):
  ((a:t1, b:t2):t5, c:t3, d:t4);  cube branch order (t1,t2,t3,t4,t5).
* Pattern compression: SITE-PATTERN (declared; these models are NOT
  base-symmetric, fold-class compression is refused by the dataset layer).
* Adequacy hook (contract point 4): ``sufficient_stats`` exposes the raw
  site-pattern counts (the exact sufficient statistic for both models).

PROVENANCE (contract point 5, ref-checked against Springer/
PubMed/AMS records, not from memory)
------------------------------------
* HKY85: Hasegawa M., Kishino H., Yano T. (1985) "Dating of the human-ape
  splitting by a molecular clock of mitochondrial DNA", J. Mol. Evol.
  22:160-174.  doi:10.1007/BF02101694, PMID 3934395.
* GTR: Tavare S. (1986) "Some probabilistic and statistical problems in the
  analysis of DNA sequences", Lectures on Mathematics in the Life Sciences
  (AMS) 17:57-86.
* Discrete gamma (mean category): Yang Z. (1994) "Maximum likelihood
  phylogenetic estimation from DNA sequences with variable rates over
  sites: approximate methods", J. Mol. Evol. 39:306-314.
  doi:10.1007/BF00160154, PMID 7932792.

VALIDATION (contract point 3): V10 in phyloexact.validate -- (a) the
Yang mean-category discretization checked live against an independent
mpmath high-precision evaluation of the incomplete-gamma quantile form
(tol YANG_GRID_TOL; named skip when mpmath is absent); (b) reduction
gates HKY(kappa=1, pi=1/4) -> JC and GTR(equal s, pi=1/4) -> JC against
the built-in JC69 loglik (certified_evidence) AND an independent
closed-form JC evaluator; (c) prior-transform pins; (d)
register-declaration cells; (e) live R3 end-to-end runs.
"""
from ..dataset import TOPO_PERM

YANG_GRID_TOL = 1e-12           # zoo rates vs an mpmath high-precision check

HKY_PRIOR = ("branch t_e ~ iid Exp(4/3) via u=exp(-4t/3) (package standard); "
             "kappa ~ LogNormal(mu=1.0, sigma=1.25) (BEAST2 BEAUti default); "
             "base freqs ~ Dirichlet(1,1,1,1) flat (stick-breaking); "
             "cube order (t1..t5, kappa, freq-stick x3), d=9")
GTRG4_PRIOR = ("branch t_e ~ iid Exp(4/3) via u=exp(-4t/3) (package standard); "
               "GTR exchangeabilities ~ Dirichlet(1^6) flat (stick-breaking); "
               "base freqs ~ Dirichlet(1^4) flat; Gamma shape alpha ~ "
               "Exponential(mean 1) (BEAST2 default gammaShape prior), "
               "Yang-1994 mean-category ncat=4; cube order (t1..t5, "
               "rate-stick x5, freq-stick x3, alpha), d=14")

HKY_D, GTRG4_D = 9, 14
NCAT = 4

# contract point 2: the register declaration the router consumes.
ZOO_REGISTERS = {
    "HKY": {
        "R1": ("refused -- HKY85 is not group-based: proven-class "
               "obstruction (irrational eigenstructure; MODELS.md roster). "
               "No rationality lemma exists, so no R1 claim is admissible."),
        "R2": ("live (lanes.zoo_r2): certified enclosure over the five branch "
               "lengths at the rationalized ML point of (kappa, pi), NCAT = 1; "
               "label 'R2' or 'R2-one-sided' by the measured lower endpoint."),
        "R3": "live (this lane): plug-in loglik on [0,1]^9, engine r3-hky.",
    },
    "GTRG4": {
        "R1": ("refused -- GTR+Gamma4 is not group-based: proven-class "
               "obstruction (irrational eigenstructure; MODELS.md roster). "
               "No rationality lemma exists, so no R1 claim is admissible."),
        "R2": ("live (lanes.zoo_r2): certified enclosure over the five branch "
               "lengths at the rationalized ML point of (s, pi, alpha), NCAT = 4 "
               "with certified Yang bins; label by the measured lower endpoint. "
               "NOTE: model 'GTR+G' is the SAME form at the engine's own pinned "
               "trnaq point rather than a fitted one."),
        "R3": "live (this lane): plug-in loglik on [0,1]^14, engine r3-gtrg4.",
    },
}


def lane_id():
    return {"lane": "phyloexact.lanes.zoo (model zoo v1)",
            "models": ["HKY85", "GTR+Gamma4-Yang"]}


# ---------------------------------------------------------------------
# R2 at the pinned point (lanes.zoo_r2)
# ---------------------------------------------------------------------

def hky_r2_enclosure(ds, topology="12|34", **kw):
    """Pinned-point HKY85 R2 enclosure (live; delegates to lanes.zoo_r2)."""
    from .zoo_r2 import zoo_enclosure
    return zoo_enclosure(ds, topology, "HKY", **kw)


def gtrg4_r2_enclosure(ds, topology="12|34", **kw):
    """Pinned-point GTR+Gamma4-Yang R2 enclosure (live; delegates to
    lanes.zoo_r2)."""
    from .zoo_r2 import zoo_enclosure
    return zoo_enclosure(ds, topology, "GTRG4", **kw)


# ---------------------------------------------------------------------
# data marshaling + adequacy hook
# ---------------------------------------------------------------------

_B = {"A": 0, "C": 1, "G": 2, "T": 3}


def site_data(ds, topology):
    """(cols (S,4) int array, wts (S,) float) raw site-pattern counts after
    the topology permutation -- the models' sufficient statistic."""
    import numpy as np
    perm = TOPO_PERM[topology]
    pats = sorted(ds.raw_pattern_counts(perm).items())
    cols = np.array([[_B[c] for c in p] for p, _ in pats])
    wts = np.array([n for _, n in pats], dtype=float)
    return cols, wts


def sufficient_stats(ds, topology="12|34"):
    """Adequacy hook (contract point 4): raw site-pattern counts, the exact
    sufficient statistic for HKY85 and GTR+Gamma4 posterior-predictive
    checks.  Compression declared: site-pattern (NOT fold-class)."""
    perm = TOPO_PERM[topology]
    return {"compression": "site-pattern",
            "pattern_counts": dict(sorted(
                ds.raw_pattern_counts(perm).items()))}


# ---------------------------------------------------------------------
# prior transforms (documented above; exact inverse-CDF forms)
# ---------------------------------------------------------------------

def branch_from_u(u):
    """t = -(3/4) ln u  <=>  t ~ Exp(4/3) for u ~ U(0,1)."""
    import numpy as np
    return -0.75 * np.log(np.clip(u, 1e-300, 1.0))


def kappa_from_u(u):
    """kappa = exp(1.0 + 1.25 * Phi^{-1}(u))  <=>  LogNormal(1.0, 1.25)."""
    import numpy as np
    from scipy.special import ndtri
    return np.exp(1.0 + 1.25 * ndtri(np.clip(u, 1e-15, 1 - 1e-15)))


def alpha_from_u(u):
    """alpha = -ln(1-u)  <=>  Exponential(mean 1)."""
    import numpy as np
    return -np.log1p(-np.clip(u, 0.0, 1 - 1e-15))


def simplex_from_u(u):
    """Exact stick-breaking Dirichlet(1,...,1) transform.

    u : (n, K-1) unit-cube block  ->  (n, K) flat-Dirichlet simplex, via the
    Beta(1, K-1-k) inverse CDFs  v_k = 1-(1-u_k)^(1/(K-1-k)).
    """
    import numpy as np
    u = np.atleast_2d(u)
    n, km1 = u.shape
    K = km1 + 1
    out = np.empty((n, K))
    rem = np.ones(n)
    for k in range(km1):
        b = K - 1 - k
        v = 1.0 - (1.0 - u[:, k]) ** (1.0 / b)
        out[:, k] = rem * v
        rem = rem * (1.0 - v)
    out[:, K - 1] = rem
    return out


def hky_params_from_u(U):
    """(n,9) cube -> (t (n,5), kappa (n,), pi (n,4)).  Order documented in
    the module docstring: (t1..t5, kappa, freq-stick x3)."""
    import numpy as np
    U = np.atleast_2d(U)
    if U.shape[1] != HKY_D:
        raise ValueError(f"HKY85 cube is {HKY_D}-dimensional, got "
                         f"{U.shape[1]}")
    return (branch_from_u(U[:, 0:5]), kappa_from_u(U[:, 5]),
            simplex_from_u(U[:, 6:9]))


def gtrg4_params_from_u(U):
    """(n,14) cube -> (t (n,5), s (n,6), pi (n,4), alpha (n,)).  Order:
    (t1..t5, rate-stick x5, freq-stick x3, alpha)."""
    import numpy as np
    U = np.atleast_2d(U)
    if U.shape[1] != GTRG4_D:
        raise ValueError(f"GTR+Gamma4 cube is {GTRG4_D}-dimensional, got "
                         f"{U.shape[1]}")
    return (branch_from_u(U[:, 0:5]), simplex_from_u(U[:, 5:10]),
            simplex_from_u(U[:, 10:13]), alpha_from_u(U[:, 13]))


# ---------------------------------------------------------------------
# the reversible-Q core (batched)
# ---------------------------------------------------------------------

_SIDX = {(0, 1): 0, (0, 2): 1, (0, 3): 2, (1, 2): 3, (1, 3): 4, (2, 3): 5}


def _q_normalized(s, pi):
    """Batched normalized GTR generator: Q_ij = s_ij pi_j (i != j), scaled
    so -sum_i pi_i Q_ii = 1.  s (n,6), pi (n,4) -> Q (n,4,4)."""
    import numpy as np
    n = s.shape[0]
    Q = np.zeros((n, 4, 4))
    for i in range(4):
        for j in range(4):
            if i != j:
                Q[:, i, j] = s[:, _SIDX[(min(i, j), max(i, j))]] * pi[:, j]
    Q[:, range(4), range(4)] = -Q.sum(axis=2)
    scale = -(pi * Q[:, range(4), range(4)]).sum(axis=1)
    return Q / scale[:, None, None]


def _eigen(s, pi):
    """Batched symmetrized eigendecomposition of the normalized Q.
    Returns (lam (n,4), Vl (n,4,4), Vr (n,4,4)) with
    expm(Q t) = Vl @ diag(exp(lam t)) @ Vr."""
    import numpy as np
    Q = _q_normalized(s, pi)
    d = np.sqrt(pi)
    S = Q * d[:, :, None] / d[:, None, :]
    lam, V = np.linalg.eigh((S + np.transpose(S, (0, 2, 1))) / 2)
    Vl = V / d[:, :, None]
    Vr = np.transpose(V * d[:, :, None], (0, 2, 1))
    return lam, Vl, Vr


def yang_mean_rates(alpha, ncat=NCAT):
    """Yang-1994 mean-category rates, batched.  alpha (n,) -> (n, ncat).
    Numerical guard: alpha clipped to [1e-6, 1e8] (declared in the prior
    doc; Exp(1) mass outside < 1.1e-6)."""
    import numpy as np
    from scipy.special import gammainc
    from scipy.stats import gamma as sgamma
    alpha = np.clip(np.atleast_1d(np.asarray(alpha, dtype=float)),
                    1e-6, 1e8)
    n = alpha.shape[0]
    if ncat == 1:
        return np.ones((n, 1))
    p = np.arange(1, ncat) / ncat
    q = sgamma.ppf(p[None, :], alpha[:, None],
                   scale=1.0 / alpha[:, None])          # (n, ncat-1)
    G = np.concatenate([np.zeros((n, 1)),
                        gammainc(alpha[:, None] + 1, alpha[:, None] * q),
                        np.ones((n, 1))], axis=1)
    return ncat * np.diff(G, axis=1)


def _loglik_batch(cols, wts, s, pi, t, rates_cat):
    """Batched quartet log-likelihood.

    cols (S,4), wts (S,); s (n,6), pi (n,4), t (n,5) in the documented edge
    order (t1,t2,t3,t4,t5=internal); rates_cat (n,ncat) equal-weight
    category rates.  Returns (n,) lnL.

    Dispatches to the compiled (numba) kernel in ``_fastzoo`` when
    available (import-guarded; CE_NO_NUMBA=1 disables); the numpy code
    below is the automatic fallback and the reference the compiled path is
    gated against (V10 + direct agreement check).
    """
    import numpy as np
    n, ncat = rates_cat.shape
    lam, Vl, Vr = _eigen(s, pi)
    try:
        from . import _fastzoo
        if _fastzoo.HAVE_NUMBA:
            return _fastzoo.loglik_batch(cols, wts, pi, lam, Vl, Vr, t,
                                         rates_cat)
    except ImportError:                                  # pragma: no cover
        pass
    site = np.zeros((n, cols.shape[0]))
    for k in range(ncat):
        tr = t * rates_cat[:, k][:, None]               # (n,5)
        P = np.empty((n, 5, 4, 4))
        for e in range(5):
            E = np.exp(lam * tr[:, e][:, None])          # (n,4)
            P[:, e] = (Vl * E[:, None, :]) @ Vr
        v3 = P[:, 2][:, :, cols[:, 2]]                   # (n,4,S) rows=b
        v4 = P[:, 3][:, :, cols[:, 3]]
        Bt = np.einsum("nab,nbs->nas", P[:, 4], v3 * v4)
        v1 = P[:, 0][:, :, cols[:, 0]]                   # (n,4,S) rows=a
        v2 = P[:, 1][:, :, cols[:, 1]]
        site += np.einsum("na,nas,nas,nas->ns", pi, v1, v2, Bt)
    site /= ncat
    return (np.log(np.maximum(site, 1e-300)) * wts[None, :]).sum(axis=1)


# ---------------------------------------------------------------------
# fixed-point evaluators (the reduction gates use these)
# ---------------------------------------------------------------------

def _kappa_to_s(kappa):
    import numpy as np
    kappa = np.atleast_1d(np.asarray(kappa, dtype=float))
    s = np.ones((kappa.shape[0], 6))
    s[:, _SIDX[(0, 2)]] = kappa                          # AG
    s[:, _SIDX[(1, 3)]] = kappa                          # CT
    return s


def hky_loglik_at(cols, wts, kappa, pi, t):
    """HKY85 lnL at a fixed parameter point (floats/sequences)."""
    import numpy as np
    pi = np.atleast_2d(np.asarray(pi, dtype=float))
    t = np.atleast_2d(np.asarray(t, dtype=float))
    ones = np.ones((pi.shape[0], 1))
    return float(_loglik_batch(cols, wts, _kappa_to_s(kappa), pi, t, ones)[0])


def gtrg4_loglik_at(cols, wts, s, pi, alpha, t, ncat=NCAT):
    """GTR+Gamma4(Yang mean-category) lnL at a fixed parameter point.
    ncat=1 gives plain GTR (used by the reduction gate)."""
    import numpy as np
    s = np.atleast_2d(np.asarray(s, dtype=float))
    pi = np.atleast_2d(np.asarray(pi, dtype=float))
    t = np.atleast_2d(np.asarray(t, dtype=float))
    rc = yang_mean_rates(alpha, ncat) if ncat > 1 else np.ones((1, 1))
    return float(_loglik_batch(cols, wts, s, pi, t, rc)[0])


# ---------------------------------------------------------------------
# unit-cube plug-in logliks (what the R3 estimator integrates)
# ---------------------------------------------------------------------

_CHUNK = 4096


def hky_cube_loglik(ds, topology):
    """fn: (n,9) unit cube -> (n,) lnL under the documented HKY85 prior
    transform.  Prior densities are absorbed by the transform (inverse-CDF
    maps), so E_U[exp(fn(U))] is the evidence under the DECLARED priors."""
    from .r3 import canonical_frame
    ds, topology = canonical_frame(ds, topology)          # record-order invariance of the seeded estimate
    import numpy as np
    cols, wts = site_data(ds, topology)

    def loglik(U):
        U = np.atleast_2d(np.asarray(U, dtype=float))
        out = np.empty(U.shape[0])
        for i in range(0, U.shape[0], _CHUNK):
            t, kappa, pi = hky_params_from_u(U[i:i + _CHUNK])
            ones = np.ones((t.shape[0], 1))
            out[i:i + _CHUNK] = _loglik_batch(cols, wts, _kappa_to_s(kappa),
                                              pi, t, ones)
        return out

    return loglik


def gtrg4_cube_loglik(ds, topology):
    """fn: (n,14) unit cube -> (n,) lnL under the documented GTR+Gamma4
    prior transform (Yang mean-category, ncat=4)."""
    from .r3 import canonical_frame
    ds, topology = canonical_frame(ds, topology)          # record-order invariance of the seeded estimate
    import numpy as np
    cols, wts = site_data(ds, topology)

    def loglik(U):
        U = np.atleast_2d(np.asarray(U, dtype=float))
        out = np.empty(U.shape[0])
        for i in range(0, U.shape[0], _CHUNK):
            t, s, pi, alpha = gtrg4_params_from_u(U[i:i + _CHUNK])
            rc = yang_mean_rates(alpha, NCAT)
            out[i:i + _CHUNK] = _loglik_batch(cols, wts, s, pi, t, rc)
        return out

    return loglik
