"""Worked R3 plug-in: a two-profile CAT-lite mixture (Lartillot-Philippe).

The model (declared here; the declaration IS the model)
-------------------------------------------------------
Two site classes k = 1, 2 with weights (w, 1 - w); class k substitutes by
the Poisson (F81-type) process with its own equilibrium profile pi^(k):
Q^(k)_ij = pi^(k)_j (i != j), normalized to one expected substitution per
unit branch length, so P^(k)(t) = e^{-mu_k t} I + (1 - e^{-mu_k t}) 1 pi^(k)T
with mu_k = 1/(1 - sum_j (pi^(k)_j)^2).  The site likelihood is the
mixture w L_1(s) + (1 - w) L_2(s) on shared branch lengths; the root
draws from the class profile.  This is the two-class instance of the
CAT profile mixture (CAT-Poisson).

Unit-cube parameterization (d = 12):
    u_1..u_5   -> branch t_e = -(3/4) ln u_e   (iid Exp(4/3), package standard)
    u_6..u_8   -> pi^(1) by exact Dirichlet(1,1,1,1) stick-breaking
    u_9..u_11  -> pi^(2) likewise
    u_12       -> w = u_12                     (Uniform(0,1))

Identities the battery checks (gate V35):
    * identical profiles pi^(1) = pi^(2) = pi: the mixture equals the
      single-profile F81(pi) likelihood pointwise (independent closed-form
      evaluator), for any w;
    * pi = (1/4,1/4,1/4,1/4) on both profiles: equals the built-in JC69
      likelihood pointwise, and the R3 evidence of the branch-only plug-in
      (profiles and weight pinned) equals the EXACT JC69 R1 value within
      the calibrated tolerance at the run budget.

Why no exact register: a single profile pi with rational entries already
gives F81 factors e^{-mu t} with mu = 1/(1 - |pi|^2) a rational multiple of
the JC rate, so a per-edge variable x_e = e^{-t_e} makes each factor
x_e^{mu} -- polynomial only when mu is an integer, and the two classes
need x^{mu_1} and x^{mu_2} simultaneously (polynomial iff both are
integers, the integer-rate JC+R situation).  Integrating the profiles
over the simplex destroys this: the exponent mu(pi) is a rational
function of the integration variables and the integral of x^{mu(pi)} over
pi is transcendental (it is an exponential-integral in the profile
coordinates).  A pinned-profile, integer-mu CAT-lite would be an exact
register of JC+R type at JC+R cost (its measured wall rules out locus
scale); it is not built.  An R2 enclosure at pinned rational profiles is
the v3 box path with a 4-state Poisson spectral block per class; not built.

    python3 examples/cat_mixture_plugin.py    # runs the R3 pilot and prints its wall
"""
import os
import sys
import time

import numpy as np

_PKG = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _PKG not in sys.path:
    sys.path.insert(0, _PKG)

from phyloexact.dataset import TOPO_PERM  # noqa: E402

_B = {"A": 0, "C": 1, "G": 2, "T": 3}
CAT2_PRIOR = ("branch t_e ~ iid Exp(4/3) via u=exp(-4t/3); two profiles "
              "pi^(1), pi^(2) ~ Dirichlet(1,1,1,1) flat (stick-breaking); "
              "class weight w ~ U(0,1); cube order (t1..t5, stick x3, "
              "stick x3, w), d=12")


def site_data(ds, topology):
    perm = TOPO_PERM[topology]
    pats = sorted(ds.raw_pattern_counts(perm).items())
    cols = np.array([[_B[c] for c in p] for p, _ in pats])
    wts = np.array([n for _, n in pats], dtype=float)
    return cols, wts


def simplex_from_u(u):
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


def f81_site_probs(cols, t5, pi):
    """Per-site probabilities under F81(pi) on the quartet; pi (n,4),
    t5 (n,5).  P_e = e^{-mu t} I + (1 - e^{-mu t}) 1 pi^T with
    mu = 1/(1 - |pi|^2).  Returns (n, S)."""
    mu = 1.0 / (1.0 - (pi * pi).sum(axis=1))          # (n,)
    ex = np.exp(-mu[:, None] * t5)                      # (n,5)

    def leaf(e, obs):                                   # (n,4,S): rows = parent state
        out = np.repeat(((1 - ex[:, e])[:, None] * pi[:, obs])[:, None, :], 4, axis=1)
        for i in range(4):
            out[:, i, :] += ex[:, e][:, None] * (obs[None, :] == i)
        return out

    v1, v2 = leaf(0, cols[:, 0]), leaf(1, cols[:, 1])
    v3, v4 = leaf(2, cols[:, 2]), leaf(3, cols[:, 3])
    P5 = ex[:, 4][:, None, None] * np.eye(4)[None] \
        + (1 - ex[:, 4])[:, None, None] * pi[:, None, :]
    Bt = np.einsum("nab,nbs->nas", P5, v3 * v4)
    return np.einsum("na,nas,nas,nas->ns", pi, v1, v2, Bt)


def loglik_batch(cols, wts, t5, pi1, pi2, w):
    site = w[:, None] * f81_site_probs(cols, t5, pi1) \
        + (1 - w)[:, None] * f81_site_probs(cols, t5, pi2)
    return (np.log(np.maximum(site, 1e-300)) * wts[None, :]).sum(axis=1)


def f81_loglik(cols, wts, t5, pi):
    """Independent single-profile evaluator (the identical-profile identity)."""
    return (np.log(np.maximum(f81_site_probs(cols, t5, pi), 1e-300))
            * wts[None, :]).sum(axis=1)


def cat2_cube_loglik(ds, topology="12|34", pi1=None, pi2=None, w=None):
    """The plug-in: fn(U) on the unit cube.  Pinning a profile drops its
    three stick coordinates; pinning w drops one (d = 12 - 3#pinned - [w])."""
    cols, wts = site_data(ds, topology)
    d = 5 + 3 * (pi1 is None) + 3 * (pi2 is None) + (w is None)

    def fn(U):
        U = np.atleast_2d(np.asarray(U, dtype=float))
        if U.shape[1] != d:
            raise ValueError(f"CAT-2 cube is {d}-dimensional, got {U.shape[1]}")
        n = U.shape[0]
        t5 = -0.75 * np.log(np.clip(U[:, :5], 1e-300, 1.0))
        k = 5
        if pi1 is None:
            p1 = simplex_from_u(U[:, k:k + 3]); k += 3
        else:
            p1 = np.tile(np.asarray(pi1, dtype=float), (n, 1))
        if pi2 is None:
            p2 = simplex_from_u(U[:, k:k + 3]); k += 3
        else:
            p2 = np.tile(np.asarray(pi2, dtype=float), (n, 1))
        ww = U[:, k] if w is None else np.full(n, float(w))
        return loglik_batch(cols, wts, t5, p1, p2, ww)

    fn.d = d
    return fn


def main():
    import phyloexact as px
    ds = px.Dataset.from_fasta(os.path.join(
        _PKG, "pins", "phylo_gkz", "realdata", "trnaq_quartet.fasta"))
    fn = cat2_cube_loglik(ds, "12|34")
    t0 = time.time()
    rep = px.evidence(ds, "12|34", px.PlugIn(fn, fn.d, name="CAT2-Poisson"),
                      register="R3", budget=20000, seed=0)
    wall = time.time() - t0
    print(f"CAT-2 plug-in R3 on the tRNA-Gln quartet (N={ds.N}, d={fn.d}): "
          f"logZ = {rep.value:.4f}, register {rep.register}, budget 20000, "
          f"wall {wall:.2f} s")
    return rep, wall


if __name__ == "__main__":
    main()
