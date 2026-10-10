"""Worked R3 plug-in: a two-state covarion switch on JC69 (Tuffley-Steel).

The model (declared here; the declaration IS the model)
-------------------------------------------------------
Each site carries a hidden switch state, ON or OFF.  ON sites evolve under
JC69 (rate 1 substitution/site); OFF sites are invariant.  The switch flips
along every branch at rates s_off->on = nu * pi_on and s_on->off =
nu * (1 - pi_on), so nu is the switching scale and pi_on the stationary
ON fraction; the root draws its switch state from (pi_on, 1 - pi_on) and
its nucleotide uniformly.  The 8-state generator on (switch x nucleotide)
is Q = E_on (x) Q_JC + S (x) I_4 with S the 2x2 switch generator; in the JC
eigenbasis it splits into four 2x2 blocks (the constant mode: S; each of
the three non-constant modes: S - (4/3) E_on), which have real spectra, so
every transition matrix is a closed-form batched computation (no expm).

Unit-cube parameterization (d = 7, or fewer with parameters pinned):
    u_1..u_5 -> branch t_e = -(3/4) ln u_e   (t_e ~ iid Exp(4/3), the package
                standard; the JC spectral variable x_e = exp(-4 t_e/3) = u_e)
    u_6      -> nu = -ln(1 - u_6)             (Exp(mean 1))
    u_7      -> pi_on = u_7                   (Uniform(0,1))

Identities the battery checks (gate V35):
    * pi_on = 1 (never switches off) is JC69 at any nu -- pointwise loglik
      equality against the built-in JC69 likelihood, and the R3 evidence of
      the branch-only plug-in against the EXACT JC69 R1 value within the
      calibrated tolerance at the run budget;
    * nu = 0 (frozen switch) is the JC + invariant-sites mixture with
      p_inv = 1 - pi_on -- pointwise equality against an independent
      closed-form JC+I evaluator.

Why no exact register: the covarion kernel is not a function of a group
difference on the observed alphabet (the hidden switch destroys the base
symmetry that the exact registers' Hadamard fold relies on), and the
site likelihood is not a polynomial in any per-edge variables with a
rational-moment prior: the 2x2 blocks have eigenvalues
-(lam + nu)/2 +- sqrt(((lam + nu)/2)^2 - lam nu pi_on) with lam in {0, 4/3},
so the per-edge factors are exponentials of irrational functions of
(nu, pi_on) -- no rationality lemma, no R1.  An enclosure (R2) would be
the v3 box path over the seven parameters with the 8x8 spectral
certification replaced by the closed-form blocks; it is not built.

    python3 examples/covarion_plugin.py    # runs the R3 pilot and prints its wall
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
COVARION_PRIOR = ("branch t_e ~ iid Exp(4/3) via u=exp(-4t/3); switching "
                  "scale nu ~ Exp(mean 1); stationary ON fraction pi_on ~ "
                  "U(0,1); cube order (t1..t5, nu, pi_on), d=7")


def site_data(ds, topology):
    perm = TOPO_PERM[topology]
    pats = sorted(ds.raw_pattern_counts(perm).items())
    cols = np.array([[_B[c] for c in p] for p, _ in pats])
    wts = np.array([n for _, n in pats], dtype=float)
    return cols, wts


def _block_exp(lam, nu, pi_on, t):
    """exp(t * B) for the 2x2 block B = [[-lam - a, a], [b, -b]] with
    a = nu (1 - pi_on) (ON->OFF), b = nu pi_on (OFF->ON), batched over
    draws.  Real spectrum: disc = ((lam + nu)/2)^2 - lam nu pi_on >= 0."""
    a = nu * (1.0 - pi_on)
    b = nu * pi_on
    tr = -(lam + a + b)
    det = (lam + a) * b - a * b
    half = 0.5 * tr
    disc = np.sqrt(np.maximum(half * half - det, 0.0))
    m1, m2 = half + disc, half - disc
    e1, e2 = np.exp(m1 * t), np.exp(m2 * t)
    # exp(tB) = e1 (B - m2 I)/(m1 - m2) + e2 (m1 I - B)/(m1 - m2)
    B = np.zeros(t.shape + (2, 2))
    B[..., 0, 0] = -(lam + a)
    B[..., 0, 1] = a
    B[..., 1, 0] = b
    B[..., 1, 1] = -b
    gap = m1 - m2
    small = gap < 1e-12
    gap_safe = np.where(small, 1.0, gap)
    I2 = np.eye(2)
    E = (e1[..., None, None] * (B - m2[..., None, None] * I2)
         - e2[..., None, None] * (B - m1[..., None, None] * I2)) / gap_safe[..., None, None]
    # degenerate (repeated eigenvalue) limit: exp(tB) = e^{m t}(I + t(B - mI))
    Edeg = np.exp(m1 * t)[..., None, None] * (I2 + t[..., None, None] * (B - m1[..., None, None] * I2))
    return np.where(small[..., None, None], Edeg, E)


def transition_matrices(t, nu, pi_on):
    """(n,) branch lengths, switching scale, ON fraction -> (n, 8, 8)
    transition matrices on states (switch, nucleotide), switch-major:
    index 4*sw + nuc with sw=0 ON, sw=1 OFF."""
    n = t.shape[0]
    E0 = _block_exp(0.0, nu, pi_on, t)          # constant mode
    E1 = _block_exp(4.0 / 3.0, nu, pi_on, t)    # the three non-constant modes
    P = np.zeros((n, 8, 8))
    J4 = np.full((4, 4), 0.25)
    C4 = np.eye(4) - J4
    for i in range(2):
        for j in range(2):
            P[:, 4 * i:4 * i + 4, 4 * j:4 * j + 4] = (
                E0[:, i, j][:, None, None] * J4 + E1[:, i, j][:, None, None] * C4)
    return P


def loglik_batch(cols, wts, t5, nu, pi_on):
    """Batched quartet log-likelihood under the covarion model.
    t5 (n,5) in the edge order (t1,t2,t3,t4,t5=internal); nu, pi_on (n,)."""
    n = t5.shape[0]
    root = np.concatenate([np.full((n, 4), 0.25) * pi_on[:, None],
                           np.full((n, 4), 0.25) * (1.0 - pi_on)[:, None]], axis=1)
    P = [transition_matrices(t5[:, e], nu, pi_on) for e in range(5)]
    # leaf partials: sum over the hidden switch of the observed nucleotide
    def leaf(Pe, obs):
        return Pe[:, :, obs] + Pe[:, :, 4 + obs]      # (n, 8, S)
    v1, v2 = leaf(P[0], cols[:, 0]), leaf(P[1], cols[:, 1])
    v3, v4 = leaf(P[2], cols[:, 2]), leaf(P[3], cols[:, 3])
    Bt = np.einsum("nab,nbs->nas", P[4], v3 * v4)
    site = np.einsum("na,nas,nas,nas->ns", root, v1, v2, Bt)
    return (np.log(np.maximum(site, 1e-300)) * wts[None, :]).sum(axis=1)


def covarion_cube_loglik(ds, topology="12|34", nu=None, pi_on=None):
    """The plug-in: fn(U) on the unit cube.  Pinning nu and/or pi_on drops
    the corresponding cube dimension (d = 7 - #pinned)."""
    cols, wts = site_data(ds, topology)
    d = 5 + (nu is None) + (pi_on is None)

    def fn(U):
        U = np.atleast_2d(np.asarray(U, dtype=float))
        if U.shape[1] != d:
            raise ValueError(f"covarion cube is {d}-dimensional, got {U.shape[1]}")
        t5 = -0.75 * np.log(np.clip(U[:, :5], 1e-300, 1.0))
        k = 5
        if nu is None:
            nu_ = -np.log1p(-np.clip(U[:, k], 0.0, 1 - 1e-15))
            k += 1
        else:
            nu_ = np.full(U.shape[0], float(nu))
        pi_ = U[:, k] if pi_on is None else np.full(U.shape[0], float(pi_on))
        return loglik_batch(cols, wts, t5, nu_, pi_)

    fn.d = d
    return fn


def jc_plus_invariant_loglik(cols, wts, t5, p_inv):
    """Independent closed-form JC + invariant-sites evaluator (the nu = 0
    identity): per site (1 - p_inv) p_JC(s) + p_inv [s constant] / 4, with
    p_JC from the 16-term internal-state sum of the JC edge factors."""
    x = np.exp(-4.0 * t5 / 3.0)                      # (n,5)
    same = (1 + 3 * x) / 4
    diff = (1 - x) / 4
    n, S = t5.shape[0], cols.shape[0]
    p = np.zeros((n, S))
    for a in range(4):
        for b in range(4):
            term = np.full((n, S), 0.25)
            for e, (u, v) in enumerate(((a, None), (a, None), (b, None), (b, None), (a, b))):
                if e < 4:
                    eq = (cols[:, e] == u)
                else:
                    eq = np.full(S, a == b)
                term *= np.where(eq[None, :], same[:, e][:, None], diff[:, e][:, None])
            p += term
    const = (cols == cols[:, [0]]).all(axis=1)
    site = (1 - p_inv)[:, None] * p + p_inv[:, None] * const[None, :] * 0.25
    return (np.log(np.maximum(site, 1e-300)) * wts[None, :]).sum(axis=1)


def main():
    import phyloexact as px
    ds = px.Dataset.from_fasta(os.path.join(
        _PKG, "pins", "phylo_gkz", "realdata", "trnaq_quartet.fasta"))
    fn = covarion_cube_loglik(ds, "12|34")
    t0 = time.time()
    rep = px.evidence(ds, "12|34", px.PlugIn(fn, fn.d, name="covarion-JC"),
                      register="R3", budget=20000, seed=0)
    wall = time.time() - t0
    print(f"covarion-JC plug-in R3 on the tRNA-Gln quartet (N={ds.N}, d={fn.d}): "
          f"logZ = {rep.value:.4f}, register {rep.register}, budget 20000, "
          f"wall {wall:.2f} s")
    return rep, wall


if __name__ == "__main__":
    main()
