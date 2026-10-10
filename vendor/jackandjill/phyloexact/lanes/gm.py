r"""GM (general Markov) quartet lane -- R3 collapsed-SMC estimator
(engine 'r3-gm-csmc'), validated against a 14-case exact rational referee
bank (see GM_CORRECTION_CONTRACT.md for the validity tiers).

MODEL (declaration pinned -- the plug-in contract text)
------------------------------------------------------------------------
Rooted quartet.  After the topology permutation (a,b,c,d) =
TOPO_PERM[topology] of the dataset taxa, the tree is

        R1 ---M5---> R2
       /  \         /  \
     M1    M2     M3    M4
     /       \    /       \
    a         b  c         d

Each directed edge e carries an ARBITRARY row-stochastic 4x4 transition
matrix M_e (row = parent state, column = child state; states A,C,G,T in
ALPHABETICAL order -- NOT the K2P engine's purine-first coding), and the
root R1 (the node joining the (a,b) cherry) carries an arbitrary
distribution pi.  Site-pattern likelihood:

    P(i,j,k,l) = sum_{x,y} pi_x M1[x,i] M2[x,j] M5[x,y] M3[y,k] M4[y,l].

GM is non-reversible and non-stationary, so ROOT PLACEMENT IS PART OF THE
MODEL DECLARATION: root = R1, the (a,b)-cherry join node.  The GM
likelihood CLASS is root-placement invariant (Chang 1996; Allman-Rhodes),
but the prior pushforward is not (verified numerically at
N=2) -- the declaration IS the model, exactly as the zoo treats declared
priors.

DECLARED PRIOR: root pi ~ Dirichlet(1,1,1,1); every row of every M_e
iid ~ Dirichlet(1,1,1,1).  A PROPER (normalized) prior -- total prior
volume 1 (unlike the K2P mech Lebesgue convention); logZ is directly the
log model evidence.

UNIT-CUBE PARAMETERIZATION (contract point 1), d = 63: 12 free parameters
per edge (4 rows x 3 stick coordinates) x 5 edges + 3 root coordinates;
exact Beta(1, K-1-k) stick-breaking (``simplex_from_u``), uniform cube <=>
the declared prior.  Carried as the contract's plug-in form and as gate
machinery (gm_cube_loglik); the ESTIMATOR does not
integrate over this cube -- see below.

ESTIMATOR (collapsed annealed SMC)
------------------------------------------------------------------------
Collapsed annealed SMC over the latent internal-state field
A = ((x_s, y_s))_{s=1..N} (states at R1, R2 per site slot); ALL 63
continuous parameters are integrated out exactly by Dirichlet-multinomial
conjugacy (a proven and verified lemma):

    Z = sum_A G(A),  G(A) = W(root counts) * prod_{e,i} W(c_e(i,.)),
    W(c) = (k-1)! prod_j c_j! / (sum c_j + k-1)!.

Annealed path p_t propto G(A)^t with EXACT base normalizer (k^2)^N;
adaptive ladder (bisection to conditional ESS = rho*P, cap on dt);
systematic resampling every step; collapsed tempered-Gibbs sweeps (exact
per-site conditionals, no tuning parameter anywhere).  Production config:
rho=0.9, cap=0.02, n_sweeps=3.

BUDGET SEMANTICS: ``budget`` = P, the SMC particle count (the lane's own
budget axis; calibrated budgets 256/1024/4096).  Cost atoms are
site-updates (= P*N*sweeps summed over the ladder), recorded in the
certificate as n_evals.  ERROR REPORTING: every evidence call runs
GM_NREP=4 independent seed replicates at the configured budget; the value
of record is the replicate-mean logZ and the certificate records the
seed-replicate SD (float-class, LABELED -- an internal-coherence error
bar, NOT a certified enclosure), plus the pooled log-mean-exp view (the
SMC estimator is unbiased for Z, not logZ).

Kernels are numba-compiled.  There is deliberately NO pure-python fallback: the calibration
graded THIS compiled path, and the register law forbids silently
substituting an ungraded estimator variant.  Without numba the router
refuses R3 GM by name.

*** LANDMINE -- the old IS chain (certified_evidence engine.estimate_v2 /
estimate_v1, pilot-MH + product-Beta/copula RQMC-IS) is 3-6.4 nats LOW on
GM with alive-looking diagnostics: proven on exact referee cases
(-3.0 to -5.7 nats on all 8 k=4 exact cases including N=1 where
Z=1/256 exactly; ~6.4 nats low at quartet locus and N=300 synthetic
scale).  That path is
HARD-REMOVED for GM: this lane never calls it, ``mode='v1'/'v2'`` raises,
and the module-level ``estimate_v1``/``estimate_v2`` stubs below raise
unconditionally (validate V17 trips this wire). ***

REGISTERS (contract point 2)
  R1: scope certificate.  Exact rationality is PROVEN and
      Fraction-exact referee evaluation is feasible at micro scale, but
      the exact sum costs Lambda(u) = prod_s C(u_s+15,15) >= 16^K for K
      distinct patterns (the 16^K wall): 16^K ~ 1.1e12 already at K=10,
      and production loci have K >= 38.  No R1 LANE ships.
  R2: scope certificate.  No enclosure path is built (float SMC over a
      latent discrete sum; no arb-ball integrand); declared possible over
      the 63-cube (polynomial integrand) but unattempted.
  R3: live -- this lane, engine 'r3-gm-csmc'.  Requires a calibration
      record (load_calibration below); no record is bundled with the
      package, and the lane refuses BY NAME without one.

PROVENANCE (contract point 5; ref-checked against
projecteuclid/DOI): general Markov model -- D. Barry & J. A. Hartigan
(1987), "Statistical analysis of hominoid molecular evolution", Statist.
Sci. 2(2):191-207, doi:10.1214/ss/1177013353.  Identifiability -- J. T.
Chang (1996), "Full reconstruction of Markov models on evolutionary
trees: identifiability and consistency", Math. Biosci. 137:51-73.
Parameter conventions pinned above (row
convention, ACGT order, R1 rooting, Dirichlet(1^4) blocks).
"""
import json
import os
from math import lgamma, log

import numpy as np

from ..dataset import TOPO_PERM, file_sha256

# ---------------------------------------------------------------------
# numba (REQUIRED for the sampler; no ungraded fallback -- module doc)
# Importing this module mutates NO process-wide state: the lane's thread
# cap is applied per call, set/restore, by _scoped_threads below.
# ---------------------------------------------------------------------
try:
    import numba
    from numba import njit, prange
    HAVE_NUMBA = True
except Exception:                                      # pragma: no cover
    HAVE_NUMBA = False

    def njit(*a, **k):
        def deco(f):
            return f
        return deco
    prange = range

GM_D = 63
GM_ENGINE = "r3-gm-csmc"
GM_NREP = 4                       # seed replicates per evidence call
GM_SMC = dict(n_sweeps=3, rho=0.9, cap=0.02)   # banked production config
GM_THREADS = 4    # kernel resource default: the graded kernels were cut
                  # and timed at <=4 threads.  Results are thread-count
                  # independent (every parallel kernel writes disjoint
                  # rows per index; thread count never enters a
                  # reduction order), so this caps resources, not math.


def _scoped_threads(fn):
    """Apply the lane's thread cap for the DURATION of one call and
    restore the caller's setting after.  A library call must never
    mutate process-wide threading state: numba's thread count is
    process-global, and capping it at import time (the old behavior)
    silently throttled every other numba consumer in the process."""
    import functools

    @functools.wraps(fn)
    def run(*a, **k):
        if not HAVE_NUMBA:
            return fn(*a, **k)
        try:
            old = numba.get_num_threads()
        except Exception:                              # pragma: no cover
            return fn(*a, **k)
        try:
            numba.set_num_threads(max(1, min(GM_THREADS, old)))
            return fn(*a, **k)
        finally:
            try:
                numba.set_num_threads(old)
            except Exception:                          # pragma: no cover
                pass
    return run
GM_PRIOR = ("root pi ~ Dirichlet(1,1,1,1); every row of every edge matrix "
            "M_e iid ~ Dirichlet(1,1,1,1) (PROPER prior, total volume 1); "
            "root DECLARED at R1 = the (a,b)-cherry join node "
            "(the GM prior pushforward is root-dependent)")

OLD_CHAIN_ERROR = (
    "GM refuses the estimate_v2/estimate_v1 IS chain BY NAME: measured "
    "-3.0 to -5.7 nats low on ALL 8 exact k=4 referee cases (including "
    "N=1, Z=1/256 exactly) and ~6.4 nats low on trnaq/N=300 with "
    "alive-looking diagnostics (measured on the exact GM referee "
    "cases).  The path is hard-removed for GM; "
    "use mode='csmc' (the collapsed-SMC lane, engine r3-gm-csmc).")

_ACGT = {"A": 0, "C": 1, "G": 2, "T": 3}
_DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
GM_CALIBRATION_PATH = os.path.join(_DATA, "calibration_gm_v1.json")


def estimate_v2(*_a, **_k):
    """Tripwire: the old IS chain is hard-removed for GM (V17 gate c)."""
    raise RuntimeError(OLD_CHAIN_ERROR)


def estimate_v1(*_a, **_k):
    """Tripwire: the old IS chain is hard-removed for GM (V17 gate c)."""
    raise RuntimeError(OLD_CHAIN_ERROR)


def lane_id():
    # the lane is package code, not a vendored engine file: its sha-bound
    # identity is this module's own pin (gm_lane in lanes/_pins.py)
    from ._pins import engine_id
    return dict(engine_id("gm_lane"),
                lane="phyloexact.lanes.gm (collapsed annealed SMC)",
                engine=GM_ENGINE,
                validated="graded against exact GM referee cases",
                kernels="compiled (numba njit, threads<=4)",
                numba=HAVE_NUMBA)


# ---------------------------------------------------------------------
# calibration record (every certificate carries its reference)
# ---------------------------------------------------------------------

_cal_cache = None
_cal_path_cache = None

CALIBRATION_UNLOCK = (
    "point $PHYLOEXACT_GM_CALIBRATION at a GM calibration record (the "
    "R3-cal-gm json schema: exact-anchor cases, banked runs, tolerances), "
    "or place one at phyloexact/lanes/data/calibration_gm_v1.json")


# The GM R3 route is NOT OFFERED to callers in this release (a module
# constant, False): a GM certificate would carry a point no verifier can check
# -- a resampling particle estimator has no derivable cross-build reproduction
# bound (verify.GM_POINT_REFUSAL) and no calibration record is PINNED -- so the
# front door (evidence._run_r3_gm) refuses by name.  The kernels, the
# calibration-record discipline and the reduction pins remain and are gated
# (V16 / V17); the gates that exercise the verifier's GM branch flip this
# constant inside their own process only.  It becomes True in the release
# that ships a pinned GM calibration AND a point-reproduction law.
RELEASE_OFFERS_GM_R3 = False


def release_unavailable():
    """The lane's scope certificate for the withheld GM R3 route."""
    from ..registers import RegisterUnavailable
    return RegisterUnavailable(
        "the GM R3 route is not offered in this release: its certificate "
        "would carry a point no verifier can check (a resampling particle "
        "estimator has no derivable cross-build reproduction bound, and no "
        "GM calibration record is pinned) -- refused by name",
        "none in this release (the GM lane returns with a pinned calibration "
        "record and a point-reproduction law)")


def calibration_path():
    """Resolve the GM calibration record: $PHYLOEXACT_GM_CALIBRATION
    (a file path) first, then the bundle-local data/ location.  Returns
    None when neither exists -- the lane then refuses BY NAME; the R3
    register requires a calibration record, and no record is bundled."""
    env = os.environ.get("PHYLOEXACT_GM_CALIBRATION")
    if env:
        return env if os.path.exists(env) else None
    return GM_CALIBRATION_PATH if os.path.exists(GM_CALIBRATION_PATH) \
        else None


def calibration_unavailable():
    """The lane's scope certificate for a missing calibration record."""
    from ..registers import RegisterUnavailable
    return RegisterUnavailable(
        "the GM R3 lane requires a calibration record (exact-referee "
        "grading backs its certificates) and none is present in this "
        "installation", CALIBRATION_UNLOCK)


def load_calibration():
    global _cal_cache, _cal_path_cache
    path = calibration_path()
    if path is None:
        raise calibration_unavailable()
    if _cal_cache is None or _cal_path_cache != path:
        _cal_cache = json.load(open(path))
        _cal_path_cache = path
    return _cal_cache


def calibration_info():
    """Same schema as lanes.r3.calibration_info(), backed by the resolved
    GM calibration record."""
    cal = load_calibration()
    cal_path = calibration_path()
    s = cal["summary"]
    parts = [f"mean|dev|={s[b]['mean_abs_dev']:.1e} @P={int(b)}"
             for b in sorted(s, key=int)]
    return {
        "calibration_id": cal["calibration_version"],
        "calibration_path": cal_path,
        "calibration_sha256": file_sha256(cal_path),
        "anchor_grading_summary": (f"{len(cal['cases'])} GM cases vs "
                                   f"{cal['anchor_register']} anchors; "
                                   + ", ".join(parts)),
        "anchor_register": cal["anchor_register"],
        "tolerances": cal["tolerances"],
    }


# ---------------------------------------------------------------------
# numba kernels -- the graded compiled sampler
# ---------------------------------------------------------------------

@njit(cache=True)
def _splitmix64(z):
    z = (z + np.uint64(0x9E3779B97F4A7C15)) & np.uint64(0xFFFFFFFFFFFFFFFF)
    z = ((z ^ (z >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)) \
        & np.uint64(0xFFFFFFFFFFFFFFFF)
    z = ((z ^ (z >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)) \
        & np.uint64(0xFFFFFFFFFFFFFFFF)
    return z ^ (z >> np.uint64(31))


@njit(cache=True)
def _next_u01(state, i):
    s = state[i]
    s ^= s >> np.uint64(12)
    s ^= (s << np.uint64(25)) & np.uint64(0xFFFFFFFFFFFFFFFF)
    s ^= s >> np.uint64(27)
    state[i] = s
    r = (s * np.uint64(2685821657736338717)) & np.uint64(0xFFFFFFFFFFFFFFFF)
    return (r >> np.uint64(11)) * (1.0 / 9007199254740992.0)


@njit(cache=True, parallel=True)
def build_counts(assign, site_pat, root_cnt, edge_cnt, k):
    P, N = assign.shape
    for p in prange(P):
        for j in range(k):
            root_cnt[p, j] = 0
        for e in range(5):
            for i in range(k):
                for j in range(k):
                    edge_cnt[p, e, i, j] = 0
        for s in range(N):
            z = assign[p, s]
            x = z // k
            y = z % k
            root_cnt[p, x] += 1
            edge_cnt[p, 0, x, site_pat[s, 0]] += 1
            edge_cnt[p, 1, x, site_pat[s, 1]] += 1
            edge_cnt[p, 2, x, y] += 1
            edge_cnt[p, 3, y, site_pat[s, 2]] += 1
            edge_cnt[p, 4, y, site_pat[s, 3]] += 1


@njit(cache=True, parallel=True)
def compute_logG(root_cnt, edge_cnt, k, out):
    """log G per particle: sum over 1+5k blocks of
    lgamma(k) + sum_j lgamma(c_j+1) - lgamma(tot + k)."""
    P = root_cnt.shape[0]
    lgk = lgamma(k)
    for p in prange(P):
        acc = lgk
        tot = 0
        for j in range(k):
            acc += lgamma(root_cnt[p, j] + 1.0)
            tot += root_cnt[p, j]
        acc -= lgamma(tot + k * 1.0)
        for e in range(5):
            for i in range(k):
                acc += lgk
                rt = 0
                for j in range(k):
                    acc += lgamma(edge_cnt[p, e, i, j] + 1.0)
                    rt += edge_cnt[p, e, i, j]
                acc -= lgamma(rt + k * 1.0)
        out[p] = acc


@njit(cache=True, parallel=True)
def gibbs_sweep(assign, root_cnt, edge_cnt, site_pat, order, t,
                rng_state, log_tab, k):
    """One tempered collapsed-Gibbs sweep over all sites (given order),
    all particles in parallel.  Exact Gibbs for p_t."""
    P, N = assign.shape
    K = k * k
    for p in prange(P):
        logits = np.empty(K)
        for oi in range(N):
            s = order[oi]
            s1 = site_pat[s, 0]
            s2 = site_pat[s, 1]
            s3 = site_pat[s, 2]
            s4 = site_pat[s, 3]
            z = assign[p, s]
            x = z // k
            y = z % k
            root_cnt[p, x] -= 1
            edge_cnt[p, 0, x, s1] -= 1
            edge_cnt[p, 1, x, s2] -= 1
            edge_cnt[p, 2, x, y] -= 1
            edge_cnt[p, 3, y, s3] -= 1
            edge_cnt[p, 4, y, s4] -= 1
            mx = -1e300
            for xc in range(k):
                r1 = 0
                r2 = 0
                r5 = 0
                for j in range(k):
                    r1 += edge_cnt[p, 0, xc, j]
                    r2 += edge_cnt[p, 1, xc, j]
                    r5 += edge_cnt[p, 2, xc, j]
                base_x = (log_tab[root_cnt[p, xc] + 1]
                          + log_tab[edge_cnt[p, 0, xc, s1] + 1]
                          - log_tab[r1 + k]
                          + log_tab[edge_cnt[p, 1, xc, s2] + 1]
                          - log_tab[r2 + k]
                          - log_tab[r5 + k])
                for yc in range(k):
                    r3 = 0
                    r4 = 0
                    for j in range(k):
                        r3 += edge_cnt[p, 3, yc, j]
                        r4 += edge_cnt[p, 4, yc, j]
                    v = (base_x
                         + log_tab[edge_cnt[p, 2, xc, yc] + 1]
                         + log_tab[edge_cnt[p, 3, yc, s3] + 1]
                         - log_tab[r3 + k]
                         + log_tab[edge_cnt[p, 4, yc, s4] + 1]
                         - log_tab[r4 + k])
                    v *= t
                    logits[xc * k + yc] = v
                    if v > mx:
                        mx = v
            tot = 0.0
            for c in range(K):
                logits[c] = np.exp(logits[c] - mx)
                tot += logits[c]
            u = _next_u01(rng_state, p) * tot
            zc = K - 1
            acc = 0.0
            for c in range(K):
                acc += logits[c]
                if u <= acc:
                    zc = c
                    break
            xn = zc // k
            yn = zc % k
            root_cnt[p, xn] += 1
            edge_cnt[p, 0, xn, s1] += 1
            edge_cnt[p, 1, xn, s2] += 1
            edge_cnt[p, 2, xn, yn] += 1
            edge_cnt[p, 3, yn, s3] += 1
            edge_cnt[p, 4, yn, s4] += 1
            assign[p, s] = zc


# ---------------------------------------------------------------------
# SMC driver (python level; gate-only plants included)
# ---------------------------------------------------------------------

def site_slots(pattern_counts, k=4):
    """{pattern str: mult} -> (N, 4) int8 leaf states, multiplicities
    expanded, deterministic order.  ACGT strings for k=4, digit strings
    for k<4 referee cases."""
    rows = []
    for p, m in sorted(pattern_counts.items()):
        if all(c in _ACGT for c in p) and k == 4:
            t = [_ACGT[c] for c in p]
        else:
            t = [int(c) for c in p]
        assert all(0 <= c < k for c in t), (p, k)
        rows.extend([t] * int(m))
    return np.array(rows, dtype=np.int8)


def _ess(lw):
    m = lw.max()
    w = np.exp(lw - m)
    s = w.sum()
    return s * s / (w * w).sum()


def _choose_dt(logG, t, P, rho, cap, floor=1e-7):
    hi = min(cap, 1.0 - t)
    if _ess(hi * logG) >= rho * P:
        return hi
    lo = 0.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if _ess(mid * logG) >= rho * P:
            lo = mid
        else:
            hi = mid
    return max(lo, floor)


def _systematic_resample(w, u01):
    P = len(w)
    pos = (u01 + np.arange(P)) / P
    return np.searchsorted(np.cumsum(w), pos).clip(0, P - 1)


def _root_block_term(root_cnt, k):
    """Per-particle log W(root counts) (vectorized; gate-plant helper)."""
    from scipy.special import gammaln
    rc = root_cnt.astype(np.float64)
    return (lgamma(k) + gammaln(rc + 1.0).sum(axis=1)
            - gammaln(rc.sum(axis=1) + k))


_PLANTS = ("leafswap13", "no-root")


@_scoped_threads
def run_csmc(pattern_counts, k=4, P=1024, seed=0, n_sweeps=None, rho=None,
             cap=None, plant=None):
    """One collapsed annealed-SMC run (production defaults
    rho=0.9, cap=0.02, n_sweeps=3).  Returns a diagnostics dict.

    plant : GATE-ONLY mutation hooks (validate V17 detection battery):
      'leafswap13' swaps leaf columns 1<->3 (breaks the declared R1
      rooting/cherry structure); 'no-root' drops the root block from the
      SMC weights (wrong target).  NEVER set outside validate.
    """
    if not HAVE_NUMBA:
        raise RuntimeError(
            "the GM collapsed-SMC kernels require numba (the graded "
            "compiled path; no ungraded fallback exists -- register law)")
    if plant is not None and plant not in _PLANTS:
        raise ValueError(f"unknown plant {plant!r}; gate plants: {_PLANTS}")
    cfg = dict(GM_SMC)
    if n_sweeps is not None:
        cfg["n_sweeps"] = int(n_sweeps)
    if rho is not None:
        cfg["rho"] = float(rho)
    if cap is not None:
        cfg["cap"] = float(cap)
    n_sweeps, rho, cap = cfg["n_sweeps"], cfg["rho"], cfg["cap"]

    import time as _time
    t0 = _time.time()
    site_pat = site_slots(pattern_counts, k)
    if plant == "leafswap13":
        site_pat = np.ascontiguousarray(site_pat[:, [2, 1, 0, 3]])
    N = site_pat.shape[0]
    K = k * k
    rng = np.random.default_rng(seed)
    base = np.uint64(0xA5A5A5A5) * np.uint64(seed + 1)
    rng_state = np.empty(P, dtype=np.uint64)
    for i in range(P):
        rng_state[i] = _splitmix64(base + np.uint64(7919 * i + 13))
        if rng_state[i] == 0:
            rng_state[i] = np.uint64(0x1234567)

    assign = rng.integers(0, K, size=(P, N)).astype(np.int16)
    root_cnt = np.empty((P, k), dtype=np.int32)
    edge_cnt = np.empty((P, 5, k, k), dtype=np.int32)
    build_counts(assign, site_pat, root_cnt, edge_cnt, k)
    log_tab = np.log(np.arange(1, N + 2 * k + 4, dtype=np.float64))
    log_tab = np.concatenate(([0.0], log_tab))
    logG = np.empty(P)

    logZ = N * log(K)
    t = 0.0
    n_temps = 0
    ess_fracs = []
    site_updates = 0
    while t < 1.0:
        compute_logG(root_cnt, edge_cnt, k, logG)
        if plant == "no-root":
            logG = logG - _root_block_term(root_cnt, k)
        dt = _choose_dt(logG, t, P, rho=rho, cap=cap)
        lw = dt * logG
        m = lw.max()
        w = np.exp(lw - m)
        logZ += m + log(w.mean())
        ess_fracs.append(_ess(lw) / P)
        w /= w.sum()
        idx = _systematic_resample(w, rng.random())
        assign = np.ascontiguousarray(assign[idx])
        root_cnt = np.ascontiguousarray(root_cnt[idx])
        edge_cnt = np.ascontiguousarray(edge_cnt[idx])
        t = min(1.0, t + dt)
        n_temps += 1
        for _ in range(n_sweeps):
            order = rng.permutation(N).astype(np.int64)
            gibbs_sweep(assign, root_cnt, edge_cnt, site_pat, order, t,
                        rng_state, log_tab, k)
            site_updates += P * N
        if n_temps > 100000:                            # pragma: no cover
            raise RuntimeError("ladder did not terminate")
    for _ in range(n_sweeps):
        order = rng.permutation(N).astype(np.int64)
        gibbs_sweep(assign, root_cnt, edge_cnt, site_pat, order, 1.0,
                    rng_state, log_tab, k)
        site_updates += P * N
    ef = np.array(ess_fracs)
    return dict(
        logZ=float(logZ), P=int(P), n_sweeps=int(n_sweeps), seed=int(seed),
        N=int(N), k=int(k), n_temps=int(n_temps),
        ess_frac_min=float(ef.min()), ess_frac_med=float(np.median(ef)),
        site_updates=int(site_updates),
        wall_s=float(_time.time() - t0), rho=rho, cap=cap,
        plant=plant)


def _rep_seed(seed, r):
    """Deterministic replicate-seed derivation (documented; disjoint from
    the calibration file's banked seeds 1..4 for any user seed >= 0)."""
    return int(seed) * 1000 + 101 + int(r)


def gm_evidence(pattern_counts, budget=1024, seed=0, n_rep=GM_NREP):
    """GM evidence with seed-replicate error reporting: n_rep independent
    collapsed-SMC runs at P=budget (production config).  Returns a dict
    with the replicate-mean logZ (value of record), the seed-replicate SD
    (float-class, LABELED), the pooled log-mean-exp view, and per-run
    diagnostics."""
    if int(budget) < 8:
        raise ValueError(f"GM budget = SMC particle count P; got {budget} "
                         f"(calibrated budgets: 256/1024/4096)")
    if int(n_rep) < 2:
        raise ValueError("n_rep >= 2 required (the seed-replicate SD is "
                         "the lane's error report; a single run has none)")
    runs = [run_csmc(pattern_counts, k=4, P=int(budget),
                     seed=_rep_seed(seed, r)) for r in range(int(n_rep))]
    lz = np.array([r["logZ"] for r in runs])
    m = lz.max()
    pooled = float(m + np.log(np.exp(lz - m).mean()))
    return {
        "logZ_mean": float(lz.mean()),
        "seed_replicate_sd": float(lz.std(ddof=1)),
        "logZ_pooled_lme": pooled,
        "replicate_logZ": [float(v) for v in lz],
        "replicate_seeds": [_rep_seed(seed, r) for r in range(int(n_rep))],
        "n_rep": int(n_rep),
        "budget_particles": int(budget),
        "config": dict(GM_SMC),
        "site_updates_total": int(sum(r["site_updates"] for r in runs)),
        "n_temps": [r["n_temps"] for r in runs],
        "wall_s": float(sum(r["wall_s"] for r in runs)),
    }


# ---------------------------------------------------------------------
# adequacy hook (contract point 4)
# ---------------------------------------------------------------------

def sufficient_stats(ds, topology="12|34"):
    """Raw site-pattern counts -- GM has NO nontrivial base symmetry
    (neither the JC 15-fold nor the K2P D4 36-fold is sufficient); only
    observed patterns matter.  Compression declared: site-pattern."""
    perm = TOPO_PERM[topology]
    return {"compression": "site-pattern",
            "pattern_counts": dict(sorted(
                ds.raw_pattern_counts(perm).items()))}


# ---------------------------------------------------------------------
# unit-cube plug-in + reduction-pin machinery, carried from the
# pilot gm.py (its gates A/B/C passed).
# Contract point 1 (the documented parameterization) + V17 gate (b).
# ---------------------------------------------------------------------

def simplex_from_u(u):
    """u (n, K-1) unit-cube block -> (n, K) flat-Dirichlet simplex via
    Beta(1, K-1-k) inverse CDFs v_k = 1-(1-u_k)^(1/(K-1-k))."""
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


def simplex_to_u(p):
    """Exact inverse of simplex_from_u (reduction gates pin the cube)."""
    p = np.asarray(p, dtype=float)
    K = p.shape[0]
    u = np.empty(K - 1)
    rem = 1.0
    for k in range(K - 1):
        b = K - 1 - k
        v = p[k] / rem
        u[k] = 1.0 - (1.0 - v) ** b
        rem = rem * (1.0 - v)
    return u


def gm_params_from_u(U):
    """U (n,63) cube -> (M (n,5,4,4) row-stochastic, pi (n,4)).  Edge order
    (t1,t2,t3,t4,t5) = (R1->a, R1->b, R2->c, R2->d, R1->R2)."""
    U = np.atleast_2d(np.asarray(U, dtype=float))
    if U.shape[1] != GM_D:
        raise ValueError(f"GM cube is {GM_D}-dimensional, got {U.shape[1]}")
    n = U.shape[0]
    M = np.empty((n, 5, 4, 4))
    for e in range(5):
        blk = U[:, 12 * e:12 * (e + 1)]
        for r in range(4):
            M[:, e, r, :] = simplex_from_u(blk[:, 3 * r:3 * r + 3])
    pi = simplex_from_u(U[:, 60:63])
    return M, pi


def gm_u_from_params(Ms, pi):
    """Exact cube point for pinned matrices (gate helper)."""
    u = np.empty(GM_D)
    for e in range(5):
        for r in range(4):
            u[12 * e + 3 * r:12 * e + 3 * r + 3] = simplex_to_u(Ms[e][r])
    u[60:63] = simplex_to_u(pi)
    return u


def gm_loglik_core(cols, wts, M, pi):
    """Batched GM quartet log-likelihood (einsum core, ACGT coding)."""
    va = M[:, 0][:, :, cols[:, 0]]
    vb = M[:, 1][:, :, cols[:, 1]]
    vc = M[:, 2][:, :, cols[:, 2]]
    vd = M[:, 3][:, :, cols[:, 3]]
    Bt = np.einsum("nxy,nys->nxs", M[:, 4], vc * vd)
    site = np.einsum("nx,nxs,nxs,nxs->ns", pi, va, vb, Bt)
    return (np.log(np.maximum(site, 1e-300)) * wts[None, :]).sum(axis=1)


def gm_loglik_at(cols, wts, Ms, pi):
    """GM lnL at a fixed parameter point (Ms (5,4,4), pi (4,))."""
    M = np.asarray(Ms, dtype=float)[None, :, :, :]
    p = np.asarray(pi, dtype=float)[None, :]
    return float(gm_loglik_core(cols, wts, M, p)[0])


def cols_wts_from_pattern_counts(pattern_counts):
    pats = sorted(pattern_counts.items())
    cols = np.array([[_ACGT[c] for c in p] for p, _ in pats],
                    dtype=np.int64)
    wts = np.array([n for _, n in pats], dtype=float)
    return cols, wts


def gm_cube_loglik(pattern_counts):
    """fn: (n,63) unit cube -> (n,) lnL under the documented GM prior
    transform (contract plug-in form; NOT the estimator's path)."""
    cols, wts = cols_wts_from_pattern_counts(pattern_counts)

    def loglik(U):
        U = np.atleast_2d(np.asarray(U, dtype=float))
        out = np.empty(U.shape[0])
        for i in range(0, U.shape[0], 4096):
            M, pi = gm_params_from_u(U[i:i + 4096])
            out[i:i + 4096] = gm_loglik_core(cols, wts, M, pi)
        return out

    return loglik


def jc_matrix(x):
    """JC transition matrix at spectral x: diag (1+3x)/4, off (1-x)/4."""
    M = np.full((4, 4), (1.0 - x) / 4.0)
    np.fill_diagonal(M, (1.0 + 3.0 * x) / 4.0)
    return M


def k2p_matrix_acgt(x, y):
    """K2P transition matrix at mech-spectral (x,y), ACGT coding: partner
    (transition) index = i XOR 2 (A<->G, C<->T); requires 0<y<sqrt(x)<1."""
    M = np.full((4, 4), (1.0 - x) / 4.0)
    for i in range(4):
        M[i, i] = (1.0 + x + 2.0 * y) / 4.0
        M[i, i ^ 2] = (1.0 + x - 2.0 * y) / 4.0
    return M
