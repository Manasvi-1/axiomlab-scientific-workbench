"""R2 enclosures for the model zoo at a PINNED PARAMETER POINT.

The zoo's R2 registers were declared possible and stubbed; this lane makes
them real in the same form the shipped GTR+Gamma4 R2 already has: a
certified enclosure of Z = int_{[0,1]^5} prod_sites P(col | t(u), theta) du
over the five branch lengths, with the substitution parameters theta pinned
at an exact rational point -- the point being the model's maximum-likelihood
fit on the data (scipy over the zoo's own plug-in log-likelihood), then
RATIONALIZED (base frequencies to the /1000 simplex, exchangeabilities /
kappa to /100, alpha to /100) so the pinned engine sees exact fmpq input.
The certificate records the fit and the rationalized point; the register
is 'R2' when the certified lower endpoint is positive within budget and
'R2-one-sided' otherwise -- the label follows the MEASURED result (SPEC
rule 3), never a blanket declaration.

Engines: the v3 box path (lanes.r2v3 over the sha-pinned
pins/phylo_r2_enclosure/enclosure_v3.py; the default) or the v1 box path
(pins/phylo_r2_enclosure/enclosure.py, READ-ONLY, sha-pinned; box_path=
'v1').  On the v1 path the engine's pinned GTR point (GTR_S / GTR_PI /
ALPHA / NCAT module constants) is overridden for the call in the parent
AND passed to the workers through the package's start-method-neutral
mapper (lanes._pool.r2_gtr_map), which sets the worker's NCAT from the
rate-category count in cfg before _g_init -- correct under fork and spawn.

Model forms:
  HKY85          : s = (1, kappa, 1, 1, kappa, 1), pi free, NO rate
                   heterogeneity (NCAT = 1; the zoo's HKY85 has none).
  GTR+Gamma4-Yang: s free (6), pi free, discrete Gamma(alpha) NCAT = 4.
"""
import os
import time
from fractions import Fraction

from . import _pool
from .r2 import _enc, _materialize_case, _REQUIRES, engine_stdout, keep_r2_logs, run_v1_engine

_SIDX = {(0, 1): 0, (0, 2): 1, (0, 3): 2, (1, 2): 3, (1, 3): 4, (2, 3): 5}


# ---------------- the pinned point: ML fit + rationalization ----------------

def fit_point(ds, topology, family, seed=0, restarts=6):
    """Maximum-likelihood point of the zoo model on the quartet (the zoo's
    own plug-in log-likelihood, scipy L-BFGS-B over the documented cube;
    several restarts, best kept).  Returns floats: dict(t, kappa|s, pi,
    alpha|None, lnL)."""
    import numpy as np
    from scipy.optimize import minimize
    from . import zoo
    cols, wts = zoo.site_data(ds, topology)
    rng = np.random.default_rng(seed)
    if family == "HKY":
        d = zoo.HKY_D
        def unpack(U):
            t, kappa, pi = zoo.hky_params_from_u(U[None, :])
            return t, zoo._kappa_to_s(kappa), pi, np.ones((1, 1))
    else:
        d = zoo.GTRG4_D
        def unpack(U):
            t, s, pi, alpha = zoo.gtrg4_params_from_u(U[None, :])
            return t, s, pi, zoo.yang_mean_rates(alpha)          # (1, 4)
    def negll(U):
        U = np.clip(U, 1e-6, 1 - 1e-6)
        t, s, pi, rates = unpack(U)
        return -float(zoo._loglik_batch(cols, wts, s, pi, t, rates)[0])
    best = None
    for r in range(restarts):
        u0 = rng.uniform(0.2, 0.8, d) if r else np.full(d, 0.5)
        res = minimize(negll, u0, method="L-BFGS-B", bounds=[(1e-6, 1 - 1e-6)] * d)
        if best is None or res.fun < best.fun:
            best = res
    U = np.clip(best.x, 1e-6, 1 - 1e-6)
    t, s, pi, rates = unpack(U)
    out = {"t": [float(x) for x in t[0]], "pi": [float(x) for x in pi[0]], "lnL": -float(best.fun),
           "restarts": restarts, "seed": seed, "cube": [float(x) for x in U]}
    if family == "HKY":
        out["kappa"] = float(zoo.kappa_from_u(U[5:6])[0]); out["alpha"] = None
    else:
        out["s"] = [float(x) for x in s[0]]; out["alpha"] = float(zoo.alpha_from_u(U[13:14])[0])
    return out


# the zoo's families and their rate-category counts -- the ONE table the lane
# and the verifier read (a point's ncat is never a free certificate integer:
# the v1 re-run's per-site cost is linear in it)
FAMILY_NCAT = {"HKY": 1, "GTRG4": 4}


def check_ml_point_bases(ds, topology, ms):
    """The zoo models' R2 route at the rationalized ML point (no caller
    point): the dataset preflight, the same rule as the free-kappa model's
    'ml' pi mode (lanes.free_r2.check_ml_pi_bases) worded for this route --
    every base must occur in the usable columns, else the ML frequency of
    the absent base is 0 (not a positive simplex point) and no pinned-point
    enclosure exists.  RegisterUnavailable by name, before the fit; returns
    the set of bases present."""
    from ..registers import RegisterUnavailable
    from ..dataset import TOPO_PERM
    present = set("".join(ds.raw_pattern_counts(TOPO_PERM[topology])))
    missing = [b for b in "ACGT" if b not in present]
    if missing:
        raise RegisterUnavailable(
            f"model {getattr(ms, 'name', ms)!r} at register 'R2' is pinned at the rationalized maximum-likelihood "
            f"point of this data, and base{'s' if len(missing) > 1 else ''} {', '.join(missing)} never occur"
            f"{'' if len(missing) > 1 else 's'} in the usable columns: the ML frequency of an absent base is 0, "
            f"which is not a positive point of the simplex, so no pinned-point enclosure exists there",
            "pin ONE positive rational point yourself (pinned_point=), use data in which every base occurs, or "
            "read the model at register 'R3'")
    return present


def rationalize_point(fit, family):
    """Exact rational pinned point: pi on the /1000 simplex (the largest
    entry absorbs the rounding remainder so the four sum to exactly 1);
    kappa, each exchangeability s and alpha rounded to /100 with a floor of
    1/100 (the engine's exchangeabilities are ratios, no normalization is
    applied).  Returns the (num, den) pairs the engine takes and the
    strings the certificate records."""
    pi_f = fit["pi"]; scaled = [Fraction(round(p * 1000), 1000) for p in pi_f]
    diff = 1 - sum(scaled)
    i = max(range(4), key=lambda k: pi_f[k]); scaled[i] += diff
    if not (sum(scaled) == 1 and all(p > 0 for p in scaled)):
        # a base absent from the usable columns has ML frequency 0 (or one
        # below 1/2000 rounds to 0): not a positive point of the simplex --
        # refused by name (the front door's preflight names the absent base
        # before the fit; this is the same refusal at the point itself)
        from ..registers import RegisterUnavailable
        zero = [b for b, p in zip("ACGT", scaled) if not p > 0]
        raise RegisterUnavailable(
            f"the zoo model's R2 enclosure is pinned at the rationalized maximum-likelihood point, and the ML "
            f"frequency of base{'s' if len(zero) != 1 else ''} {', '.join(zero) or '?'} rationalizes to 0 on the "
            f"/1000 simplex (a base that never occurs in the usable columns, or almost never): not a positive point "
            f"of the simplex, so no pinned-point enclosure exists there",
            "pin ONE positive rational point yourself (pinned_point=), use data in which every base occurs, or read "
            "the model at register 'R3'")
    pi_pairs = [(p.numerator, p.denominator) for p in scaled]
    if family == "HKY":
        k = max(Fraction(round(fit["kappa"] * 100), 100), Fraction(1, 100))
        s = [Fraction(1)] * 6; s[_SIDX[(0, 2)]] = k; s[_SIDX[(1, 3)]] = k
        alpha_pair, ncat = None, FAMILY_NCAT["HKY"]
    else:
        s = [max(Fraction(round(x * 100), 100), Fraction(1, 100)) for x in fit["s"]]
        a = max(Fraction(round(fit["alpha"] * 100), 100), Fraction(1, 100)); alpha_pair, ncat = (a.numerator, a.denominator), FAMILY_NCAT["GTRG4"]
    s_pairs = [(x.numerator, x.denominator) for x in s]
    return {"pi_pairs": pi_pairs, "s_pairs": s_pairs, "alpha_pair": alpha_pair, "ncat": ncat,
            "pi": [str(p) for p in scaled], "s": [str(x) for x in s], "kappa": (str(s[1]) if family == "HKY" else None),
            "alpha": (str(Fraction(*alpha_pair)) if alpha_pair else None)}


def _exact(label, x):
    try:
        q = Fraction(x) if not isinstance(x, float) else Fraction(str(x))
    except (ValueError, TypeError, ZeroDivisionError) as e:
        raise ValueError(f"pinned_point[{label!r}] must be an exact rational (int, "
                         f"Fraction or 'a/b' string); got {x!r} ({e})")
    if q <= 0:
        raise ValueError(f"pinned_point[{label!r}] must be positive; got {q}")
    return q


def caller_point(family, pinned_point):
    """The caller's exact rational pinned point, validated and put in the
    SAME record form as ``rationalize_point`` (the (num, den) pairs the
    engine takes and the strings the certificate records).  HKY85 takes
    {'kappa', 'pi'} (ncat 1); GTR+Gamma4-Yang takes {'s' (6), 'pi', 'alpha'}
    (ncat 4).  Every value is an int, a Fraction or an 'a/b' string
    (floats are read as the decimal typed); pi must sum to exactly 1.
    Refuses by name on any other key, count or value."""
    if not isinstance(pinned_point, dict):
        raise ValueError("pinned_point must be a dict of exact rationals")
    want = {"HKY": {"kappa", "pi"}, "GTRG4": {"s", "pi", "alpha"}}[family]
    got = set(pinned_point)
    if got != want:
        raise ValueError(f"pinned_point for {family} needs exactly the keys {sorted(want)}; "
                         f"got {sorted(got)}")
    pi = [_exact("pi", x) for x in list(pinned_point["pi"])]
    if len(pi) != 4 or sum(pi) != 1:
        raise ValueError(f"pinned_point['pi'] must be four positive rationals summing to "
                         f"exactly 1; got {[str(p) for p in pi]} (sum {sum(pi)})")
    if family == "HKY":
        k = _exact("kappa", pinned_point["kappa"])
        s = [Fraction(1)] * 6; s[_SIDX[(0, 2)]] = k; s[_SIDX[(1, 3)]] = k
        alpha, ncat = None, FAMILY_NCAT["HKY"]
    else:
        s = [_exact("s", x) for x in list(pinned_point["s"])]
        if len(s) != 6:
            raise ValueError(f"pinned_point['s'] must be six positive rationals; got {len(s)}")
        alpha, ncat = _exact("alpha", pinned_point["alpha"]), FAMILY_NCAT["GTRG4"]
    return {"pi_pairs": [(p.numerator, p.denominator) for p in pi],
            "s_pairs": [(x.numerator, x.denominator) for x in s],
            "alpha_pair": ((alpha.numerator, alpha.denominator) if alpha is not None else None),
            "ncat": ncat, "pi": [str(p) for p in pi], "s": [str(x) for x in s],
            "kappa": (str(s[1]) if family == "HKY" else None),
            "alpha": (str(alpha) if alpha is not None else None)}


# ---------------- the enclosure at the pinned point ----------------

def zoo_enclosure(ds, topology, family, minutes=5.0, procs=None, prec=128, seed=0,
                  box_path="v3", target_nats=0.05, verbose=False, point=None,
                  rounds=None, rounds_max=None):
    """Certified enclosure of Z over the five branch lengths at the
    rationalized ML point of the zoo model.  Returns the engine's result
    dict plus the fit and the point.  box_path 'v3' (default): the shipped
    v3 engine (lanes.r2v3; falls back by name to the v1 path on a
    degenerate spectrum); 'v1': the plain matrix-exponential box path of
    enclosure.py.  Refuses by name, BEFORE the scipy ML fit, without
    python-flint, and on the v3 path under a non-fork start method or a
    failed pin check (lanes.r2v3.preflight_v3).  ``verbose=False`` captures
    the engine's stdout chatter into a log under the package scratch dir
    (kept with PHYLOEXACT_KEEP_R2_LOGS=1); ``verbose=True`` leaves stdout
    alone.  ``point`` (from ``caller_point``): the caller's own exact
    rational point -- no ML fit runs and the result carries fit None.
    ``rounds`` / ``rounds_max`` (the v1 box path only): the round-driven
    stopping rule of lanes.r2.run_v1_engine (the verifier's exact
    reproduction / the front door's leaf ceiling)."""
    try:
        import flint  # noqa: F401
    except ImportError:
        from ..registers import RegisterUnavailable
        raise RegisterUnavailable(*_REQUIRES)
    if box_path not in ("v3", "v1"):
        raise ValueError(f"box_path must be 'v3' or 'v1'; got {box_path!r}")
    if box_path == "v3":
        from .r2v3 import preflight_v3
        preflight_v3()       # start-method guard + pin pre-verification, ahead of the fit
    if point is None:
        fit = fit_point(ds, topology, family, seed=seed)
        pt = rationalize_point(fit, family)
    else:
        fit, pt = None, dict(point)
    if int(pt.get("ncat", 0)) > 1 and not pt.get("alpha_pair"):
        # a discrete-Gamma point names its shape: never a silent default
        # (the engine's ALPHA once fell back to (1, 1) for a null alpha
        # under ncat 4, and the certificate read 'alpha=None')
        raise ValueError(f"zoo_enclosure: the pinned point carries no alpha (alpha_pair {pt.get('alpha_pair')!r}) "
                         f"with ncat = {pt.get('ncat')} > 1 -- a discrete-Gamma point names its shape; the lane "
                         f"never defaults it (refused by name)")
    if box_path == "v3":
        from .r2v3 import stage2_v3
        res = stage2_v3(ds, topology, pi_pairs=pt["pi_pairs"], s_pairs=pt["s_pairs"],
                        alpha_pair=pt["alpha_pair"], ncat=pt["ncat"], minutes=minutes,
                        target_nats=target_nats, procs=procs, prec=prec, verbose=verbose)
        res["fit"] = fit; res["pinned_point"] = pt; res["family"] = family
        return res
    enc = _enc()
    work, case = _materialize_case(ds, topology)
    log = os.path.join(enc.HERE, f"v1_stdout_{case}_{os.getpid()}_{int(time.time())}.log")
    saved = (enc.CASES, enc.GTR_S, enc.GTR_PI, enc.ALPHA, enc.NCAT)
    try:
        enc.CASES = work
        enc.GTR_S = list(pt["s_pairs"]); enc.GTR_PI = list(pt["pi_pairs"])
        enc.NCAT = pt["ncat"]
        # at NCAT = 1 the rate is exactly 1 and ALPHA is never read (the
        # refusal above holds every NCAT > 1 point to its own alpha)
        enc.ALPHA = tuple(pt["alpha_pair"]) if pt["alpha_pair"] else (1, 1)
        with engine_stdout(log, verbose):
            res = run_v1_engine(enc, case, minutes, procs, prec, rounds=rounds, rounds_max=rounds_max)
    finally:
        enc.CASES, enc.GTR_S, enc.GTR_PI, enc.ALPHA, enc.NCAT = saved
        if not keep_r2_logs():
            try:
                os.remove(log)
            except OSError:
                pass
    res["fit"] = fit; res["pinned_point"] = pt; res["family"] = family; res["v3"] = False
    res["box_path"] = "v1"
    res["partition_gate"] = {"passed": None, "note": "v1 box path: partition identity not gated"}
    return res


def model_desc(family, pt):
    """The model string of a pinned-point certificate, recomputed by the
    verifier from the certificate's own pinned_point block (the point and
    who pinned it are part of the model the certificate names)."""
    who = ("pinned by the caller (no ML fit)" if pt.get("pinned_by") == "caller"
           else "rationalized from the ML fit")
    if family == "HKY":
        return (f"HKY85 at the pinned point (kappa={pt['kappa']}, pi={pt['pi']}; no rate "
                f"heterogeneity), {who} -- the R2 register certifies "
                f"Z at this exact point")
    return (f"GTR+Gamma4-Yang at the pinned point (s={pt['s']}, pi={pt['pi']}, "
            f"alpha={pt['alpha']}, 4 mean-rate categories, certified Yang bins), "
            f"{who} -- the R2 register certifies Z at this exact point")


def is_jc_point(pt):
    """True iff a pinned point IS the JC69 point (ncat 1, every
    exchangeability 1, every frequency 1/4): the one pinned point with an
    exact reference (the JC69 R1 value), which the verifier then uses for
    the containment cross-check.  Every rational is read through the
    verifier's ONE guarded parser (verify._cert_fraction: exponent / float
    notation and over-long digit strings refused, never a raw Fraction()
    on a certificate string -- '1e30000000' once cost seconds here); a
    block the parser refuses is not the JC point."""
    from ..verify import _cert_fraction
    try:
        ncat = pt.get("ncat", 0)
        if isinstance(ncat, bool) or not isinstance(ncat, int) or ncat != 1:
            return False
        s = list(pt["s"])
        pi = list(pt["pi"])
        if len(s) != 6 or len(pi) != 4:
            return False
        return (all(_cert_fraction(x) == 1 for x in s)
                and all(_cert_fraction(p) == Fraction(1, 4) for p in pi))
    except (KeyError, TypeError, ValueError, AttributeError):
        return False
