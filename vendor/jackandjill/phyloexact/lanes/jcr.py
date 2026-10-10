"""JC+R lane: exact rational quartet evidence for integer-rate JC mixtures.

Wraps (READ-ONLY, path-pinned) pins/phylo_jcr_engine/engine.py: R integer
rate classes on the pinned ladder (1..R), mixture weights ~ Dirichlet(1,..,1),
per-site likelihood sum_r w_r p^JC(x^r) — the proven JC+R rationality lemma
made executable at MICRO scale.  JC relabeling symmetry survives the
mixture, so the lane feeds on 15-class fold counts (folded datasets are
sufficient — no raw-count requirement).

Admission is register-honest: the SAME measured feasibility envelope as the
router (router.jcr_feasible) preflights every call, so the two can never
disagree; walled inputs raise RegisterUnavailable naming the parameter and
the limit.  There is no locus-scale exact JC+R register anywhere — the
mixture core is measured dense-cap-tracking (~n^8.2 at four rate classes,
about 1e19 multiply-adds at tRNA scale), so the envelope is the register.

Denominator bound (certified-register check, a-priori, the lemma's L-a
form):  den(Z) | 256^N * lcm(1..R*N+1)^5 * (N+R-1)!/(R-1)!.

Reduction law: at r=1 the mixture IS plain JC69 (point-mass weight, unit
multiplier) and the lane's value must equal the JC69 R1 evidence
byte-identically on the same data — a validation-battery gate.
"""
from fractions import Fraction

from ._pins import load_pinned, engine_id
from ..registers import RegisterUnavailable


def _eng():
    return load_pinned("jcr_engine")


def lane_id(mode):
    return dict(engine_id("jcr_engine"), lane="phylo_jcr_engine/engine.py",
                mode=mode)


# ---------------- dataset -> engine inputs ----------------

def u15_from_fold_counts(counts):
    """{'xxyz'-style fold label: n} -> validated 15-class count vector."""
    return _eng().u15_from_fold_counts(counts)


# ---------------- evidence ----------------

def jcr_evidence(u15, n_rates, preflight=True):
    """Exact JC+R quartet evidence for r = n_rates integer rate classes.
    Returns the engine result dict: Z (Fraction) + support/wall statistics.
    Preflight: the SAME feasibility envelope as the router
    (router.jcr_feasible) on the actual count vector — walled inputs raise
    RegisterUnavailable naming the parameter and the limit."""
    e = _eng()
    u15 = e.u15_from_fold_counts(u15)
    if preflight:
        from ..router import jcr_feasible
        ok, why = jcr_feasible(sum(u15.values()), n_rates)
        if not ok:
            raise RegisterUnavailable(
                f"JC+R exact micro engine walled: {why}",
                "truncate to the measured envelope, lower the rate-class "
                "count, or supply a plug-in loglik for R3")
    return e.evidence_jcr(u15, n_rates)


# ---------------- certified-register denominator bound ----------------

def denominator_bound(N, n_rates):
    return _eng().denominator_bound(N, n_rates)


def bound_check(Z, N, n_rates):
    """(description, divides) for the certificate."""
    return _eng().bound_check(Z, N, n_rates)


def as_fraction(Z):
    return Fraction(Z)
