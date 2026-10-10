"""R1 lane: exact rational quartet evidence via the K2P micro-engine.

Wraps (READ-ONLY, path-pinned) pins/phylo_k2p_engine/engine.py:
  * JC69 quartets      = the engine's GATE mode (M_gate route, Thm 4.3'):
                         b-marginalized staged contraction with the J-ladder
                         kernel; equals Z_JC(fold(u)) at alpha=1 (Thm 4.3).
                         Banked byte-identical to the independent JC/CRT
                         pipeline at N=68 (trnaq).  JC needs NO domain choice
                         -- the mech/rect distinction is hidden here.
  * K2P quartets       = PAIR mode on a pinned prior domain:
                         (D-mech) {0<x<1, 0<y<sqrt(x)} per edge  [DEFAULT]
                         (D-rect) Lebesgue on (0,1)^2 per edge   [explicit
                         opt-in; unphysical certification rectangle -- Z can
                         be legitimately negative there].

Import note: engine.py inserts the lemma x0 directory into sys.path and
imports its ``common`` module at import time; we therefore import lazily.

Denominator bounds (certified-register checks, both a-priori):
  JC gate:  den(Z) | 256^N * lcm(1..N+1)^5        (Lemma-1 form; the gate
            kernel J_N has denominators dividing lcm(1..N+1) and the staged
            normalization contributes 4^{6N}, which reduces into 256^N after
            cancellation -- validated against the banked N=68 value).
  K2P pair: den(Z) | 256^N * lcm(1..hi)^10, hi = N+1 (rect) / 2N+3 (mech)
            (PROOF Thm 1.4 L-a bound, as used by the engine's own gate (d)).
"""
from fractions import Fraction
from math import lcm

from ._pins import load_pinned, engine_id
from ..registers import RegisterUnavailable


def _eng():
    # the engine's `import common` (its x0 lemma machinery) is a PRIVATE
    # import: bound to the pinned x0/common.py through the finder, registered
    # under its own pin name, never left as / taken from the session's 'common'
    return load_pinned("r1_engine", private_imports=("common",))


def x0_common():
    """The exact engine's x0 lemma module (pins/phylo_k2p_engine/x0/common.py,
    pin r1_engine_x0_common) as the engine imported it -- by its private
    name, never the session's 'common'."""
    import sys as _sys
    eng = _eng()
    mod = _sys.modules.get("phyloexact_pin_r1_engine_x0_common")
    return mod if mod is not None else getattr(eng, "common", None)


def lane_id(mode):
    return dict(engine_id("r1_engine"), lane="phylo_k2p_engine/engine.py",
                mode=mode)


# ---------------- dataset -> engine inputs ----------------

def sites_from_rows(rows_in_order):
    """Aligned ACGT(/U) rows (already leaf-permuted) -> list of int 4-tuples;
    columns with any non-ACGTU symbol dropped (engine convention)."""
    e = _eng()
    sites = []
    for col in zip(*rows_in_order):
        if all(c in e.S2I for c in col):
            sites.append(tuple(e.S2I[c] for c in col))
    return sites


def u36_from_raw_counts(counts):
    """{'ACGT'-pattern: n} -> 36-class count vector keyed by D4-orbit reps."""
    e = _eng()
    u = {}
    for pat, n in counts.items():
        key = tuple(e.S2I[c] for c in pat)
        rep = e.REP_OF[key]
        u[rep] = u.get(rep, 0) + int(n)
    return u


def u36_from_sites(sites):
    return _eng().counts36(sites)


# ---------------- evidence ----------------

def jc_evidence(u36, b_subset=None):
    """Exact JC69 quartet evidence (gate mode).  Returns the StagedResult
    dict: Z (Fraction) + support/ops/wall statistics."""
    return _eng().evidence_staged(u36, "gate", b_subset=b_subset)


def k2p_evidence(u36, domain, preflight=True):
    """Exact K2P quartet evidence (pair mode) on 'mech' or 'rect'.
    Preflight: the SAME feasibility envelope as the router
    (router.k2p_pair_feasible), measured on the actual 36-class split --
    walled inputs raise RegisterUnavailable with the measured numbers."""
    e = _eng()
    if domain not in ("mech", "rect"):
        raise ValueError(f"K2P domain must be 'mech' or 'rect', got {domain!r}")
    if preflight:
        from ..router import k2p_pair_feasible
        _, _, nb, m = e.split_counts({r: n for r, n in u36.items() if n > 0})
        ok, why = k2p_pair_feasible(nb + m, m)
        if not ok:
            raise RegisterUnavailable(
                f"K2P pair-mode preflight walled on the measured split: "
                f"{why} (pinned cost form {e.cost_pinned(nb, m):.2e} madds)",
                "a shorter / mixed-poorer locus, or the gate projection "
                "(model='K2P-gate')")
    return e.evidence_staged(u36, domain)


# ---------------- certified-register denominator bounds ----------------

def jc_denominator_bound(N):
    return 256 ** N * lcm(*range(1, N + 2)) ** 5


def pair_denominator_bound(N, domain):
    hi = N + 1 if domain == "rect" else 2 * N + 3
    return 256 ** N * lcm(*range(1, hi + 1)) ** 10


def bound_check(Z, N, mode, domain=None):
    """(description, divides) for the certificate."""
    if mode == "gate":
        bound = jc_denominator_bound(N)
        desc = f"den(Z) | 256^{N} * lcm(1..{N + 1})^5 (Lemma-1 form)"
    else:
        bound = pair_denominator_bound(N, domain)
        hi = N + 1 if domain == "rect" else 2 * N + 3
        desc = (f"den(Z) | 256^{N} * lcm(1..{hi})^10 "
                f"(PROOF Thm 1.4 L-a bound, domain {domain})")
    return desc, bound % Z.denominator == 0


def as_fraction(Z):
    return Fraction(Z)
