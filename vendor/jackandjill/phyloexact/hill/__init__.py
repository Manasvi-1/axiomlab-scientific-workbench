"""phyloexact.hill — the large-scale rung (Jack, Jill, and HILL).

Hill is the scale rung of the phyloexact register ladder, built from an
independently validated component tree:

  hill.scan        H1 window-scan engine: per-window R3 3-topology
                   posterior (L5 'measured-empirical off-anchor' wording
                   verbatim in every certificate) + R0 tie/stabilizer
                   certificate + exact sup-ceiling misfit gap + anchor
                   queueing; crash-safe jsonl + MANIFEST discipline.
                   (heavy: imported lazily — hill.scan pulls the compiled
                   R3 survey kernel through the pin layer)
  hill.ceiling     H2 exact rational sup ceiling for ANY alignment
                   (O(N*T) column-hash; gap-mask stratification;
                   partitions; two-integer audit ceiling).  The
                   gate-ordering pitfall is closed here: the int->str cap
                   is raised explicitly at module top — receipt in the
                   module header + gate V20.
  hill.grader      H2 zero-data impossibility grader for published
                   .iqtree/PAUP*/MrBayes tables (iqtree conventions
                   PINNED; claim discipline: scope certificates by name).
  hill.weights     H3 certified weight files (wASTRAL / wQFM) + sidecar
                   certificates carrying the L1-conditional sentence
                   VERBATIM (weights.L1_CONDITIONAL_SENTENCE, grep-gated
                   by V21).  Certified INPUTS, not certified trees.
  hill.verify_cert H3 sidecar-certificate verifier (tamper detection).
  hill.l4_check    H3 L4 score-gap certificate checker (exact Fraction).
  hill.bench       H4 large-m bench: the GPU runner refuses BY NAME
                   off-device (BenchUnavailable); never a silent CPU
                   fallback.

Validation: gates V19 (H1 scan code-check: refusal discipline, exact
ceilings, same-seed determinism), V20 (H2 28,628-partition lemma brute
force + ceiling identities + grader claim discipline + the int-cap
receipt), V21 (H3 emit/verify round-trip + L1 sentence + tamper battery),
V22 (H4 off-device refusal) in phyloexact.validate.

Fences (binding, riding verbatim): no certified trees;
no MSC claims from per-locus products; quintet anomaly zones block porting
L1 language to quintets; headroom caveat verbatim on any cross-N meter
comparison; convention audit before any impossibility claim.
"""

# every submodule and re-exported name is resolved LAZILY (PEP 562): a tool
# run as `python -m phyloexact.hill.<tool>` (scan, weights, verify_cert)
# imports this package first, and an eager import of that very module here
# would put it in sys.modules before runpy executes it (the interpreter's
# RuntimeWarning); the heavy scan module (numpy / numba + the pinned R3
# survey kernel) was already lazy for its cost
_SUBMODULES = ("scan", "ceiling", "grader", "weights", "verify_cert", "l4_check", "bench")
_REEXPORTS = {
    "BenchUnavailable": ("bench", "BenchUnavailable"),
    "sup_ceiling": ("ceiling", "sup_ceiling"), "sup_ceiling_from_counts": ("ceiling", "sup_ceiling_from_counts"),
    "sup_ceiling_partitioned": ("ceiling", "sup_ceiling_partitioned"), "pattern_counts": ("ceiling", "pattern_counts"),
    "pattern_counts_from_fasta": ("ceiling", "pattern_counts_from_fasta"),
    "two_integer_log_ceiling": ("ceiling", "two_integer_log_ceiling"),
    "grade": ("grader", "grade"),
    "verify_weight_certificate": ("verify_cert", "verify"),
    "L1_CONDITIONAL_SENTENCE": ("weights", "L1_CONDITIONAL_SENTENCE"), "emit_weights": ("weights", "emit"),
}


def __getattr__(name):          # PEP 562 lazy import of submodules and re-exported names
    import importlib
    if name in _SUBMODULES:
        mod = importlib.import_module(f".{name}", __name__)
        globals()[name] = mod
        return mod
    if name in _REEXPORTS:
        modname, attr = _REEXPORTS[name]
        val = getattr(importlib.import_module(f".{modname}", __name__), attr)
        globals()[name] = val
        return val
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__():
    return sorted(set(globals()) | set(_SUBMODULES) | set(_REEXPORTS))


__all__ = [
    "scan", "ceiling", "grader", "weights", "verify_cert", "l4_check",
    "bench",
    "sup_ceiling", "sup_ceiling_from_counts", "sup_ceiling_partitioned",
    "pattern_counts", "pattern_counts_from_fasta",
    "two_integer_log_ceiling", "grade",
    "emit_weights", "verify_weight_certificate", "L1_CONDITIONAL_SENTENCE",
    "BenchUnavailable",
]
