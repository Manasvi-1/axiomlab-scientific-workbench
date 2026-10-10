"""phyloexact — register-honest, hardware-adaptive, self-certifying
phylogenetic evidence.

    import phyloexact as px
    ds  = px.Dataset.from_fasta(path, taxa=[...])
    rep = px.evidence(ds, topology='12|34', model='JC69', register='auto')
    rep.value          # exact Fraction (R1) or float logZ view (R2/R3)
    rep.register       # 'R0'|'R1'|'R2'|'R2-one-sided'|'R3' actually delivered
    rep.certificate    # machine-checkable dict (SPEC schema)
    px.decidability(ds)   # R0 certificate directly (4 <= n_taxa <= 32, nucleotide rows)
    px.validate()         # the self-certification suite (writes
                          # VALIDATION_REPORT.json into the current working
                          # directory; the package's warrant)

It runs on what it can or what it must: the capability probe (cores, flint,
torch+cuda, GPU memory) runs at import; the router consults it; every
RegisterUnavailable names the missing capability AND the smallest capability
that would unlock the request.  No silent fallbacks anywhere.
"""
# the pin layer FIRST: its finder governs every later import of this
# package (every phyloexact.* module compiled from its source bytes with
# bytecode caching off -- the bytecode law, lanes._pins); the three modules
# that host the law (this file, lanes/__init__.py, lanes/_pins.py) execute
# before it exists and are the law's boundary
from .lanes import _pins as _pin_layer  # noqa: E402,F401
from .capability import CAPABILITIES, capabilities
from .dataset import Dataset, DatasetStats, FOLD_LABELS, fold_label, recode_sr4, alphabet_gate, AlphabetError, MissingTaxaError
from .evidence import (EvidenceReport, ModelComparisonReport,
                       TopologySumReport,
                       check_adequacy, compare, compare_models,
                       decidability, evidence, grade_model,
                       prior_predictive)
from .pail import (PailReport, PailRowReport, pail_aggregate,
                   pail_evidence, pail_row)
from .evidence import evidence as _evidence_impl, refuse_foreign_register_options as _refuse_foreign_register_options
import functools as _functools


@_functools.wraps(_evidence_impl)
def evidence(ds, topology="12|34", model="JC69", register="auto", target=None, **kw):
    # the user-facing door: an option of ANOTHER register at an explicit exact /
    # enclosure register is refused BY NAME (evidence.refuse_foreign_register_options);
    # the compounds' leg calls go to the implementation directly
    _refuse_foreign_register_options(register, target=target, **{k: kw[k] for k in ("seed", "budget", "minutes", "procs", "prec") if k in kw})
    return _evidence_impl(ds, topology, model, register, target, **kw)


from .registers import REGISTER_LAW, REGISTERS, RegisterUnavailable
from .router import ModelSpec, PlugIn, RouteDecision, parse_model, route
from .verify import verify_certificate
from .version import SUITE_VERSION, __version__
from . import hill  # the large-scale rung (H1-H4);
#                     heavy hill.scan stays lazy inside the subpackage
from . import quintet  # the exact quintet rung (certified engine +
#                        A3 certified-ML layer); ALL vendored loads stay lazy behind
#                        quintet.engine() / quintet.a3()


def validate(report=None, gates=None):
    """Run the self-certification suite. Returns True iff every gate PASSes;
    writes VALIDATION_REPORT.json (into the current working directory
    unless report= is given; never beside the package).
    gates= runs a named subset: a list (["V1", "V24"]) or one
    comma-separated string ("V1,V24").  The call stays available after use:
    importing the suite rebinds ``phyloexact.validate`` to the (callable)
    module, whose call has this same signature."""
    from .validate import run
    return run(report=report, gates=gates) == 0


def __getattr__(name):
    """Lazy package attributes: ``px.BetaPrior`` -- the certified_evidence
    BetaPrior class the JC69 / K2P R3 estimator lanes accept as ``prior=`` (experimental; see README.md 'Experimental features')
    (resolved through the pin layer on first access, so a plain ``import
    phyloexact`` stays light); ``px.canonical_topology`` -- the one
    topology front door."""
    if name == "BetaPrior":
        from .lanes import r3 as _r3
        return _r3._ce().BetaPrior
    if name == "canonical_topology":
        from .evidence import canonical_topology
        return canonical_topology
    raise AttributeError(f"module 'phyloexact' has no attribute {name!r}")


__all__ = [
    "Dataset", "DatasetStats", "FOLD_LABELS", "fold_label", "recode_sr4", "alphabet_gate", "AlphabetError", "MissingTaxaError",
    "evidence", "decidability", "compare", "EvidenceReport", "canonical_topology", "BetaPrior",
    "compare_models", "ModelComparisonReport", "TopologySumReport",
    "grade_model", "check_adequacy", "prior_predictive",
    "pail_evidence", "pail_row", "pail_aggregate",
    "PailReport", "PailRowReport",
    "route", "parse_model", "RouteDecision", "ModelSpec", "PlugIn",
    "RegisterUnavailable", "REGISTERS", "REGISTER_LAW",
    "capabilities", "CAPABILITIES", "verify_certificate",
    "validate", "SUITE_VERSION", "__version__",
    "hill", "quintet",
]
