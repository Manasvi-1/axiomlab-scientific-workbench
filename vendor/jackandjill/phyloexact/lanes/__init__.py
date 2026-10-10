"""Lane wrappers around the READ-ONLY pinned engines.

Every lane resolves its pinned source through the pin layer and imports LAZILY
(inside functions), because several sources have import-time side effects
(sys.path insertion of the lemma x0 machinery, numpy/scipy pulls, torch).
Nothing in the source runs is copied or modified.
"""

# the pin layer's finder is installed when _pins is imported: import it here
# FIRST, so every lane module -- the five pin-table modules of this package
# (gm, r0_general, adequacy, free_r2, jcr_r2) included -- is imported under
# the finder and executes through PinSourceLoader from its verified source
# bytes (the bytecode law, lanes._pins)
from . import _pins  # noqa: E402,F401


_SUBMODULES = ("r0", "r0_general", "r1", "r2", "r2v3", "r3", "gm", "gpu", "jcr", "jcr_r2", "k3st", "zoo", "zoo_r2",
               "free_r2", "adequacy", "saturated")


def __getattr__(name):
    """Lane submodules on first access (``phyloexact.lanes.r3`` after a plain
    ``import phyloexact``): imported lazily under the finder above, so the
    documented ``px.lanes.r3`` path resolves without an explicit import and
    without loading every engine at package import."""
    if name in _SUBMODULES:
        import importlib
        return importlib.import_module(f"{__name__}.{name}")
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
