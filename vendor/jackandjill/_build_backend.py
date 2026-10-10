"""PEP 517 build backend of the phyloexact source tree.

phyloexact runs FROM ITS SOURCE TREE: the package (phyloexact/), the pinned
bundle it verifies itself against (pins/), the pages (README.md, GUIDE.md,
SPEC.md, MODELS.md, GATES.md, AMBIGUITIES.md), the examples and the producer
scripts live side by side under one directory, and the pin layer binds them
by content.  Two routes carry that tree, and both are supported:

  * ``pip install -e <this directory>`` -- an EDITABLE install: the
    environment points at the tree, nothing is copied out of it; or
  * no install at all: the directory on ``PYTHONPATH`` / ``sys.path`` (the
    unpacked git-archive tarball, placed anywhere).

A NON-EDITABLE build (``pip install <dir>``, ``pip wheel``, ``python -m
build``) would copy the package directory ALONE into site-packages: without
the bundle the first front door dies on a missing pinned file, and the pin
layer would govern a directory that is not the bundle's.  Such builds are
REFUSED HERE BY NAME (NonEditableBuildRefused) instead of producing an
install that cannot work.

The editable hooks delegate to ``setuptools.build_meta`` and leave the tree
as they found it: the metadata directories setuptools writes into the source
directory while it builds (``phyloexact.egg-info/``, ``build/``, and the
interpreter's bytecode cache of this module under ``__pycache__/``) are removed
again when they were not there before, so ``python -m phyloexact.validate
--tree-sha`` keeps printing git's ``HEAD:<dir>`` tree id after an editable
install and ``git status`` stays clean.
"""
import os
import shutil

_ROOT = os.path.dirname(os.path.abspath(__file__))

REFUSAL = (
    "phyloexact builds no stand-alone wheel or sdist: the package runs from its "
    "source tree (the pinned bundle pins/, the pages and the examples live beside "
    "the package directory and are bound by content, so a copy of the package "
    "directory alone in site-packages cannot work).  Install it EDITABLE -- "
    "`pip install -e <this directory>` -- or install nothing and put the directory "
    "on PYTHONPATH / sys.path (an unpacked git-archive tarball, anywhere).  See "
    "README.md, 'Install'.")


class NonEditableBuildRefused(RuntimeError):
    """A non-editable build (wheel / sdist) of the source tree was requested."""


def _refuse(*_args, **_kwargs):
    # the refused routes leave nothing behind either: the interpreter cached
    # this module's bytecode at the tree root when the front end imported it
    _sweep_own_bytecode()
    raise NonEditableBuildRefused(REFUSAL)


# ---- the refused routes (PEP 517 mandatory + optional wheel/sdist hooks) ----
def build_wheel(wheel_directory, config_settings=None, metadata_directory=None):
    _refuse()


def build_sdist(sdist_directory, config_settings=None):
    _refuse()


def get_requires_for_build_wheel(config_settings=None):
    _refuse()


def get_requires_for_build_sdist(config_settings=None):
    _refuse()


def prepare_metadata_for_build_wheel(metadata_directory, config_settings=None):
    _refuse()


# ---- the supported route: PEP 660 editable hooks, delegated to setuptools ----
def _byproducts():
    return {n for n in os.listdir(_ROOT) if n.endswith(".egg-info") or n == "build"}


def _sweep_own_bytecode():
    """The build front end IMPORTS this module from source, so the interpreter
    caches its bytecode under __pycache__/ at the tree root before any hook
    runs: that cache file is a by-product of building and nothing else (no
    package module lives at the root), so it is removed after every hook, and
    the __pycache__ directory with it when that leaves it empty."""
    cache = os.path.join(_ROOT, "__pycache__")
    try:
        for n in os.listdir(cache):
            if n.startswith("_build_backend.") and n.endswith((".pyc", ".pyo")):
                os.remove(os.path.join(cache, n))
        if not os.listdir(cache):
            os.rmdir(cache)
    except OSError:
        pass


def _delegate(hook, *args):
    from setuptools import build_meta as _sb
    before = _byproducts()
    try:
        return getattr(_sb, hook)(*args)
    finally:
        for name in _byproducts() - before:
            shutil.rmtree(os.path.join(_ROOT, name), ignore_errors=True)
        _sweep_own_bytecode()


def get_requires_for_build_editable(config_settings=None):
    return _delegate("get_requires_for_build_editable", config_settings)


def prepare_metadata_for_build_editable(metadata_directory, config_settings=None):
    return _delegate("prepare_metadata_for_build_editable", metadata_directory, config_settings)


def build_editable(wheel_directory, config_settings=None, metadata_directory=None):
    return _delegate("build_editable", wheel_directory, config_settings, metadata_directory)
