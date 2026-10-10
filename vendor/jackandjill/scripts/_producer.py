"""The PRODUCER block a measurement receipt carries (shared by the
measurement scripts): the script and its sha, the package's git identity
(HEAD and its TREE sha -- the tree is invariant under a history rewrite
that touches commit messages, so a record survives one: gate V36 holds
the head to resolve in the delivered history with exactly that tree --
the branch, the repository toplevel, the package's path in it, the dirty
flag with the dirty file list when any), the engine pins the receipt
depends on (pin KEY, relpath and the recorded sha authority -- never
re-hashed here; the pin layer enforces them on use) and the platform --
never the producing host's name.  The ship step (scripts/
ship_frontier_receipts.py) reduces the toplevel and the launch line to
record-relative content."""
import hashlib, os, platform, sys
from datetime import datetime, timezone

PKG = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def stamp():
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha_file(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def _git(*args):
    """ONE isolated git invocation (phyloexact.validate._git_isolated: a
    scratch HOME, GIT_* stripped, GIT_CONFIG_NOSYSTEM, every program-valued
    configuration key neutralised on the command line, plumbing only) --
    the producer scripts read the package's git identity exactly as the
    battery does, never through the host's git configuration."""
    if PKG not in sys.path:
        sys.path.insert(0, PKG)
    from phyloexact.validate import _git_isolated
    try:
        rc, out, _err = _git_isolated(list(args), cwd=PKG)
    except Exception:
        return None
    return out.strip() if rc == 0 else None


def git_dirty():
    """DIRTY decided by object through plumbing: the delivered files' tree
    sha (phyloexact.lanes._pins.package_tree_sha, the ONE definition)
    against git's committed subtree of the package at HEAD (`rev-parse
    HEAD:<prefix>`) -- never `git status` (porcelain that runs attribute
    filter drivers a repository's configuration names).  None outside a
    repository."""
    if not _own_history():
        return None                      # a foreign / untracked / unreadable state: undecidable, never False
    if PKG not in sys.path:
        sys.path.insert(0, PKG)
    from phyloexact.lanes._pins import package_tree_sha
    prefix = _git("rev-parse", "--show-prefix")
    if prefix is None:
        return None
    head_tree = _git("rev-parse", "--verify", "--quiet", "HEAD:" + prefix.rstrip("/"))
    if head_tree is None:
        return None
    return package_tree_sha(PKG) != head_tree


def _own_history():
    """True only in state 'repo' (git_state): the bare readers below return
    None in every other state, so no caller can record an ENCLOSING foreign
    repository's HEAD / tree / dirty flag as the package's (the state gate
    git_info applies, applied at the readers themselves)."""
    return git_state() == "repo"


def git_head():
    if not _own_history():
        return None
    h = _git("rev-parse", "HEAD")
    return h if h and len(h) == 40 else None


def git_tree():
    if not _own_history():
        return None
    h = _git("rev-parse", "HEAD^{tree}")
    return h if h and len(h) == 40 else None


_STATE_CACHE = {}


def git_state():
    """The repository beside the package classified on the PACKAGE'S OWN
    history (phyloexact.validate._v36_repo_state: 'repo' only when the
    repository above the package tracks the package's files AND carries its
    delivered history; 'foreign' / 'untracked' / 'unreadable' / 'tarball'
    otherwise) -- the classification the battery uses, never a bare
    `rev-parse` that would describe an ENCLOSING foreign repository as the
    package's own."""
    if "state" in _STATE_CACHE:
        return _STATE_CACHE["state"]
    if PKG not in sys.path:
        sys.path.insert(0, PKG)
    try:
        from phyloexact.validate import _v36_repo_state
        st = _v36_repo_state()
    except Exception as exc:
        st = f"unreadable ({type(exc).__name__})"
    _STATE_CACHE["state"] = st
    return st


def git_info():
    """The package's git identity -- recorded ONLY in state 'repo' (the
    package's own delivered history beside it).  In any other state the head,
    tree and branch are None and package_git_state names why: a producer
    must never record a FOREIGN repository's HEAD / tree as the package's
    (a package vendored untracked under someone else's checkout once did).
    package_git_dirty is True / False decided by object (git_dirty), or the
    string 'undecidable' when the tree comparison cannot be made -- never
    False by default."""
    state = git_state()
    if state != "repo":
        return {"package_git_state": state, "package_git_head": None, "package_git_tree": None,
                "package_git_branch": None, "package_git_toplevel": None, "package_relpath_in_repo": None,
                "package_git_dirty": "undecidable",
                "package_git_status": [f"repository state {state!r}: not the package's own delivered history -- no head / tree recorded"]}
    head = git_head()
    top = _git("rev-parse", "--show-toplevel")
    rel = os.path.relpath(PKG, top) if top else None
    dirty = git_dirty() if head else None
    return {"package_git_state": state,
            "package_git_head": head,
            "package_git_tree": git_tree(),
            "package_git_branch": _git("rev-parse", "--abbrev-ref", "HEAD"),
            "package_git_toplevel": top,
            "package_relpath_in_repo": rel,
            "package_git_dirty": ("undecidable" if dirty is None else bool(dirty)),
            "package_git_status": (["the package tree sha differs from HEAD's committed subtree"] if dirty
                                   else ["the dirty flag is undecidable: the package's committed subtree at HEAD could not be read"] if dirty is None
                                   else [])}


def producer(script_file, engine_pin_keys, **extra):
    sys.path.insert(0, PKG)
    from phyloexact.lanes._pins import PIN_SHA256, PIN_RELPATH
    p = {"script": os.path.relpath(os.path.abspath(script_file), PKG),
         "script_sha256": sha_file(script_file),
         **git_info(),
         "engine_pins": {k: {"relpath": PIN_RELPATH[k], "sha256": PIN_SHA256[k]} for k in engine_pin_keys},
         "python": platform.python_version(), "platform": platform.platform(),
         "cores_logical": os.cpu_count(), "launch": " ".join(sys.argv), "started_utc": stamp()}
    p.update(extra)
    return p
