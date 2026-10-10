"""Shared persistent worker pool for the lanes' parallel sections.

One process-wide ``multiprocessing.Pool`` serves every parallel lane call
(R2 enclosure node-pairs for JC and for the JC+R mixtures, GTR box
evaluations, R3 regression cells, adequacy evidence evaluations).  The
pool is created on first use with the interpreter's DEFAULT start method
(fork on Linux, spawn on macOS/Windows) and reused for the life of the
process, so under spawn the per-worker interpreter
boot + import cost is paid once per session rather than once per lane
call.  A call that requests more workers than the pool has grows it once
(the NEW pool is created first; the old one is closed only after the new
one exists, so a failed grow leaves the old pool serving); the pool never
shrinks.

Worker precision contract: every task sets the flint working precision
(``ctx.prec``) and every other module global its evaluation reads (the
GTR rate-category count ``NCAT``) from ITS OWN payload at task entry, on
every task -- never from the state an earlier task or a cached init left
in the worker.  The per-key table caches (``_WSTATE``) only skip the
TABLE build; they never decide the precision a box or a node pair is
evaluated at (a stage-1 task at another precision once rewrote the
worker's ``ctx.prec`` under a cached GTR configuration, and the v1
reproduction of one certificate then depended on which tasks the pool
had run before it).

Start-method neutrality contract — one code path, correct under both
fork and spawn:
  * every task function submitted to the pool is a top-level function of
    THIS module, picklable by qualified name in a freshly booted worker;
  * all engine state a task needs (the pinned enclosure module, the R3
    package sys.path pin, the pin-root override) travels in the task
    payload and is installed lazily inside the worker, cached per key —
    nothing relies on fork-inherited parent state;
  * a caller's ``procs``/``workers`` request is honored as a concurrency
    cap by splitting its work into at most that many chunks.

Width law: the pool is never wider than POOL_WIDTH_MAX, the ONE ceiling
of every lane's parallel section -- the admitted core count of THIS
process (capability.CAPABILITIES['cores']: os.cpu_count() clamped by the
cgroup-v2 cpu.max quota the process runs under), read once at import.
A lane's default concurrency is admitted_width() (the same number); a
caller's explicit request above the ceiling is honoured as a chunk count,
never as extra workers.  The width was once keyed on os.cpu_count(): on
a many-core host under a small cgroup quota the pool forked one worker
per logical core, and width x worker footprint outran the memory
admitted to the scope (the pool's width law: width x worst-case RSS <=
admitted RAM).  Gate V9 (s12) raises the ceiling in-gate for its
grow control and restores it; (s12') holds a request above the ceiling
to the ceiling with the pool serving.
"""
import errno
import multiprocessing as mp
import os
import threading

_LOCK = threading.RLock()
_POOL = None
_WIDTH = 0


class PoolResourceExhaustion(RuntimeError):
    """The shared pool could not be created or grown because the HOST
    refused the resources: a MemoryError; an OSError / BlockingIOError
    with errno ENOMEM or EAGAIN at the workers' fork (an exhausted host, a
    process limit), EMFILE or ENFILE at the workers' pipes (the file
    descriptor limit), ENOSPC (the disk); or the interpreter's RuntimeError
    "can't start new thread" at the pool's handler threads (the thread
    limit).  The pool layer's own wrapped form of the verifier's resource
    exhaustion (verify._is_resource_exhaustion names it), never a
    certificate's value failure; the original exception is the
    __cause__."""


# the host's resource refusals the pool layer and the verifier name as
# exhaustion: memory / a process (ENOMEM, EAGAIN), a file descriptor (EMFILE,
# ENFILE), disk space (ENOSPC); ONE tuple, the verifier's predicate reads it
_EXHAUSTION_ERRNOS = (errno.ENOMEM, errno.EAGAIN, errno.EMFILE, errno.ENFILE, errno.ENOSPC)
_THREAD_EXHAUSTION_TEXT = "can't start new thread"


def _is_exhaustion(exc):
    """The host's resource exhaustion, by class: a MemoryError; an OSError
    (BlockingIOError included) with an errno in _EXHAUSTION_ERRNOS; the
    interpreter's own thread-limit RuntimeError (its text is the only
    identity CPython gives it).  Any other exception is what it is."""
    return (isinstance(exc, MemoryError)
            or (isinstance(exc, OSError) and getattr(exc, "errno", None) in _EXHAUSTION_ERRNOS)
            or (isinstance(exc, RuntimeError) and not isinstance(exc, PoolResourceExhaustion)
                and str(exc).startswith(_THREAD_EXHAUSTION_TEXT)))


def admitted_width():
    """The admitted core count of this process (capability.CAPABILITIES
    ['cores']: os.cpu_count() clamped by the cgroup-v2 cpu.max quota), the
    ONE number every lane's default concurrency and the pool's width
    ceiling read; at least 1."""
    from ..capability import CAPABILITIES
    try:
        return max(1, int(CAPABILITIES.get("cores") or 1))
    except (TypeError, ValueError):
        return 1


# the ONE width ceiling of the shared pool (module docstring: the width law);
# read once at import from the admitted core count -- a gate may raise it
# in-gate for a control and restore it, a lane never
POOL_WIDTH_MAX = admitted_width()


def default_width():
    """Pool width when no caller has asked for more: the admitted core
    count, at most 16."""
    return max(1, min(admitted_width(), 16))


def bounded_width(procs=None):
    """A lane's worker count under the ONE ceiling: the caller's request
    (or the admitted width when none) clamped to POOL_WIDTH_MAX -- the
    number a lane hands to the shared pool AND to any pool an engine
    creates for itself (the pinned enclosure engines' own Pool(procs)), so
    no parallel section of the package is wider than the admitted core
    count; at least 1."""
    return max(1, min(int(procs or admitted_width()), max(1, int(POOL_WIDTH_MAX))))


def shared_pool(procs=None):
    """The process-wide persistent pool (created on first use, grown when
    a caller requests more workers than exist).  Uses the interpreter's
    default multiprocessing context."""
    global _POOL, _WIDTH
    # the ONE width ceiling applied BEFORE any worker is forked: a request
    # above it is honoured as a chunk count by the caller, never as workers
    want = min(max(int(procs or 0), default_width()), max(1, int(POOL_WIDTH_MAX)))
    with _LOCK:
        if _POOL is None or want > _WIDTH:
            # the NEW pool is created BEFORE the old one is closed: a grow
            # whose fork the host refuses is named once and leaves the old
            # pool serving every later call (a closed pool with its old
            # width once made every later honest re-run fail 'Pool not
            # running'); with no old pool the module state stays empty, so
            # the next call re-creates
            try:
                pool = mp.get_context().Pool(want)
            except Exception as exc:
                if _is_exhaustion(exc):
                    # the host refused the workers (memory / a process at
                    # the fork, a file descriptor at the pipes, disk space,
                    # a thread at the handlers): the pool layer's own named
                    # form, so every caller sees ONE exhaustion class (the
                    # cause kept)
                    raise PoolResourceExhaustion(
                        f"the shared pool could not be created with {want} workers: "
                        f"{type(exc).__name__}: {exc}") from exc
                raise
            old = _POOL
            _WIDTH = want
            _POOL = pool
            if old is not None:
                old.close()        # in-flight tasks drain, workers exit
        return _POOL


def _chunked(seq, k):
    """<= k contiguous near-equal chunks of seq (k >= 1)."""
    k = max(1, min(int(k), len(seq)))
    step = -(-len(seq) // k)
    return [seq[i:i + step] for i in range(0, len(seq), step)]


# ---------------- worker-side state (per worker process) ----------------

_WSTATE = {}


def _install_pin_root(pin_root):
    """Make the worker's pin resolution match the caller's (the payload
    carries the caller's effective pin root; a no-op when they already
    agree, e.g. under fork or via $PHYLOEXACT_PIN_ROOT)."""
    from ._pins import _pin_root, set_pin_root
    if pin_root != _pin_root():
        set_pin_root(pin_root)


# ---------------- R2: JC enclosure GL node-pairs ------------------------

def _r2_chunk(task):
    """One chunk of GL node pairs for the R2 JC enclosure.  Loads the
    pinned enclosure module in this worker (sha-verified through the pin
    layer), (re)builds its per-process arb tables when (classes, n, prec)
    differ from the tables this worker holds, then evaluates each pair.
    Returns the pinned worker's lossless dyadic 4-tuples in chunk order."""
    pin_root, classes, n, prec, pairs = task
    _install_pin_root(pin_root)
    from ._pins import load_pinned
    from flint import ctx
    enc = load_pinned("r2_enclosure")
    key = (classes, n, prec)
    if _WSTATE.get("r2") != key:
        enc._w_init(classes, n, prec)
        _WSTATE["r2"] = key
    # the working precision is THIS task's, set on every task (the table
    # build above sets it too, but only on a key miss)
    ctx.prec = int(prec)
    return [enc._w_pair(p) for p in pairs]


def r2_pairs(classes, n, prec, procs):
    """Evaluate all n*n GL node pairs on the shared pool.  ``classes``
    must be a hashable tuple of (pattern-tuple, weight) pairs; returns
    the flat list of dyadic 4-tuples in pair order."""
    from ._pins import _pin_root
    pool = shared_pool(procs)
    pairs = [(i1, i2) for i1 in range(n) for i2 in range(n)]
    pr = _pin_root()
    tasks = [(pr, classes, n, prec, ch) for ch in _chunked(pairs, procs)]
    return [part for out in pool.map(_r2_chunk, tasks) for part in out]


# ---------------- R2: JC+R mixture enclosure GL node-pairs -------------

def _jcr_r2_chunk(task):
    """One chunk of GL node pairs for the JC+R R2 enclosure
    (lanes.jcr_r2).  (Re)builds the worker's arb tables when (classes,
    R, n, prec, outer) differ from the tables this worker holds, then
    evaluates each pair.  Returns the lossless dyadic 4-tuples in chunk
    order."""
    pin_root, classes, R, n, prec, outer, pairs = task
    _install_pin_root(pin_root)
    from . import jcr_r2
    from flint import ctx
    key = (classes, R, n, prec, outer)
    if _WSTATE.get("jcr_r2") != key:
        jcr_r2._w_init(classes, R, n, prec, outer)
        _WSTATE["jcr_r2"] = key
    # the working precision is THIS task's, set on every task
    ctx.prec = int(prec)
    return [jcr_r2._w_pair(p) for p in pairs]


def jcr_r2_pairs(classes, R, n, prec, outer, procs):
    """Evaluate all n*n GL node pairs of the JC+R enclosure on the shared
    pool.  ``classes`` must be a hashable tuple of (pattern-tuple, weight)
    pairs, ``outer`` the tuple of outer-stick node counts; returns the
    flat list of dyadic 4-tuples in pair order."""
    from ._pins import _pin_root
    pool = shared_pool(procs)
    pairs = [(i1, i2) for i1 in range(n) for i2 in range(n)]
    pr = _pin_root()
    tasks = [(pr, classes, R, n, prec, outer, ch)
             for ch in _chunked(pairs, procs)]
    return [part for out in pool.map(_jcr_r2_chunk, tasks) for part in out]


# ---------------- R2: GTR+Gamma adaptive boxes --------------------------

def _r2_gtr_chunk(task):
    """One chunk of GTR+Gamma adaptive-box evaluations for the v1-path R2
    enclosure (label by measurement).  Loads the pinned enclosure module in this
    worker (sha-verified through the pin layer), (re)builds its
    per-process GTR arb tables via ``_g_init`` when the config key
    differs from the tables this worker holds, then evaluates each box
    task with ``_g_box``.  Returns the rows in task order."""
    pin_root, cfg_key, cfg, tasks = task
    _install_pin_root(pin_root)
    from ._pins import load_pinned
    from flint import ctx
    enc = load_pinned("r2_enclosure")
    # the rate-category count travels in cfg (rk_pairs); the pinned
    # module's NCAT is a module constant read by _site_values/_g_box, so
    # it is set in THIS worker from THIS task's cfg on EVERY task (the zoo
    # pinned-point lane runs HKY85 at NCAT = 1) -- correct under fork and
    # spawn alike, and never the value an earlier task left behind
    enc.NCAT = len(cfg[4])
    if _WSTATE.get("r2gtr") != cfg_key:
        enc._g_init(*cfg)
        _WSTATE["r2gtr"] = cfg_key
    # the working precision is THIS task's (cfg's last entry, the prec the
    # tables were built at), set on every task: a stage-1 or JC+R task at
    # another precision in the same worker rewrote ctx.prec under a cached
    # configuration, and the box values then followed the pool's history
    ctx.prec = int(cfg[5])
    return [enc._g_box(t) for t in tasks]


def r2_gtr_map(cfg, tasks, procs):
    """Evaluate GTR box tasks on the shared pool; returns the ``_g_box``
    rows in task order.  ``cfg`` is the pinned enclosure module's
    ``_g_init`` argument tuple (plain ints/tuples/lists -- picklable);
    matches the ``pool_map`` contract of ``enclosure.gtr_rigorous``, so
    the GTR lane runs one code path correct under both fork and spawn."""
    from ._pins import _pin_root, pin_sha256
    pool = shared_pool(procs)
    cfg_key = (pin_sha256("r2_enclosure"), repr(cfg))
    pr = _pin_root()
    payloads = [(pr, cfg_key, cfg, ch)
                for ch in _chunked(list(tasks), procs)]
    return [row for out in pool.map(_r2_gtr_chunk, payloads)
            for row in out]


# ---------------- R3: regression-gate cells -----------------------------

def _r3_chunk(task):
    """A chunk of (case, budget, seed, mode, calibration) cells through
    the R3 package's own gate worker, the package imported inside the
    worker THROUGH the pin layer (lanes._pins.import_pinned on the pinned
    directory key, the caller's pin root installed first): the bytecode
    law, never a raw sys.path import."""
    pin_root, dir_key, jobs = task
    _install_pin_root(pin_root)
    # the package's HELD worker (lanes.r3._run_one_held): the calibration
    # table through the pin layer, the case files through the table's
    # recorded shas, the estimator through the pin layer -- never the
    # vendored gate's raw opens of the table and the case files
    from ._pins import import_pinned
    import_pinned("certified_evidence", dir_key)          # the package held to the bytecode law in this worker first
    from .r3 import _run_one_held
    return [_run_one_held(j) for j in jobs]


def r3_cells(dir_key, jobs, workers):
    """Run R3 regression cells on the shared pool; returns rows in job
    order.  ``dir_key`` is the pin key of the certified_evidence package
    directory (the worker resolves it under the caller's pin root)."""
    from ._pins import _pin_root
    pool = shared_pool(workers)
    tasks = [(_pin_root(), dir_key, ch) for ch in _chunked(list(jobs), workers)]
    return [row for out in pool.map(_r3_chunk, tasks) for row in out]


# ---------------- adequacy: evidence evaluations ------------------------

def _adequacy_chunk(tasks):
    """A chunk of adequacy evidence evaluations (the lane's task tuples
    are self-contained and picklable; results are exact num/den strings,
    identical to the serial run)."""
    from .adequacy import _eval_counts_task
    return [_eval_counts_task(t) for t in tasks]


def adequacy_results(tasks, workers):
    """Run adequacy evidence tasks on the shared pool, yielding each
    (key, num, den, digest) as its chunk completes (unordered across
    chunks)."""
    pool = shared_pool(workers)
    chunks = _chunked(list(tasks), workers)
    for out in pool.imap_unordered(_adequacy_chunk, chunks):
        for item in out:
            yield item
