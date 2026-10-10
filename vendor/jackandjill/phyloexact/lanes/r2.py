"""R2 lane: rigorous enclosures via pins/phylo_r2_enclosure/enclosure.py.

Wraps (READ-ONLY, path-pinned):
  * stage-1 JC quartet: tensor Gauss-Legendre, exact quadrature identity for
    the polynomial integrand, every operation an arb ball, interval assembly
    and containment tests in exact fmpq.  TWO-SIDED.
  * stage-2 GTR+Gamma4: adaptive certified box subdivision at the engine's
    pinned point; the label follows the measured lower endpoint (SPEC rule
    3).  The same engine serves the zoo's pinned-point
    enclosures (lanes.zoo_r2).

Runtime configuration (no source modification):
  * enclosure.HERE is repointed to a phyloexact scratch dir so its worker
    checkpoint files never land in the read-only lane.
  * for arbitrary datasets we materialize a one-off case (nexus + newick) in
    a temp dir and repoint enclosure.CASES at it for the call.

Precision/node knobs: ``jc_gate_trnaq(prec=64)`` runs the origin-tree trnaq
12|34 containment gate at reduced arb precision -- the GL node count
n = ceil((N+1)/2) is NEVER reduced (it is what makes the quadrature an
identity; reducing precision only widens the certified interval).
NOTE: the shipped V4 gate (validate.v4_r2_containment) does NOT call
jc_gate_trnaq -- V4 goes through px.evidence(register='R2') on the trnaq
prefix dataset.  jc_gate_trnaq needs the RevBayes case bank and the exact
control JSON, neither of which ships; point PHYLOEXACT_REVBAYES_CASES and
PHYLOEXACT_EXACT_CONTROL at them, otherwise it raises FileNotFoundError by
name.
"""
import contextlib
import os
import time

from . import _pool
from ._pins import load_pinned, engine_id, pin_path, pin_sha256, \
    scratch_dir
from ..dataset import TOPO_PERM

_REQUIRES = ("python-flint is required for R2 (arb ball arithmetic)",
             "pip install python-flint", "flint")     # (reason, unlock, the capability class)


def _enc():
    mod = load_pinned("r2_enclosure")
    work = os.path.join(scratch_dir(), "r2")
    os.makedirs(work, exist_ok=True)
    if mod.HERE != work:
        mod.HERE = work          # checkpoints out of the read-only lane
    return mod


def lane_id(stage):
    return dict(engine_id("r2_enclosure"),
                lane="phylo_r2_enclosure/enclosure.py", stage=stage)


def rigor_doc():
    return {"path": pin_path("r2_rigor"), "sha256": pin_sha256("r2_rigor")}


def keep_r2_logs():
    """PHYLOEXACT_KEEP_R2_LOGS=1 keeps the stage-2 by-products (cell logs,
    placement files, the captured engine stdout) after assembly."""
    return bool(os.environ.get("PHYLOEXACT_KEEP_R2_LOGS"))


@contextlib.contextmanager
def engine_stdout(log_path, verbose=False):
    """Parent-process stdout of a pinned stage-2 engine call: the engine
    prints its progress chatter ([warm] / [init] / [gate] / [round] lines)
    to stdout; inside px.evidence that chatter is captured into
    ``log_path`` (beside the engine's own cell log under the package
    scratch dir) so a library call prints nothing.  ``verbose=True`` leaves
    stdout alone.  The log is removed after assembly unless
    PHYLOEXACT_KEEP_R2_LOGS=1 (the caller removes it with the other
    by-products; this manager only writes it).  Only the parent's
    ``sys.stdout`` is swapped: the fork-inherited worker pools of the
    engines are created inside the block, so their prints land in the same
    file."""
    if verbose:
        yield None
        return
    os.makedirs(os.path.dirname(log_path), exist_ok=True)
    with open(log_path, "a") as fh, contextlib.redirect_stdout(fh):
        yield log_path


# ---------------- stage 1: JC quartet, arbitrary dataset ----------------

def classes_from_dataset(ds, topology="12|34"):
    """JC fold classes [(int-tuple pattern, weight)] in the enclosure lane's
    convention (first-occurrence integer folding of the leaf-permuted col)."""
    perm = TOPO_PERM[topology]
    fc = ds.fold_counts(perm)
    lab2int = {"x": 0, "y": 1, "z": 2, "w": 3}
    return sorted((tuple(lab2int[c] for c in lab), n) for lab, n in fc.items())


def jc_enclosure(classes, prec=128, nodes=None, procs=None):
    """Certified two-sided enclosure of Z for JC fold classes.

    Orchestrates the lane's own certified workers (enclosure._w_init /
    enclosure._w_pair) exactly as enclosure.jc_rigorous does, but takes the
    fold classes directly instead of a case file, and runs the node pairs
    on the lanes' shared persistent pool (lanes._pool) — start-method
    neutral, workers booted once per session.  Returns dict with exact
    fmpq mid/rad.
    """
    _enc()                     # parent-side pin sha verification up front
    from flint import fmpq
    N = sum(w for _, w in classes)
    n = nodes or (N + 2) // 2
    assert 2 * n - 1 >= N, "GL node count must keep the quadrature exact"
    procs = _pool.bounded_width(procs)
    t0 = time.time()
    parts = _pool.r2_pairs(tuple(classes), n, prec, procs)
    two = fmpq(2)
    mid = fmpq(0)
    rad = fmpq(0)
    for (mm, me, rm, re) in parts:
        mid += fmpq(mm) * two ** me
        rad += fmpq(rm) * two ** re
    return dict(n_sites=N, gl_nodes=n, prec_bits=prec, procs=procs,
                classes=len(classes), wall_s=time.time() - t0,
                mid=mid, rad=rad)


def enclosure_views(mid, rad):
    """JSON-able exact endpoints + certified log string for the certificate."""
    enc = _enc()
    lo, hi = mid - rad, mid + rad
    out = {
        "Z_lo": f"{lo.p}/{lo.q}", "Z_hi": f"{hi.p}/{hi.q}",
        "Z_mid": f"{mid.p}/{mid.q}", "Z_rad": f"{rad.p}/{rad.q}",
        "endpoint_encoding": "exact rationals num/den (dyadic-assembled)",
    }
    # the float views are DIRECTED (phyloexact.logview: decimal logarithms,
    # the double moved outward): logZ_lo_float <= ln Z_lo and ln Z_hi <=
    # logZ_hi_float ALWAYS, so the float pair encloses what the exact pair
    # encloses -- a libm ln p - ln q of two large integers lands ulps off on
    # either side and did not
    from ..logview import ln_down, ln_up
    if lo > 0:
        logs, _ = enc.fmpq_interval_log_str(mid, rad)
        out["logZ_enclosure"] = logs
        out["logZ_lo_float"] = ln_down(int(lo.p), int(lo.q))
        out["logZ_hi_float"] = ln_up(int(hi.p), int(hi.q))
    else:
        out["logZ_enclosure"] = ("lower endpoint <= 0: only a certified "
                                 "upper bound is available")
        from ..certs import INF_NEG
        # the ONE certificate spelling of an infinite view (certs.INF_NEG:
        # the JSON string '-inf'; RFC 8259 has no infinity literal)
        out["logZ_lo_float"] = INF_NEG
        out["logZ_hi_float"] = (ln_up(int(hi.p), int(hi.q)) if hi > 0 else INF_NEG)
    return out


def jc_gate_trnaq(prec=64, nodes=None, procs=None, case="trnaq_12-34",
                  topo="12|34"):
    """The origin-tree stage-1 containment gate (NOT the shipped V4, which
    uses px.evidence(register='R2') instead): certified enclosure of the
    trnaq 12|34 evidence MUST contain the banked exact rational (exact fmpq
    test).  Reduced precision only widens the interval -- containment is
    containment.  Requires PHYLOEXACT_REVBAYES_CASES and
    PHYLOEXACT_EXACT_CONTROL (the case bank and exact control do not ship);
    without them the pinned enclosure raises FileNotFoundError by name."""
    enc = _enc()
    return enc.jc_gate(case, topo, n=nodes, prec=prec,
                       procs=_pool.bounded_width(procs))


# ---------------- stage 2: GTR+Gamma (label by measurement) -------------

_CASE_DIRS_SWEPT = set()


def _register_case_cleanup(work):
    """The staged case files of THIS process (r2cases/<pid>/ under the
    package's scratch directory) are removed when the process exits: the
    pair is an input hand-off to the pinned engines' file-based entry
    points, not an artifact (the certificate carries the dataset sha and
    the rows).  Registered once per directory."""
    if work in _CASE_DIRS_SWEPT:
        return
    _CASE_DIRS_SWEPT.add(work)
    import atexit, shutil
    atexit.register(shutil.rmtree, work, True)


def _materialize_case(ds, topology, case=None):
    """Write a one-off (data.nex, tre) case pair for the lane's file-based
    GTR entry points.  Returns (tmpdir, case_name); ``case`` names the
    pair (default 'px_case'; lanes.r2v3 keys it by dataset and point)."""
    work = os.path.join(scratch_dir(), "r2cases", str(os.getpid()))
    os.makedirs(work, exist_ok=True)
    _register_case_cleanup(work)
    case = case or "px_case"
    # the USABLE columns only, by the package's ONE missing-data convention
    # (the predicate of Dataset.raw_pattern_counts, dataset._ACGT: a column
    # with a gap or an ambiguity code in any of the four rows is dropped, and
    # the certificate's N_used states the count) -- the pinned engines'
    # pattern tables key on A/C/G/T and raise on anything else.  A sequences
    # dataset keeps its usable columns IN THEIR ORDER (an alignment without a
    # dropped column is staged byte for byte as before, so an earlier
    # certificate's reproduction is unchanged); a raw-count quartet is
    # materialized by expanding the pattern counts (the site order is
    # irrelevant to the likelihood)
    from ..dataset import _ACGT
    if ds.rows is None:
        if ds.kind != "counts_raw":
            raise ValueError("the stage-2 enclosure needs raw ACGT columns "
                             "(sequences or raw pattern counts); folded "
                             "15-class counts are not a sufficient statistic")
        cols = []
        for pat, n in sorted(ds.raw_pattern_counts((0, 1, 2, 3)).items()):
            cols.extend([pat] * int(n))
        rows = {ds.taxa[i]: "".join(c[i] for c in cols) for i in range(4)}
    else:
        ds.raw_pattern_counts((0, 1, 2, 3))          # the alphabet law's backstop (a protein dataset refused by name) and the quartet check
        seqs = list(ds.rows.items())
        keep = [j for j, col in enumerate(zip(*(sq for _, sq in seqs))) if set(col) <= _ACGT]
        rows = {name: "".join(sq[j] for j in keep) for name, sq in seqs}
    if not rows or not len(next(iter(rows.values()))):
        raise ValueError("the stage-2 enclosure: no usable column (every column carries a gap or an ambiguity code in "
                         "some row, or the alignment is empty) -- nothing to integrate")
    with open(os.path.join(work, f"{case}.data.nex"), "w") as f:
        f.write("#NEXUS\nbegin data;\nmatrix\n")
        for name, seq in rows.items():
            f.write(f"{name.replace(' ', '_')} {seq}\n")
        f.write(";\nend;\n")
    perm = TOPO_PERM[topology]
    taxa = [ds.taxa[i] for i in perm]
    with open(os.path.join(work, f"{case}.tre"), "w") as f:
        f.write(f"(({taxa[0]},{taxa[1]}),{taxa[2]},{taxa[3]});\n")
    return work, case


def v1_round_witness(enc=None):
    """(init_leaves, batch): the pinned v1 box engine's OWN round structure,
    READ from its entry point's signature (gtr_rigorous(init_cells,
    batch): the initial partition is init_cells**5 boxes and every round
    splits `batch` boxes, one leaf each, so the leaf count after k rounds
    is init_cells**5 + k * batch).  A structural witness the verifier
    recomputes from the certificate's node_count.leaves -- never typed."""
    import inspect
    enc = enc or _enc()
    params = inspect.signature(enc.gtr_rigorous).parameters
    return int(params["init_cells"].default) ** 5, int(params["batch"].default)


def v1_rounds_of(leaves, enc=None):
    """The round count the pinned v1 engine ran for a leaf count, or None
    when no run of the engine produces that count (below the initial
    partition, or not on the engine's round lattice)."""
    init_leaves, batch = v1_round_witness(enc)
    try:
        leaves = int(leaves)
    except (TypeError, ValueError):
        return None
    if isinstance(leaves, bool) or leaves < init_leaves or (leaves - init_leaves) % batch:
        return None
    return (leaves - init_leaves) // batch


class _RoundClock:
    """The clock the pinned v1 engine's round loop reads (enclosure.time),
    swapped in for one call: real time until the requested number of
    rounds has been evaluated, then a time past every deadline, so the
    loop -- whose only exits are the deadline and an empty heap -- stops
    exactly there and the engine assembles the state after that round.
    The engine's own values are untouched: the round sequence is
    deterministic (a heap keyed on the box radii and ids, batches split
    in key order), only its stopping point is driven."""
    _PAST = 1e15

    def __init__(self, real):
        self._real = real
        self.done = False

    def time(self):
        t = self._real.time()
        return t + self._PAST if self.done else t


def _round_driven_map(rounds_stop, clock):
    """The engine's pool_map with a round counter: the first call evaluates
    the initial partition, every later call one round; once
    ``rounds_stop`` rounds have been evaluated the clock is moved past the
    deadline (the engine reads it before each round)."""
    calls = {"n": 0}

    def pool_map(cfg, tasks, procs):
        out = _pool.r2_gtr_map(cfg, tasks, procs)
        calls["n"] += 1
        if calls["n"] >= rounds_stop + 1:
            clock.done = True
        return out
    return pool_map


def run_v1_engine(enc, case, minutes, procs, prec, rounds=None, rounds_max=None):
    """One call of the pinned v1 box engine (enclosure.gtr_rigorous) on
    the lanes' shared start-method-neutral pool, with its stopping point
    driven by rounds where asked:
      * rounds=k (the verifier's reproduction): the engine runs EXACTLY k
        rounds after the initial partition whatever the clock says -- the
        deterministic state the certificate's leaf witness names -- and
        `minutes` is not read;
      * rounds_max=m (the front door): the clock budget applies, and the
        engine stops after at most m rounds (the ONE leaf ceiling the
        verifier reproduces up to, router.R2_V1_LEAVES_MAX);
      * neither: the clock alone (the pinned engine's own rule).
    Returns the engine's result dict with wall_s the real wall of the call
    and rounds the count run."""
    real_time = enc.time
    if rounds is not None:
        clock = _RoundClock(real_time)
        pool_map = _round_driven_map(int(rounds), clock)
        minutes = 1e9          # never the stop: the round counter is
    elif rounds_max is not None:
        clock = _RoundClock(real_time)
        pool_map = _round_driven_map(int(rounds_max), clock)
    else:
        clock, pool_map = None, _pool.r2_gtr_map
    t0 = real_time.time()
    try:
        if clock is not None:
            enc.time = clock
        res = enc.gtr_rigorous(case, minutes=minutes,
                               procs=_pool.bounded_width(procs),
                               prec=prec, pool_map=pool_map)
    finally:
        enc.time = real_time
    res["wall_s"] = real_time.time() - t0
    res["rounds"] = v1_rounds_of(res["leaves"], enc)
    return res


def gtr_enclosure(ds, topology="12|34", minutes=5.0, procs=None, prec=128,
                  verbose=False, rounds=None, rounds_max=None):
    """Certified GTR+Gamma4 enclosure (adaptive subdivision, the v1 box
    path) at the engine's pinned point.  The caller labels the result by
    the measured lower endpoint ('R2' if certified positive within budget,
    else 'R2-one-sided').  The engine's stdout chatter is captured into a
    log under the package scratch dir (removed after assembly unless
    PHYLOEXACT_KEEP_R2_LOGS=1); ``verbose=True`` leaves stdout alone.
    ``rounds`` / ``rounds_max``: the round-driven stopping rule of
    run_v1_engine (the verifier's exact reproduction / the front door's
    leaf ceiling)."""
    enc = _enc()
    work, case = _materialize_case(ds, topology)
    log = os.path.join(enc.HERE, f"v1_stdout_{case}_{os.getpid()}_{int(time.time())}.log")
    old_cases = enc.CASES
    try:
        enc.CASES = work
        # box evaluations run on the lanes' shared persistent pool
        # (start-method neutral: correct under fork AND spawn); the
        # pinned module's own process-local pool is only fork-safe
        with engine_stdout(log, verbose):
            res = run_v1_engine(enc, case, minutes, procs, prec, rounds=rounds, rounds_max=rounds_max)
    finally:
        enc.CASES = old_cases
        if not keep_r2_logs():
            try:
                os.remove(log)
            except OSError:
                pass
    res["box_path"] = "v1"
    res["v3"] = False
    return res


def engine_pinned_point():
    """The engine's own pinned GTR+Gamma point as a certificate records it
    (exact 'num/den' strings from the pinned module's constants GTR_PI /
    GTR_S / ALPHA / NCAT; pinned_by 'engine'): the witness the verifier
    binds back to the same constants."""
    from fractions import Fraction
    enc = _enc()
    return {"pi": [str(Fraction(int(p), int(q))) for p, q in enc.GTR_PI],
            "s": [str(Fraction(int(p), int(q))) for p, q in enc.GTR_S],
            "kappa": None,
            "alpha": str(Fraction(int(enc.ALPHA[0]), int(enc.ALPHA[1]))),
            "ncat": int(enc.NCAT), "pinned_by": "engine"}


def gtr_model_desc():
    enc = _enc()
    return (f"GTR+Gamma{enc.NCAT} (alpha={enc.ALPHA[0]}/{enc.ALPHA[1]}, "
            f"Yang-1994 certified mean-category rates), pinned rational "
            f"GTR point pi={enc.GTR_PI}, s={enc.GTR_S}; branch prior "
            f"Exponential(4/3) via u=exp(-4t/3)")
