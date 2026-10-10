"""Stage-2 R2 enclosures with the v3 box path: the banked
enclosure_v3.py (second-order centered forms integrated exactly per axis,
log-u charts on deep columns, corner-monotone positivity, crash-safe
partition logging with the exact-Fraction partition identity at assembly;
RIGOR_V3.md) is now shipped and sha-pinned beside enclosure.py /
enclosure_v2.py.  This wrapper runs it at an arbitrary rational pinned
point (the engine's own GTR+Gamma4 point, or the zoo's rationalized ML
points) on a one-off materialized case, with every by-product under the
package scratch dir.  The vendored bytes are never modified: the pinned
point, the case bank, the model-selection hook and the output dirs are
runtime overrides on the loaded module graph (v3 -> v2 -> v1), exactly as
lanes.r2 already does for CASES/HERE.

Measured on the tRNA-Gln 12|34 quartet by the pinned engine's own record
(pins/phylo_r2_enclosure/RIGOR_V3.md §4, machine record
GATE_RESULTS_V3.json beside it): the JC point two-sided at 0.0467 nats
(containment of the exact rational TRUE) after a 15-minute pilot plus a
45-minute capped resume on 48 cores; the GTR+Gamma4 pinned point still
one-sided (upper bound -252.105) after a 15-minute pilot plus about 60
minutes on 64 cores.  The label of every delivered enclosure follows the
measured lower endpoint (SPEC rule 3).

Start method: the v3 engine drives its own multiprocessing.Pool with a
fork-inherited worker state; under any other start method (spawn,
forkserver -- including an interpreter whose unresolved default is not
fork) the lane refuses by name (unlock: the fork start method, or the v1
box path -- box_path='v1' through px.evidence -- which is start-method
neutral).

Every pinned file the run depends on (enclosure_v3.py, the enclosure_v2.py
and enclosure.py it imports, RIGOR_V3.md) is sha-verified through the pin
layer BEFORE any compute; a tampered byte refuses the run up front.  Both
guards live in ``preflight_v3`` and run before any fit or compute (the zoo
lane calls it ahead of its scipy ML fit).

Stdout: the pinned engine prints progress chatter ([warm] / [init] /
[gate] / [round]); ``stage2_v3`` captures the parent-process stdout of the
engine call into ``v3_stdout_<tag>.log`` beside the cell log under the
package scratch dir (kept with PHYLOEXACT_KEEP_R2_LOGS=1, else removed
after assembly); ``verbose=True`` leaves stdout alone.
"""
import hashlib
import multiprocessing
import os
import time

from ._pins import load_pinned, engine_id, pin_path, pin_sha256, scratch_dir
from ._pool import bounded_width as _bounded_width
from .r2 import _materialize_case, _REQUIRES, engine_stdout, keep_r2_logs


def _v3():
    """The v3 module (loads v2 and v1 from the pinned directory), with its
    log/result directory repointed to scratch."""
    mod = load_pinned("r2_enclosure_v3")
    work = os.path.join(scratch_dir(), "r2v3")
    os.makedirs(work, exist_ok=True)
    if mod.HERE != work:
        mod.HERE = work
    return mod


def lane_id(stage):
    return dict(engine_id("r2_enclosure_v3"),
                lane="phylo_r2_enclosure/enclosure_v3.py", stage=stage,
                v2_sha256=pin_sha256("r2_enclosure_v2"),
                v1_sha256=pin_sha256("r2_enclosure"))


def rigor_doc():
    return {"path": pin_path("r2_rigor_v3"), "sha256": pin_sha256("r2_rigor_v3")}


V3_PINS = ("r2_enclosure_v3", "r2_enclosure_v2", "r2_enclosure", "r2_rigor_v3")


def preflight_v3():
    """The v3 box path's admission guards, run BEFORE any fit or compute:
    python-flint present (refusal by name otherwise); the multiprocessing
    start method is 'fork' (the engine's worker pool inherits its state by
    fork; under 'spawn' / 'forkserver' the refusal names the start method
    and the unlock -- box_path='v1' through px.evidence -- before a second
    of compute is spent); every pinned file the run depends on
    (enclosure_v3.py, enclosure_v2.py, enclosure.py, RIGOR_V3.md)
    sha-verified through the pin layer (a tampered byte refuses up front).
    Called first by ``stage2_v3``, by ``lanes.zoo_r2.zoo_enclosure`` ahead
    of its scipy ML fit, and by the evidence front door's zoo R2 branch.
    Each refusal carries its capability CLASS ('flint' / 'fork':
    RegisterUnavailable.capability) so a battery leg or a fixture can name
    the class it lacks without reading the text."""
    from ..registers import RegisterUnavailable
    try:
        import flint  # noqa: F401
    except ImportError:
        raise RegisterUnavailable(*_REQUIRES)
    from ..capability import start_method, unlock
    start = start_method()          # the fixed method, else the platform default -- read WITHOUT fixing it
    if start != "fork":
        raise RegisterUnavailable(
            "the v3 stage-2 engine drives a fork-inherited worker pool; the "
            f"start method here is {start!r}",
            f"{unlock('fork')}, or use the v1 box path "
            "(box_path='v1' through px.evidence; lanes.r2.gtr_enclosure / "
            "lanes.zoo_r2.zoo_enclosure(box_path='v1')), which is "
            "start-method neutral", capability="fork")
    for key in V3_PINS:
        pin_path(key)


# the ONE text of the v3 box path's refusal by name at a pinned point whose
# spectrum is not certified simple (the v1 engine runs instead): the
# certificate's notes carry it; format 0.2.0 wrote it inside the
# displayed method / engine.stage, and the verifier rebuilds that spelling
# from this constant (evidence.r2_stage2_texts_v1_fallback_0_2_0)
V3_REFUSED_NOTE = ("v3 refused: the pinned point's spectrum is not certified simple; "
                   "the v1 matrix-exponential box path (enclosure.py) ran instead "
                   "(one-sided in practice)")


def stage2_v3(ds, topology, pi_pairs, s_pairs, alpha_pair, ncat,
              minutes=5.0, target_nats=0.05, procs=None, prec=128, tag=None,
              verbose=False):
    """Certified enclosure of Z over the five branch lengths at the exact
    rational point (pi_pairs, s_pairs; ncat rate categories with certified
    Yang bins at alpha_pair when ncat > 1, unit rate when ncat == 1) by the
    v3 box path.  Returns the engine's result dict (mid, rad as fmpq,
    leaves, wall_s, partition_gate, ...).  ``verbose=False`` captures the
    engine's stdout chatter into a log beside the cell log (see the module
    docstring); ``verbose=True`` leaves stdout alone."""
    preflight_v3()          # flint, start method, pin shas -- before any compute
    v3 = _v3(); v2 = v3.v2; v1 = v3.v1
    # the case name keys the engine's placement files by dataset, pinned
    # point and process, so runs never share or delete each other's files
    point_key = hashlib.sha256(repr((list(map(tuple, pi_pairs)), list(map(tuple, s_pairs)),
                                     tuple(alpha_pair) if alpha_pair else None, ncat)).encode()).hexdigest()[:8]
    case_name = f"px_{ds.sha256[:12]}_{point_key}_{os.getpid()}"
    work, case = _materialize_case(ds, topology, case=case_name)
    tag = tag or f"px_{os.getpid()}_{int(time.time())}"
    keep_logs = keep_r2_logs()
    stdout_log = os.path.join(v3.HERE, f"v3_stdout_{tag}.log")   # beside the cell log
    byproducts = [os.path.join(v3.HERE, f"v3_cells_{tag}.jsonl"),
                  os.path.join(v3.HERE, f"v2_float_gtr_{case}.json"),
                  os.path.join(v3.HERE, f"v2_float_jc_{case}.json"),
                  stdout_log]
    # remove any stale log for this tag (a fresh run; resume is by tag)
    for f in byproducts:
        if os.path.exists(f):
            os.remove(f)
    saved = (v1.CASES, v1.GTR_S, v1.GTR_PI, v1.ALPHA, v1.NCAT, v2.ORIG_GTR,
             v2.set_model)

    def set_model_pinned(model):
        # the runtime model hook: the engine's 'gtr' path at OUR point
        assert model == "gtr", model
        v1.GTR_S, v1.GTR_PI = list(s_pairs), list(pi_pairs)
        v1.NCAT = ncat
        if ncat == 1:
            rk_pairs = [(1, 1, 1, 1)]
        else:
            v1.ALPHA = tuple(alpha_pair)
            rk_pairs = v1.gamma_rates_certified()
        pi, Q, CQ = v1.gtr_Q()
        return (ncat, [(int(p.p), int(p.q)) for p in pi],
                [[(int(x.p), int(x.q)) for x in row] for row in Q],
                (int(CQ.p), int(CQ.q)), rk_pairs)
    is_jc = (ncat == 1 and all(tuple(x) == (1, 1) for x in s_pairs)
             and all(tuple(p) == (1, 4) for p in pi_pairs))
    try:
        v1.CASES = work
        v1.GTR_S, v1.GTR_PI = list(s_pairs), list(pi_pairs)
        v1.NCAT = ncat
        v1.ALPHA = tuple(alpha_pair) if alpha_pair else (10 ** 6, 1)   # placement register only at ncat == 1
        v2.ORIG_GTR = (list(s_pairs), list(pi_pairs))
        if is_jc:
            # the JC point has a repeated spectrum: v3's exact-linear JC
            # path (P affine in u) is the right engine there
            model = "jc"
        else:
            v2.set_model = set_model_pinned
            model = "gtr"
            if v2.spectral_certified() is None:
                # a degenerate spectrum at this pinned point (e.g. equal
                # frequencies with equal exchangeabilities): the v3 GTR
                # path requires certified simple spectrum -- named
                # fallback to the v2/v1 matrix-exponential box path
                from .r2 import _enc, run_v1_engine
                from ..router import r2_v1_rounds_max
                enc = _enc()
                saved_enc = (enc.CASES, enc.GTR_S, enc.GTR_PI, enc.ALPHA, enc.NCAT)
                try:
                    enc.CASES = work; enc.GTR_S = list(s_pairs); enc.GTR_PI = list(pi_pairs)
                    enc.NCAT = ncat; enc.ALPHA = tuple(alpha_pair) if alpha_pair else (1, 1)
                    with engine_stdout(stdout_log, verbose):
                        # the same round-capped driver as the v1 lane (the ONE
                        # leaf ceiling the verifier reproduces up to)
                        res = run_v1_engine(enc, case, minutes, procs, prec, rounds_max=r2_v1_rounds_max())
                finally:
                    enc.CASES, enc.GTR_S, enc.GTR_PI, enc.ALPHA, enc.NCAT = saved_enc
                res["tag"] = tag; res["v3"] = False; res["box_path"] = "v1"
                res["note"] = V3_REFUSED_NOTE
                res["partition_gate"] = {"passed": None, "note": "v1 box path: partition identity not gated"}
                return res
        with engine_stdout(stdout_log, verbose):
            res = v3.adaptive_run3(case, model, minutes, target_nats,
                                   _bounded_width(procs), prec, tag)
    finally:
        (v1.CASES, v1.GTR_S, v1.GTR_PI, v1.ALPHA, v1.NCAT, v2.ORIG_GTR,
         v2.set_model) = saved
        if not keep_logs:
            # the crash-safe cell log and the placement files served their
            # purpose at assembly; PHYLOEXACT_KEEP_R2_LOGS=1 keeps them
            for f in byproducts:
                try:
                    os.remove(f)
                except OSError:
                    pass
    res["tag"] = tag
    res["v3"] = True
    res["box_path"] = "v3"
    res["engine_model_path"] = model
    return res
