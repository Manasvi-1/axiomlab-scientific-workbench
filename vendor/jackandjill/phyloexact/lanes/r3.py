"""R3 lane: the evidence ESTIMATORS (float Monte Carlo with measured
calibration and a replicate spread on every result) of the certified_evidence
package (pins/phylo_r3_package, READ-ONLY, imported THROUGH THE PIN LAYER:
lanes._pins.import_pinned puts the pinned directory on sys.path and imports
under the pin layer's finder, so every module of the package executes from
its source bytes with no bytecode cache read or written, each pinned module
held to its sha authority as it is imported, and the imported modules are
held to that law by object -- never a raw sys.path import).

Every estimate carries the shipped calibration file reference (version id,
path, content hash, anchor grading summary) in its certificate, per SPEC.
"""
import os

from . import _pool
from ._pins import pin_path
from ..dataset import file_sha256, newick_for_topology


def _ce():
    """The certified_evidence package, imported through the pin layer
    (lanes._pins.import_pinned: the bytecode law, every module of the
    package held to it by object on every call)."""
    from ._pins import import_pinned
    return import_pinned("certified_evidence", "r3_pkg")


# the estimator's unit-cube dimension per lane (JC: one x_e per edge; K2P
# mech cube: (ux, uy) per edge): a BetaPrior is broadcast to it
CUBE_DIM = {"jc": 5, "k2p": 10}


def beta_prior_desc(base, prior, d):
    """The prior string an R3 certificate declares when the caller passes
    ``prior=`` (a certified_evidence BetaPrior) on a lane whose unit cube
    has ``d`` coordinates: the exact per-coordinate parameters (the prior
    broadcast to d, exactly as the estimator integrates it), so the
    verifier rebuilds the SAME prior for the reproduction run.  Returns
    (description, parameters) -- parameters None for the banked uniform
    prior, in which case the lane's own prior string stands."""
    if prior is None or bool(getattr(prior, "is_uniform", False)):
        return base, None
    bp = prior.broadcast(int(d))
    alpha = [float(x) for x in bp.alpha]
    beta = [float(x) for x in bp.beta]
    params = {"family": "Beta", "alpha": alpha, "beta": beta,
              "coordinates": "the estimator's unit-cube coordinates, in order"}
    desc = (f"per-coordinate Beta(alpha_e, beta_e) prior on the estimator's unit cube, "
            f"alpha={alpha!r}, beta={beta!r} (replaces the banked prior: {base})")
    return desc, params


def prior_from_parameters(params):
    """The BetaPrior a certificate's prior_parameters block names (None for
    the banked uniform prior)."""
    if not params:
        return None
    ce = _ce()
    return ce.BetaPrior(list(params["alpha"]), list(params["beta"]))


# the shipped calibration TABLES by version key, as pins (lanes._pins): a
# table is opened ONLY through the pin layer, so the bytes an estimate cites
# are the pin table's (sha-verified) and a table edited on disk refuses BY
# NAME (PinIntegrityError) at production -- never a raw-path read of the
# estimator package's data directory
CALIBRATION_PINS = {"v2": "r3_calibration_table_v2",
                    "k2p-v2": "r3_calibration_table_k2p_v2",
                    # the previous estimator's tables (its record; an accepted
                    # prior identity a re-issued certificate never cites)
                    "v1": "r3_calibration_table",
                    "k2p-v1": "r3_calibration_table_k2p",
                    "k2p-v1.1": "r3_calibration_table_k2p_v1_1"}


def calibration_pin(key=None):
    """The pin key of the shipped table a version key names (``key=None``
    = the package's default version, the JC table)."""
    ce = _ce()
    key = ce.calibration.DEFAULT_VERSION if key is None else key
    if key not in CALIBRATION_PINS:
        raise KeyError(f"no shipped calibration table is pinned for version "
                       f"key {key!r}; pinned: {sorted(CALIBRATION_PINS)}")
    return CALIBRATION_PINS[key]


def _table_for_pin(pin):
    """(CalibrationTable, sha256) of a shipped table opened through the pin
    layer: the bytes are read ONCE, hashed and held to the pin table's
    authority (lanes._pins.read_pin_bytes) BEFORE anything parses them,
    and the parsed record is then held to those same bytes (the table the
    package builds from the path must equal the JSON of the verified
    bytes) -- so the content check is applied to the very bytes served on
    THIS read, never to a per-process memory of an earlier read: a table
    edited in place after an earlier verification refuses here by name
    (PinIntegrityError propagates, never a fallthrough to another copy)."""
    import hashlib
    from ._pins import read_pin_bytes
    path, data = read_pin_bytes(pin)
    return _table_from_bytes(path, data), hashlib.sha256(data).hexdigest()


def _table_from_bytes(path, data):
    """A CalibrationTable built from BYTES the pin layer held to its
    authority -- the object parsed is the object hashed (ONE read): the
    vendored class is instantiated WITHOUT its own path-opening __init__
    and given exactly the fields that __init__ derives from the record
    (path, raw, version, tolerances, cases, runs, the banked index, the
    directory), so nothing re-opens the table's path after the hash."""
    import json
    import os as _os
    ce = _ce()
    cal = ce.CalibrationTable.__new__(ce.CalibrationTable)
    cal.path = _os.path.abspath(path)
    cal.raw = json.loads(data.decode("utf-8"))
    cal.version = cal.raw["calibration_version"]
    cal.tolerances = cal.raw["tolerances"]
    cal.cases = {c["case"]: c for c in cal.raw["cases"]}
    cal.runs = cal.raw["runs"]
    cal._banked = {(r["case"], r["budget"], r["seed"]): r for r in cal.runs}
    cal._dir = _os.path.dirname(cal.path)
    return cal


def calibration_case_held(cal, case):
    """(Dataset, newick, exact logZ) of a banked case of a pin-held table,
    the case INPUT FILES held to the sha256 the table records for them
    (cases[i].sha256_data / sha256_tree; the table itself held to the pin
    table's authority) and parsed from those very bytes -- never the
    vendored loader's raw open of the case files.  A case file whose bytes
    are not the recorded ones refuses BY NAME (PinIntegrityError)."""
    import hashlib
    import os as _os
    from ._pins import PinIntegrityError
    ce = _ce()
    c = cal.cases[case]
    out = []
    for field, rel in (("sha256_data", c["data"]), ("sha256_tree", c["newick"])):
        p = _os.path.join(cal._dir, rel)
        with open(p, "rb") as fh:
            b = fh.read()
        want = c.get(field)
        if not isinstance(want, str) or hashlib.sha256(b).hexdigest() != want:
            raise PinIntegrityError(f"pin integrity failure for calibration case {case!r}: {rel} does not hash to the "
                                    f"{field} the pin-held table {cal.version!r} records for it; refusing to proceed")
        out.append(b)
    return ce.Dataset.from_nexus(out[0].decode("utf-8")), out[1].decode("utf-8").strip(), cal.exact(case)


def _run_one_held(job):
    """The regression-gate worker for ONE (case, budget, seed, mode,
    version) cell -- the vendored gate's cell with its inputs HELD: the
    calibration table through the pin layer (calibration_table), the case
    files through the table's recorded shas (calibration_case_held), the
    estimator package imported through the pin layer (_ce)."""
    import time
    import warnings
    case, budget, seed, mode, cal_version = job
    warnings.filterwarnings("ignore")          # Sobol power-of-2 notice
    ce = _ce()
    cal = calibration_table(cal_version)
    ds, tree, exact = calibration_case_held(cal, case)
    t0 = time.time()
    res = ce.Estimator(model=ce.JC69(), mode=mode, calibration=cal).evidence(ds, tree=tree, budget=budget, seed=seed)
    return dict(case=case, budget=budget, seed=seed, logZ=res.logZ, dev=res.logZ - exact, n_evals=res.n_evals,
                wall_s=time.time() - t0)


def calibration_table(key=None):
    """The shipped CalibrationTable for a version key, opened through the
    pin layer (the bytes hashed on THIS read and held to the pin table's
    authority before they are parsed; a PinIntegrityError propagates,
    never a fallthrough to another copy)."""
    return _table_for_pin(calibration_pin(key))[0]


def calibration_info_for_pin(pin, mode=None, lane=None):
    """Calibration identity + grading for certificates, from PIN-held bytes:
    the estimator's calibration TABLE identity (id + path + sha256 + anchor
    grading summary -- the table the estimator engine carries) and the
    ``tolerances`` block DERIVED FROM THE SEED-SWEEP RECORD for the sweep
    lane and estimator mode (sweep_tolerances): the tolerance a point may
    claim is the one MEASURED there, never the table's own anchor summary.
    ``lane`` is the sweep lane ('jc' / 'k2p') or any other lane name (not
    swept: no tolerance); None derives it from the pin.  ``mode`` None is
    the lane's default estimator mode."""
    cal, sha = _table_for_pin(pin)
    ref = cal.ref()
    sl = lane if lane is not None else SWEEP_LANE_OF_PIN.get(pin)
    return {
        "calibration_id": ref.version,
        "calibration_path": ref.path,
        "calibration_sha256": sha,
        "anchor_grading_summary": ref.summary,
        "anchor_register": cal.raw.get("anchor_register"),
        "tolerances": sweep_tolerances(sl, mode),
    }


# ---- the MEASURED tolerance: ONE record, ONE reader.  An R3 point's error
# bound is the tolerance the shipped SEED-SWEEP record measured for its
# (lane, estimator mode, budget rung) -- 3 x the largest |estimate - exact|
# over every swept case and ten seeds, rounded up -- and it is claimed only
# for a request inside the swept data class (the REGIME: quartets, N and m up
# to the largest swept case, the lane's DEFAULT prior).  A rung whose measured
# tolerance exceeds the record's usefulness bar is DROPPED (ungraded, by
# name); a lane or mode the record does not sweep (the GTR / zoo / free-kappa
# / user plug-in lanes) carries NO tolerance; a caller prior is UNGRADED by
# name.  The producer writes the derived block and the verdict on the
# certificate; the verifier derives both again from the pin-held record and
# the dataset.
SEED_SWEEP_PIN = "r3_seed_sweep"
SWEEP_LANE_OF_PIN = {"r3_calibration_table_v2": "jc", "r3_calibration_table_k2p_v2": "k2p",
                     "r3_calibration_table": "jc", "r3_calibration_table_k2p": "k2p",
                     "r3_calibration_table_k2p_v1_1": "k2p"}
SWEEP_LANE_OF_ENGINE = {"r3-jc": "jc", "r3-k2p": "k2p"}       # every other R3 engine is not swept
SWEEP_DEFAULT_MODE = {"jc": "v1", "k2p": "v1"}
BETA_SHAPE_MIN = 1.0     # a product-Beta prior with a shape below 1 is endpoint-singular: the cube-coordinate
#                          importance sampler does not resolve it (5-15 nats low measured) -- refused by name at the
#                          front door.  Shapes >= 1 are SERVED but never graded: the record sweeps the default prior only
_SWEEP_CACHE = {}


def seed_sweep():
    """(record dict, sha256 hex, path) of the shipped seed-sweep record, its
    bytes read and held to the pin table's authority on THIS read
    (lanes._pins.read_pin_bytes) before they are parsed."""
    import hashlib
    import json
    from ._pins import read_pin_bytes
    path, data = read_pin_bytes(SEED_SWEEP_PIN)
    sha = hashlib.sha256(data).hexdigest()
    rec = _SWEEP_CACHE.get(sha)
    if rec is None:
        rec = json.loads(data.decode("utf-8"))
        _SWEEP_CACHE.clear()
        _SWEEP_CACHE[sha] = rec
    return rec, sha, path


def sweep_tolerances(lane, mode=None):
    """The certificate's calibration.tolerances block for (sweep lane,
    estimator mode), every number copied from the pin-held record:
    run_abs_dev {budget: tolerance} over the GRADED rungs, max_abs_dev and
    n_runs per swept rung, the swept budgets, the dropped rungs with their
    measured numbers, the record identity and the rule.  A lane / mode the
    record does not sweep gets the same block with no rung and the reason."""
    rec, sha, _path = seed_sweep()
    rule = rec.get("rule") or {}
    mode_eff = mode or SWEEP_DEFAULT_MODE.get(lane)
    base = {"record_id": rec.get("record_id"), "record_pin": SEED_SWEEP_PIN, "record_sha256": sha,
            "lane": lane, "mode": mode_eff,
            "rule": (f"tolerance = {rule.get('tolerance')}; a rung is graded iff {rule.get('graded_iff')}; a budget "
                     "carries the tolerance of the largest swept rung at or below it when that rung is graded; the "
                     "lane's DEFAULT prior only (a caller prior is ungraded); quartets inside the swept N / m only"),
            "seeds": len(rule.get("seeds") or [])}
    lane_tab = (rec.get("table") or {}).get(lane) if lane is not None else None
    rows = (((lane_tab or {}).get("modes") or {}).get(mode_eff) or {}).get("budgets") if lane_tab else None
    if not rows:
        why = (f"the {lane!r} lane is not swept by the calibration record (it sweeps {sorted((rec.get('table') or {}))}): "
               "no tolerance exists for its points" if not lane_tab else
               f"estimator mode {mode_eff!r} of the {lane!r} lane is not swept by the calibration record (swept modes: "
               f"{sorted((lane_tab.get('modes') or {}))}): no tolerance exists for it")
        return dict(base, run_abs_dev={}, max_abs_dev={}, n_runs={}, swept_budgets=[], dropped_rungs={}, why_no_rung=why)
    keys = sorted(rows, key=int)
    return dict(base,
                run_abs_dev={k: float(rows[k]["tolerance_3x_max"]) for k in keys if rows[k].get("graded")},
                max_abs_dev={k: float(rows[k]["max_abs_dev"]) for k in keys},
                n_runs={k: int(rows[k]["n"]) for k in keys},
                swept_budgets=[int(k) for k in keys],
                dropped_rungs={k: {"max_abs_dev": float(rows[k]["max_abs_dev"]),
                                   "tolerance_3x_max": float(rows[k]["tolerance_3x_max"])} for k in keys if not rows[k].get("graded")})


def spread_of(replicates):
    """The replicate spread (nats, a float >= 0) a replicates block carries
    (replicates_block: 'spread_nats'), else None -- read through the guarded
    float view (a bool, a non-finite or a negative number is no spread)."""
    import math
    if not isinstance(replicates, dict):
        return None
    v = replicates.get("spread_nats")
    if isinstance(v, bool) or not isinstance(v, (int, float)):
        return None
    v = float(v)
    return v if math.isfinite(v) and v >= 0.0 else None


def error_from(class_tolerance, spread):
    """The ONE error figure of a graded R3 estimate: max(the class tolerance,
    ERROR_SPREAD_FACTOR x the replicate spread) -- indicative accuracy, not a
    bound (GUIDE 'THE MEASURED TOLERANCE')."""
    if spread is None:
        return float(class_tolerance)
    return float(max(float(class_tolerance), ERROR_SPREAD_FACTOR * float(spread)))


ERROR_SPREAD_FACTOR = 3.0      # error_nats = max(class tolerance, 3 x replicate spread)


def grading_state(tolerances, budget, regime_inside=True, regime_reasons=(), spread=None):
    """The ONE reader of a tolerances block (sweep_tolerances) at a budget:
    {'graded', 'tolerance', 'class_tolerance', 'replicate_spread', 'rung',
    'first_graded_budget', 'kind', 'reason'}.  kind: 'graded' | 'no_rung'
    (lane / mode not swept) | 'below' (budget below the first swept rung) |
    'dropped' (the applicable rung failed the usefulness bar) | 'regime'
    (the request lies outside the swept data class) | 'replicates' (the
    run's internal replicates disagree by more than the class tolerance:
    the estimate is unstable and UNGRADED by name) | 'no_table' (no
    tolerances block at all: a lane with its own record rules, e.g. GM).
    ``spread`` is the run's replicate spread (nats) or None (not known here);
    'tolerance' is the ERROR figure error_from(class tolerance, spread),
    'class_tolerance' the record's measured rung tolerance.  The producer's
    label, the report's error, the verifier's grading fact and every
    compound's propagated error read this."""
    tol = tolerances if isinstance(tolerances, dict) else None
    if tol is None or ("run_abs_dev" not in tol and "swept_budgets" not in tol):
        return {"graded": False, "tolerance": None, "class_tolerance": None, "replicate_spread": spread, "rung": None,
                "first_graded_budget": None, "kind": "no_table",
                "reason": "no calibration tolerances block: the lane ships no swept record (its own record rules apply)"}
    rad = tol.get("run_abs_dev") if isinstance(tol.get("run_abs_dev"), dict) else {}
    try:
        graded_keys = sorted(int(k) for k in rad)
    except (TypeError, ValueError):
        graded_keys = []
    try:
        swept = sorted(int(k) for k in (tol.get("swept_budgets") or graded_keys))
    except (TypeError, ValueError):
        swept = list(graded_keys)
    first = graded_keys[0] if graded_keys else None
    out = {"graded": False, "tolerance": None, "class_tolerance": None, "replicate_spread": spread, "rung": None,
           "first_graded_budget": first}
    if not swept:
        return dict(out, kind="no_rung", reason=str(tol.get("why_no_rung") or "the lane / estimator mode is not swept by the "
                                                    "calibration record: no tolerance exists for its points"))
    try:
        b = int(budget)
        if isinstance(budget, bool):
            raise TypeError
    except (TypeError, ValueError):
        return dict(out, kind="below", reason=f"budget {budget!r} is not an integer: no rung applies")
    le = [s for s in swept if s <= b]
    if not le:
        return dict(out, kind="below", reason=f"budget {b} lies below the calibration record's first swept rung {swept[0]}"
                    + (f" (first graded rung {first})" if first is not None and first != swept[0] else "") + ": no tolerance is measured there")
    rung = le[-1]
    out["rung"] = rung
    if rung not in graded_keys:
        dr = (tol.get("dropped_rungs") or {}).get(str(rung)) or {}
        return dict(out, kind="dropped",
                    reason=(f"the swept rung at budget {rung} (the largest at or below {b}) is DROPPED: its measured tolerance "
                            f"{dr.get('tolerance_3x_max')} nats (3 x max|dev| {dr.get('max_abs_dev')}) exceeds the usefulness bar"
                            + (f"; the first graded rung is {first}" if first is not None else "; no rung of this mode is graded")))
    if regime_inside is False:
        return dict(out, kind="regime",
                    reason="the request lies outside the calibration record's regime -- " + "; ".join(str(x) for x in list(regime_reasons)[:4]))
    key = str(rung)
    ctol = float(rad[key] if key in rad else rad[rung])
    out["class_tolerance"] = ctol
    if spread is not None and float(spread) > ctol:
        return dict(out, kind="replicates",
                    reason=(f"the run's internal replicates disagree by {float(spread):g} nats, more than the class tolerance "
                            f"{ctol:g} nats at rung {rung}: the estimate is unstable at this budget on this dataset (raise the "
                            "budget, or use an exact register)"))
    err = error_from(ctol, spread)
    return dict(out, graded=True, tolerance=err, kind="graded",
                reason=(f"graded: budget {b} is at or above the swept rung {rung}, whose measured class tolerance {ctol:g} nats "
                        "applies, the request lies inside the record's regime"
                        + (f", and the run's internal replicates agree within it (spread {float(spread):g} nats); error = "
                           f"max(class tolerance, {ERROR_SPREAD_FACTOR:g} x replicate spread) = {err:g} nats" if spread is not None else
                           f"; error = the class tolerance {err:g} nats (no replicate spread known here)")))


def leg_grading_reason(cert):
    """The one-line grading state of an R3 leg certificate through the ONE
    reader (grading_state on its tolerances block, budget and displayed
    regime verdict): 'graded (tolerance X nats)' or the ungraded kind with
    its reason -- the text every compound's error_note quotes per leg."""
    cal = cert.get("calibration") if isinstance(cert.get("calibration"), dict) else {}
    rg = cal.get("regime") if isinstance(cal.get("regime"), dict) else {}
    st = grading_state(cal.get("tolerances"), cert.get("budget"), rg.get("inside", True), rg.get("reasons") or (),
                       spread_of(cert.get("replicates")))
    if st["graded"]:
        return f"graded (error {st['tolerance']:g} nats: max(class tolerance {st['class_tolerance']:g}, {ERROR_SPREAD_FACTOR:g} x replicate spread))"
    return f"{st['kind']}: {st['reason']}"


UNGRADED_CAUSES_TEXT = ("a lane or estimator mode the calibration record does not sweep, a budget below its first swept "
                        "rung, a dropped rung whose measured tolerance failed the usefulness bar, a request outside the "
                        "record's regime -- taxon count, N, mixed-site count m, a caller prior -- or internal replicates that "
                        "disagree by more than the class tolerance")


# ---- the ONE label of an R3 number.  R3 is an ESTIMATE (float Monte Carlo):
# its accuracy is MEASURED on a calibration class (the seed-sweep record's
# swept cases) and every run carries its internal replicate spread; the label
# says exactly that, graded or UNGRADED, and is the first note of every R3
# certificate.  The verifier rebuilds the label from the pin-held record, its
# own regime verdict and the reproduced replicate spread and holds the
# certificate's to it -- an estimate is never relabelled upward.
ESTIMATE_HEAD = "R3 estimate (float Monte Carlo)"


def estimate_label(tolerances, st, replicates=None):
    """The ONE label text of an R3 estimate from its tolerances block (the
    record identity), its grading state (grading_state) and its replicates
    block."""
    tol = tolerances if isinstance(tolerances, dict) else {}
    R = (replicates or {}).get("R") if isinstance(replicates, dict) else None
    sp = spread_of(replicates)
    rep_txt = (f"replicate spread {sp:g} nats over {R} internal replicates" if sp is not None and R else
               "no replicate spread recorded")
    if st.get("graded"):
        return (f"{ESTIMATE_HEAD}, calibration class {tol.get('record_id')}/{tol.get('lane')}/{tol.get('mode')}/rung {st.get('rung')}: "
                f"measured max|dev| x3 = {st['class_tolerance']:g} nats on the swept class (indicative accuracy measured on the "
                f"calibration class, not a bound); {rep_txt}; error_nats = max(class tolerance, "
                f"{ERROR_SPREAD_FACTOR:g} x replicate spread) = {st['tolerance']:g}")
    return (f"{ESTIMATE_HEAD}, UNGRADED ({st.get('kind')}): {st.get('reason')}; {rep_txt}; no error figure is claimed for "
            "this number")


def replicates_block(res):
    """The certificate's replicates block from an estimator result (the
    certified_evidence EvidenceResult): R, the replicate log-evidences, the
    spread (max - min, nats) and the structure text."""
    lzs = [float(z) for z in (getattr(res, "replicate_logZ", None) or [])]
    return {"R": len(lzs), "logZ": lzs,
            "spread_nats": float(max(lzs) - min(lzs)) if lzs else None,
            "structure": ("independent scrambled-Sobol replicates of the run's importance stage from ONE fitted multi-start "
                          "mixture (the post-pilot budget split between them; replicate r of a run seeded s uses scrambling "
                          "seed s*R + r); the point is their draw-weighted (pooled) mean")}


def lane_regime(lane):
    """The REGIME of a sweep lane ('jc' / 'k2p'), read off the pin-held
    record: the taxon counts, the largest site count N and mixed-site count
    m swept (m: the sites whose fold class is not cherry-constant in the
    topology's frame -- dataset.m_mixed), and the prior ('lane default
    only').  Any other lane name: the not-swept regime (nothing inside)."""
    rec, _sha, _path = seed_sweep()
    rg = (rec.get("regime") or {}).get(lane) if lane is not None else None
    if not rg:
        return {"n_taxa": [], "N_max": None, "m_max": None, "prior": "not swept", "swept": False,
                "text": f"the {lane!r} lane is not swept by the calibration record: no request lies inside its regime"}
    return {"n_taxa": [int(x) for x in rg.get("n_taxa") or [4]], "N_max": int(rg["N_max"]), "m_max": int(rg["m_max"]),
            "prior": str(rg.get("prior") or "lane default only"), "swept": True, "text": str(rg.get("text") or "")}


def table_regime(pin):
    """The regime of the sweep lane a calibration-table pin belongs to
    (lane_regime; SWEEP_LANE_OF_PIN)."""
    return lane_regime(SWEEP_LANE_OF_PIN.get(pin))


REGIME_DECLARED_KEYS = ("n_taxa", "N_max", "m_max", "prior")


def regime_verdict(regime, n_taxa, N, m, prior_parameters=None):
    """(inside, reasons): whether a request (n_taxa, N usable sites, m mixed
    sites in the topology's frame, the caller prior's parameters or None)
    lies inside ``regime`` (lane_regime); the reasons name every coordinate
    outside.  Inside: the record's tolerance at the run's rung is the
    point's error bound; outside: the point is UNGRADED by name."""
    why = []
    if not regime.get("swept", True) or not regime.get("n_taxa"):
        return False, [str(regime.get("text") or "the lane is not swept by the calibration record")]
    if n_taxa not in (regime.get("n_taxa") or [4]):
        why.append(f"n_taxa = {n_taxa}: the record sweeps {regime.get('n_taxa')} only")
    if regime.get("N_max") is not None and (N is None or int(N) > int(regime["N_max"])):
        why.append(f"N = {N} usable sites exceeds the record's largest swept case N = {regime['N_max']}")
    # the m axis is decided only where m is DETERMINED (the producer always
    # holds the data; a verifier without the dataset and without a recorded
    # block cannot count the mixed sites -- that axis is then not decided
    # here, never read as outside: an undetermined coordinate is no verdict)
    if regime.get("m_max") is not None and m is not None and int(m) > int(regime["m_max"]):
        why.append(f"m = {m} mixed sites exceeds the record's largest swept case m = {regime['m_max']} (a more "
                   "diverged / saturated data class than any swept anchor)")
    if prior_parameters is not None:
        why.append("a caller prior (prior=): the record sweeps the lane's DEFAULT prior only, so no measured tolerance "
                   "exists under this prior -- UNGRADED by name (served, never graded)")
    return (not why), why


def regime_block(pin, n_taxa, N, m, prior_parameters=None, lane=None):
    """The certificate's calibration.regime block: the DECLARED regime of
    the sweep lane (lane_regime), THIS request's coordinates, the verdict and
    its reasons (regime_verdict) -- displayed; the verifier recomputes every
    field (the declared part from the pin-held record, N and m from the
    dataset, the verdict from both).  ``lane``: the sweep lane or any other
    lane name (not swept); None derives it from the pin."""
    reg = lane_regime(lane if lane is not None else SWEEP_LANE_OF_PIN.get(pin))
    inside, why = regime_verdict(reg, n_taxa, N, m, prior_parameters)
    return {"declared": {k: reg[k] for k in REGIME_DECLARED_KEYS}, "declared_text": reg["text"],
            "this": {"n_taxa": int(n_taxa), "N": (None if N is None else int(N)), "m": (None if m is None else int(m)),
                     "caller_prior": prior_parameters is not None},
            "inside": bool(inside), "reasons": list(why)}


def check_beta_prior_shapes(prior):
    """Refuse BY NAME a caller's product-Beta prior with any shape below
    BETA_SHAPE_MIN: the density is endpoint-singular (unbounded at a cube
    face) and the cube-coordinate importance sampler of the graded modes
    does not resolve it -- measured 5 to 15 nats LOW under Beta(1/2, 1/2).
    None and shapes >= 1 pass: they are SERVED; a caller prior is never
    graded (the calibration record sweeps the lane's default prior only, and
    concentrated shapes such as Beta(1000, 1) are measured nats low at graded
    budgets), so its point carries no error bound."""
    if prior is None:
        return
    import math as _m
    try:
        import numpy as _np
        shapes = [float(x) for x in _np.atleast_1d(getattr(prior, "alpha", []))] + \
                 [float(x) for x in _np.atleast_1d(getattr(prior, "beta", []))]
    except Exception:
        shapes = []
    if not shapes or not all(_m.isfinite(x) and x > 0 for x in shapes):
        # a prior object whose shapes are absent, non-finite or non-positive is
        # no prior: refused BY NAME here (never handed to the estimator, whose
        # pilot would return nan and be misreported as a budget floor)
        raise ValueError(f"prior=: the Beta shape parameters must be finite positive numbers -- refused by name; got "
                         f"alpha={getattr(prior, 'alpha', None)!r}, beta={getattr(prior, 'beta', None)!r} (pass a px.BetaPrior)")
    if shapes and min(shapes) < BETA_SHAPE_MIN:
        raise ValueError(f"prior=: a Beta shape parameter {min(shapes):g} is below {BETA_SHAPE_MIN:g} -- refused by name: the "
                         "product-Beta density is then unbounded at a cube face (endpoint-singular) and the estimator's "
                         "cube-coordinate importance sampler does not resolve it (its estimate is 5 to 15 nats low under "
                         "Beta(1/2, 1/2) at budgets the default prior is graded at); shapes >= 1 are SERVED but UNGRADED -- "
                         "the calibration record sweeps the lane's default prior only, so a point under prior= carries no "
                         "error bound (a concentrated prior such as Beta(1000, 1) is measured nats low at those budgets)")


def calibration_info(key=None, mode=None, lane=None):
    """Calibration identity + measured grading for certificates
    (calibration_info_for_pin).  ``key=None`` = the shipped default (JC)
    table; a registered version key (e.g. 'k2p-v1') selects that model's
    own table; ``mode`` the estimator mode (None = the lane default);
    ``lane`` the sweep lane or the engine's lane name when it is not swept
    (None derives it from the table pin).  Resolved through the pin layer."""
    return calibration_info_for_pin(calibration_pin(key), mode=mode, lane=lane)


# the estimator package's value-determining modules (lanes/_pins.py): the
# estimator front end is the ONE sha-bound engine identity of an R3
# certificate; the rest ride on the engine block as package_files
R3_PACKAGE_PINS = {"estimator.py": "r3_estimator", "engine.py": "r3_engine",
                   "models.py": "r3_models", "prior.py": "r3_prior",
                   "fastlik.py": "r3_fastlik", "fastlik_k2p.py": "r3_fastlik_k2p",
                   "k2p.py": "r3_k2p", "calibration.py": "r3_calibration",
                   "survey.py": "r3_survey", "dataset.py": "r3_dataset",
                   "registers.py": "r3_registers", "__init__.py": "r3_init"}
# the package version at which each module joined the identity block: a
# certificate emitted before that version recorded no sha for it (the
# verifier binds the modules a certificate's version recorded; a module
# added later is named as bound from its version, its pin carrying no
# superseded predecessor -- lanes._pins.PIN_HISTORY -- the shipped bytes the
# only bytes ever pinned under it)
R3_PACKAGE_PINS_SINCE = {"survey.py": (0, 2, 1), "dataset.py": (0, 2, 1), "registers.py": (0, 2, 1), "__init__.py": (0, 2, 1)}


def lane_id():
    from ._pins import engine_id, pin_sha256
    ce = _ce()
    return dict(engine_id("r3_estimator"),
                lane="phylo_r3_package/certified_evidence",
                package_pin="r3_pkg",      # the directory pin the package resolves through
                package_dir=os.path.dirname(os.path.abspath(ce.__file__)),
                package_files={name: pin_sha256(k) for name, k in R3_PACKAGE_PINS.items()},
                version=ce.__version__)


def _ce_dataset(ds):
    ce = _ce()
    if ds.kind == "sequences":
        return ce.Dataset.from_rows(ds.rows)
    if ds.kind == "counts_fold":
        import numpy as np
        vec = np.zeros(15)
        classes = ce.quartet_fold_classes()
        lab2int = {"x": 0, "y": 1, "z": 2, "w": 3}
        idx = {c: i for i, c in enumerate(classes)}
        for lab, n in ds.counts.items():
            vec[idx[tuple(lab2int[c] for c in lab)]] = n
        return ce.Dataset.from_fold_counts(vec, taxa=ds.taxa)
    # counts_raw: fold (JC-only lane use)
    import numpy as np
    vec = np.zeros(15)
    classes = ce.quartet_fold_classes()
    lab2int = {"x": 0, "y": 1, "z": 2, "w": 3}
    idx = {c: i for i, c in enumerate(classes)}
    for lab, n in ds.fold_counts().items():
        vec[idx[tuple(lab2int[c] for c in lab)]] += n
    return ce.Dataset.from_fold_counts(vec, taxa=ds.taxa)


# ---------------- the canonical frame (record-order invariance) ----------------
#
# An R3 estimate is a SEEDED float computation: the pilot chain, the RQMC
# scramble and the pruning order all see the rows in the order the estimator
# is handed them, so the same labelled tree on the same {name: row} data once
# gave numbers 2.8 nats apart under two record orders.  Every R3 lane
# therefore re-expresses its input in ONE frame before the estimator sees it:
# the taxa SORTED by name, each renamed to the token 'x000', 'x001', ... by
# rank (so no taxon name -- quotes, colons, spaces -- reaches an estimator's
# Newick parser either), the topology's canonical key re-derived in that
# frame.  The seeded run is then a function of the scientific question
# ({name: row}, the labelled unrooted tree, budget, seed) only.  The verifier
# re-runs the lanes through the same functions, so it reproduces the same
# frame; the survey record's meta is checked against canonical_labels().

def canonical_labels(names, topology):
    """(tokens_sorted, topology_c, newick_c) from the taxa NAMES (in the
    certificate's / dataset's order) and the topology's canonical key in that
    order: the token list in sorted-name order, the canonical key in the
    sorted frame, and the unrooted Newick over the tokens the estimator is
    handed.  Names only -- no rows needed (the verifier calls it on a
    certificate)."""
    from ..dataset import newick_for_topology
    from . import r0_general as G
    names = [str(n) for n in names]
    n = len(names)
    order = sorted(range(n), key=lambda i: names[i])
    rank = {i: r for r, i in enumerate(order)}
    tok = ["x%03d" % rank[i] for i in range(n)]          # token of the taxon at CALLER position i
    tokens_sorted = ["x%03d" % r for r in range(n)]
    T = G.parse_topology(topology, n, names)              # the labelled tree, caller frame
    if n <= 5:
        nwk_tok = newick_for_topology(G.topology_key(T, n, names), tok)
    else:
        nwk_tok = G.topology_key(T, n, tok)                # canonical Newick over the tokens (caller frame)
    T_c = G.parse_topology(nwk_tok, n, tokens_sorted)     # the same labelled tree, sorted frame
    topo_c = G.topology_key(T_c, n, tokens_sorted)
    return tokens_sorted, topo_c, newick_for_topology(topo_c, tokens_sorted)


def canonical_frame(ds, topology):
    """(ds_c, topology_c): the dataset re-expressed in the canonical frame
    (taxa sorted by name under the tokens of canonical_labels; sequence rows
    renamed, quartet counts' pattern positions permuted) and the topology's
    canonical key in that frame.  A dataset already in the frame maps to an
    equal dataset (same rows, same key)."""
    from ..dataset import Dataset, fold_label
    names = [str(n) for n in ds.taxa]
    tokens_sorted, topo_c, _nwk = canonical_labels(names, topology)
    order = sorted(range(len(names)), key=lambda i: names[i])
    if ds.kind == "sequences":
        ds_c = Dataset.from_rows([(tokens_sorted[r], ds.rows[names[i]]) for r, i in enumerate(order)],
                                 alphabet=getattr(ds, "alphabet", None))
    elif ds.kind == "counts_raw":
        cc = {}
        for pat, v in ds.counts.items():
            k = "".join(pat[i] for i in order)
            cc[k] = cc.get(k, 0) + v
        ds_c = Dataset("counts_raw", counts=cc, taxa=tokens_sorted)
    else:
        cc = {}
        for lab, v in ds.counts.items():
            k = fold_label(lab[i] for i in order)
            cc[k] = cc.get(k, 0) + v
        ds_c = Dataset("counts_fold", counts=cc, taxa=tokens_sorted)
    return ds_c, topo_c


def adequacy_frame_index(names, topology):
    """The fixed permutation between the two split-reading orders of a quartet
    site pattern: idx[k] is the position, in the CANONICAL frame's pattern
    string, of the letter the CALLER frame's pattern shows at position k
    (caller position k reads caller taxon TOPO_PERM[topology][k]; canonical
    position k' reads the taxon sorted k'-th under TOPO_PERM[topology_c]).
    Names and the topology key only -- the verifier derives it from a
    certificate.  The identity when the names are already sorted."""
    from ..dataset import TOPO_PERM
    names = [str(n) for n in names]
    order = sorted(range(len(names)), key=lambda i: names[i])
    _tok, topo_c, _nwk = canonical_labels(names, topology)
    perm, perm_c = TOPO_PERM[topology], TOPO_PERM[topo_c]
    at = {order[perm_c[kp]]: kp for kp in range(len(perm_c))}
    return [at[perm[k]] for k in range(len(perm))]


def adequacy_rows_canonical_order(names, topology, observed_rows):
    """The observed site-pattern rows of an adequacy table (caller frame)
    re-ordered as the canonical frame sorts them (each pattern re-expressed
    through adequacy_frame_index and sorted) -- the order in which the labeled
    route summed its float discrepancy.  Rows are returned unmodified."""
    idx = adequacy_frame_index(names, topology)
    inv = [idx.index(j) for j in range(len(idx))]
    return sorted(observed_rows, key=lambda r: "".join(str(r["class"])[i] for i in inv))


def adequacy_r3_canonical(ds, topology, ms, budget, seed, notes):
    """The labeled (R3) adequacy pass run in the CANONICAL frame and expressed
    back in the caller's frame -- the ONE function the producer
    (px.check_adequacy) and the verifier's seeded re-run both call, so the
    site-pattern table, its MC standard errors, the ESS and the discrepancy D
    are functions of ({name: row}, labelled tree, budget, seed) only, never of
    the record order (the importance pass assigns its drawn branch lengths to
    leaves by position: without the frame law a re-ordered file drew a
    different estimate of the same quantity).

    The pass runs on canonical_frame(ds, topology); its observed rows' pattern
    strings are re-expressed in the caller's split-reading order
    (adequacy_frame_index: a fixed permutation of the four positions) and
    re-sorted; the fold-class VIEW (a sum in table order, keyed by the
    frame's own fold labels) is recomputed on the re-expressed table exactly
    as the verifier recomputes it.  The discrepancy block, the per-row
    numbers, the unseen row, the estimator block and the notes are the
    canonical pass's verbatim -- so D is the same double in every record
    order (the verifier recomputes it in the canonical row order,
    adequacy_rows_canonical_order, as well as in table order)."""
    from . import adequacy as lad
    from ..dataset import fold_label
    ds_c, topo_c = canonical_frame(ds, topology)
    blk = lad._r3_route(ds_c, topo_c, ms, budget, seed, notes)
    idx = adequacy_frame_index(ds.taxa, topology)
    rows = [dict(r, **{"class": "".join(r["class"][i] for i in idx)}) for r in blk["table"][:-1]]
    rows.sort(key=lambda r: r["class"])
    fold_view = {}
    for r in rows:
        fv = fold_view.setdefault(fold_label(r["class"]), {"n": 0, "predictive_float": 0.0})
        fv["n"] += int(r["n"])
        fv["predictive_float"] += float(r["predictive"]["float"])
    out = dict(blk)
    out["table"] = rows + [blk["table"][-1]]
    out["fold_class_view"] = dict(blk["fold_class_view"], rows=fold_view)
    return out


def free_kappa_cube_loglik(ds, topology, pi):
    """The free-kappa R3 plug-in log-likelihood (lanes.free_r2) built in the
    canonical frame -- the ONE constructor the producer and the verifier
    call, so the seeded estimate is record-order invariant."""
    from . import free_r2 as lf
    ds_c, topo_c = canonical_frame(ds, topology)
    return lf.hky_free_kappa_cube_loglik(ds_c, topo_c, pi)


def evidence_jc(ds, topology, budget=100000, seed=0, mode="v1", prior=None):
    """R3 JC69 estimate (any taxon count: pruning on the unrooted tree the
    canonical key names), computed in the canonical frame (canonical_frame:
    record-order invariant; token leaf names).  Returns the
    certified_evidence EvidenceResult."""
    ce = _ce()
    ds_c, topo_c = canonical_frame(ds, topology)
    newick = newick_for_topology(topo_c, ds_c.taxa)
    est = ce.Estimator(model=ce.JC69(), mode=mode,
                       calibration=calibration_table())
    return est.evidence(_ce_dataset(ds_c), tree=newick, budget=budget,
                        seed=seed, prior=prior)


def _ce_dataset_raw(ds):
    """Sequences-kind certified_evidence Dataset preserving raw base
    identities (K2P lane: the D4-orbit fold is taken INSIDE the kernel, so
    no 15-class fold may intervene — JC fold counts are not sufficient)."""
    ce = _ce()
    if ds.kind == "sequences":
        return ce.Dataset.from_rows(ds.rows)
    if ds.kind == "counts_raw":
        cols = []
        for pat, n in sorted(ds.counts.items()):
            cols += [pat] * int(n)
        rows = {t: "".join(c[i] for c in cols)
                for i, t in enumerate(ds.taxa)}
        return ce.Dataset.from_rows(rows)
    raise ValueError("the K2P R3 lane needs raw sequences or raw ACGT "
                     "pattern counts (folded 15-class counts lose the "
                     "ts/tv distinction)")


def k2p_calibration_key():
    """The calibration version key the shipped K2P model declares."""
    ce = _ce()
    return ce.K2P.calibration_key


def evidence_k2p(ds, topology, budget=100000, seed=0, mode="v1",
                 prior=None):
    """R3 K2P-mech estimate (the first-class estimator rung: D4-orbit
    36-class folded kernel + mech-domain cube transform; calibration key
    'k2p-v1').  Returns the certified_evidence EvidenceResult; the logZ is
    in the banked Lebesgue-measure convention — the SAME number the exact
    R1 pair lane certifies (normalized-prior evidence = Z*(3/2)^nedge)."""
    ce = _ce()
    ds_c, topo_c = canonical_frame(ds, topology)
    newick = newick_for_topology(topo_c, ds_c.taxa)
    est = ce.Estimator(model=ce.K2P(), mode=mode,
                       calibration=calibration_table(k2p_calibration_key()))
    return est.evidence(_ce_dataset_raw(ds_c), tree=newick, budget=budget,
                        seed=seed, prior=prior)


def evidence_plugin(plugin, budget=100000, seed=0, mode="v2"):
    ce = _ce()
    model = ce.PlugInLoglik(plugin.loglik_fn, dim=plugin.d, name=plugin.name)
    est = ce.Estimator(model=model, mode=mode,
                       calibration=calibration_table())
    return est.evidence(None, tree=None, budget=budget, seed=seed)


# ---------------- GTR+Gamma plug-in loglik (float, R3-only) ------------

def gtr_plugin_loglik(ds, topology):
    """Float GTR+Gamma4 log-likelihood on the u-cube [0,1]^5, at the SAME
    pinned rational GTR point / Gamma spec / branch prior as the R2 lane
    (constants imported from enclosure.py; float evaluation mirrors its
    non-rigorous dev cross-check).  R3/float-class ONLY -- never feeds an
    enclosure.  Calibration caveat: the shipped calibration was graded on JC
    anchors; re-grade against R2 anchors before leaning on plug-in error
    bars (surfaced in the certificate meta)."""
    import numpy as np
    from scipy.stats import gamma as sgamma
    from scipy.special import gammainc
    from ._pins import load_pinned
    enc = load_pinned("r2_enclosure")
    from ..dataset import TOPO_PERM
    ds, topology = canonical_frame(ds, topology)          # record-order invariance of the seeded estimate
    perm = TOPO_PERM[topology]
    pats = sorted(ds.raw_pattern_counts(perm).items())
    B = {"A": 0, "C": 1, "G": 2, "T": 3}
    cols = np.array([[B[c] for c in p] for p, _ in pats])
    wts = np.array([n for _, n in pats], dtype=float)
    # pinned rational GTR point -> floats (same normalization as gtr_Q)
    pi = np.array([p / q for (p, q) in enc.GTR_PI])
    s = [p / q for (p, q) in enc.GTR_S]
    idx = {(0, 1): 0, (0, 2): 1, (0, 3): 2, (1, 2): 3, (1, 3): 4, (2, 3): 5}
    Q = np.zeros((4, 4))
    for i in range(4):
        for j in range(4):
            if i != j:
                Q[i, j] = s[idx[(min(i, j), max(i, j))]] * pi[j]
    np.fill_diagonal(Q, -Q.sum(axis=1))
    Q /= -(pi * np.diag(Q)).sum()
    al = enc.ALPHA[0] / enc.ALPHA[1]
    ncat = enc.NCAT
    edges = sgamma.ppf(np.arange(1, ncat) / ncat, al, scale=1.0 / al)
    Gv = np.concatenate([[0.0], gammainc(al + 1, al * edges), [1.0]])
    rk = ncat * np.diff(Gv)
    d = np.sqrt(pi)
    S = (Q * d[:, None]) / d[None, :]
    lam, V = np.linalg.eigh((S + S.T) / 2)
    Vl = V / d[:, None]
    Vr = (V * d[:, None]).T

    def loglik(U):
        U = np.clip(np.atleast_2d(U), 1e-300, 1.0)
        t = -0.75 * np.log(U)
        n = U.shape[0]
        P = np.empty((n, 5, ncat, 4, 4))
        for e in range(5):
            for k in range(ncat):
                E = np.exp(lam[None, :] * (rk[k] * t[:, e])[:, None])[:, None, :]
                P[:, e, k] = (Vl[None] * E) @ Vr[None]
        ll = np.zeros(n)
        for ci, w in zip(cols, wts):
            v3 = P[:, 2, :, :, ci[2]]
            v4 = P[:, 3, :, :, ci[3]]
            Bt = np.einsum("nkab,nkb->nka", P[:, 4], v3 * v4)
            site = np.einsum("a,nka,nka,nka->nk", pi, P[:, 0, :, :, ci[0]],
                             P[:, 1, :, :, ci[1]], Bt).mean(axis=1)
            ll += w * np.log(np.maximum(site, 1e-300))
        return ll

    return loglik


def evidence_gtr(ds, topology, budget=100000, seed=0, mode="v2"):
    from ..router import PlugIn
    fn = gtr_plugin_loglik(ds, topology)
    return evidence_plugin(PlugIn(fn, 5, name="GTR+Gamma4", _shipped_lane=True), budget=budget,
                           seed=seed, mode=mode)


# ---------------- regression-gate runners (validate V5) ----------------

def gate_subset(cases, budgets, seeds, mode="v1", workers=None):
    """Re-run a (cases x budgets x seeds) subset through the lane's own gate
    worker and apply the BANKED tolerances: per-run ACCURACY vs the R1-exact
    anchor, and (v1) REPRO vs the banked cell.  Returns (ok, rows)."""
    ce = _ce()
    cal = calibration_table()
    tol = cal.tolerances
    jobs = [(c, b, s, mode, ce.calibration.DEFAULT_VERSION) for c in cases for b in budgets
            for s in seeds]
    workers = min(len(jobs), _pool.bounded_width(workers), 36)
    rows = _pool.r3_cells("r3_pkg", jobs, workers)
    failures = []
    for r in rows:
        tol_run = tol["run_abs_dev"].get(str(r["budget"]),
                                         max(tol["run_abs_dev"].values()))
        if abs(r["dev"]) > tol_run:
            failures.append(f"ACCURACY {r['case']} b={r['budget']} "
                            f"s={r['seed']}: |dev|={abs(r['dev']):.2e} > "
                            f"{tol_run}")
        if mode == "v1":
            banked = cal.banked(r["case"], r["budget"], r["seed"])
            if banked is not None:
                diff = abs(r["logZ"] - banked["logZ"])
                r["repro_diff"] = diff
                if diff > tol["repro_logZ"]:
                    failures.append(
                        f"REPRO {r['case']} b={r['budget']} s={r['seed']}: "
                        f"{diff:.2e} > {tol['repro_logZ']}")
    return failures, rows


def gate_full(mode="v1", report=None):
    """The lane's own full regression gate over the whole calibration
    grid (box-side heavy tier; the shipped battery runs the subset)."""
    from ._pins import import_pinned
    run_gate = import_pinned("certified_evidence.gate", "r3_pkg").run_gate
    return run_gate(mode=mode, report=report)
