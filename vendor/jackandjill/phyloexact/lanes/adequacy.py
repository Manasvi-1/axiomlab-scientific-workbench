"""ADEQUACY lane — px.check_adequacy: exact/certified model checking on
pattern sufficient statistics (Jill component J5; gates V14 and V30).

Mathematics (derived in the source module; verified by its gates and V14)
-------------------------------------------------------------------------
Data: site-pattern counts over the model's declared sufficient-statistic
classes (MODELS.md contract point 4).  For an i.i.d.-site model M with
prior pi over parameters theta, the posterior-predictive probability that
ONE new site falls in class k is

    p_pred(k | n)  =  INT  P_theta(class k)  d post(theta | n)
                   =  w_k * Z(n + e_k) / Z(n)

where Z(.) is the evidence of the counts under M (ordered-data product
over sites, NO multinomial coefficient — the package likelihood convention),
e_k adds one site whose pattern is a REPRESENTATIVE of class k, and w_k is
the class MULTIPLICITY (number of raw patterns in the class; P_theta is
constant across the class exactly because the classes are the model's
sufficient-statistic orbits).  Any unnormalized-prior constant cancels in
the ratio.  When both evidences are exact rationals (R1), p_pred(k) is an
EXACT Fraction, and

    sum_k p_pred(k)  =  1        (Fraction identity: summing w_k*Z(n+e_k)
                                  over classes = summing Z(n+e_pattern)
                                  over ALL raw patterns = Z(n), because
                                  sum_patterns P_theta(pattern) = 1)

— V14 gate (a) checks this identity exactly, plus byte-equality of every Z
against an independent direct-integration evaluator at small N.

Class systems (the model's declared pattern sufficient statistics):
  * JC69 (base-symmetric):  the 15 fold classes (dataset.FOLD_LABELS);
    w_k = 4!/(4-j)! for j = #distinct letters in the fold label
    (4 / 12 / 24 / 24 for j = 1/2/3/4; sum of w_k = 256).
  * K2P: the 36 D4-orbit classes of raw quartet patterns (the u36
    sufficient statistic), read from the pinned R1 engine's orbit map
    (transitively through lanes.r1); w_k = orbit size (4 or 8; sum = 256).
    Raw counts required (folded input refused, same rule as the px router).
    ALPHABET TRAP (documented at the class-system builder): the engine's
    state alphabet is A,G,C,T PURINE-FIRST, not ACGT — never decode the
    engine's rep tuples with the ACGT alphabet.
  * R3 zoo models (HKY85, GTR+G4-Yang, JC-R3): raw site patterns
    (compression 'site-pattern', the shared `zoo.sufficient_stats` hook);
    the table lists each OBSERVED pattern plus one aggregated '(unseen)'
    row, and a fold-class VIEW is also reported (valid as a view for any
    model; its keys are the same fold labels as the JC/J3 tables, so the
    meter table and the adequacy tables join on identical class labels).

The scalar discrepancy (choice justified in the source DESIGN.md)
------------------------------------------------------------------
    D  =  (1/N) sum_k n_k * ln( (n_k/N) / p_pred(k) )      [nats/site]
       =  KL( observed class frequencies || posterior predictive )
       =  predictive log-loss  -  saturated log-loss   (both per site,
          saturated = the J3 sup ceiling applied to the CLASS counts:
          sup_p prod p_k^{n_k} = prod (n_k/N)^{n_k})

D >= 0 always (Gibbs); for data truly from the model it is small (the
fold-class routes print a chi-square noise SCALE as a range, the site-
pattern route prints none: noise_scale_note / SITE_PATTERN_NOISE_NOTE);
misspecification inflates it.  On the exact register D is a float VIEW of the exact
rational  exp(N*D) = prod_k (n_k/N)^{n_k} / prod_k p_pred(k)^{n_k}
(num/den strings in the certificate).  This is the one-new-site predictive
analog of the J3 misspecification meter (px.grade_model, lanes.saturated);
both use the identical saturated convention, so the two meters sit on a
common footing.

Register law (package law; no silent fallbacks)
---------------------------------------------
  * 'R1-adequacy': every table entry backed by exact Fractions; the
    evidence sub-certificates (engine id + denominator-bound checks) are
    embedded.  Available exactly when the px router delivers R1 for the
    model on this dataset.
  * 'R3-adequacy': float-class, LABELED — self-normalized importance
    sampling from the declared prior with (budget, seed, ESS) recorded and
    per-entry MC standard errors.  It never feeds an exact-register claim.
  * register='auto' tries R1 and falls back to R3 with the R1 refusal
    reason RECORDED in the certificate notes (labeled, not silent); it
    never spends the R2 budget unasked.
  * 'R2-adequacy': CERTIFIED interval bounds on the same statistics the
    exact route computes, for JC69 quartets (nucleotide fold classes) --
    the sixteen evidences Z(n) and Z(n+e_k) are enclosed by the stage-1
    tensor Gauss-Legendre enclosure (lanes.r2: arb balls, exact-rational
    endpoints, two-sided) and every table entry is propagated by outward
    interval arithmetic (the mathematics below).  Refused by name outside
    that scope (other models, SR4-recoded input, non-quartets, missing
    python-flint, N beyond the stage-1 wall, a leg whose certified lower
    endpoint is not positive at the requested precision).

R2 route: the interval arithmetic (every bound is exact-rational)
------------------------------------------------------------------
Legs: [Z0_lo, Z0_hi] encloses Z(n); [Zk_lo, Zk_hi] encloses Z(n+e_k), all
lower endpoints positive.  Then, with w_k the class multiplicity:

    p_k  in  [w_k Zk_lo / Z0_hi,  w_k Zk_hi / Z0_lo]          (ratio bounds)

The exact identity sum_k p_k = 1 sharpens every class without any new
computation: p_k = 1 - sum_{j != k} p_j, so

    p_k  in  [max(lo_k, 1 - sum_{j != k} hi_j),  min(hi_k, 1 - sum_{j != k} lo_j)]

and the same identity is a consistency gate on the legs: 1 must lie in
[sum_k lo_k, sum_k hi_k] (an R2 certificate is refused otherwise).  The
residual p_k - n_k/N inherits the sharpened bounds shifted by the exact
observed frequency.  The discrepancy backing exp(N*D) =
prod (n_k/N)^{n_k} / prod p_k^{n_k} is monotone decreasing in every p_k, so

    exp(N*D)  in  [ sat / prod hi_k^{n_k},  sat / prod lo_k^{n_k} ],
    sat = prod (n_k/N)^{n_k}   (exact Fractions; products over n_k > 0),

and D >= 0 (Gibbs) lets the lower endpoint be raised to 1 when it falls
below it.  D and the per-site log-losses are logs of these exact bounds
divided by N; their float views are outward-rounded through an arb ball of
the log (one ulp beyond the ball, self-checked), never bare float
arithmetic.  The certified claims are the exact-rational endpoints; every
float in the block is a labeled view of them.

fractions.Fraction end-to-end on exact paths; sympy.nsimplify is BANNED
(package law) and not imported.
"""
import hashlib
import json
import os
import sys
import time
from fractions import Fraction
from itertools import product
from math import log

# The exact backing ratio exp(N*D) legitimately reaches 10^4..10^5 digits
# at real-data scale (products of p_pred_k^{n_k} with ~500-digit rational
# p_pred_k); Python >= 3.11 caps int<->str conversion at 4300 digits by
# default, and that cap crashed the first trnaq heavy run at
# certificate-assembly time (AFTER 48 min of exact evidence work).  The
# same bump lives in certs.py (every place certs assemble big rationals).
if hasattr(sys, "set_int_max_str_digits") and \
        sys.get_int_max_str_digits() < 2_000_000:
    sys.set_int_max_str_digits(2_000_000)

from .. import certs
from ..capability import CAPABILITIES, snapshot_now
from ..dataset import Dataset, FOLD_LABELS, TOPO_PERM, fold_label
from ..registers import RegisterUnavailable
from ..router import parse_model, route
from ._pins import engine_id

MODULE_VERSION = "jill-adequacy/v3"   # v3: the register-law text says the
#                                       labeled route's numbers are ESTIMATES
#                                       that never feed an exact-register
#                                       claim (v2's text verbatim below; a v1
#                                       certificate is refused by name as a
#                                       version gap)
DISCREPANCY_NAME = ("predictive-vs-saturated log-loss gap = "
                    "KL(observed class freqs || posterior predictive), "
                    "nats/site")
REGISTER_LAW = ("adequacy register law: 'R1-adequacy' = exact Fractions "
                "end-to-end (predictive probs are ratios of R1 evidences); "
                "'R2-adequacy' = rigorous exact-rational interval bounds "
                "on the same statistics, propagated by outward interval "
                "arithmetic from sixteen two-sided stage-1 evidence "
                "enclosures (JC69 quartets only; refused by name outside "
                "that scope); 'R3-adequacy' = float-class LABELED "
                "importance-sampling ESTIMATES (budget/seed/ESS + MC "
                "standard errors recorded) -- never feeds an exact-register "
                "claim; register='auto' downgrades R1->R3 only with the "
                "refusal reason recorded in notes and never spends the R2 "
                "budget unasked.")
# the register-law text EVERY admitted module version wrote, verbatim: the
# verifier holds a certificate's register_law to the text of ITS module
# version (both verifier constants; v2's text is the previous package's)
REGISTER_LAW_TEXTS = {
    "jill-adequacy/v2": ("adequacy register law: 'R1-adequacy' = exact Fractions "
                         "end-to-end (predictive probs are ratios of R1 evidences); "
                         "'R2-adequacy' = certified exact-rational interval bounds "
                         "on the same statistics, propagated by outward interval "
                         "arithmetic from sixteen two-sided stage-1 evidence "
                         "enclosures (JC69 quartets only; refused by name outside "
                         "that scope); 'R3-adequacy' = float-class LABELED "
                         "importance-sampling estimates (budget/seed/ESS + MC "
                         "standard errors recorded) -- never feeds a certified "
                         "claim; register='auto' downgrades R1->R3 only with the "
                         "refusal reason recorded in notes and never spends the R2 "
                         "budget unasked."),
    MODULE_VERSION: REGISTER_LAW,
}

# The prior predictive's dataset block, EXACTLY (zero conditioning sites: no
# dataset exists for the kind; px.verify_certificate holds the certificate's
# block equal to this constant -- the note optional, every other key and
# value exact, no recoding sub-block; gate V31).
PRIOR_PREDICTIVE_DATASET_BLOCK = {"kind": "none", "N_used": 0, "dropped_columns": 0,
                                  "note": "zero conditioning sites: the prior "
                                          "predictive names no dataset"}

# The one sentence an R2-adequacy certificate certifies (verified VERBATIM
# by px.verify_certificate; gate V30).
R2_CERTIFIED_STATEMENT = (
    "Certified: every posterior-predictive class probability, residual "
    "and the discrepancy D in this table lies inside the stated "
    "exact-rational bounds, which are propagated by outward interval "
    "arithmetic from sixteen certified two-sided enclosures of the "
    "evidences Z(n) and Z(n+e_k) (stage-1 tensor Gauss-Legendre, arb ball "
    "arithmetic, exact-rational endpoints), so the exact values the R1 "
    "route would return are contained in them.")
R2_FLOAT_VIEW_LAW = ("float views are outward-rounded views of the "
                     "exact-rational bounds (probabilities: correctly "
                     "rounded then one ulp outward; logs: a 64-bit arb ball "
                     "of the log, one ulp beyond the ball); the certified "
                     "claim is the exact endpoint, never the float")
R2_LOG_PREC = 64
R2_SUM_IDENTITY_STATEMENT = (
    "sum_k p_pred(k) == 1 exactly; the legs must be consistent with it: 1 "
    "in [sum_k lo_k, sum_k hi_k] (ratio bounds), checked in exact "
    "arithmetic, and the identity sharpens every class bound (p_k = 1 - "
    "sum_{j != k} p_j)")
# the labeled R3 route's estimator strings (bound verbatim by the verifier)
R3_ESTIMATOR_METHOD = ("self-normalized importance sampling from the "
                       "DECLARED prior (unit-cube inverse-CDF transforms, "
                       "zoo conventions)")
R3_ESTIMATOR_WARNING = ("float-class; prior-IS ESS can be poor at large "
                        "N -- check ess before use")

_ACGT = "ACGT"
_B = {"A": 0, "C": 1, "G": 2, "T": 3}
_FOLD2ACGT = {"x": "A", "y": "G", "z": "C", "w": "T"}


# --------------------------------------------------- small exact utilities
# (log_int/log_fraction shared verbatim with lanes/saturated.py — stdlib-
#  only helpers, kept local so the two lanes stay independently readable)

def log_int(n):
    """log of an arbitrarily large positive int, overflow-safe."""
    if n <= 0:
        raise ValueError("log_int needs a positive integer")
    b = n.bit_length()
    if b <= 900:
        return log(n)
    s = b - 900
    return log(n >> s) + s * log(2.0)


def log_fraction(fr):
    """Float view of log of a positive Fraction, overflow-safe."""
    return log_int(fr.numerator) - log_int(fr.denominator)


def _frac_field(fr):
    return {"num": str(fr.numerator), "den": str(fr.denominator),
            "float": float(fr)}


def fold_multiplicity(label):
    """w_k = number of raw ACGT quartet patterns with this fold label
    = 4!/(4-j)! for j distinct letters (injective letter assignments)."""
    j = len(set(label))
    w = 1
    for i in range(j):
        w *= 4 - i
    return w


def fold_representative(label):
    """One raw ACGT pattern in the fold class (x->A y->G z->C w->T; any
    injective assignment gives the same base-symmetric likelihood)."""
    return "".join(_FOLD2ACGT[c] for c in label)


def _declared_prior(ms):
    """The model's pinned/declared prior string for the base certificate
    (same declarations the evidence front door embeds)."""
    from ..evidence import _JC_PRIOR, _K2P_PRIOR
    if ms.family == "JC":
        return _JC_PRIOR
    if ms.family == "K2P":
        return _K2P_PRIOR[ms.domain]
    if ms.family == "K3ST":
        from ..evidence import _K3ST_PRIOR
        return _K3ST_PRIOR[ms.domain]
    from . import zoo
    if ms.family == "HKY":
        return zoo.HKY_PRIOR
    if ms.family == "GTRG4":
        return zoo.GTRG4_PRIOR
    return "model's declared prior (see evidence sub-certificates)"


def exact_route_refusal(ms):
    """Why the exact (R1-adequacy) and prior-predictive routes refuse a
    model BY NAME -- None when the label is one those routes emit.  Both
    routes run on the 4-state alphabet with the family's own class system
    (JC -> fold15, K2P -> d4-orbit36), so two labels the router otherwise
    serves at R1 are never emitted: a recoded label ('JC-SR4': the table
    would be the JC69 table of the recoded rows, mislabelled) and the K2P
    gate projection ('K2P-gate': the JC projection, ts/tv-blind, whose
    predictive class system is the JC fold15 system under the JC prior --
    the d4-orbit36 table and the D-mech prior string would describe an
    engine mode that never ran).  The verifier binds the certificate's
    model label to this law (gate V31)."""
    if ms.family not in ("JC", "K2P"):
        return None                       # other families: the route's own law
    if ms.recode:
        return (f"the exact adequacy routes run on the 4-state alphabet; the "
                f"recoded label {ms.name!r} is never emitted here (the prior "
                f"predictive conditions on no dataset, so there are no rows to "
                f"recode: pass model='JC69' -- the SR4-recoded rows' model IS "
                f"JC69 on the 4-state alphabet)")
    if ms.projection == "gate":
        return (f"the K2P gate projection {ms.name!r} is the JC projection "
                f"(ts/tv-blind; equals JC69 of the folded counts, Thm 4.3): its "
                f"predictive class system is the JC fold15 system under the JC "
                f"prior, so the label is never emitted here (pass model='JC69' "
                f"for that check, or model='K2P' for the D4-orbit table)")
    return None


# --------------------------------------------------------- class systems

def _jc_class_system():
    """15 fold classes; multiplicity = injective-assignment count."""
    classes = [{"label": lab, "multiplicity": fold_multiplicity(lab),
                "representative": fold_representative(lab)}
               for lab in FOLD_LABELS]
    assert sum(c["multiplicity"] for c in classes) == 256
    return {"name": "fold15",
            "compression": "fold-class",
            "sufficient_for": "base-symmetric models (JC69/Neyman)",
            "classes": classes}


def _k2p_class_system():
    """36 D4-orbit classes (the u36 K2P sufficient statistic), built via
    the pinned R1 engine's orbit map (read-only)."""
    from . import r1 as l1
    orbits = {}
    for pat in ("".join(p) for p in product(_ACGT, repeat=4)):
        (rep,) = l1.u36_from_raw_counts({pat: 1}).keys()
        orbits.setdefault(rep, []).append(pat)
    # representative = lexicographically first ACTUAL member of the orbit
    # (never decode the engine's rep tuple: its alphabet is A,G,C,T --
    # purine-first -- not ACGT; the source module's gates caught exactly
    # this, breaking the sum identity at 1.2178)
    classes = [{"label": sorted(members)[0],
                "multiplicity": len(members),
                "representative": sorted(members)[0],
                "_rep_tuple": rep}
               for rep, members in sorted(orbits.items())]
    assert len(classes) == 36
    assert sum(c["multiplicity"] for c in classes) == 256
    return {"name": "d4-orbit36",
            "compression": "d4-orbit",
            "sufficient_for": "K2P (ts/tv models with the D4 symmetry)",
            "classes": classes}


def _class_counts(ds, topology, system):
    """Observed count per class, in the CHERRY (post-permutation) frame --
    the frame in which class labels are quoted."""
    perm = TOPO_PERM[topology]
    if system["name"] == "fold15":
        fc = ds.fold_counts(perm)
        return {c["label"]: int(fc.get(c["label"], 0))
                for c in system["classes"]}
    from . import r1 as l1
    u36 = l1.u36_from_raw_counts(ds.raw_pattern_counts(perm))
    return {c["label"]: int(u36.get(c["_rep_tuple"], 0))
            for c in system["classes"]}


def _ds_plus_class(ds, topology, system, class_entry):
    """Dataset with ONE extra site of the given class.  The added site is
    the class representative expressed in the INPUT frame (inverse of the
    topology permutation), so that px.evidence(..., topology) sees the
    representative in the cherry frame."""
    perm = TOPO_PERM[topology]
    rep = class_entry["representative"]
    inp = [None] * 4
    for i in range(4):
        inp[perm[i]] = rep[i]
    rep_input = "".join(inp)
    if system["name"] == "fold15":
        counts = dict(ds.fold_counts((0, 1, 2, 3)))
        lab = fold_label(rep_input)
        counts[lab] = counts.get(lab, 0) + 1
        return Dataset.from_counts(counts, taxa=ds.taxa)
    counts = dict(ds.raw_pattern_counts((0, 1, 2, 3)))
    counts[rep_input] = counts.get(rep_input, 0) + 1
    return Dataset.from_counts(counts, taxa=ds.taxa)


def _base_dataset(ds, system):
    """Reduce the input dataset to the class-system sufficient counts in
    the INPUT frame (so all evidence calls share one canonical form)."""
    if system["name"] == "fold15":
        return Dataset.from_counts(ds.fold_counts((0, 1, 2, 3)),
                                   taxa=ds.taxa)
    return Dataset.from_counts(ds.raw_pattern_counts((0, 1, 2, 3)),
                               taxa=ds.taxa)



def noise_scale_note(rows, N):
    """The fold-class routes' sampling-noise statement: a chi-square SCALE
    (never an expectation) for D on data truly from the model -- (K-1)/(2N)
    with K between the classes observed nonzero and the class count -- as
    a range; D well above its top signals misfit, D near or inside it does
    not.  (The posterior-fitted predictive and the sparse classes at quartet
    scale put E[D] itself outside any closed form: the range is the honest
    statement.)"""
    k_nz = sum(1 for r in rows if r["n"])
    k_all = len(rows)
    lo = max(k_nz - 1, 0) / (2.0 * N)
    hi = max(k_all - 1, 0) / (2.0 * N)
    return ("D >= 0 always; sampling-noise SCALE for data truly from the model (chi-square heuristic, for scale only, "
            "not an expectation: the predictive is posterior-fitted and the classes are sparse): (K-1)/(2N) with K "
            "between the %d classes observed nonzero and the %d classes of the system = %.6f .. %.6f nats/site here; "
            "D well above the top of that range signals misfit, D near or inside it does not -- calibrate a verdict "
            "against model-true replicates (simulate under the model and re-run this check)" % (k_nz, k_all, lo, hi))


SITE_PATTERN_NOISE_NOTE = (
    "D >= 0 always; NO analytic noise floor is printed for the site-pattern statistic (256 sparse pattern classes at "
    "quartet scale, a posterior-fitted predictive: the chi-square heuristic does not apply -- it under-states the "
    "model-true D severalfold); calibrate D against model-true replicates (simulate under the model and re-run this "
    "check), or read the exact routes' fold-class D (register='R1' / 'R2'), whose note carries a noise scale; "
    "float-class values also carry MC error (see mc_se)")


# ----------------------------------------------------- discrepancy scalar

def _discrepancy_exact(rows, N):
    """Exact backing ratio  exp(N*D) = prod (n_k/N)^{n_k} / prod p_k^{n_k}
    (a positive Fraction) + float views."""
    ratio = Fraction(1)
    for r in rows:
        n = r["n"]
        if n:
            ratio *= (Fraction(n, N) / r["_p_frac"]) ** n
    D = log_fraction(ratio) / N
    sat = Fraction(1)
    for r in rows:
        if r["n"]:
            sat *= Fraction(r["n"], N) ** r["n"]
    sat_ll = -log_fraction(sat) / N
    return {
        "name": DISCREPANCY_NAME,
        "D_nats_per_site": D,
        "predictive_logloss_per_site": sat_ll + D,
        "saturated_logloss_per_site": sat_ll,
        "exact_backing_exp_N_D": {"num": str(ratio.numerator),
                                  "den": str(ratio.denominator)},
        "noise_floor_note": noise_scale_note(rows, N),
        "tie_to_J3": (
            "saturated reference = the J3 sup ceiling (lanes.saturated / "
            "px.grade_model) applied to the CLASS counts: "
            "sup_p prod p_k^{n_k} = prod (n_k/N)^{n_k}.  J3 gaps the "
            "EVIDENCE against this reference; D gaps the ONE-NEW-SITE "
            "predictive against it.  Same convention, common footing."),
    }


def _discrepancy_float(rows, N):
    ln_ratio = 0.0
    sat_ll = 0.0
    for r in rows:
        n = r["n"]
        if n:
            f = n / N
            ln_ratio += n * (log(f) - log(r["predictive"]["float"]))
            sat_ll -= n * log(f)
    D = ln_ratio / N
    return {
        "name": DISCREPANCY_NAME,
        "D_nats_per_site": D,
        "predictive_logloss_per_site": sat_ll / N + D,
        "saturated_logloss_per_site": sat_ll / N,
        "exact_backing_exp_N_D": None,
        "float_class": True,
        "noise_floor_note": SITE_PATTERN_NOISE_NOTE,
        "tie_to_J3": (
            "saturated reference = the J3 sup ceiling applied to the "
            "class counts (same convention as the exact route)."),
    }


# ------------------------------------------------------------ exact route

def _subcert_digest(rep):
    c = rep.certificate
    return {"register": rep.register,
            "value": {"num": str(rep.value.numerator),
                      "den": str(rep.value.denominator)},
            "logZ": rep.logZ,
            "denominator_bound": c.get("denominator_bound"),
            "engine": {k: c.get("engine", {}).get(k)
                       for k in ("lane", "mode", "sha256", "path")
                       if c.get("engine", {}).get(k) is not None},
            "wall_seconds": c.get("wall_seconds")}


def _eval_cache_path(cache_dir, counts, topology, model_name):
    body = "\n".join(f"{k}\t{int(v)}" for k, v in sorted(counts.items())
                     if int(v))
    h = hashlib.sha256(("adequacy/evcache/v1\n%s\n%s\n%s"
                        % (model_name, topology, body)).encode())
    return os.path.join(cache_dir, h.hexdigest() + ".json")


def _eval_counts_task(args):
    """Picklable worker: one exact evidence evaluation.
    args = (key, counts_input_frame, taxa, topology, model_name,
    cache_dir).  With cache_dir set, the exact result is written to disk
    on completion and reused on re-runs (a crash after the pool finishes
    can then never lose the compute — lesson from the first trnaq run)."""
    from ..evidence import evidence
    key, counts, taxa, topology, model_name, cache_dir = args
    cpath = None
    if cache_dir:
        cpath = _eval_cache_path(cache_dir, counts, topology, model_name)
        if os.path.exists(cpath):
            c = json.load(open(cpath))
            return key, c["num"], c["den"], c["digest"]
    ds = Dataset.from_counts(counts, taxa=taxa)
    rep = evidence(ds, topology=topology, model=model_name, register="R1")
    num, den = str(rep.value.numerator), str(rep.value.denominator)
    dig = _subcert_digest(rep)
    if cpath:
        tmp = cpath + ".tmp.%d" % os.getpid()
        with open(tmp, "w") as f:
            json.dump({"num": num, "den": den, "digest": dig,
                       "model": model_name, "topology": topology,
                       "counts": {k: int(v) for k, v in counts.items()}},
                      f)
        os.replace(tmp, cpath)
    return key, num, den, dig


# the exact route's class systems: the model families whose declared
# sufficient-statistic classes are wired into the predictive chain and the
# verifier's family table (verify._ADEQ_SYSTEM_OF_FAMILY).  Every other R1
# family is refused BY NAME here: K3ST's sufficient statistic is the 64
# translation classes (lanes.k3st.sufficient_stats) and the K2P 36-class
# D4 fold is NOT sufficient for it (the sum identity fails), so applying
# it would be an inconsistent predictive -- never an assertion at the end
# of 37 exact evaluations.
_EXACT_ADEQUACY_FAMILIES = ("JC", "K2P")


def _k3st_adequacy_refusal(ms, register):
    """The ONE by-name refusal of K3ST at the adequacy front door, on
    every register ('auto' / 'R1' / 'R2' / 'R3'): the reason names the 64
    translation-class sufficient statistic that is not wired into the
    predictive chain (the K2P 36-class fold is not sufficient for K3ST,
    the R2 route's sixteen enclosures serve JC69 only, and no R3 adequacy
    estimator ships for the family); the unlock names what wires it."""
    where = {"R2": "the certified (R2) route's sixteen stage-1 enclosures "
                   "serve the JC69 integrand only",
             "R3": "no labeled (R3) adequacy estimator ships for K3ST (the "
                   "float route covers " + ", ".join(r3_served_models()) + ")"}
    return RegisterUnavailable(
        f"adequacy is not served for {ms.name!r} on register {register!r}: "
        f"its sufficient statistic is the 64 translation classes "
        f"(lanes.k3st.sufficient_stats), and the predictive chain's class "
        f"systems are the JC 15-fold and the K2P 36 D4-orbit systems, "
        f"neither sufficient for K3ST (the predictive sum identity fails on "
        f"the 36-class fold); "
        + where.get(register, "the exact (R1) route has no K3ST class system"),
        "wire the 64 translation-class system (multiplicity 4 per class, "
        "prior volume (1/4)^5 on phys) into the exact route and the "
        "verifier's family table; no R2 enclosure and no R3 adequacy "
        "estimator ships for K3ST either")


def _exact_adequacy_refusal(ms):
    """The by-name refusal for an R1-routable family the exact adequacy
    chain does not serve (None when it does)."""
    if ms.family in _EXACT_ADEQUACY_FAMILIES:
        return None
    if ms.family == "K3ST":
        return _k3st_adequacy_refusal(ms, "R1")
    return RegisterUnavailable(
        f"exact (R1) adequacy is not served for family {ms.family!r}: no "
        f"declared sufficient-statistic class system is wired for it",
        "use a family with a wired class system (JC69, K2P) or the R3 route")


def _exact_route(ds, topology, ms, notes, progress=None, workers=None,
                 cache_dir=None):
    refusal = _exact_adequacy_refusal(ms)
    if refusal is not None:
        raise refusal
    system = (_jc_class_system() if ms.family == "JC"
              else _k2p_class_system())
    if system["name"] == "d4-orbit36" and not ds.raw_available:
        raise ValueError(
            "K2P adequacy needs raw pattern counts (folded 15-class input "
            "is not sufficient for the D4-orbit classes); provide "
            "sequences or raw counts — no silent fallback (register law)")
    base = _base_dataset(ds, system)
    counts = _class_counts(base, topology, system)
    N = base.N
    if cache_dir:
        os.makedirs(cache_dir, exist_ok=True)

    base_counts = (base.fold_counts((0, 1, 2, 3))
                   if system["name"] == "fold15"
                   else base.raw_pattern_counts((0, 1, 2, 3)))
    tasks = [("__data__", base_counts, base.taxa, topology, ms.name,
              cache_dir)]
    for c in system["classes"]:
        ds_k = _ds_plus_class(base, topology, system, c)
        ck = (ds_k.fold_counts((0, 1, 2, 3))
              if system["name"] == "fold15"
              else ds_k.raw_pattern_counts((0, 1, 2, 3)))
        tasks.append((c["label"], ck, base.taxa, topology, ms.name,
                      cache_dir))

    results = {}
    if workers and workers > 1:
        from . import _pool
        for key, num, den, dig in _pool.adequacy_results(tasks,
                                                         int(workers)):
            results[key] = (Fraction(int(num), int(den)), dig)
            if progress:
                progress(key, dig.get("wall_seconds"))
    else:
        for t in tasks:
            key, num, den, dig = _eval_counts_task(t)
            results[key] = (Fraction(int(num), int(den)), dig)
            if progress:
                progress(key, dig.get("wall_seconds"))

    Z0, rep0_digest = results["__data__"]
    rows, plus_digests, total = [], {}, Fraction(0)
    for c in system["classes"]:
        Zk, dig_k = results[c["label"]]
        p = c["multiplicity"] * Zk / Z0
        total += p
        n_k = counts[c["label"]]
        obs = Fraction(n_k, N)
        rows.append({
            "class": c["label"],
            "multiplicity": c["multiplicity"],
            "n": n_k,
            "observed_freq": _frac_field(obs),
            "predictive": _frac_field(p),
            "residual_pred_minus_obs": _frac_field(p - obs),
            "_p_frac": p,
        })
        plus_digests[c["label"]] = dig_k

    sum_ok = (total == 1)
    disc = _discrepancy_exact(rows, N)
    for r in rows:
        del r["_p_frac"]
    block = {
        "register": "R1-adequacy",
        "class_system": {k: system[k] for k in
                         ("name", "compression", "sufficient_for")},
        "n_classes": len(system["classes"]),
        "N": N,
        "table": rows,
        "predictive_sum_identity": {
            "statement": ("sum_k w_k * Z(n+e_k) == Z(n)  <=>  "
                          "sum_k p_pred(k) == 1, checked as an exact "
                          "Fraction identity"),
            "holds": bool(sum_ok),
            "sum": _frac_field(total),
        },
        "discrepancy": disc,
        "evidence_subcerts": {"Z_data": rep0_digest,
                              "Z_plus_class": plus_digests},
        "notes": notes,
    }
    if not sum_ok:                                    # pragma: no cover
        raise AssertionError(
            "predictive sum identity FAILED (sum = %s); refusing to emit "
            "a certificate for an inconsistent predictive" % total)
    return block


# ------------------------------------------------- R3 route (labeled float)

def _per_site_probs(cols, s, pi, t, rates_cat):
    """Per-site pattern probabilities (n_draws, S) — the un-logged,
    un-summed core of zoo._loglik_batch (same eigendecomposition helper,
    read-only import)."""
    import numpy as np
    from .zoo import _eigen
    n, ncat = rates_cat.shape
    lam, Vl, Vr = _eigen(s, pi)
    site = np.zeros((n, cols.shape[0]))
    for k in range(ncat):
        tr = t * rates_cat[:, k][:, None]
        P = np.empty((n, 5, 4, 4))
        for e in range(5):
            E = np.exp(lam * tr[:, e][:, None])
            P[:, e] = (Vl * E[:, None, :]) @ Vr
        v3 = P[:, 2][:, :, cols[:, 2]]
        v4 = P[:, 3][:, :, cols[:, 3]]
        Bt = np.einsum("nab,nbs->nas", P[:, 4], v3 * v4)
        v1 = P[:, 0][:, :, cols[:, 0]]
        v2 = P[:, 1][:, :, cols[:, 1]]
        site += np.einsum("na,nas,nas,nas->ns", pi, v1, v2, Bt)
    return site / ncat


def _r3_params(ms, U):
    """Unit-cube draws -> (s, pi, t, rates_cat) under the model's DECLARED
    prior transforms (zoo conventions; JC = GTR(equal s, pi=1/4), ncat=1,
    t = -(3/4) ln u — the same Exp(4/3) package-standard branch prior as R1 JC)."""
    import numpy as np
    from . import zoo
    n = U.shape[0]
    if ms.family == "HKY":
        t, kappa, pi = zoo.hky_params_from_u(U)
        return zoo._kappa_to_s(kappa), pi, t, np.ones((n, 1))
    if ms.family == "GTRG4":
        t, s, pi, alpha = zoo.gtrg4_params_from_u(U)
        return s, pi, t, zoo.yang_mean_rates(alpha, zoo.NCAT)
    if ms.family == "JC":
        t = zoo.branch_from_u(U)
        return (np.ones((n, 6)), np.full((n, 4), 0.25), t,
                np.ones((n, 1)))
    raise NotImplementedError(
        f"adequacy-r3 for family {ms.family!r} "
        f"('{ms.family.lower()}-r3-adequacy'): no declared cube prior "
        f"transform wired here")


_R3_DIMS = {"HKY": 9, "GTRG4": 14, "JC": 5}
# the MODEL NAMES the labeled route serves, as every certificate and refusal
# prints them (a refusal names models, never family codes)
_R3_MODEL_NAMES = {"HKY": "HKY85", "GTRG4": "GTR+Gamma4-Yang (model 'GTR+G4-Yang')", "JC": "JC69"}


def r3_served_models():
    """The labeled (R3) adequacy route's served models, by printed name."""
    return [_R3_MODEL_NAMES[k] for k in sorted(_R3_DIMS)]


def _colsum_pairwise(M):
    """Column sums of an (n, P) float array by numpy's PAIRWISE summation
    (np.sum over a C-contiguous 1-D copy of each column: unrolled blocks,
    then a binary tree -- rounding error O(u log2 n) on positive terms).
    numpy reduces axis 0 of a C-ordered array SEQUENTIALLY (error O(u n));
    the verifier's reproduction bound (SPEC 'The float law', F1) is derived
    from the pairwise depth, so every sum over the draws goes through here
    or through a 1-D np.sum."""
    import numpy as np
    M = np.asarray(M, dtype=float)
    return np.array([float(np.sum(np.ascontiguousarray(M[:, j]))) for j in range(M.shape[1])], dtype=float)


def _r3_route(ds, topology, ms, budget, seed, notes):
    import numpy as np
    from ..router import check_r3_budget, R3_ADEQUACY_ESS_MIN
    # the shared R3 budget ceiling AND the adequacy route's own FLOOR
    # (router.R3_BUDGET_MIN['adequacy']), refused BY NAME before any draw on
    # EVERY path that lands here (register='R3' or 'auto' alike)
    budget = check_r3_budget(budget, "adequacy")
    if not ds.raw_available:
        raise ValueError(
            "R3 adequacy needs raw pattern counts (site-pattern "
            "compression is the zoo models' declared sufficient "
            "statistic); folded input refused — no silent fallback")
    if ms.family == "K3ST":
        raise _k3st_adequacy_refusal(ms, "R3")
    if ms.family not in _R3_DIMS:
        raise RegisterUnavailable(
            f"no labeled (R3) adequacy estimator ships for family "
            f"{ms.family!r} ({ms.name!r}): the float route's declared cube "
            f"prior transforms cover {r3_served_models()} only",
            "use one of those models on the R3 route, or a family with a "
            "wired class system (JC69, K2P) on the exact route")
    perm = TOPO_PERM[topology]
    obs = dict(sorted(ds.raw_pattern_counts(perm).items()))
    pats = list(obs)
    N = sum(obs.values())
    cols = np.array([[_B[c] for c in p] for p in pats])

    rng = np.random.default_rng(seed)
    U = rng.random((int(budget), _R3_DIMS[ms.family]))
    s, pi, t, rc = _r3_params(ms, U)

    chunk = 2048
    site = np.empty((U.shape[0], len(pats)))
    for i in range(0, U.shape[0], chunk):
        site[i:i + chunk] = _per_site_probs(
            cols, s[i:i + chunk], pi[i:i + chunk], t[i:i + chunk],
            rc[i:i + chunk])
    site = np.maximum(site, 1e-300)
    wts = np.array([obs[p] for p in pats], dtype=float)
    ll = (np.log(site) * wts[None, :]).sum(axis=1)
    w = np.exp(ll - ll.max())
    wsum = w.sum()
    ess = float(wsum ** 2 / (w ** 2).sum())

    # the column sums over the draws reduced PAIRWISE (_colsum_pairwise:
    # numpy's 1-D sum over a contiguous copy of each column), never by an
    # axis-0 reduction (sequential: rounding error linear in the budget) --
    # the verifier's law F1 derives its reproduction bound from the pairwise
    # depth ceil(log2 n) + c1, logarithmic in the budget
    phat = _colsum_pairwise(w[:, None] * site) / wsum          # observed pats
    se = np.sqrt(_colsum_pairwise(w[:, None] ** 2 * (site - phat[None, :]) ** 2)) / wsum
    unseen = 1.0 - phat.sum()
    unseen_draws = 1.0 - site.sum(axis=1)
    unseen_se = float(np.sqrt((w ** 2 * (unseen_draws - unseen) ** 2)
                              .sum()) / wsum)

    rows = []
    for j, p in enumerate(pats):
        rows.append({
            "class": p, "multiplicity": 1, "n": int(obs[p]),
            "observed_freq": {"float": obs[p] / N},
            "predictive": {"float": float(phat[j]),
                           "mc_se": float(se[j])},
            "residual_pred_minus_obs": {"float": float(phat[j])
                                        - obs[p] / N},
        })
    rows.append({
        "class": "(unseen: all %d unobserved raw patterns)"
                 % (256 - len(pats)),
        "multiplicity": 256 - len(pats), "n": 0,
        "observed_freq": {"float": 0.0},
        "predictive": {"float": float(unseen), "mc_se": unseen_se},
        "residual_pred_minus_obs": {"float": float(unseen)},
    })

    # fold-class VIEW (a valid grouping for any model; comparable to the
    # exact JC table and keyed by the SAME fold labels as px.grade_model's
    # class tables).  Unseen mass cannot be attributed to fold classes
    # from observed-pattern draws alone, so the view carries the unseen
    # row separately and is labeled a view, not a class system.
    fold_view = {}
    for j, p in enumerate(pats):
        lab = fold_label(p)
        fv = fold_view.setdefault(lab, {"n": 0, "predictive_float": 0.0})
        fv["n"] += int(obs[p])
        fv["predictive_float"] += float(phat[j])

    disc = _discrepancy_float(rows, N)
    return {
        "register": "R3-adequacy",
        "float_class": True,
        "class_system": {"name": "site-pattern",
                         "compression": "site-pattern",
                         "sufficient_for": ("any quartet model (the zoo "
                                            "adequacy-hook statistic)")},
        "n_classes": len(rows),
        "N": N,
        "table": rows,
        "fold_class_view": {"rows": fold_view,
                            "unseen_mass_float": float(unseen),
                            "note": "grouping VIEW of the site-pattern "
                                    "table, not a sufficient-stat claim"},
        "predictive_sum_identity": {
            "statement": ("per-draw identity sum_patterns P_theta = 1 "
                          "holds analytically; table rows + unseen row "
                          "sum to 1 up to float rounding"),
            "holds": bool(abs(phat.sum() + unseen - 1.0) < 1e-9),
            "sum": {"float": float(phat.sum() + unseen)},
        },
        "discrepancy": disc,
        "estimator": {"method": R3_ESTIMATOR_METHOD,
                      "budget": int(budget), "seed": int(seed),
                      "ess": ess,
                      "warning": R3_ESTIMATOR_WARNING},
        # the labeled route is package code (no vendored engine file): its
        # sha-bound engine identity is this module's own pin (adequacy_lane
        # in lanes/_pins.py), resolved by the verifier from the pin table
        "engine": dict(engine_id("adequacy_lane"),
                       lane="phyloexact.lanes.adequacy (labeled R3 route: "
                            "self-normalized importance sampling)",
                       mode="r3-adequacy"),
        # the EFFECTIVE-draw law: a pass whose Kish ESS lies below
        # router.R3_ADEQUACY_ESS_MIN says so BY NAME (the verifier holds the
        # flag to the number); the table is still the pass's honest output
        "notes": notes + ([f"low effective sample size: the importance pass kept ess = {ess:.3g} effective draws of "
                           f"{int(budget)}, below router.R3_ADEQUACY_ESS_MIN = {R3_ADEQUACY_ESS_MIN:g}; the predictive "
                           "table's MC standard errors are NOT converged -- raise the budget (a pass up to the verifier's "
                           "reproduction ceiling verify.RECOMPUTE_ADEQUACY_BUDGET_MAX reproduces under its default mode; the route draws branch "
                           "lengths from the PRIOR, so at a hundred sites and more the effective sample stays small at any "
                           "budget: read the table as indicative there)"] if float(ess) < float(R3_ADEQUACY_ESS_MIN) else []),
    }


# ----------------------------------------- R2 route (certified bounds)

def _frac_pair(lo, hi):
    """Exact-rational bounds + outward-rounded float views (probabilities
    and residuals: Fraction -> float is correctly rounded, then one ulp
    outward; both directions self-checked in exact arithmetic)."""
    import math
    flo = math.nextafter(float(lo), -math.inf)
    fhi = math.nextafter(float(hi), math.inf)
    if not (Fraction(flo) <= lo and Fraction(fhi) >= hi):   # pragma: no cover
        raise AssertionError("outward float view failed its exact self-check")
    return {"lo": {"num": str(lo.numerator), "den": str(lo.denominator)},
            "hi": {"num": str(hi.numerator), "den": str(hi.denominator)},
            "lo_float": flo, "hi_float": fhi}


def ln_bounds_float(lo, hi, scale=1):
    """Outward-rounded float views of [ln(lo)/scale, ln(hi)/scale] for
    positive Fractions lo <= hi, through arb balls of the logs at
    R2_LOG_PREC bits: the lower view is one ulp below the ball's lower
    bound, the upper one ulp above its upper bound, each self-checked by
    a certain arb comparison.  ln(1) is returned as an exact 0.0.  Needs
    python-flint (the R2 route requires it)."""
    import math
    from flint import arb, fmpq, ctx
    if not (0 < lo <= hi):
        raise ValueError("ln_bounds_float needs 0 < lo <= hi")
    saved = ctx.prec
    try:
        ctx.prec = R2_LOG_PREC
        out = []
        for q, direction in ((lo, -1), (hi, +1)):
            if q == 1:
                out.append(0.0)
                continue
            ball = arb(fmpq(q.numerator, q.denominator)).log() / int(scale)
            bound = ball.lower() if direction < 0 else ball.upper()
            f = math.nextafter(float(bound),
                               -math.inf if direction < 0 else math.inf)
            okc = (arb(f) <= bound) if direction < 0 else (arb(f) >= bound)
            if not okc:                                    # pragma: no cover
                raise AssertionError("outward log view failed its arb "
                                     "self-check")
            out.append(f)
    finally:
        ctx.prec = saved
    return out[0], out[1]


def r2_bounds_from_legs(system, counts, N, Z0, Zk):
    """The R2 interval arithmetic (module docstring), exact Fractions in
    and out.  Z0 = (lo, hi) for Z(n); Zk[label] = (lo, hi) for Z(n+e_k).
    Every lower endpoint must be positive.  Returns the per-class raw and
    sharpened bounds, the residual bounds, the sum bounds, and the
    discrepancy backing bounds; raises AssertionError when the legs are
    inconsistent with the sum identity (1 outside [sum lo, sum hi]).
    Shared by the route and by px.verify_certificate, which recomputes
    every certificate entry through it from the embedded legs."""
    Z0_lo, Z0_hi = Z0
    if not (0 < Z0_lo <= Z0_hi):
        raise AssertionError("Z(n) enclosure must have 0 < lo <= hi")
    raw = {}
    for c in system["classes"]:
        lab, w = c["label"], c["multiplicity"]
        lo_k, hi_k = Zk[lab]
        if not (0 < lo_k <= hi_k):
            raise AssertionError(f"Z(n+e_{lab}) enclosure must have "
                                 f"0 < lo <= hi")
        raw[lab] = (w * lo_k / Z0_hi, w * hi_k / Z0_lo)
    S_lo = sum((v[0] for v in raw.values()), Fraction(0))
    S_hi = sum((v[1] for v in raw.values()), Fraction(0))
    if not (S_lo <= 1 <= S_hi):
        raise AssertionError(
            "predictive sum identity INCONSISTENT with the leg enclosures: "
            "1 is outside [sum_k lo_k, sum_k hi_k] = [%s, %s]; refusing to "
            "emit a certificate" % (float(S_lo), float(S_hi)))
    sharp, resid = {}, {}
    for lab, (lo_k, hi_k) in raw.items():
        lo_s = max(lo_k, 1 - (S_hi - hi_k))
        hi_s = min(hi_k, 1 - (S_lo - lo_k))
        if not (lo_s <= hi_s):                            # pragma: no cover
            raise AssertionError("sharpened bounds crossed")
        sharp[lab] = (lo_s, hi_s)
        obs = Fraction(counts[lab], N)
        resid[lab] = (lo_s - obs, hi_s - obs)
    sat = Fraction(1)
    P_lo = Fraction(1)
    P_hi = Fraction(1)
    for lab, n in counts.items():
        if n:
            sat *= Fraction(n, N) ** n
            P_lo *= sharp[lab][0] ** n
            P_hi *= sharp[lab][1] ** n
    ratio_lo, ratio_hi = sat / P_hi, sat / P_lo
    gibbs = ratio_lo < 1
    if gibbs:
        ratio_lo = Fraction(1)
    return {"raw": raw, "sharp": sharp, "resid": resid,
            "sum": (S_lo, S_hi), "sat": sat, "P": (P_lo, P_hi),
            "ratio": (ratio_lo, ratio_hi), "gibbs_floor_applied": gibbs}


def _leg_bounds(leg_cert):
    enc = leg_cert["enclosure"]
    return Fraction(enc["Z_lo"]), Fraction(enc["Z_hi"])


def _r2_scope_check(ds, topology, ms, stats):
    """Refusals by name for the R2 adequacy route (JC69 quartets only,
    then the router's own stage-1 gates for the data and for its
    one-site-larger legs)."""
    if ms.family != "JC" or ms.recode:
        raise RegisterUnavailable(
            f"R2 adequacy is built for JC69 quartets only (the sixteen "
            f"evidence legs go through the stage-1 tensor Gauss-Legendre "
            f"enclosure of the JC polynomial integrand); model {ms.name!r} "
            f"has no certified enclosure of its predictive class system"
            + (" (SR4-recoded input is not routed here: recode the rows "
               "yourself and pass model='JC69')" if ms.recode else ""),
            "model='JC69' for certified bounds; register='R1' inside the "
            "exact envelope or register='R3' (labeled float) otherwise")
    if ds.n_taxa != 4:
        raise RegisterUnavailable(
            f"R2 adequacy is quartet-only (n_taxa={ds.n_taxa})",
            "a four-taxon dataset")
    for st, what in ((stats, "the data"),
                     (stats._replace(N=stats.N + 1),
                      "the one-site-larger legs Z(n+e_k)")):
        dec = route(ms, st, "R2", CAPABILITIES)
        if isinstance(dec, RegisterUnavailable):
            raise RegisterUnavailable(
                f"R2 adequacy refused for {what}: {dec.reason}", dec.unlock)


def _r2_leg_cache_path(cache_dir, ds_leg, topology, prec):
    """Per-leg checkpoint path: sha256 of model | topology | prec | the
    leg's canonical fold counts (a leg is one stage-1 enclosure; the
    checkpoint is its full R2 certificate, verified again on reuse)."""
    body = "\n".join(f"{k}\t{int(v)}" for k, v in
                     sorted(ds_leg.fold_counts((0, 1, 2, 3)).items())
                     if int(v))
    h = hashlib.sha256(("adequacy/r2legcache/v1\nJC69\n%s\nprec=%d\n%s"
                        % (topology, int(prec), body)).encode())
    return os.path.join(cache_dir, h.hexdigest() + ".json")


def _r2_route(ds, topology, ms, stats, notes, prec=128, procs=None,
              progress=None, cache_dir=None):
    """Certified interval bounds on the J5 statistics (JC69 quartets):
    sixteen stage-1 enclosures through px.evidence(register='R2'), then
    the interval arithmetic of r2_bounds_from_legs.  With ``cache_dir``
    every completed leg certificate is checkpointed on disk (keyed by
    model | topology | prec | the leg's counts) and reused on a re-run
    after an interruption -- the same crash safety the exact route's
    per-evidence cache gives."""
    from ..evidence import evidence
    from ..router import check_r2_prec
    prec = check_r2_prec(prec)      # the shared R2 precision ceiling, BEFORE any leg
    _r2_scope_check(ds, topology, ms, stats)
    system = _jc_class_system()
    base = _base_dataset(ds, system)
    counts = _class_counts(base, topology, system)
    N = base.N
    t0 = time.time()
    if cache_dir:
        os.makedirs(cache_dir, exist_ok=True)

    def _leg(ds_leg, label):
        cpath = None
        if cache_dir:
            cpath = _r2_leg_cache_path(cache_dir, ds_leg, topology, prec)
            if os.path.exists(cpath):
                c = json.load(open(cpath))
                if c.get("dataset_sha256") == ds_leg.sha256 \
                        and c.get("register") == "R2" \
                        and c.get("prec_bits") == prec:
                    if progress:
                        progress(label, c.get("wall_seconds"))
                    return c
        rep = evidence(ds_leg, topology=topology, model=ms.name,
                       register="R2", prec=prec, procs=procs)
        c = rep.certificate
        if rep.register != "R2" or c.get("one_sided") \
                or not (Fraction(c["enclosure"]["Z_lo"]) > 0):
            raise RegisterUnavailable(
                f"R2 adequacy needs every leg two-sided with a positive "
                f"certified lower endpoint; leg {label!r} delivered "
                f"{rep.register} at prec={prec} bits (the ratio bounds "
                f"would have no finite upper endpoint)",
                f"a higher arb precision (prec > {prec})")
        if cpath:
            tmp = cpath + ".tmp.%d" % os.getpid()
            with open(tmp, "w") as f:
                json.dump(c, f)
            os.replace(tmp, cpath)
        if progress:
            progress(label, c.get("wall_seconds"))
        return c

    leg0 = _leg(base, "__data__")
    legs = {}
    for c in system["classes"]:
        legs[c["label"]] = _leg(_ds_plus_class(base, topology, system, c),
                                c["label"])

    Z0 = _leg_bounds(leg0)
    Zk = {lab: _leg_bounds(lc) for lab, lc in legs.items()}
    b = r2_bounds_from_legs(system, counts, N, Z0, Zk)

    rows = []
    for c in system["classes"]:
        lab = c["label"]
        obs = Fraction(counts[lab], N)
        raw_lo, raw_hi = b["raw"][lab]
        pf = _frac_pair(*b["sharp"][lab])
        pf["ratio_bounds"] = {
            "lo": {"num": str(raw_lo.numerator), "den": str(raw_lo.denominator)},
            "hi": {"num": str(raw_hi.numerator), "den": str(raw_hi.denominator)},
            "note": "w_k Z(n+e_k) / Z(n) before the sum-identity sharpening"}
        rows.append({
            "class": lab,
            "multiplicity": c["multiplicity"],
            "n": counts[lab],
            "observed_freq": _frac_field(obs),
            "predictive": pf,
            "residual_pred_minus_obs": _frac_pair(*b["resid"][lab]),
        })
    S_lo, S_hi = b["sum"]
    ratio_lo, ratio_hi = b["ratio"]
    P_lo, P_hi = b["P"]
    sat = b["sat"]
    D_lo, D_hi = ln_bounds_float(ratio_lo, ratio_hi, N)
    # predictive log-loss per site = -(1/N) ln prod p_k^{n_k}: monotone in
    # the products, so its bounds come from P_hi (lower) and P_lo (upper)
    ll_lo = -ln_bounds_float(P_hi, P_hi, N)[1]
    ll_hi = -ln_bounds_float(P_lo, P_lo, N)[0]
    sat_lo, sat_hi = ln_bounds_float(sat, sat, N)
    n_nonzero = sum(1 for r in rows if r["n"])
    disc = {
        "name": DISCREPANCY_NAME,
        "D_lo_nats_per_site": D_lo,
        "D_hi_nats_per_site": D_hi,
        "predictive_logloss_lo_per_site": ll_lo,
        "predictive_logloss_hi_per_site": ll_hi,
        "saturated_logloss_per_site": {"lo_float": -sat_hi,
                                       "hi_float": -sat_lo,
                                       "exact_backing_prod_freq_pow_n":
                                       {"num": str(sat.numerator),
                                        "den": str(sat.denominator)}},
        "exact_backing_exp_N_D": {
            "lo": {"num": str(ratio_lo.numerator),
                   "den": str(ratio_lo.denominator)},
            "hi": {"num": str(ratio_hi.numerator),
                   "den": str(ratio_hi.denominator)}},
        "exact_backing_prod_p_pow_n": {
            "lo": {"num": str(P_lo.numerator), "den": str(P_lo.denominator)},
            "hi": {"num": str(P_hi.numerator), "den": str(P_hi.denominator)}},
        "gibbs_floor_applied": bool(b["gibbs_floor_applied"]),
        "float_view_law": R2_FLOAT_VIEW_LAW,
        "noise_floor_note": noise_scale_note(rows, N),
        "tie_to_J3": (
            "saturated reference = the J3 sup ceiling (lanes.saturated / "
            "px.grade_model) applied to the CLASS counts: "
            "sup_p prod p_k^{n_k} = prod (n_k/N)^{n_k}.  J3 gaps the "
            "EVIDENCE against this reference; D gaps the ONE-NEW-SITE "
            "predictive against it.  Same convention, common footing."),
    }
    enc0 = leg0["engine"]
    notes = list(notes) + [
        f"R2 route: sixteen stage-1 enclosures (Z(n) and the fifteen "
        f"Z(n+e_k)) at prec={prec} bits; bounds propagated by outward "
        f"interval arithmetic and sharpened by the exact sum identity; "
        f"the exact R1 values are contained by construction "
        f"(gate V30 checks this against the exact route)"]
    return {
        "register": "R2-adequacy",
        "certified_statement": R2_CERTIFIED_STATEMENT,
        "class_system": {k: system[k] for k in
                         ("name", "compression", "sufficient_for")},
        "n_classes": len(system["classes"]),
        "N": N,
        "table": rows,
        "predictive_sum_identity": {
            "statement": R2_SUM_IDENTITY_STATEMENT,
            "holds": True,
            "sum_bounds": _frac_pair(S_lo, S_hi),
        },
        "discrepancy": disc,
        "enclosure_legs": {"Z_data": leg0, "Z_plus_class": legs},
        "enclosure": {
            "legs": 1 + len(legs),
            "prec_bits": prec,
            "gl_nodes_per_axis": {"Z_data":
                                  leg0["node_count"]["gl_nodes_per_axis"],
                                  "Z_plus_class":
                                  legs[system["classes"][0]["label"]]
                                  ["node_count"]["gl_nodes_per_axis"]},
            "engine": {k: enc0.get(k) for k in
                       ("lane", "stage", "sha256", "path")},
            "rigor_doc": leg0["rigor_doc"],
            "method": leg0["method"],
            "wall_seconds": round(time.time() - t0, 3),
        },
        "notes": notes,
    }


# ------------------------------------------------------------- front door

def check_adequacy(data, topology="12|34", model="JC69", register="auto",
                   budget=None, seed=None, taxa=None, progress=None,
                   workers=None, cache_dir=None, prec=128, procs=None):
    """Exact/certified posterior-predictive model checking on the model's
    pattern sufficient statistics (MODELS.md contract point 4).

    data     : px.Dataset, OR a mapping of counts (fold labels or raw
               'ACGT' quadruples), OR a fasta path.
    topology : quartet key '12|34' | '13|24' | '14|23'.
    model    : any px model name.  R1-routable with a wired class system
               (JC69, K2P in-envelope) -> exact route; zoo R3 models
               (HKY85, GTR+G4-Yang) -> LABELED float route; K3ST is
               refused BY NAME on every register (its 64 translation-
               class sufficient statistic is not wired into the
               predictive chain; the refusal names the unlock).
    register : 'auto' (R1 first, labeled R3 fallback with the refusal
               reason recorded; never spends R2 unasked) | 'R1' | 'R2'
               (certified interval bounds, JC69 quartets only -- refused
               by name outside that scope) | 'R3'.
    budget, seed : R3 route only (importance-sampling draws; defaults
               20000 and 0).  Passing either with register='R2' is
               refused by name (the certified route draws nothing).
    prec, procs : R2 route only -- arb working precision in bits and the
               worker count for the sixteen stage-1 enclosures (the
               Gauss-Legendre node count is never reduced: it is what
               makes the quadrature exact).  workers= with register='R2'
               is refused by name (procs= is that route's knob).
    progress : optional callback(label, wall_seconds) per evidence call
               (the exact route runs 1 + n_classes evidences).
    workers  : exact route only — parallelize the 1 + n_classes evidence
               evaluations over the lanes' shared persistent pool
               (lanes._pool; start-method neutral).  They are
               independent; the assembled Fractions are identical to
               the serial run.
    cache_dir: exact and R2 routes — per-evidence on-disk cache (exact
               route: num/den + sub-certificate digest, keyed by sha256
               of model|topology|canonical counts; R2 route: the full
               leg certificate, keyed by model|topology|prec|counts).
               Completed evaluations survive crashes and are reused on
               re-runs.

    Returns the adequacy certificate dict (SPEC base schema via
    certs.base_certificate + certs.adequacy_block): per-class residual
    table (exact Fractions on R1), the predictive-sum identity, the
    scalar discrepancy D (nats/site, exact backing on R1), evidence
    sub-certificates, and the register/certificate fields per the package register law.
    """
    t0 = time.time()
    if isinstance(data, Dataset):
        ds = data
    elif hasattr(data, "items"):
        ds = Dataset.from_counts(data, taxa=taxa)
    elif isinstance(data, str):
        ds = Dataset.from_fasta(data, taxa=taxa)
    else:
        raise TypeError("data must be a px.Dataset, a counts mapping, or "
                        "a fasta path")
    if topology not in TOPO_PERM:
        raise ValueError(f"topology must be one of {sorted(TOPO_PERM)}")
    if register not in ("auto", "R1", "R2", "R3"):
        raise ValueError("register must be 'auto', 'R1', 'R2', or 'R3'")

    ms = parse_model(model)
    stats = ds.stats(topology)
    notes = []

    if ms.family == "K3ST":
        # refused BY NAME on every register, before any route is entered
        # (the R2 route would otherwise answer 'JC69 quartets only' and the
        # R3 route a bare NotImplementedError; neither names the 64-class
        # reason or the unlock)
        raise _k3st_adequacy_refusal(ms, "R1" if register == "auto" else register)
    if register == "R2":
        passed = [k for k, v in (("budget", budget), ("seed", seed),
                                 ("workers", workers)) if v is not None]
        if passed:
            raise ValueError(
                f"{', '.join(passed)}= refused by name on the R2 adequacy "
                f"route: budget and seed belong to the labeled R3 route "
                f"(the certified route draws nothing) and workers to the "
                f"exact route (the sixteen enclosures take procs=); drop "
                f"them, or pass cache_dir= for per-leg checkpoints")
        block = _r2_route(ds, topology, ms, stats, notes, prec=prec,
                          procs=procs, progress=progress,
                          cache_dir=cache_dir)
    elif exact_route_refusal(ms) is not None:
        # a recoded label or the K2P gate projection: never emitted by the
        # exact route, and the labeled R3 route would run the JC / K2P zoo
        # kernel on the raw rows under the wrong label -- refused by name
        # on every register (the R2 route refuses them by its own law)
        raise ValueError(f"check_adequacy refuses {ms.name!r} by name: "
                         f"{exact_route_refusal(ms)}")
    elif register in ("auto", "R1"):
        # ONE call site, the SAME router decision every other door takes:
        # register='auto' consults the router's own 'auto' table (the CPU
        # exact JC69 lane's measured auto envelope router.JC_AUTO_ENVELOPE
        # included), so auto never silently embarks on the exact route where
        # px.evidence's auto would deliver the labeled estimate; the exact
        # route is taken only when the router's decision IS the exact
        # register (register='R1' forces it, or is refused by name)
        decision = route(ms, stats, register, CAPABILITIES)
        if not isinstance(decision, RegisterUnavailable):
            # an R1-routable family the exact chain does not serve is
            # refused here by name (K3ST), before any evidence is spent
            decision = _exact_adequacy_refusal(ms) or decision
        refused = isinstance(decision, RegisterUnavailable)
        if not refused and decision.register == "R1":
            block = _exact_route(ds, topology, ms, notes,
                                 progress=progress, workers=workers,
                                 cache_dir=cache_dir)
        elif register == "R1":
            raise decision
        elif ms.family not in _R3_DIMS:
            # no labeled R3 adequacy route exists for this family either, so
            # the EXACT register's own answer is the whole story: where auto
            # routed away from the exact lane (an estimate decision), the
            # exact register's refusal -- its wall and its unlock, by name --
            # is what the caller needs (never the estimate route's label, never
            # a bare NotImplementedError from the fallback; K3ST never reaches
            # here -- its refusal is the front door's)
            if not refused:
                exact = route(ms, stats, "R1", CAPABILITIES)
                if not isinstance(exact, RegisterUnavailable):
                    exact = _exact_adequacy_refusal(ms) or exact
                if isinstance(exact, RegisterUnavailable):
                    decision, refused = exact, True
            why = decision.reason if refused else "; ".join(decision.notes)
            raise RegisterUnavailable(
                f"{why}; and no R3 adequacy estimator ships for "
                f"family {ms.family!r} (the labeled float route covers "
                f"{r3_served_models()})",
                decision.unlock if refused else "register='R1' forces the exact adequacy route")
        else:
            if refused:
                notes.append("register='auto': R1 unavailable for %s here "
                             "(%s); LABELED float R3 route used" %
                             (ms.name, decision.reason))
            else:
                # the router's auto decision is NOT the exact register here
                # (outside the measured auto envelope, or an enclosure /
                # estimate route): its route note is carried verbatim and
                # the labeled R3 adequacy route is used -- auto never spends
                # the exact route (1 + n_classes exact evidences) where ONE
                # exact evidence is already outside the envelope, and never
                # spends R2 unasked
                notes.extend(str(n_) for n_ in decision.notes if str(n_).startswith("register='auto'"))
                notes.append("register='auto': the router's auto decision for %s at N=%d, m=%d is register %s, not "
                             "the exact register, so the exact adequacy route (1 + n_classes exact evidences) is not "
                             "embarked on; LABELED float R3 route used (register='R1' forces the exact route, "
                             "register='R2' the enclosure route where it is served)" %
                             (ms.name, stats.N, stats.m, decision.register))
            block = _r3_route(ds, topology, ms,
                              20000 if budget is None else budget,
                              0 if seed is None else seed, notes)
    else:
        block = _r3_route(ds, topology, ms,
                          20000 if budget is None else budget,
                          0 if seed is None else seed, notes)

    cert = certs.base_certificate(
        register=block["register"], model=ms.name,
        prior=_declared_prior(ms), ds=ds, topology=topology,
        wall_seconds=time.time() - t0)
    cert.update(certs.adequacy_block(block, REGISTER_LAW, MODULE_VERSION))
    cert["wall_seconds"] = round(time.time() - t0, 3)
    return cert


def prior_predictive(model="JC69", topology="12|34"):
    """EXACT prior-predictive class probabilities (zero conditioning
    sites): pi_k = w_k * Z({rep_k: 1}) / vol — the N=0 limit of the
    predictive chain, where Z(empty) = vol is the total mass of the
    model's pinned prior (1 for the proper JC prior; (2/3)^5 for the
    unnormalized K2P D-mech Lebesgue prior, the same volume
    px.compare_models and PAIL divide by).  Z(empty) is the empty
    ordered product integrated against the prior, a convention of the
    predictive chain rule, NOT a certified evidence claim; px itself
    refuses empty datasets and this function never constructs one.
    Returns (probs: {class: Fraction}, cert); the certificate carries the
    SPEC base schema with no dataset (dataset_sha256 and taxa are None:
    the certificate conditions on zero sites) and, per class, the
    one-site evidence digest the probability is a multiple of, so
    px.verify_certificate can recompute every entry from the model's
    class system alone."""
    from ..evidence import _prior_volume, evidence
    t0 = time.time()
    ms = parse_model(model)
    if ms.family == "K3ST":
        raise NotImplementedError(
            f"exact prior predictive is not served for {ms.name!r}: K3ST is "
            f"an R1 family, but its sufficient statistic is the 64 "
            f"translation classes (lanes.k3st.sufficient_stats) and only "
            f"the JC 15-fold and K2P 36 D4-orbit class systems are wired "
            f"into the predictive chain (the 36-class fold is not "
            f"sufficient for K3ST); unlock: wire the 64-class system "
            f"(multiplicity 4 per class, prior volume (1/4)^5 on phys) "
            f"into prior_predictive and the verifier's family table")
    if ms.family not in ("JC", "K2P"):
        raise NotImplementedError(
            f"exact prior predictive needs an R1 family; {ms.family!r} "
            f"is not one (use the R3 route on data instead)")
    why = exact_route_refusal(ms)
    if why is not None:
        raise ValueError(f"prior_predictive refuses {ms.name!r} by name: {why}")
    system = _jc_class_system() if ms.family == "JC" \
        else _k2p_class_system()
    perm = TOPO_PERM[topology]
    vol = _prior_volume(ms)
    probs, digests = {}, {}
    for c in system["classes"]:
        rep = c["representative"]
        inp = [None] * 4
        for i in range(4):
            inp[perm[i]] = rep[i]
        ds1 = Dataset.from_counts({"".join(inp): 1})
        r = evidence(ds1, topology=topology, model=ms.name, register="R1")
        probs[c["label"]] = c["multiplicity"] * r.value / vol
        digests[c["label"]] = _subcert_digest(r)
    total = sum(probs.values(), Fraction(0))
    cert = {
        "kind": "prior-predictive",
        "register": "R1-adequacy",
        "model": ms.name,
        "prior": _declared_prior(ms),
        "dataset_sha256": None,
        "taxa": None,
        "topology": topology,
        "dataset": dict(PRIOR_PREDICTIVE_DATASET_BLOCK),
        "class_system": system["name"],
        "prior_volume_total": _frac_field(vol),
        "probs": {k: {"num": str(v.numerator), "den": str(v.denominator),
                      "float": float(v)} for k, v in probs.items()},
        "sum_identity": {"statement": ("sum_k w_k * Z({rep_k: 1}) == vol "
                                       "(the prior's total mass)  <=>  "
                                       "sum_k pi_k == 1, checked as an "
                                       "exact Fraction identity"),
                         "holds": total == 1,
                         "sum": _frac_field(total)},
        "evidence_subcerts": digests,
        "module_version": MODULE_VERSION,
        "suite_version": certs.SUITE_VERSION,
        # the snapshot at EMIT time (the start method read live), like every
        # certificate of the package (certs.base_certificate)
        "capability_snapshot": snapshot_now(),
        "wall_seconds": round(time.time() - t0, 3),
    }
    if total != 1:                                    # pragma: no cover
        raise AssertionError("prior predictive does not sum to 1: %s"
                             % total)
    return probs, cert
