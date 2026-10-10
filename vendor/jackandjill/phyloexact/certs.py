"""Certificate assembly — the exact SPEC schema.

Every rep carries:

    {register, model, prior, dataset_sha256, taxa, topology,
     <register-specific block>,
     suite_version, capability_snapshot, wall_seconds}

Register-specific blocks:
  R1: exact fraction (num/den strings) + denominator-bound check + engine id
  R2: enclosure [lo, hi] as exact rationals (dyadic-assembled) + rigor doc
      ref + node count
  R3: point + calibration file id + anchor grading summary + budget + seeds
  R0: stabilizer group (generators + order) per register (raw / folded_k2p /
      folded) + invariant classes + topology orbits / forced pairs + register
      statement
Compound blocks: compare_block (model comparison), grade_block (J3
misspecification meter), adequacy_block (J5 predictive model checking).
"""
import math
import os
import sys

from .capability import snapshot_now
from .version import SUITE_VERSION

# Certificates serialize exact rationals as num/den STRINGS; the adequacy
# lane's backing ratio exp(N*D) legitimately reaches 10^4..10^5 digits at
# real-data scale, and Python >= 3.11 caps int<->str at 4300 digits by
# default (that cap crashed the first trnaq heavy adequacy run at
# certificate-assembly time, AFTER 48 min of exact evidence work).  Raise
# the cap wherever certs assemble big rationals; never lower it.
if hasattr(sys, "set_int_max_str_digits") and \
        sys.get_int_max_str_digits() < 2_000_000:
    sys.set_int_max_str_digits(2_000_000)


# ---- the ONE spelling of an infinite float view in a certificate.  RFC 8259
# JSON has no infinity literal (Python's json writes the non-standard tokens
# Infinity / -Infinity, which other parsers reject), so a view that is an
# infinity -- the lower log endpoint of a one-sided enclosure (Z_lo <= 0),
# the propagated error over such a leg -- is written as the JSON STRING
# 'inf' / '-inf'.  Every reader (real_of here; the verifier's
# _cert_float_view) maps exactly these strings back to the IEEE infinities
# and reads the legacy spelling (a real infinity, as certificates written
# before this convention carry after a Python json round trip) the same
# way.  NaN is never a certificate value.
INF_POS = "inf"
INF_NEG = "-inf"
_INF_TEXT = {"inf": float("inf"), "+inf": float("inf"), "-inf": float("-inf")}


def json_real(x):
    """The certificate spelling of a float view: the float itself when
    finite, the string 'inf' / '-inf' for an infinity; NaN refused."""
    f = float(x)
    if math.isnan(f):
        raise ValueError("NaN is not a certificate value")
    if math.isinf(f):
        return INF_POS if f > 0 else INF_NEG
    return f


def real_of(v, name="value"):
    """A certificate float view READ: a float (a legacy real infinity
    included), an integral int (JSON has one number type), or exactly the
    string 'inf' / '+inf' / '-inf' -> float; a bool, None, NaN or any other
    string is a ValueError naming the field."""
    if isinstance(v, str) and v in _INF_TEXT:
        return _INF_TEXT[v]
    if isinstance(v, bool) or not isinstance(v, (int, float)):
        raise ValueError(f"{name}: {type(v).__name__} {str(v)[:24]!r} is not a certificate real (a float, or the "
                         f"string 'inf' / '-inf' for an infinity)")
    f = float(v)
    if math.isnan(f):
        raise ValueError(f"{name}: NaN is not a certificate real")
    return f


def json_safe(obj, paths=True):
    """The certificate's ONE exit form: every infinite float re-spelled by
    json_real (mappings and lists walked; everything else untouched), so
    the certificate is RFC 8259 JSON under any serializer (NaN refused), AND
    every path the producing install recorded (an engine file, a rigor note,
    a calibration record under the bundle) written BUNDLE-RELATIVE
    ('pins/...', 'phyloexact/...': bundle_relative) -- the sha256 recorded
    beside each path is the authority and the verifier re-anchors a relative
    path on the receiving install, so a certificate mailed elsewhere carries
    no home directory and verifies the same.  ``paths=False`` (the battery's
    report, whose rows quote the host's own scratch paths on purpose) spells
    the reals only."""
    if isinstance(obj, float):
        return json_real(obj) if (math.isinf(obj) or math.isnan(obj)) else obj
    if isinstance(obj, str):
        return bundle_relative(obj) if paths else obj
    if isinstance(obj, dict):
        return {k: json_safe(v, paths) for k, v in obj.items()}
    if isinstance(obj, list):
        return [json_safe(v, paths) for v in obj]
    if isinstance(obj, tuple):
        return tuple(json_safe(v, paths) for v in obj)
    return obj


_BUNDLE_PREFIXES = None


def bundle_relative(text):
    """A string with the producing install's bundle root (and its realpath)
    struck from every path under it: '/home/u/pkg/pins/x/engine.py' ->
    'pins/x/engine.py'.  Text that carries no such path is returned as is."""
    global _BUNDLE_PREFIXES
    if _BUNDLE_PREFIXES is None:
        from .lanes._pins import bundle_root, _pin_root
        roots = {bundle_root(), os.path.realpath(bundle_root())}
        pr = _pin_root()
        if pr:
            roots |= {pr, os.path.realpath(pr)}
        _BUNDLE_PREFIXES = sorted({r.rstrip(os.sep) + os.sep for r in roots if r}, key=len, reverse=True)
    if os.sep not in text:
        return text
    for pref in _BUNDLE_PREFIXES:
        if pref in text:
            text = text.replace(pref, "")
    return text


def base_certificate(register, model, prior, ds, topology, wall_seconds,
                     r0_precheck=None):
    cert = {
        "register": register,
        "model": model,
        "prior": prior,
        "dataset_sha256": ds.sha256,
        "taxa": list(ds.taxa),
        "topology": topology,
        # dropped-column disclosure: N is the
        # usable-site count the engines saw; dropped_columns counts the
        # non-ACGT columns removed before counting
        "dataset": {"kind": ds.kind, "N_used": ds.N,
                    "dropped_columns": ds.dropped,
                    # the reading the rows were counted under ('nucleotide' |
                    # 'protein': declared by the caller or detected); a counts
                    # dataset is a nucleotide quartet.  The verifier rebuilds a
                    # dataset given as a path or a mapping under THIS alphabet
                    # and holds a supplied Dataset's alphabet to it
                    "alphabet": ds.alphabet},
        "suite_version": SUITE_VERSION,
        # the snapshot at EMIT time (the start method and the fork class read
        # live; the rest the import-time probe)
        "capability_snapshot": snapshot_now(),
        "wall_seconds": round(float(wall_seconds), 3),
    }
    if r0_precheck is not None:
        cert["r0_precheck"] = r0_precheck
    return cert


def inherit_recoded_dataset_block(cert, leg_certs):
    """A COMPOUND over recoded legs (JC-SR4: every leg ran on the SAME
    recoded rows) describes those rows exactly as its legs do: when every
    leg's dataset block carries a 'recoding' sub-block and the blocks are
    identical, the compound's own dataset block becomes a copy of it ({kind,
    N_used, dropped_columns of the RECODED rows, recoding {scheme,
    recoded_sha256, note}}) and the legs' recode note is carried into the
    compound's notes.  Call AFTER the compound block (with its 'notes') is in
    place.  Returns the scheme, or None when the legs are not (all) recoded
    -- the block then stays the rows-as-supplied block base_certificate
    wrote.  The verifier decides the compound's recoding on the legs' model
    LABELS and requires this block then (verify._bind_dataset_block)."""
    import copy as _cp
    import json as _js
    blocks = [c.get("dataset") for c in leg_certs if isinstance(c, dict)]
    if not blocks or not all(isinstance(b, dict) and isinstance(b.get("recoding"), dict) for b in blocks):
        return None
    if len({_js.dumps(b, sort_keys=True, default=str) for b in blocks}) != 1:
        return None
    cert["dataset"] = _cp.deepcopy(blocks[0])
    scheme = blocks[0]["recoding"].get("scheme")
    note = next((n for c in leg_certs for n in (c.get("notes") or []) if isinstance(n, str) and n.startswith(f"{scheme}-recoded on entry")), None)
    if note is not None and isinstance(cert.get("notes"), list) and note not in cert["notes"]:
        cert["notes"].append(note)
    return scheme


def r1_block(Z, bound_desc, bound_ok, engine, notes=()):
    return {
        "value": {"num": str(Z.numerator), "den": str(Z.denominator)},
        "denominator_bound": {"bound": bound_desc, "divides": bool(bound_ok)},
        "engine": engine,
        "notes": list(notes),
    }


def r2_block(views, rigor_doc, node_count, prec_bits, engine, one_sided,
             method, notes=()):
    return {
        "enclosure": views,
        "rigor_doc": rigor_doc,
        "node_count": node_count,
        "prec_bits": prec_bits,
        "engine": engine,
        "one_sided": bool(one_sided),
        "method": method,
        "notes": list(notes),
    }


class R3PointNotFinite(ValueError):
    """The estimator returned a non-finite point (nan / inf): the budget
    lies below the estimator mode's floor on this dataset (the pilot
    stage produced no finite estimate).  Refused BY NAME at the ONE R3
    block constructor -- the front door never emits a certificate whose
    value is not a number (one was once emitted with point nan,
    error None and no refusal; the verifier failed it only incidentally)."""


def r3_block(point, calibration, budget, seed, n_evals, estimator_mode,
             engine, notes=(), replicates=None):
    import math
    # the estimator mode's FLOOR at the ONE block constructor too (router.
    # R3_BUDGET_MIN: the front door refuses first; a caller of the pinned
    # lane that reaches here below the floor is refused by name, never handed
    # a certificate of a number known wrong)
    from .router import R3_BUDGET_MIN, check_r3_budget
    if estimator_mode in R3_BUDGET_MIN:
        check_r3_budget(int(budget), estimator_mode)
    if not isinstance(point, (int, float)) or isinstance(point, bool) or not math.isfinite(float(point)):
        raise R3PointNotFinite(
            f"the R3 point is not a finite number ({point!r}) at budget {int(budget)} in estimator mode "
            f"{estimator_mode!r}: the budget lies below this mode's floor on this dataset (the estimator's "
            f"pilot stage produced no finite estimate); refused by name at the front door -- no certificate "
            f"is emitted; unlock: raise the budget to one the lane's shipped calibration table grades")
    notes = list(notes)
    # the point's grading through the ONE reader (lanes.r3.grading_state on the
    # tolerances block, the regime verdict and the run's replicate spread) and
    # its ONE label (lanes.r3.estimate_label): an R3 number is an ESTIMATE --
    # graded (its error figure max(class tolerance, 3 x replicate spread):
    # indicative accuracy measured on the calibration class, not a bound) or
    # UNGRADED by name with its cause -- a lane / mode the calibration record
    # does not sweep, a budget below the first swept rung, a DROPPED rung, a
    # request outside the record's regime (taxon count / N / m / a caller
    # prior), internal replicates that disagree by more than the class
    # tolerance.  The label is the certificate's FIRST note
    from .lanes.r3 import grading_state, estimate_label, spread_of
    regime = (calibration or {}).get("regime") if isinstance((calibration or {}).get("regime"), dict) else None
    st = grading_state((calibration or {}).get("tolerances"), budget,
                       True if regime is None else regime.get("inside", True),
                       () if regime is None else (regime.get("reasons") or ()), spread_of(replicates))
    notes.insert(0, estimate_label((calibration or {}).get("tolerances"), st, replicates))
    if st["kind"] != "no_table" and not st["graded"]:
        notes.append(f"ungraded: {st['reason']} -- no error figure is claimed for this number (a compound reading it propagates "
                     "error None / decidable None; a model comparison says so in comparison.error_note and is refused under "
                     "strict=True)" + ("; re-measure the estimator on exact anchors of this data class (scripts/r3_seed_sweep.py) "
                                       "before quoting a figure" if st["kind"] == "regime" else ""))
    block = {
        "point": float(point),
        "calibration": calibration,
        "budget": int(budget),
        "seed": int(seed),
        "n_evals": int(n_evals),
        "estimator_mode": estimator_mode,
        "engine": engine,
        "notes": notes,
    }
    if replicates is not None:
        block["replicates"] = replicates
    return block


def compare_block(comparison, cert_a, cert_b, notes=()):
    """The compound model-comparison certificate block (kind marker +
    comparison summary + BOTH embedded sub-certificates).  The claim
    register lives in the base certificate's ``register`` field and must
    equal the weaker of the two sub-registers (verified by
    verify_certificate; V11 tamper-gated)."""
    return {
        "kind": "model-comparison",
        "comparison": comparison,
        "sub_certificates": {"A": cert_a, "B": cert_b},
        "notes": list(notes),
    }


def grade_block(meter, sub_certificates, notes=()):
    """The compound model-grade certificate block (px.grade_model, the J3
    misspecification meter).  ``meter`` carries the sup-ceiling HEADLINE
    gap plus both Bayesian-convention gaps (each a lanes.saturated
    misspec_gap certificate with the weaker-of-two register law);
    ``sub_certificates`` embeds the model's evidence certificate and the
    three saturated-reference certificates."""
    return {
        "kind": "model-grade",
        "meter": meter,
        "sub_certificates": sub_certificates,
        "notes": list(notes),
    }


def adequacy_block(route_block, register_law, module_version):
    """The adequacy-check certificate block (px.check_adequacy, J5).
    ``route_block`` is the lane's per-route payload (register, class
    system, residual table, predictive-sum identity, discrepancy D,
    embedded evidence sub-certificates / estimator block); the register
    names 'R1-adequacy'/'R3-adequacy' live in the register-strength map
    used by the weaker-of-two law (evidence/verify _REG_ORDER)."""
    return {
        "kind": "adequacy-check",
        "register_law": register_law,
        "module_version": module_version,
        **route_block,
    }


def pail_marginal_block(marginal, sub_certificates, notes=()):
    """The compound PAIL marginalized-evidence certificate block
    (px.pail_evidence): Zbar over the three quartet topologies under the
    uniform 1/3 prior (kind marker + marginal summary + the three
    embedded per-topology evidence sub-certificates).  Protocol of
    record: pinned, gate-anchored (V18)."""
    return {
        "kind": "pail-marginal",
        "marginal": marginal,
        "sub_certificates": sub_certificates,
        "notes": list(notes),
    }


def pail_row_block(row, sub_certificates, notes=()):
    """The compound PAIL model-comparison-row certificate block
    (px.pail_row): per-model marginalized evidences (each model's full
    marginal block under ``row.models[label].marginal``) + pairwise Deltas
    on proper-prior ln Zbar.  ``sub_certificates`` is {label: {topology:
    evidence certificate}} -- the per-model, per-topology EVIDENCE
    certificates, never the pail-marginal compounds (a compound never
    embeds another compound).  The claim register lives in the base
    certificate's ``register`` field and equals the WEAKEST register
    across the models (mixed rows only by explicit
    allow_mixed_registers=True; gates V18 and V31)."""
    return {
        "kind": "pail-row",
        "row": row,
        "sub_certificates": sub_certificates,
        "notes": list(notes),
    }


def topology_sum_block(summary, sub_certificates, notes=()):
    """The compound topology-sum certificate block (px.evidence with
    topology='all'): Z_total = sum_T prior(T) Z_T over EVERY topology of
    the taxon set (the 3 unrooted quartet topologies; the quintet
    rung's 15 rooted shapes are its own register), the posterior
    topology probabilities P(T | data) = prior(T) Z_T / Z_total beside,
    and every per-topology evidence sub-certificate embedded.  Exact
    Fraction arithmetic at R1; interval arithmetic over the sub-enclosures
    at R2; propagated float at R3.  The claim register lives in the base
    certificate's ``register`` field and equals the WEAKEST sub-register
    (verified by verify_certificate; gate V28)."""
    return {
        "kind": "topology-sum",
        "summary": summary,
        "sub_certificates": sub_certificates,
        "notes": list(notes),
    }


def r0_block(general, engine, cross_check=None):
    """The R0 block from the general-n certificate body
    (lanes/r0_general.certificate): one stabilizer block per register
    (raw / folded_k2p / folded; None where the data cannot support the
    register), each carrying the group (generators + order + the chain
    identity, elements listed up to ELEMENT_LIST_MAX), the invariant
    classes it was found through, the topology orbits (explicit for
    n <= 7, the requested topology's orbit beyond) with the
    orbit-stabilizer identity, the forced pairs (n <= 5) and the register
    statement; plus the action convention and, at n = 4, 5, the agreement
    with the pinned brute-force engine."""
    regs = general["registers"]
    return wide_ints_as_strings({
        "stabilizer": {r: regs.get(r) for r in ("raw", "folded_k2p",
                                                  "folded")},
        "n_taxa": general["n_taxa"],
        "n_topologies": general["n_topologies"],
        "action_convention": general["action_convention"],
        "subgroup_chain_orders": general["subgroup_chain_orders"],
        "subgroup_chain_holds": general["subgroup_chain_holds"],
        "cross_check": cross_check,
        "engine": engine,
    })


# ---- integers a JSON round trip through IEEE doubles cannot carry (RFC 8259
# sec. 6: outside [-(2^53)+1, 2^53-1] numbers are not interoperable): an R0
# certificate's topology count (2n-5)!! passes 2^53 at n = 18 and a large
# stabilizer's order (n!) long before n = 32.  Such an integer is written as
# its DECIMAL STRING (the spelling every exact rational already uses); the
# verifier reads either spelling back as the integer (wide_ints_from_strings)
# and compares integers, so a certificate survives a JavaScript / jq round trip.
# The labeled (R3) adequacy route tabulates RAW SITE-PATTERN classes, the
# exact routes (R1 / R2) the model's FOLD classes: the predictive-vs-saturated
# gap over a finer class system is a DIFFERENT statistic (larger by the
# refinement, never comparable digit for digit), so it carries different
# field names.  One name, one statistic.
def log_bf_kind(register_A, register_B):
    """What comparison.log_bf_A_over_B IS, derived from the two legs'
    REGISTERS alone (the ONE rule the producer states and the verifier
    recomputes; each leg's register is itself bound to its measurement by
    the label law): R1/R1 -> the ln of the exact Bayes factor; R2/R2 both
    two-sided -> a point inside a certified interval; a one-sided R2 leg
    has no point view -- its view is ln Z_hi, an upper bound on its log
    evidence -- so the headline bounds ln BF from one side only (A
    one-sided: an UPPER bound on ln BF(A:B); B one-sided: a LOWER bound;
    both: neither); anything else -> a point view, no interval claimed."""
    one_sided_A = register_A == "R2-one-sided"
    one_sided_B = register_B == "R2-one-sided"
    has_exact_bf = register_A == "R1" and register_B == "R1"
    has_bf_interval = register_A == "R2" and register_B == "R2"
    if one_sided_A and one_sided_B:
        return ("unbounded: both legs one-sided (each view is ln Z_hi, an upper bound); the number bounds "
                "ln BF in neither direction")
    if one_sided_A:
        return ("upper bound: leg A is one-sided (its view is ln Z_hi(A) >= ln Z(A)), so the number is an "
                "UPPER BOUND on ln BF(A:B), not a point")
    if one_sided_B:
        return ("lower bound: leg B is one-sided (its view is ln Z_hi(B) >= ln Z(B)), so the number is a "
                "LOWER BOUND on ln BF(A:B), not a point")
    if has_exact_bf:
        return "exact: the ln of the exact proper-prior Bayes factor (bayes_factor_A_over_B)"
    if has_bf_interval:
        return ("point inside a certified interval: the midpoint views' difference; bf_interval_A_over_B "
                "brackets the Bayes factor")
    return ("point view: each leg's log view (R3 an estimate, R2 the midpoint of its certified log "
            "endpoints, R1 exact) -- no interval claimed")


SITE_PATTERN_DISCREPANCY_NAME = (
    "predictive-vs-saturated log-loss gap over the RAW SITE-PATTERN classes = "
    "KL(observed site-pattern freqs || posterior predictive), nats/site -- NOT "
    "the fold-class D of the exact routes (a finer class system: larger by the "
    "refinement, never comparable to it digit for digit)")
SITE_PATTERN_DISCREPANCY_FIELDS = {
    "D_nats_per_site": "D_site_pattern_nats_per_site",
    "saturated_logloss_per_site": "saturated_site_pattern_logloss_per_site",
    "predictive_logloss_per_site": "predictive_site_pattern_logloss_per_site",
}


def site_pattern_discrepancy(disc):
    """The float route's discrepancy block under its own names (the three
    per-site views renamed by SITE_PATTERN_DISCREPANCY_FIELDS, the statistic's
    name SITE_PATTERN_DISCREPANCY_NAME, classes='site-pattern')."""
    out = {}
    for k, v in disc.items():
        out[SITE_PATTERN_DISCREPANCY_FIELDS.get(k, k)] = v
    out["name"] = SITE_PATTERN_DISCREPANCY_NAME
    out["classes"] = "site-pattern"
    return out


CERT_RATIONAL_DIGITS_MAX = 200_000
# the ONE ceiling on the decimal digits of an exact integer a certificate
# carries, shared by the producers and the verifier: verify._cert_int /
# _cert_fraction refuse a longer numerator or denominator BY NAME (a parser
# guard: Fraction('1e30000000') once cost minutes on ten characters), and a
# producer whose exact value would exceed it -- the model grade's saturated
# references, whose integers carry about N log10 N digits -- refuses BY NAME
# before emitting a certificate the verifier could not read
# (evidence.grade_model; digit_ceiling_sites() is the alignment length that fits).


def digit_ceiling_sites(digits=CERT_RATIONAL_DIGITS_MAX):
    """The largest site count N with N * log10(N) <= digits: the alignment
    length whose sup-ceiling denominator N^N (before cancellation) fits the
    certificate digit ceiling -- quoted by the grade's refusal and the docs
    from this one function."""
    lo, hi = 1, max(2, digits)
    while lo < hi:
        mid = (lo + hi + 1) // 2
        if mid * math.log10(mid) <= digits:
            lo = mid
        else:
            hi = mid - 1
    return lo


JSON_SAFE_INT_MAX = 2 ** 53


def wide_ints_as_strings(obj):
    """obj with every int of magnitude above JSON_SAFE_INT_MAX re-spelled as
    its decimal string (mappings and lists walked; bools untouched)."""
    if isinstance(obj, bool):
        return obj
    if isinstance(obj, int):
        return str(obj) if abs(obj) > JSON_SAFE_INT_MAX else obj
    if isinstance(obj, dict):
        return {k: wide_ints_as_strings(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [wide_ints_as_strings(v) for v in obj]
    if isinstance(obj, tuple):
        return [wide_ints_as_strings(v) for v in obj]
    return obj


def wide_ints_from_strings(obj, digits_max=200):
    """The inverse read: every string that is a bare decimal integer of 16 to
    ``digits_max`` digits (the spelling wide_ints_as_strings writes; never a
    sha256 hex, a split key or prose) becomes the int, parsed in fixed-size
    chunks so no interpreter digit limit is met; everything else untouched."""
    if isinstance(obj, str):
        s = obj
        t = s[1:] if s.startswith("-") else s
        if 16 <= len(t) <= digits_max and t.isdigit() and t.isascii():
            v = 0
            for i in range(0, len(t), 15):
                chunk = t[i:i + 15]
                v = v * 10 ** len(chunk) + int(chunk)
            return -v if s.startswith("-") else v
        return obj
    if isinstance(obj, dict):
        return {k: wide_ints_from_strings(v, digits_max) for k, v in obj.items()}
    if isinstance(obj, list):
        return [wide_ints_from_strings(v, digits_max) for v in obj]
    return obj


def jcr_classes_digest(classes):
    """sha256 of the canonical fold-class list the JC+R enclosure lane
    integrates: sorted [[pattern ints], weight] pairs with a positive
    weight, JSON with no whitespace.  The list is SPLIT-DEPENDENT (the
    pattern ints are read in the split's leaf order), so a certificate
    carrying it (engine.stats.class_sha256, format 0.2.0 on) binds its
    topology to the data at every N -- the class-weight MULTISET alone is
    invariant under every leaf permutation and binds nothing.  Producer
    (evidence._run_r2_jcr) and verifier (verify._verify_r2_jcr_structure)
    share this one function."""
    import hashlib
    import json
    canon = sorted(([int(v) for v in c], int(w)) for c, w in classes if int(w))
    return hashlib.sha256(json.dumps(canon, separators=(",", ":")).encode()).hexdigest()
