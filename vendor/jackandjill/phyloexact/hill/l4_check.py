#!/usr/bin/env python3
"""HILL H3 — L4 score-gap certificate checker (implements l4_spec.md).

Input (JSON file or stdin):

    {
      "returned": "T1",
      "candidates": [{"tree_id": "T1", "score": "12.75"}, ...],
      "weights": [{"id": "q0", "bound": "0.00051",
                   "bound_register": "measured-empirical"}, ...],
      "differing": {"T2": ["q0", "q3"], ...}        # optional, per rival
    }

Scores and bounds are decimal/rational STRINGS; all arithmetic is exact
`fractions.Fraction` (no float compare on the certificate path).
`bound_register` per weight: "proven" or "measured-empirical".
`differing[T]` (optional) lists weight ids in the symmetric difference
D(T̂,T); absent → conservative global budget Σ_q b_q for that rival.

Output (stdout): a certificate json (L4-proven or L4-measured-empirical),
or a scope certificate naming exactly what is missing / short.
Exit 0 = certificate issued, 3 = scope certificate, 2 = malformed input.

The SPEC reference string points at the copy of l4_spec.md shipped
beside this module.
"""

import argparse
import json
import sys
from fractions import Fraction

L1_CONDITIONAL_SENTENCE = (
    "these weights are certified per-quartet inputs; lemma L1 regime (a) is "
    "proven (FORM-E: expected weights asymptotically favor the true quartet "
    "under MSC+JC, pinned caterpillar species shape only); no claim about "
    "the assembled tree follows — finite-N dominance regions, the balanced "
    "species shape, rate statements, and quintets remain open, and "
    "tree-level language further waits on L2 (prove pipeline, in progress)"
)
SPEC = "phyloexact/hill/l4_spec.md"
VALID_REGISTERS = ("proven", "measured-empirical")


def _frac(s, what):
    if isinstance(s, int):
        return Fraction(s)
    if not isinstance(s, str):
        raise Malformed(f"{what}: expected decimal/rational string, got "
                        f"{type(s).__name__} ({s!r}) — floats are refused on "
                        "the certificate path")
    try:
        return Fraction(s)
    except (ValueError, ZeroDivisionError):
        raise Malformed(f"{what}: {s!r} is not a decimal/rational string")


class Malformed(ValueError):
    pass


def _scope(reason, missing, detail):
    return {
        "certificate": "scope-certificate/L4/v1",
        "spec": SPEC,
        "outcome": "no L4 certificate issues",
        "reason": reason,
        "missing_or_short": missing,
        "detail": detail,
        "scope_note": "a scope certificate names exactly what is missing; "
                      "it makes no claim, positive or negative, about the "
                      "ranking",
        "l1_conditional": L1_CONDITIONAL_SENTENCE,
    }


def check(payload):
    """Returns (exit_code, output_dict)."""
    missing = [k for k in ("returned", "candidates", "weights")
               if k not in payload]
    if missing:
        return 3, _scope("malformed-input", missing,
                         "required top-level fields absent")

    cands = payload["candidates"]
    if not isinstance(cands, list) or any(
            not isinstance(c, dict) or "tree_id" not in c for c in cands):
        raise Malformed("candidates: list of {tree_id, score} required")
    no_score = [c["tree_id"] for c in cands if "score" not in c]
    if no_score:
        return 3, _scope("missing-scores", no_score,
                         "these candidates are in the list but carry no "
                         "score; only trees the assembler actually scored "
                         "can enter the scored-candidate set")
    ids = [c["tree_id"] for c in cands]
    if len(set(ids)) != len(ids):
        raise Malformed("candidates: duplicate tree_id")
    scores = {c["tree_id"]: _frac(c["score"], f"score[{c['tree_id']}]")
              for c in cands}

    returned = payload["returned"]
    if returned not in scores:
        return 3, _scope("returned-tree-not-scored", [returned],
                         "the returned tree is not among the scored "
                         "candidates; L4 quantifies over scored candidates "
                         "only")
    if len(scores) < 2:
        return 3, _scope("nothing-to-rank", [],
                         "fewer than 2 scored candidates; a 1-element "
                         "ranking is vacuous and L4 refuses to dress it as "
                         "a certificate")

    weights = payload["weights"]
    if not isinstance(weights, list) or not weights:
        return 3, _scope("missing-bounds", ["weights"],
                         "empty or missing per-weight bound list")
    bounds = {}
    registers = set()
    bad = []
    for i, w in enumerate(weights):
        wid = w.get("id", f"#{i}")
        if "bound" not in w or "bound_register" not in w:
            bad.append(wid)
            continue
        reg = w["bound_register"]
        if reg not in VALID_REGISTERS:
            raise Malformed(f"weight {wid}: bound_register {reg!r} not in "
                            f"{VALID_REGISTERS}")
        b = _frac(w["bound"], f"bound[{wid}]")
        if b < 0:
            raise Malformed(f"weight {wid}: negative bound")
        if wid in bounds:
            raise Malformed(f"weight id {wid} duplicated")
        bounds[wid] = b
        registers.add(reg)
    if bad:
        return 3, _scope("missing-bounds", bad,
                         "these weights lack a certified bound and/or its "
                         "register; every weight must carry both")

    global_budget = sum(bounds.values(), Fraction(0))
    differing = payload.get("differing", {})
    unknown = sorted({q for qs in differing.values() for q in qs} - set(bounds))
    if unknown:
        return 3, _scope("missing-bounds", unknown,
                         "differing sets reference weight ids with no bound")

    rivals = []
    shortfalls = []
    for tid, s in scores.items():
        if tid == returned:
            continue
        gap = scores[returned] - s
        if tid in differing:
            budget = sum((bounds[q] for q in differing[tid]), Fraction(0))
            budget_kind = "per-pair (symmetric difference)"
        else:
            budget = global_budget
            budget_kind = "global (sum of all bounds; conservative)"
        entry = {
            "rival": tid,
            "gap": str(gap),
            "budget": str(budget),
            "budget_kind": budget_kind,
            "cleared": gap > budget,
        }
        rivals.append(entry)
        if not entry["cleared"]:
            entry["shortfall"] = str(budget - gap)
            shortfalls.append(entry)

    if shortfalls:
        return 3, _scope(
            "gap-not-cleared",
            [e["rival"] for e in shortfalls],
            {"note": "for these scored rivals the observed gap does not "
                     "strictly exceed the error budget; the ranking is NOT "
                     "certified invariant (and is not certified variant "
                     "either — no claim issues)",
             "rivals": rivals})

    if registers == {"proven"}:
        register = "L4-proven"
        register_statement = (
            "all per-weight error bounds are proven; the ranking of the "
            "returned tree above every other SCORED candidate is invariant "
            "to all numeric error in the weights")
    else:
        register = "L4-measured-empirical"
        register_statement = (
            "DOWNGRADE (explicit, per l4_spec.md §5): at least one "
            "per-weight error bound is measured-empirical, not proven; the "
            "ranking-invariance statement is conditional on those empirical "
            "bounds actually bounding the error — no theorem guarantees "
            "that off the calibration anchor set (L5 open)")

    cert = {
        "certificate": f"{register}/v1",
        "spec": SPEC,
        "outcome": "ranking of returned tree above every other scored "
                   "candidate is invariant to admissible weight error"
                   + ("" if register == "L4-proven"
                      else " CONDITIONAL on the measured-empirical bounds"),
        "register": register,
        "register_statement": register_statement,
        "bound_registers_present": sorted(registers),
        "returned": returned,
        "scored_candidates": sorted(scores),
        "scope": "scored candidates ONLY — no claim over unscored tree "
                 "space (l4_spec.md §2, bold)",
        "rivals": rivals,
        "arithmetic": "exact Fraction from decimal/rational strings; "
                      "strict inequality gap > budget per rival",
        "l1_conditional": L1_CONDITIONAL_SENTENCE,
    }
    return 0, cert


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("input", nargs="?", default="-",
                    help="input json path ('-' = stdin)")
    a = ap.parse_args(argv)
    raw = sys.stdin.read() if a.input == "-" else open(a.input).read()
    try:
        payload = json.loads(raw)
    except json.JSONDecodeError as e:
        print(json.dumps(_scope("malformed-input", ["<json>"], str(e)),
                         indent=1, ensure_ascii=False))
        return 2
    try:
        code, out = check(payload)
    except Malformed as e:
        print(json.dumps(_scope("malformed-input", [], str(e)), indent=1,
                         ensure_ascii=False))
        return 2
    print(json.dumps(out, indent=1, ensure_ascii=False))
    return code


if __name__ == "__main__":
    sys.exit(main())
