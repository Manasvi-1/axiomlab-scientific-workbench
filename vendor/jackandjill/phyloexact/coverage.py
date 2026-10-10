"""phyloexact.coverage -- the verifier's check rows enumerated from the SOURCE
of phyloexact/verify.py by AST, each classified at its emit site, and the
planted-defect registry (phyloexact.plants) run against that enumeration
(gate V37; the shipped matrix pins/verifier_coverage/COVERAGE_MATRIX.json,
emitted by scripts/ship_coverage_matrix.py).

THE ROW.  A check row is one emission of a report row -- a call
``<report>.add(<text>, <status>, [info], kind=<kind>)`` on a ``_Report``
(the receivers ``rep`` / ``sub`` / ``self``) anywhere in verify.py.  Its
KEY is the emitting function's name plus the row's TEXT TEMPLATE: the
text expression with every format field normalised to ``{}`` (an
f-string's fields, a ``%``-formatted field, a conditional fragment, a
parameter the caller passes); a text held in a local or module NAME is
resolved to that name's ONE literal assignment (an unresolvable name is
UNCLASSIFIED, never guessed).  Several emit sites may share one key (the
pass and fail arms of one check); the key's line list names them all.

THE CLASS.  Every emit site declares its class with ``kind=``, read from
the AST as a string literal (an absent or non-literal kind is
UNCLASSIFIED; the enumeration refuses to classify by guesswork):

  value      VALUE -- the row decides on a recomputed / reproduced /
             recounted quantity against the certificate's claim, or binds
             a certificate field to something the verifier derives (an
             engine identity from the pin table, a label the lane emits, a
             hash, a count, an arithmetic identity)
  structure  NOT-VALUE -- the presence, type, shape or parse of a
             certificate field; a malformed field refused by name
  refusal    NOT-VALUE -- a refusal by name of a certificate no shipped
             route emits (a field against a verifier ceiling or constant,
             a lane this install cannot run, an impossible label / dataset
             combination, the verifier's own resource exhaustion, the
             strict-mode refusal of a skipped check)
  skip       NOT-VALUE -- a named skip (the check was not performed and
             the row says why; strict=True refuses every named skip by
             name, so a skip is never absorbed as a pass)
  info       NOT-VALUE -- an informational row (what the verifier resolved
             or declares unverified); it cannot fail
  aggregate  NOT-VALUE -- a row summarising an embedded leg's own report
             (the leg's rows carry the values)

A KEY is VALUE iff any of its emit sites is ``value``; a NOT-VALUE key
lists the reason of every site.  Consistency is checked from the code: a
``skip`` site emits only 'skipped', an ``info`` site never emits 'fail',
a ``value`` key has a site that can emit 'fail'.

THE MATCH.  At run time every row carries ``emit`` = ``<function>:<line>``
(recorded by ``_Report.add`` from its caller's frame), so a row of a
report is matched to exactly one emit site of the enumeration -- the
plant registry's flip sets are read per site, and a VALUE key counts as
covered only when a plant fails it AT a value-class site.
"""
import ast
import copy
import json
import os
import re

VERIFY_PY = os.path.join(os.path.dirname(os.path.abspath(__file__)), "verify.py")
REPORT_RECEIVERS = ("rep", "sub", "self")
KINDS = ("value", "structure", "refusal", "skip", "info", "aggregate")
REASON = {
    "structure": "structural: the presence, type, shape or parse of a certificate field is checked; no quantity is recomputed",
    "refusal": "a refusal by name: a certificate no shipped route emits (a field against a verifier ceiling or constant, a lane this install cannot run, an impossible label / dataset combination, the verifier's own exhaustion, a strict-mode refusal of a skip) is refused; no quantity is recomputed",
    "skip": "a named skip (strict refuses): the check was not performed and the row says why; under strict=True every named skip is a refusal by name, never an opt-out",
    "info": "informational: the row records what the verifier resolved or declares unverified; it cannot fail",
    "aggregate": "an aggregate: the row summarises an embedded leg's own report (the leg's rows carry the values)",
}
STATUSES = ("pass", "fail", "skipped")


class CoverageError(RuntimeError):
    """The enumeration cannot be read from the source as the law above
    demands (a parser target gone, an emit site of an unreadable shape)."""


def _parents(tree):
    par = {}
    for n in ast.walk(tree):
        for c in ast.iter_child_nodes(n):
            par[c] = n
    return par


def _enclosing_function(node, par):
    q = node
    while q in par:
        q = par[q]
        if isinstance(q, ast.FunctionDef):
            p2 = par.get(q)
            return (p2.name + "." if isinstance(p2, ast.ClassDef) else "") + q.name, q
    return "<module>", None


def _literal_assignments(body_nodes):
    """{name: [value nodes]} for every simple ``name = <expr>`` in a list of
    statements (nested blocks walked; nested function bodies excluded)."""
    out = {}

    def walk(stmts):
        for s in stmts:
            if isinstance(s, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
                continue
            if isinstance(s, ast.Assign) and len(s.targets) == 1 and isinstance(s.targets[0], ast.Name):
                out.setdefault(s.targets[0].id, []).append(s.value)
            for attr in ("body", "orelse", "finalbody"):
                sub = getattr(s, attr, None)
                if isinstance(sub, list):
                    walk(sub)
            for h in getattr(s, "handlers", []) or []:
                walk(h.body)
    walk(body_nodes)
    return out


_PCT = re.compile(r"%[-+ #0]*\d*(?:\.\d+)?[sdirfFeEgGxXoc]")


def _template(node, fn_node, module_assigns, depth=0):
    """(template, problems): the text template of a row-text expression."""
    if depth > 8:
        return "{}", ["name resolution too deep"]
    if isinstance(node, ast.Constant) and isinstance(node.value, str):
        return node.value, []
    if isinstance(node, ast.JoinedStr):
        parts, probs = [], []
        for v in node.values:
            if isinstance(v, ast.Constant):
                parts.append(str(v.value))
            elif isinstance(v, ast.FormattedValue):
                parts.append("{}")
            else:
                probs.append(f"unreadable f-string part {type(v).__name__}")
        return "".join(parts), probs
    if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Add):
        a, pa = _template(node.left, fn_node, module_assigns, depth)
        b, pb = _template(node.right, fn_node, module_assigns, depth)
        return a + b, pa + pb
    if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Mod):
        a, pa = _template(node.left, fn_node, module_assigns, depth)
        return _PCT.sub("{}", a), pa
    if isinstance(node, ast.IfExp):
        return "{}", []
    if isinstance(node, ast.Name):
        params = set()
        if fn_node is not None:
            params = {a.arg for a in fn_node.args.posonlyargs + fn_node.args.args + fn_node.args.kwonlyargs}
        if node.id in params:
            return "{}", []            # a text the caller passes: a format field
        local = _literal_assignments(fn_node.body) if fn_node is not None else {}
        cands = local.get(node.id) or module_assigns.get(node.id) or []
        if len(cands) != 1:
            return "{}", [f"name {node.id!r} has {len(cands)} literal assignment(s) in scope (exactly one is readable)"]
        return _template(cands[0], fn_node, module_assigns, depth + 1)
    return "{}", [f"unreadable text expression {type(node).__name__}"]


def _statuses(node):
    if isinstance(node, ast.Constant) and isinstance(node.value, str):
        return {node.value}, []
    if isinstance(node, ast.IfExp):
        a, pa = _statuses(node.body)
        b, pb = _statuses(node.orelse)
        return a | b, pa + pb
    return set(), [f"status is not a literal or a literal conditional ({type(node).__name__})"]


def _kind(call):
    for kw in call.keywords:
        if kw.arg == "kind":
            if isinstance(kw.value, ast.Constant) and isinstance(kw.value.value, str):
                return kw.value.value, []
            return None, ["kind= is not a string literal"]
    return None, ["no kind= at the emit site"]


def enumerate_sites(verify_path=None):
    """Every emit site of verify.py in source order: {function, line,
    end_line, template, statuses, kind, problems}."""
    verify_path = verify_path or VERIFY_PY
    from .lanes._pins import decode_python_source
    with open(verify_path, "rb") as fh:
        src = decode_python_source(fh.read(), verify_path)      # decoded exactly as the import system decodes it
    tree = ast.parse(src, filename=verify_path)
    par = _parents(tree)
    module_assigns = {}
    for s in tree.body:
        if isinstance(s, ast.Assign) and len(s.targets) == 1 and isinstance(s.targets[0], ast.Name):
            module_assigns.setdefault(s.targets[0].id, []).append(s.value)
    sites = []
    for n in ast.walk(tree):
        if not (isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute) and n.func.attr == "add"
                and isinstance(n.func.value, ast.Name) and n.func.value.id in REPORT_RECEIVERS):
            continue
        fn_name, fn_node = _enclosing_function(n, par)
        probs = []
        if len(n.args) < 2:
            probs.append("fewer than two positional arguments (text, status)")
            template, statuses, kind = "{}", set(), None
        else:
            template, p1 = _template(n.args[0], fn_node, module_assigns)
            statuses, p2 = _statuses(n.args[1])
            kind, p3 = _kind(n)
            probs += p1 + p2 + p3
        if kind is not None and kind not in KINDS:
            probs.append(f"kind {kind!r} is not one of {list(KINDS)}")
        if kind == "skip" and statuses and statuses != {"skipped"}:
            probs.append(f"kind 'skip' at a site emitting {sorted(statuses)}")
        if kind == "info" and "fail" in statuses:
            probs.append("kind 'info' at a site that can emit 'fail'")
        if kind not in (None, "skip") and statuses == {"skipped"}:
            probs.append(f"kind {kind!r} at a site emitting only 'skipped' (a named skip is kind 'skip')")
        sites.append({"function": fn_name, "line": n.lineno, "end_line": n.end_lineno,
                      "receiver": n.func.value.id, "template": template,
                      "statuses": sorted(statuses), "kind": kind, "problems": probs})
    sites.sort(key=lambda s: s["line"])
    if not sites:
        raise CoverageError(f"parser target not found: no report row emission in {os.path.basename(verify_path)}")
    return sites


def row_key(function, template):
    return f"{function}::{template}"


def enumerate_rows(verify_path=None):
    """The check rows (keys) of verify.py: {key, function, template, lines,
    sites: [{line, end_line, statuses, kind}], statuses, kinds, class
    ('VALUE' | 'NOT-VALUE' | 'UNCLASSIFIED'), reasons, problems} in source
    order of the first site.  Returns (rows, sites)."""
    sites = enumerate_sites(verify_path)
    rows = {}
    for s in sites:
        key = row_key(s["function"], s["template"])
        r = rows.setdefault(key, {"key": key, "function": s["function"], "template": s["template"],
                                  "lines": [], "sites": [], "statuses": set(), "kinds": [], "problems": []})
        r["lines"].append(s["line"])
        r["sites"].append({"line": s["line"], "end_line": s["end_line"], "statuses": s["statuses"], "kind": s["kind"]})
        r["statuses"] |= set(s["statuses"])
        if s["kind"] not in r["kinds"]:
            r["kinds"].append(s["kind"])
        r["problems"] += [f"line {s['line']}: {p}" for p in s["problems"]]
    out = []
    for r in rows.values():
        r["statuses"] = sorted(r["statuses"])
        kinds = [k for k in r["kinds"] if k is not None]
        if r["problems"] or None in r["kinds"]:
            r["class"] = "UNCLASSIFIED"
        elif "value" in kinds:
            r["class"] = "VALUE"
            fail_value = [s for s in r["sites"] if s["kind"] == "value" and "fail" in s["statuses"]]
            if not fail_value:
                r["class"] = "UNCLASSIFIED"
                r["problems"].append("a VALUE key with no value-class site that can emit 'fail'")
        else:
            r["class"] = "NOT-VALUE"
        r["reasons"] = sorted({REASON[k] for k in kinds if k in REASON})
        out.append(r)
    out.sort(key=lambda r: r["lines"][0])
    return out, sites


def counts(rows):
    c = {"rows": len(rows), "VALUE": 0, "NOT-VALUE": 0, "UNCLASSIFIED": 0, "sites": sum(len(r["sites"]) for r in rows),
         "not_value_by_reason": {k: 0 for k in REASON}}
    for r in rows:
        c[r["class"]] += 1
        if r["class"] == "NOT-VALUE":
            for k in r["kinds"]:
                if k in REASON:
                    c["not_value_by_reason"][k] += 1
    return c


def _template_regex(template):
    parts = template.split("{}")
    return re.compile("".join(re.escape(p) + ("(?s:.*?)" if i < len(parts) - 1 else "") for i, p in enumerate(parts)) + r"\Z")


def site_index(sites):
    """{function: [(line, end_line, site)]} for matching a report row's
    ``emit`` ('<function>:<line>') to its emit site."""
    idx = {}
    for s in sites:
        idx.setdefault(s["function"], []).append(s)
    return idx


def match_row(row, sites_by_function, rows_by_key):
    """The (site, key) a report row was emitted from, or (None, problem):
    the row's ``emit`` names the function and the line of the call; the
    site whose call spans that line is the emitter, and its template must
    match the row's text."""
    emit = row.get("emit")
    if not isinstance(emit, str) or ":" not in emit:
        return None, None, "row carries no emit site"
    fn, _, ln = emit.rpartition(":")
    try:
        ln = int(ln)
    except ValueError:
        return None, None, f"unreadable emit line {emit!r}"
    cands = [s for s in sites_by_function.get(fn, []) if s["line"] <= ln <= s["end_line"]]
    if len(cands) != 1:
        return None, None, f"emit {emit!r} spans {len(cands)} enumerated site(s)"
    s = cands[0]
    key = row_key(fn, s["template"])
    if not _template_regex(s["template"]).match(str(row.get("check", ""))):
        return None, None, f"row text does not match the template of its emit site {emit!r}"
    return s, key, None


if __name__ == "__main__":
    rows, sites = enumerate_rows()
    print(json.dumps(counts(rows), indent=1))
    for r in rows:
        if r["class"] == "UNCLASSIFIED":
            print("UNCLASSIFIED", r["lines"], r["problems"][:2], r["template"][:80])


# ====================================================================
# the plant registry run against the enumeration
# ====================================================================

def resolve_row(rows_by_function, function, prefix):
    """The ONE key of the enumeration whose function is ``function`` and
    whose template starts with ``prefix``; (key, None) or (None, problem)."""
    cands = [r for r in rows_by_function.get(function, []) if r["template"].startswith(prefix)]
    exact = [r for r in cands if r["template"] == prefix]
    if len(exact) == 1:
        return exact[0]["key"], None
    if len(cands) == 1:
        return cands[0]["key"], None
    return None, (f"({function!r}, {prefix[:60]!r}) names {len(cands)} enumerated row(s) "
                  f"(exactly one is required)")


def _run_verify(cert, ds, vk):
    from .verify import verify_certificate
    return verify_certificate(cert, dataset=(ds if vk["dataset"] else None),
                              recompute=vk["recompute"], strict=vk["strict"])


def _flips(report, sites_by_function, rows_by_key):
    """{key: [emit lines]} of the failing rows of a report, plus the
    problems of rows that match no enumerated site, plus the set of value
    sites hit."""
    flips, problems, value_hit = {}, [], set()
    for row in report["checks"]:
        s, key, prob = match_row(row, sites_by_function, rows_by_key)
        if prob:
            problems.append(prob)
            continue
        if row["status"] == "fail":
            flips.setdefault(key, []).append(s["line"])
            if s["kind"] == "value":
                value_hit.add(key)
    return flips, problems, value_hit


def _fragment_found(report, keys, fragment, sites_by_function=None, rows_by_key=None):
    """True when ``fragment`` occurs in the check text or info of a FAILING
    row of ``report`` that is one of the plant's rows (``keys``: the target
    rows + the expected extras) -- never a failing row outside them (a
    fragment carried only by an aggregate or an unrelated row once
    counted).  An empty fragment is no claim (True; the gate states the
    count of plants that name one)."""
    if not fragment:
        return True
    for row in report["checks"]:
        if row["status"] != "fail":
            continue
        if keys is not None and sites_by_function is not None:
            _s, key, prob = match_row(row, sites_by_function, rows_by_key)
            if prob or key not in keys:
                continue
        text = str(row.get("check", "")) + " " + str(row.get("info", ""))
        if fragment in text:
            return True
    return False


def run_registry(rows, sites, plants_mod=None, only=None, heavy=True):
    """Run every plant of phyloexact.plants against the enumeration.
    Returns {"plants": [...], "fixtures": {...}, "value_keys": [...],
    "coverage": {...}} -- the per-plant flip sets, the fixtures built or
    NOT RUN by name, and per VALUE key the plants that cover it.  A plant
    or a fixture whose capability classes this install lacks (plants.
    unmet_needs: 'flint', 'fork', 'numba', ...) is NOT RUN naming every
    missing class with its unlock, and the classes are carried on the
    plant's result and on the key's coverage ('unmet') so the claim is
    stated per class -- a fixture is never entered without its classes (a
    refusal at the front door would be a FAIL by name).  A host refusal
    inside a fixture build or a plant's verification (the verifier's ONE
    exhaustion class, verify._is_resource_exhaustion) PROPAGATES -- gate
    V37 names it as the verifier's resource exhaustion and fails by name;
    it is never recorded as a plant's FAIL (a coverage verdict) or a
    fixture's refusal."""
    import time
    from . import plants as P
    from .verify import _is_resource_exhaustion
    plants_mod = plants_mod or P
    by_fn = {}
    for r in rows:
        by_fn.setdefault(r["function"], []).append(r)
    by_key = {r["key"]: r for r in rows}
    sbf = site_index(sites)
    honest = {}          # (fixture, dataset, recompute, strict) -> report
    fixtures = {}
    results = []
    for p in plants_mod.PLANTS:
        if only and p.id not in only:
            continue
        res = {"id": p.id, "fixture": p.fixture, "verify": dict(p.verify), "source": p.source, "note": p.note,
               "heavy": bool(p.heavy), "fragment": p.fragment, "status": "ok", "problems": [],
               "expected": [], "extras": [], "flip": {}, "value_site_hit": [], "wall_s": None,
               "twin_fixture": {}, "twin_absent": {}, "twin_fails": {}, "twin_not_run": []}
        results.append(res)
        for fn, pre in p.rows:
            key, prob = resolve_row(by_fn, fn, pre)
            if prob:
                res["problems"].append("target row: " + prob)
            else:
                res["expected"].append(key)
        # the positive-twin declarations resolved to keys (a declaration that
        # names no unique row, or a row that is not a target, fails by name)
        for attr, tag in (("twin", "twin_fixture"), ("twin_absent", "twin_absent"), ("twin_fails", "twin_fails")):
            for (fn, pre), val in getattr(p, attr).items():
                key, prob = resolve_row(by_fn, fn, pre)
                if prob:
                    res["problems"].append(f"{tag} declaration: " + prob)
                elif tag != "twin_fails" and key not in res["expected"]:
                    res["problems"].append(f"{tag} declaration names a row that is not a target row: {key[:80]}")
                else:
                    res[tag][key] = val
        for fn, pre, why, needs in p.extras:
            key, prob = resolve_row(by_fn, fn, pre)
            if prob:
                res["problems"].append("extra row: " + prob)
            elif not P.unmet_needs(needs):
                res["extras"].append({"key": key, "why": why})
            else:
                res.setdefault("extras_not_expected", []).append(
                    {"key": key, "why": why, "needs": list(needs), "note": "a named skip on this install, not expected to flip"})
        if res["problems"]:
            res["status"] = "FAIL"
            continue
        if p.heavy and not heavy:
            res["status"] = "NOT RUN"
            res["problems"].append("heavy plant: not run in this tier (the parity tier runs it)")
            continue
        # the plant's own capability classes and its fixture's, each named
        # with its unlock (plants.unavailable_text); the classes carried on
        # the result so the coverage claim can be stated PER CLASS
        unmet = P.unmet_needs(p.needs)
        if unmet:
            res["status"] = "NOT RUN"
            res["unmet"] = list(unmet)
            res["problems"].append("the plant " + P.unavailable_text(unmet) + " on this install")
            continue
        fx = plants_mod.FIXTURES.get(p.fixture)
        if fx is None:
            res["status"] = "FAIL"
            res["problems"].append(f"fixture {p.fixture!r} is not registered")
            continue
        try:
            t0 = time.time()
            cert, ds = plants_mod.build_fixture(p.fixture)
            fixtures.setdefault(p.fixture, {"status": "built", "needs": list(fx.needs), "desc": fx.desc,
                                            "build_wall_s": round(time.time() - t0, 3)})
        except plants_mod.Unavailable as exc:
            unmet_fx = P.unmet_needs(fx.needs)
            fixtures.setdefault(p.fixture, {"status": "NOT RUN", "needs": list(fx.needs), "desc": fx.desc,
                                            "unmet": list(unmet_fx), "why": str(exc)})
            res["status"] = "NOT RUN"
            res["unmet"] = list(unmet_fx)
            res["problems"].append(f"fixture {p.fixture!r} not built on this install: {exc}")
            continue
        except Exception as exc:
            if _is_resource_exhaustion(exc):
                raise          # the host's refusal (the verifier's ONE exhaustion class): named at the gate, never a plant's FAIL
            fixtures.setdefault(p.fixture, {"status": "FAIL", "needs": list(fx.needs), "desc": fx.desc,
                                            "why": f"{type(exc).__name__}: {exc}"[:200]})
            res["status"] = "FAIL"
            res["problems"].append(f"fixture {p.fixture!r} refused by the front door: {type(exc).__name__}: {exc}"[:200])
            continue
        vk = p.verify
        hk = (p.fixture, vk["dataset"], vk["recompute"], vk["strict"])
        t0 = time.time()
        try:
            if hk not in honest:
                honest[hk] = _run_verify(cert, ds, vk)
            hrep = honest[hk]
            hflips, hprobs, _ = _flips(hrep, sbf, by_key)
            if hprobs:
                res["problems"] += ["honest twin: " + x for x in hprobs[:3]]
            declared_fail = set(res["twin_fails"])
            if not hrep["ok"] and not declared_fail:
                res["problems"].append("honest twin: the unmutated fixture does not verify ok=True: "
                                       + "; ".join(sorted(hflips))[:300])
            if declared_fail:
                # the declared failures of the honest twin (rows the package
                # cannot pass): exactly those, nothing else
                undeclared = set(hflips) - declared_fail
                missing_d = declared_fail - set(hflips)
                if undeclared:
                    res["problems"].append("honest twin: the unmutated fixture fails rows beyond its declared twin_fails: "
                                           + "; ".join(sorted(k[:70] for k in undeclared))[:300])
                if missing_d:
                    res["problems"].append("honest twin: a declared twin_fails row does not fail on the unmutated fixture: "
                                           + "; ".join(sorted(k[:70] for k in missing_d))[:300])
            res["twin"] = {}
            res["twin_law"] = {}
            for key in res["expected"]:
                if key in hflips:
                    res["problems"].append(f"honest twin: the target row fails on the unmutated fixture: {key[:80]}")
                st = sorted({row["status"] for row in hrep["checks"] if match_row(row, sbf, by_key)[1] == key})
                res["twin"][key] = "/".join(st) if st else "absent (the row is reached only on the mutated path)"
                # THE POSITIVE-TWIN LAW (plants: module docstring): the target row
                # reads 'pass' on the honest twin -- on the plant's fixture, or on
                # the twin fixture the plant names; a row with no pass arm is absent
                # or skipped there; a row declared mutated-path-only is absent there
                has_pass_arm = "pass" in (by_key[key].get("statuses") or [])
                if "pass" in st:
                    res["twin_law"][key] = "pass on the plant's fixture"
                elif not has_pass_arm:
                    if st and st != ["skipped"]:
                        res["problems"].append(f"honest twin: a fail-only row reads {'/'.join(st)} on the unmutated fixture: {key[:80]}")
                    res["twin_law"][key] = f"no pass arm (a fail-only row): {res['twin'][key][:20]} on the honest twin"
                elif key in res["twin_fixture"]:
                    tfx = res["twin_fixture"][key]
                    fx2 = plants_mod.FIXTURES.get(tfx)
                    if fx2 is None:
                        res["problems"].append(f"twin fixture {tfx!r} is not registered")
                        continue
                    unmet2 = P.unmet_needs(fx2.needs)
                    if unmet2:
                        res["twin_not_run"].append({"row": key, "fixture": tfx, "unmet": list(unmet2),
                                                    "why": "the twin fixture " + P.unavailable_text(unmet2) + " on this install"})
                        res["twin_law"][key] = f"twin fixture {tfx!r} NOT RUN on this install ({', '.join(unmet2)})"
                        continue
                    hk2 = (tfx, vk["dataset"], vk["recompute"], vk["strict"])
                    if hk2 not in honest:
                        cert2, ds2 = plants_mod.build_fixture(tfx)
                        honest[hk2] = _run_verify(cert2, ds2, vk)
                    st2 = sorted({row["status"] for row in honest[hk2]["checks"] if match_row(row, sbf, by_key)[1] == key})
                    if "pass" not in st2 or not honest[hk2]["ok"]:
                        res["problems"].append(f"twin fixture {tfx!r}: the target row reads "
                                               f"{'/'.join(st2) if st2 else 'absent'} there (ok={honest[hk2]['ok']}); "
                                               f"a positive control 'pass' is required: {key[:80]}")
                    res["twin_law"][key] = f"pass on the twin fixture {tfx!r}"
                elif key in res["twin_absent"]:
                    # declared mutated-path-only: on the honest fixture the row is ABSENT, or present only as a NAMED
                    # SKIP (a check the verifier declares it does not perform there -- the GM point's refusal); a pass
                    # or a fail on the honest fixture contradicts the declaration
                    if st and set(st) != {"skipped"}:
                        res["problems"].append(f"honest twin: a row declared mutated-path-only reads {'/'.join(st)} on the "
                                               f"unmutated fixture: {key[:80]}")
                    res["twin_law"][key] = ("declared mutated-path-only" + (" (a named skip on the honest fixture)" if st else "") + ": "
                                            + str(res["twin_absent"][key])[:120])
                else:
                    res["problems"].append(f"honest twin: the target row reads {res['twin'][key][:30]} on the unmutated fixture "
                                           f"and the plant names no twin fixture nor a mutated-path-only reason; a positive "
                                           f"control 'pass' is required: {key[:80]}")
            mut = copy.deepcopy(cert)
            out = p.mutate(mut, ds)
            if isinstance(out, dict):
                mut = out
            mrep = _run_verify(mut, ds, vk)
            flips, mprobs, value_hit = _flips(mrep, sbf, by_key)
            res["flip"] = {k: v for k, v in sorted(flips.items())}
            res["problems"] += ["mutated: " + x for x in mprobs[:3]]
            want = set(res["expected"]) | {e["key"] for e in res["extras"]} | declared_fail
            got = set(flips)
            if got != want:
                res["problems"].append("flip set != the expected rows: missing "
                                       + str(sorted(k[:70] for k in want - got)) + "; extra "
                                       + str(sorted(k[:70] for k in got - want)))
            if mrep["ok"]:
                res["problems"].append("the mutated certificate verifies ok=True")
            res["value_site_hit"] = sorted(k for k in res["expected"] if k in value_hit)
            for key in res["expected"]:
                if by_key[key]["class"] == "VALUE" and key not in value_hit:
                    res["problems"].append(f"the target VALUE row failed at a non-value emit site only: {key[:80]}")
            if not _fragment_found(mrep, set(res["expected"]), p.fragment, sbf, by_key):
                res["problems"].append(f"the failure fragment {p.fragment!r} appears in no failing TARGET row of the plant "
                                       "(an extra row carrying it does not count)")
        except Exception as exc:
            if _is_resource_exhaustion(exc):
                raise          # the host's refusal (the verifier's ONE exhaustion class): named at the gate, never a plant's FAIL
            res["problems"].append(f"exception during the plant: {type(exc).__name__}: {exc}"[:300])
        res["wall_s"] = round(time.time() - t0, 3)
        if res["problems"]:
            res["status"] = "FAIL"
    value_keys = [r["key"] for r in rows if r["class"] == "VALUE"]
    coverage = {}
    for key in value_keys:
        ran = [r["id"] for r in results if r["status"] == "ok" and key in r["value_site_hit"]]
        not_run = [r["id"] for r in results if r["status"] == "NOT RUN" and key in r["expected"]]
        failed = [r["id"] for r in results if r["status"] == "FAIL" and key in r["expected"]]
        # the capability classes that would unlock the row's NOT RUN plants
        # (the union over them; the coverage claim is stated per class)
        unmet = sorted({cap for r in results if r["status"] == "NOT RUN" and key in r["expected"]
                        for cap in r.get("unmet", [])})
        coverage[key] = {"covered_by": ran, "not_run": not_run, "failed_plants": failed, "unmet": unmet}
    return {"plants": results, "fixtures": fixtures, "value_keys": value_keys, "coverage": coverage}


# ====================================================================
# the shipped matrix: the enumeration, the plant table, the fixtures and
# the declared exceptions, in the ONE serialised form the ship script
# writes and gate V37 compares
# ====================================================================
MATRIX_PIN = "verifier_coverage_matrix"


def plant_table(rows, plants_mod=None):
    """The plant registry serialised against an enumeration: every target
    and extra row resolved to its key (a name that resolves to no unique
    row is carried as a problem, never guessed)."""
    from . import plants as P
    plants_mod = plants_mod or P
    by_fn = {}
    for r in rows:
        by_fn.setdefault(r["function"], []).append(r)
    out, problems = [], []
    for p in plants_mod.PLANTS:
        keys, extras = [], []
        for fn, pre in p.rows:
            key, prob = resolve_row(by_fn, fn, pre)
            if prob:
                problems.append(f"plant {p.id}: target {prob}")
            keys.append(key)
        for fn, pre, why, needs in p.extras:
            key, prob = resolve_row(by_fn, fn, pre)
            if prob:
                problems.append(f"plant {p.id}: extra {prob}")
            extras.append({"key": key, "why": why, "needs": list(needs)})
        decl = {}
        for attr in ("twin", "twin_absent", "twin_fails"):
            for (fn, pre), val in getattr(p, attr).items():
                key, prob = resolve_row(by_fn, fn, pre)
                if prob:
                    problems.append(f"plant {p.id}: {attr} declaration {prob}")
                decl.setdefault(attr, {})[key] = val
        out.append({"id": p.id, "rows": keys, "fixture": p.fixture, "verify": dict(p.verify), "fragment": p.fragment,
                    "extras": extras, "source": p.source, "note": p.note, "heavy": bool(p.heavy), "needs": list(p.needs),
                    **decl})
    fixtures = {name: {"needs": list(fx.needs), "desc": fx.desc} for name, fx in plants_mod.FIXTURES.items()}
    unreachable = {}
    for (fn, pre), why in plants_mod.UNREACHABLE_VALUE_ROWS.items():
        key, prob = resolve_row(by_fn, fn, pre)
        if prob:
            problems.append(f"unreachable row: {prob}")
        unreachable[key] = why
    return out, fixtures, unreachable, problems


def matrix_body(verify_path=None, plants_mod=None):
    """The matrix WITHOUT its producer block: {'enumeration', 'plants',
    'fixtures', 'value_rows_without_plant'}; problems raise."""
    rows, sites = enumerate_rows(verify_path)
    plants, fixtures, unreachable, problems = plant_table(rows, plants_mod)
    if problems:
        raise CoverageError("; ".join(problems))
    enum_rows = [{k: r[k] for k in ("key", "function", "template", "lines", "sites", "statuses", "kinds", "class", "reasons", "problems")}
                 for r in rows]
    return {"enumeration": {"counts": counts(rows), "rows": enum_rows},
            "plants": plants, "fixtures": fixtures, "value_rows_without_plant": unreachable}


def read_matrix():
    """The shipped matrix through the pin layer (the pin table's sha the
    authority)."""
    from .lanes._pins import read_pin_bytes
    _p, data = read_pin_bytes(MATRIX_PIN)
    return json.loads(data.decode("utf-8"))


def matrix_drift(shipped, live):
    """The differences between the shipped matrix body and the live one,
    named: [] when equal."""
    findings = []
    for part in ("enumeration", "plants", "fixtures", "value_rows_without_plant"):
        a, b = shipped.get(part), live.get(part)
        if a == b:
            continue
        if part == "enumeration":
            ra = {r["key"]: r for r in (a or {}).get("rows", [])}
            rb = {r["key"]: r for r in (b or {}).get("rows", [])}
            for k in sorted(set(ra) - set(rb)):
                findings.append(f"enumeration: the shipped matrix carries a row the source no longer emits: {k[:100]}")
            for k in sorted(set(rb) - set(ra)):
                findings.append(f"enumeration: the source emits a row the shipped matrix lacks: {k[:100]}")
            for k in sorted(set(ra) & set(rb)):
                if ra[k] != rb[k]:
                    diff = [f for f in ra[k] if ra[k].get(f) != rb[k].get(f)]
                    findings.append(f"enumeration: row differs in {diff}: {k[:100]}")
            if (a or {}).get("counts") != (b or {}).get("counts"):
                findings.append(f"enumeration: the counts differ (shipped {(a or {}).get('counts')}, live {(b or {}).get('counts')})")
        elif part == "plants":
            pa = {x["id"]: x for x in a or []}
            pb = {x["id"]: x for x in b or []}
            for k in sorted(set(pa) ^ set(pb)):
                findings.append(f"plants: {k!r} is in {'the shipped matrix only' if k in pa else 'the registry only'}")
            for k in sorted(set(pa) & set(pb)):
                if pa[k] != pb[k]:
                    diff = [f for f in pa[k] if pa[k].get(f) != pb[k].get(f)]
                    findings.append(f"plants: {k!r} differs in {diff}")
        else:
            findings.append(f"{part}: the shipped matrix and the registry differ")
    return findings
