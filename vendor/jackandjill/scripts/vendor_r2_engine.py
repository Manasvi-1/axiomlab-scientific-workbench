#!/usr/bin/env python3
"""Vendor the stage-2 R2 engine record into pins/phylo_r2_enclosure/ with a
PROVENANCE.json.

    python3 scripts/vendor_r2_engine.py --source <record dir>

The record directory's basename is ``phylo_r2_enclosure``; an unmodified
copy of its seven vendored files (the record) is held outside the package
under the same basename, beside a MANIFEST.sha256.  The package ships no
path to it: PROVENANCE.json names the record by the sha256 of every record
file and by ``record_manifest_sha256``.

What is produced
----------------
* enclosure_v2.py, enclosure_v3.py, RIGOR_V2.md, RIGOR_V3.md: the record
  bytes with a KEYED scrub of comment / docstring / documentation text
  only.  Every scrub entry names a line span of the RECORD file (1-based
  ``line``, ``n`` lines), the sha256 of the exact removed span (its lines
  joined by "\\n", no trailing newline, utf-8) and the replacement text.
  The removed text is never recorded anywhere in the package; the span is
  located by line number, its sha256 is verified, and the script refuses
  on any mismatch.  The two engine modules are proven code-identical to the
  record by an AST comparison with docstrings stripped.
* GATE_RESULTS_V3.json: the record's machine record with keyed edits to
  four string-valued entries (an inventory reduced to the shipped names
  plus a note, two budget strings, one verification string) and one key
  rename; every numeric value is byte-identical to the record, which the
  script verifies token by token.  Each edit records the sha256 of the old
  value (``json.dumps(old, ensure_ascii=False)``, utf-8) or of the old key.
* enclosure.py and RIGOR.md (v1) are NOT regenerated: their shipped bytes
  were produced by the base package before this record existed and are
  left as pinned.  The script records their shipped and record sha256 and
  a line-diff hunk list against the record (record span, its sha256,
  shipped span, class), refusing on any hunk without a class label.
* PROVENANCE.json: per file the shipped sha256, record sha256, sizes and
  the keyed scrub list (line, n, old_sha256, class, new text); a
  ``record`` block with the record directory basename, every record file's
  sha256 and ``record_manifest_sha256`` (sha256 of the sorted
  "<name> <sha256>\\n" lines).
"""
import argparse
import ast
import difflib
import hashlib
import json
import os
import re
import sys
from datetime import datetime, timezone

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.dirname(HERE)
DEST = os.path.join(PKG, "pins", "phylo_r2_enclosure")
RECORD_DIRNAME = "phylo_r2_enclosure"

# The seven record files this package vendors (the record manifest).
RECORD_FILES = ["enclosure.py", "enclosure_v2.py", "enclosure_v3.py",
                "RIGOR.md", "RIGOR_V2.md", "RIGOR_V3.md",
                "GATE_RESULTS_V3.json"]

# ---------------------------------------------------------------------------
# Keyed scrub table.  {file: [{line, n, old_sha256, class, new}, ...]}
# line/n address the RECORD file (1-based, whole lines); old_sha256 is the
# sha256 of the removed span (lines joined by "\n"); new is the shipped
# replacement (whole lines; "\n"-separated).  Spans are applied bottom-up so
# every line number refers to the unmodified record.
# ---------------------------------------------------------------------------
SCRUB = {
    "enclosure_v3.py": [
        {"line": 2, "n": 1,
         "old_sha256": "c10af03c4037250043c0ee611e65be415cce8b3c7c308672c4dadca5a5a2e50d",
         "class": "private instruction",
         "new": '"""R2 v3: box-path upgrades over enclosure_v2 (2026-07-11).'},
        {"line": 22, "n": 1,
         "old_sha256": "de7506bbd437085596d13f026569c342e4a0e9c23bba58cf095686d48b2a30ec",
         "class": "internal label",
         "new": " 4. Crash-safe partition logging: a root MANIFEST is written"},
        {"line": 485, "n": 1,
         "old_sha256": "4ab1d7375b79ba0770b0ef6f2403d519f6c99aeed1353923652618bd9ee329bb",
         "class": "internal label",
         "new": '    """MANDATORY assembly gate: leaf volumes must sum EXACTLY'},
        {"line": 507, "n": 1,
         "old_sha256": "985aec2650f2252523c3e98e4b0c5a349f1cd09c173b35254cfe173c8692006c",
         "class": "internal label",
         "new": "# ---------------- crash-safe cell log (crash-safe protocol) -----------------"},
        {"line": 715, "n": 1,
         "old_sha256": "d538ec09ae412e55d4c1ac39a4fa657e3f30f233f86affd5723bd93640552ab1",
         "class": "output-file name pattern in a docstring",
         "new": '    """Exact assembly of the CURRENT leaf partition in the tag\'s crash-safe cell log,'},
    ],
    "enclosure_v2.py": [
        {"line": 2, "n": 1,
         "old_sha256": "716c56ef1cfa9b8ef9fac68f96ce1a7ae6ea98d524e597c6b0c2f127287406e1",
         "class": "internal label",
         "new": '"""R2 v2: TWO-SIDED certified GTR+Gamma4 enclosure.'},
        {"line": 4, "n": 1,
         "old_sha256": "ea72f8bc702bf9198cf8bc2c250bc28c95deadfb66bc35e24dd332d590020aa4",
         "class": "unshipped-file reference",
         "new": "Fixes v1's stage-2 lower-bound collapse (see RIGOR_V2.md section 3):"},
        {"line": 748, "n": 1,
         "old_sha256": "ddf0804ff5a75181e3d70ef78ea0d16455201019771e81d8150a6dfc9039bcf8",
         "class": "run-directory reference",
         "new": "        # report schema: width_nats must"},
        {"line": 753, "n": 1,
         "old_sha256": "985c9c57fc690eb0f12060c3ac6c69d1b60b131024c1dd116c42d1cc52210c23",
         "class": "internal label",
         "new": "            float(arb(hi / lo).log().upper()), math.inf)   # outward"},
        {"line": 758, "n": 1,
         "old_sha256": "a1c4146806875e51feb3496a09b9e0b12f486f6c6d04d2298dc591c2498a1676",
         "class": "run-directory reference",
         "new": "        # NEAREST; the enclosure's outward-rounding law)"},
        {"line": 774, "n": 1,
         "old_sha256": "fed5dbf1e75d8767ab9513ec941acd7557f3f3dc0bb403231fb6a66a1bddbf03",
         "class": "internal label",
         "new": "        # case-named copy of the report (GTR/pinned-point model only)"},
    ],
    "RIGOR_V3.md": [
        {"line": 4, "n": 3,
         "old_sha256": "2a4da849e8f9aa70d5a39d8181fc6eb550525a03a3354f96913018ccfe751dfb",
         "class": "unshipped-file reference",
         "new": "`enclosure_v2.py` READ-ONLY) and `GATE_RESULTS_V3.json` (the machine\n"
                "record of section 4).  No v1/v2 file is modified."},
        {"line": 29, "n": 1,
         "old_sha256": "33288c2fb9801fea7c4a5423529772e14c7e3266b31fb25790dfa79fb044993c",
         "class": "internal label",
         "new": "(1) DOMAIN PARTITION + IDENTITY GATE (v2 §2(1) plus enforcement)."},
        {"line": 70, "n": 1,
         "old_sha256": "0ca3f984c339d8c7bebc6b3b9ef59b7b9fd32bd51f419188bca4b73070f0c57a",
         "class": "unshipped-file reference",
         "new": "    tightening 9.5–137x (JC), 5.4–9.8x (GTR); see GATE_RESULTS_V3.json\n"
                "    (gap1_centered_form_unit_check)."},
        {"line": 147, "n": 1,
         "old_sha256": "7ff6f6858528c9ac6a050a07c4ea3068d6b39d81e8ba9ec0c613a63e9136b7f0",
         "class": "unshipped-file reference",
         "new": "  tightening factors in GATE_RESULTS_V3.json."},
        {"line": 151, "n": 1,
         "old_sha256": "05ffd87f023e2839fd11e9d42440c403e07a46ef90581d20ebcbf40577dc74a8",
         "class": "operations narrative",
         "new": "  [-261.42575, -261.37902], 6,665,764 leaves, a 15-minute pilot plus a\n"
                "  45-minute capped resume on 48 cores;"},
        {"line": 154, "n": 2,
         "old_sha256": "54bf1ae8ef1739d3d2aa722af03bdac505b530d6c4a32ff2b8ed6fa5989837bc",
         "class": "documentation note removed",
         "new": "  assembly (partition gate PASS, deficit 0).  Containment + width were\n"
                "  independently re-verified from the banked cell log."},
        {"line": 158, "n": 2,
         "old_sha256": "d253f47516f952bc0702f0b9894afc73c5a97d078d80d5ddef5e1fa8758af325",
         "class": "operations narrative",
         "new": "* GTR (gap-3): honest ONE-SIDED as measured.  logZ_hi = -252.10507,\n"
                "  lower endpoint <= 0 (rel radius 2.28 when the run ended), 3,033,883 leaves,"},
        {"line": 160, "n": 2,
         "old_sha256": "c234858e188dc77e81c92100cfdc02d4b070b86b3c7fedc760802a0759714e91",
         "class": "operations narrative",
         "new": "  a 15-minute pilot plus about 60 minutes of the capped resume on 64 cores\n"
                "  before the driver process ended; banked by assembly-only replay of the cell log"},
        {"line": 167, "n": 2,
         "old_sha256": "4deb3c19e41dd009dc2e6679cbd828feaf6d03cb28210f439d302f37760cfb79",
         "class": "operations narrative",
         "new": "  (float rel was falling ~2e-4/s in log when the run ended)."},
        {"line": 170, "n": 10,
         "old_sha256": "021bd64faec438fe3b4b1a125b4d7162133130afa3dd00c51cf19271bf1e8af3",
         "class": "operations narrative",
         "new": "## 5. Crash-safety note\n"
                "\n"
                "* The banked GTR run ended before its budget; NO BOUND WAS AFFECTED: per\n"
                "  the crash-safe protocol the banked cell log replayed to an exact\n"
                "  partition (gate PASS, deficit 0, 0 orphans — the end landed between\n"
                "  batch fsyncs) and the result json was produced by `assemble` from the\n"
                "  banked cells only.  This is exactly the failure mode v3's partition\n"
                "  logging was built to survive, exercised on the banked artifact."},
    ],
    "RIGOR_V2.md": [
        {"line": 1, "n": 1,
         "old_sha256": "321b174d84c91b8136dd6ccbad0480086fd5878b4a273fd4b9b2382dd3690964",
         "class": "internal label",
         "new": "# RIGOR_V2 — R2 v2: two-sided certified GTR+Gamma4 enclosure"},
        {"line": 3, "n": 4,
         "old_sha256": "a213223212a43ae6cf5a4720cda530f116665ef2c378b3e86f3d459b86291c9c",
         "class": "unshipped-file reference",
         "new": "Files: `enclosure_v2.py` (all v2 code); the v3 record (`RIGOR_V3.md`,\n"
                "`GATE_RESULTS_V3.json`) supersedes the v2 gate record. v1 files\n"
                "(`enclosure.py`, `RIGOR.md`) are imported READ-ONLY and unmodified."},
        {"line": 17, "n": 1,
         "old_sha256": "7a2185c8d1f7ed5c4b56a39328357a60dbb0504c6c6a82b653c3d3e4bdd7be3d",
         "class": "run-directory reference",
         "new": "lane."},
        {"line": 127, "n": 1,
         "old_sha256": "5aecbc1c39ce3889c2ce3fa5984e43b2b7cfe0883576e8f3fd76510b047075c4",
         "class": "unshipped-file reference",
         "new": "Summary: v1's `lcut` economy skipped the"},
        {"line": 178, "n": 1,
         "old_sha256": "cfdbfe21e7baf61a5d02e54f4728bd3feb4337501910885fdbeb7d8fcf47f6ba",
         "class": "record file-name reference",
         "new": "(the R1 exact-rational control for this quartet; logZ = -261.40306415034736590814...)."},
        {"line": 209, "n": 2,
         "old_sha256": "794a1829e27dff25994e74d545d224861400764cb056172f2e413fe2b3ae3c43",
         "class": "unshipped-file reference",
         "new": "(the v2 gate results as measured; the v2 result files are not shipped\n"
                "and the v3 record supersedes them)"},
        {"line": 215, "n": 1,
         "old_sha256": "4321cdb76a174a42a813e6d12cbc6e39f7bb5deb357c6212c314ee2dff6be5f9",
         "class": "unshipped-file reference",
         "new": "  (2-box decomposition, n=35 nodes/axis)."},
        {"line": 220, "n": 1,
         "old_sha256": "5b7e3c79db3ef5df5b88aae81e9eeb9263b16228907a17256841eb56661bbb7b",
         "class": "unshipped-file reference",
         "new": "  3.532 nats)."},
        {"line": 222, "n": 1,
         "old_sha256": "266a5d0395f133239d57c9fe0be4fdd9190f4dcceed85d4bbca9d4c3eda9d94e",
         "class": "operations narrative",
         "new": "  ONE-SIDED as measured: logZ_hi = -244.46607, lower -inf,"},
        {"line": 223, "n": 2,
         "old_sha256": "033cfdda7aa76689dbf346f11154a2d6103a3834a316cd6229ffa97292155af0",
         "class": "unshipped-file reference",
         "new": "  3,348,945 certified leaves. For scale: v1's certified upper bound was"},
        {"line": 227, "n": 2,
         "old_sha256": "6ff951a923b33ad17c0f0cad6a77dfa5a822fee1a03694887e91d7f32e145d82",
         "class": "operations narrative",
         "new": "  needs the v3 forms (§7). Shipped as measured, 2026-07-11."},
        {"line": 257, "n": 10,
         "old_sha256": "fbd139c1720a0d7e489f9639a306efbdc046df6bdf9363afb8cf0870491d54b1",
         "class": "operations narrative",
         "new": "Two scheduling-register fixes made during the v2 runs affected no bound:\n"
                "every stop test recomputes its running sums with a fresh `math.fsum`\n"
                "(`fresh_sums`), and u**kappa on coarse first-column boxes is evaluated by\n"
                "monotone endpoints (§2(3)) rather than a hull ball."},
    ],
}

# ---------------------------------------------------------------------------
# GATE_RESULTS_V3.json: keyed edits.  "path" addresses the value; the old
# value is identified by sha256(json.dumps(old, ensure_ascii=False)); a key
# rename by sha256(old key).  Numeric values are never touched (verified).
# ---------------------------------------------------------------------------
GATE_JSON = "GATE_RESULTS_V3.json"
GATE_JSON_EDITS = [
    {"op": "replace", "path": ["files"],
     "old_sha256": "d3537a10b499502d1f4fbad3aa9b090e8e61a1536c46c572cb61886054528183",
     "class": "unshipped-file reference",
     "new": ["enclosure_v3.py", "RIGOR_V3.md"]},
    {"op": "insert_after", "path": ["files_note"], "after": "files",
     "class": "note added",
     "new": ("inventory reduced to the shipped names; the record's inventory "
             "also named its gap ledger, three per-run result files and two "
             "crash-safe cell logs, which are not shipped (PROVENANCE.json "
             "keys the change)")},
    {"op": "replace", "path": ["gap2_jc_calibration", "budget"],
     "old_sha256": "d9c5a35d414e58af5439b88b51b8853430892b824d5aba56286ec5ec46844646",
     "class": "operations narrative",
     "new": "a 15-minute pilot plus a 45-minute capped resume on 48 cores"},
    {"op": "replace", "path": ["gap2_jc_calibration", "external_verification"],
     "old_sha256": "70b622f0f6ddb5b51af647d819613afa12c9e61d853feb0898be628bb479e236",
     "class": "documentation note removed",
     "new": "containment and width independently re-verified from the banked cell log"},
    {"op": "replace", "path": ["gap3_gtr_g4_pinned", "budget"],
     "old_sha256": "da3cbf378d0e287d1a858531b98959941812a08e3ffde7c4baa2374c80728e9d",
     "class": "operations narrative",
     "new": ("a 15-minute pilot plus about 60 minutes on 64 cores; assembled "
             "from the banked cell log, 0 orphans dropped")},
    {"op": "rename_key", "path": [],
     "old_key_sha256": "bc0cdeced2e7bd1e5b754b607f3c46a700168ad2c787c53227ec8679ae4fc277",
     "class": "internal label",
     "new_key": "crash_safe_partition_logging_verification"},
]

# ---------------------------------------------------------------------------
# v1 files: shipped bytes are left as pinned; their difference from the
# record is described by a labeled hunk list.  {file: {record_line: class}}
# ---------------------------------------------------------------------------
V1_FILES = {
    "RIGOR.md": {
        "note": ("edited by the base package's documentation pass of 2026-08-24 "
                 "(re-blessed 2026-08-26) before this provenance record existed "
                 "and without a recorded scrub table; differs from the record in "
                 "the hunks listed (run date and host removed; a record file "
                 "name made relative to the pinned tree; wording).  Bytes left as "
                 "pinned (r2_rigor); the hunks are derived here by a line diff "
                 "against the record."),
        "classes": {28: "wording: record-bank reference",
                    69: "wording: record-bank reference",
                    71: "record file-name reference made relative to the pinned tree",
                    73: "run date and host removed",
                    76: "wording: record-bank reference"},
    },
    "enclosure.py": {
        "note": ("adapted by the base package before this provenance record "
                 "existed (2026-08-26: case-bank and control paths made "
                 "env-gated, resolved beside the pinned tree, loud refusal when "
                 "absent; 2026-09-01: an injectable start-method-neutral pool "
                 "mapper); NOT code-identical to the record (the AST differs). "
                 "Bytes left as pinned (r2_enclosure); the hunks are derived here "
                 "by a line diff against the record."),
        "classes": {44: "base-package code adaptation: path resolution env-gated",
                    259: "base-package code adaptation: path resolution env-gated",
                    307: "base-package code adaptation: path resolution env-gated",
                    434: "base-package code adaptation: path resolution env-gated",
                    668: "base-package code adaptation: injectable pool mapper",
                    698: "base-package code adaptation: injectable pool mapper",
                    729: "base-package code adaptation: injectable pool mapper",
                    741: "base-package code adaptation: injectable pool mapper",
                    930: "base-package code adaptation: path resolution env-gated",
                    938: "base-package code adaptation: path resolution env-gated",
                    941: "base-package code adaptation: path resolution env-gated"},
    },
}

CONVENTIONS = {
    "scrub_span": ("line and n address the RECORD file (1-based, whole lines); "
                   "old_sha256 = sha256 of the removed lines joined by '\\n' (no "
                   "trailing newline), utf-8; the removed text is never recorded; "
                   "new is the shipped replacement text"),
    "json_edit": ("old_sha256 = sha256 of json.dumps(old value, ensure_ascii=False), "
                  "utf-8; for a key rename old_key_sha256 = sha256 of the old key "
                  "(the value under it is unchanged); every numeric value of the "
                  "record is byte-identical in the shipped file"),
    "v1_hunk": ("record_line/record_n and shipped_line/shipped_n from a line diff "
                "of the record against the shipped bytes; old_sha256 as for a "
                "scrub span; the shipped bytes are not regenerated by this script"),
    "record_manifest": ("record_manifest_sha256 = sha256 of the sorted "
                        "'<name> <sha256>\\n' lines over record.files"),
}


def sha_bytes(b):
    return hashlib.sha256(b).hexdigest()


def sha_text(s):
    return hashlib.sha256(s.encode("utf-8")).hexdigest()


def strip_docstrings(tree):
    for node in ast.walk(tree):
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef, ast.Module)):
            if (node.body and isinstance(node.body[0], ast.Expr)
                    and isinstance(getattr(node.body[0], "value", None), ast.Constant)
                    and isinstance(node.body[0].value.value, str)):
                node.body = node.body[1:] or [ast.Pass()]
    return tree


def ast_identical(src_a, src_b):
    return (ast.dump(strip_docstrings(ast.parse(src_a)))
            == ast.dump(strip_docstrings(ast.parse(src_b))))


def apply_scrub(name, text, entries):
    """Replace every keyed span (bottom-up); refuse on any sha mismatch."""
    lines = text.split("\n")
    order = sorted(entries, key=lambda e: e["line"], reverse=True)
    end = None
    for e in order:                       # overlap check (descending)
        top = e["line"] + e["n"] - 1
        if end is not None and top >= end:
            sys.exit(f"{name}: overlapping scrub spans at line {e['line']}")
        end = e["line"]
    for e in order:
        i, n = e["line"] - 1, e["n"]
        if i < 0 or i + n > len(lines):
            sys.exit(f"{name}: scrub span {e['line']}+{n} is outside the file")
        span = "\n".join(lines[i:i + n])
        got = sha_text(span)
        if got != e["old_sha256"]:
            sys.exit(f"{name}: line {e['line']} (n={n}): removed-span sha256 "
                     f"mismatch (got {got[:16]}, keyed {e['old_sha256'][:16]}); "
                     f"refusing -- the source is not the record this table keys")
        lines[i:i + n] = e["new"].split("\n") if e["new"] != "" else []
    return "\n".join(lines)


def scrub_record(entries):
    return [{"line": e["line"], "n": e["n"], "old_sha256": e["old_sha256"],
             "class": e["class"], "new": e["new"]} for e in entries]


def _walk_nonstring(obj, path=()):
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from _walk_nonstring(v, path + (k,))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            yield from _walk_nonstring(v, path + (i,))
    elif not isinstance(obj, str):
        yield path, obj


_NUM = re.compile(r"(?<![\w.])-?(?:\d+\.\d+(?:e[+-]?\d+)?|\d+|Infinity|NaN)(?![\w.])")
_STR = re.compile(r'"(?:[^"\\]|\\.)*"')


def numeric_tokens(text):
    """The serialized numeric tokens OUTSIDE string literals, in order."""
    return _NUM.findall(_STR.sub('""', text))


def edit_gate_json(raw):
    d = json.loads(raw)
    if json.dumps(d, indent=1).encode("utf-8") != raw:
        sys.exit(f"{GATE_JSON}: the record does not round-trip through "
                 f"json.dumps(indent=1); refusing (formatting would change)")
    listed = []
    for e in GATE_JSON_EDITS:
        if e["op"] == "replace":
            parent = d
            for k in e["path"][:-1]:
                parent = parent[k]
            k = e["path"][-1]
            got = sha_text(json.dumps(parent[k], ensure_ascii=False))
            if got != e["old_sha256"]:
                sys.exit(f"{GATE_JSON}: old-value sha256 mismatch at "
                         f"{'.'.join(e['path'])}; refusing")
            parent[k] = e["new"]
            listed.append({"op": "replace", "key": ".".join(e["path"]),
                           "old_sha256": e["old_sha256"], "class": e["class"],
                           "new": e["new"]})
        elif e["op"] == "insert_after":
            k = e["path"][-1]
            if k in d:
                sys.exit(f"{GATE_JSON}: key {k} already present; refusing")
            items = []
            for kk, vv in d.items():
                items.append((kk, vv))
                if kk == e["after"]:
                    items.append((k, e["new"]))
            d = dict(items)
            listed.append({"op": "insert", "key": k, "after": e["after"],
                           "class": e["class"], "new": e["new"]})
        elif e["op"] == "rename_key":
            hits = [kk for kk in d if sha_text(kk) == e["old_key_sha256"]]
            if len(hits) != 1:
                sys.exit(f"{GATE_JSON}: keyed top-level key for the rename "
                         f"matches {len(hits)} keys (need 1); refusing")
            old = hits[0]
            d = dict((e["new_key"] if kk == old else kk, vv) for kk, vv in d.items())
            listed.append({"op": "rename_key", "key_position": list(d).index(e["new_key"]),
                           "old_key_sha256": e["old_key_sha256"],
                           "class": e["class"], "new_key": e["new_key"],
                           "value_unchanged": True})
        else:
            sys.exit(f"{GATE_JSON}: unknown op {e['op']!r}")
    out = json.dumps(d, indent=1).encode("utf-8")
    # numeric identity: every non-string leaf equal (value and type) and the
    # serialized numeric tokens identical in sequence
    rec = json.loads(raw)
    renames = {kk: e["new_key"] for e in GATE_JSON_EDITS if e["op"] == "rename_key"
               for kk in rec if sha_text(kk) == e["old_key_sha256"]}
    a = [(tuple(renames.get(x, x) if i == 0 else x for i, x in enumerate(p)), v, type(v))
         for p, v in _walk_nonstring(rec)]
    b = [(tuple(p), v, type(v)) for p, v in _walk_nonstring(d)]
    if a != b:
        sys.exit(f"{GATE_JSON}: a non-string value changed; refusing")
    if numeric_tokens(raw.decode("utf-8")) != numeric_tokens(out.decode("utf-8")):
        sys.exit(f"{GATE_JSON}: numeric tokens differ after the edit; refusing")
    return out, listed


def v1_hunks(name, record_text, shipped_text, classes):
    a, b = record_text.split("\n"), shipped_text.split("\n")
    sm = difflib.SequenceMatcher(a=a, b=b, autojunk=False)
    hunks = []
    for tag, i1, i2, j1, j2 in sm.get_opcodes():
        if tag == "equal":
            continue
        cls = classes.get(i1 + 1)
        if cls is None:
            sys.exit(f"{name}: unlabeled hunk at record line {i1 + 1} "
                     f"(shipped line {j1 + 1}); refusing -- label it in V1_FILES")
        hunks.append({"record_line": i1 + 1, "record_n": i2 - i1,
                      "old_sha256": sha_text("\n".join(a[i1:i2])),
                      "shipped_line": j1 + 1, "shipped_n": j2 - j1,
                      "class": cls})
    labeled = set(classes)
    seen = {h["record_line"] for h in hunks}
    if labeled - seen:
        sys.exit(f"{name}: V1_FILES labels record lines {sorted(labeled - seen)} "
                 f"that are not hunks; refusing")
    return hunks


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--source", required=True,
                    help="the record directory (basename %s)" % RECORD_DIRNAME)
    a = ap.parse_args()
    os.makedirs(DEST, exist_ok=True)
    record = {}
    for name in RECORD_FILES:
        p = os.path.join(a.source, name)
        if not os.path.isfile(p):
            sys.exit(f"record file missing: {p}")
        record[name] = open(p, "rb").read()
    manifest_lines = sorted(f"{name} {sha_bytes(record[name])}\n" for name in RECORD_FILES)
    manifest_sha = sha_text("".join(manifest_lines))

    files = []
    for name in RECORD_FILES:
        raw = record[name]
        rel = f"pins/phylo_r2_enclosure/{name}"
        entry = {"relpath": rel, "record_name": name,
                 "record_sha256": sha_bytes(raw), "size_record": len(raw)}
        if name in SCRUB:
            text = apply_scrub(name, raw.decode("utf-8"), SCRUB[name])
            out = text.encode("utf-8")
            entry["kind"] = "scrubbed"
            entry["scrub"] = scrub_record(SCRUB[name])
            if name.endswith(".py"):
                if not ast_identical(raw.decode("utf-8"), text):
                    sys.exit(f"{name}: the scrub changed CODE (AST differs with "
                             f"docstrings stripped); refusing")
                entry["code_ast_identical"] = True
            open(os.path.join(DEST, name), "wb").write(out)
        elif name == GATE_JSON:
            out, listed = edit_gate_json(raw)
            entry["kind"] = "json-edited"
            entry["edits"] = listed
            entry["numeric_values_identical"] = True
            open(os.path.join(DEST, name), "wb").write(out)
        else:
            dest = os.path.join(DEST, name)
            if not os.path.isfile(dest):
                sys.exit(f"{name}: shipped v1 file missing at {dest}; this script "
                         f"does not regenerate v1 files")
            out = open(dest, "rb").read()
            spec = V1_FILES[name]
            entry["kind"] = "base-package-adapted"
            entry["note"] = spec["note"]
            entry["hunks"] = v1_hunks(name, raw.decode("utf-8"),
                                      out.decode("utf-8"), spec["classes"])
            if name.endswith(".py"):
                entry["code_ast_identical"] = ast_identical(raw.decode("utf-8"),
                                                            out.decode("utf-8"))
        entry["sha256"] = sha_bytes(out)
        entry["size"] = len(out)
        files.append(entry)

    prov = {
        "producer": {"script": os.path.relpath(os.path.abspath(__file__), PKG),
                     "script_sha256": sha_bytes(open(__file__, "rb").read()),
                     "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")},
        "note": ("the stage-2 R2 engine record, vendored with a keyed scrub: "
                 "enclosure_v2.py and enclosure_v3.py carry comment/docstring-only "
                 "edits and are code-identical to the record (AST equal with "
                 "docstrings stripped); RIGOR_V2.md and RIGOR_V3.md drop an "
                 "operations narrative, internal labels and references to "
                 "files the package does not ship; GATE_RESULTS_V3.json carries "
                 "keyed edits to four string entries and one key rename with every "
                 "numeric value byte-identical; the v1 enclosure.py and RIGOR.md "
                 "are shipped as adapted by the base package before this record "
                 "existed (their difference from the record is listed per hunk, "
                 "and the v1 module is NOT code-identical to the record).  No "
                 "removed text is recorded: each removed span is identified by "
                 "its line span in the record and its sha256."),
        "conventions": CONVENTIONS,
        "record": {
            "dirname": RECORD_DIRNAME,
            "files": {name: sha_bytes(record[name]) for name in RECORD_FILES},
            "record_manifest_sha256": manifest_sha,
            "record_copy": ("an unmodified copy of these seven files is held "
                            "outside the package under a directory of the same "
                            "basename, beside a MANIFEST.sha256 (sha256sum "
                            "format); the package ships no path to it"),
        },
        "files": files,
    }
    with open(os.path.join(DEST, "PROVENANCE.json"), "w", encoding="utf-8") as f:
        json.dump(prov, f, indent=1, ensure_ascii=False)
    for fi in files:
        print(f"{fi['relpath']}: sha256 {fi['sha256'][:16]} record "
              f"{fi['record_sha256'][:16]} kind={fi['kind']}")
    print(f"record manifest sha256 {manifest_sha[:16]}")
    print("PROVENANCE.json written")


if __name__ == "__main__":
    main()
