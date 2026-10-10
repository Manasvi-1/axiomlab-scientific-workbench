#!/usr/bin/env python3
"""Scrub the vendored engine notes and engines under pins/ of what a shipped
file must not carry -- the producing fleet's run-tree and sibling-tree
citations, its host-size and timing claims, and the LIVE sibling / environment
sys.path fallbacks of the vendored engines (a pinned engine imports through
the pin layer only: the vendored directory beside it ships every module it
imports) -- and record the scrub.

The rewrites are a fixed table (REWRITES: file, the exact span removed, its
replacement, the class), each span asserted to occur exactly once before the
rewrite; every other byte of every file is unchanged.  The removed text is
never recorded: the record carries the sha256 of each removed span, the
replacement and the class, the sha256 of each file before and after, the pin
key of each pinned file re-pinned from the shipped bytes (never hand-typed),
and a producer block through scripts/_producer.git_info (the script and its
sha, the package head WITH ITS TREE, the dirty flag -- computed BEFORE any
file is written, so run from a committed clean tree).  Idempotent: a second
run finds every span already replaced, rewrites nothing and re-emits the
record with the same file shas; a listed file changed AFTER the scrub under
supersessions the pin table's HISTORY records keeps its scrub row (before /
after carried) with a changed_since_scrub note naming its current sha.

The files whose bytes a shipped MEASUREMENT record binds are not touched:
pins/phylo_r2_enclosure/RIGOR_V3.md (its sha is the rigor_doc.sha256 of
every leg of the shipped R2 measurement receipts) keeps its text and is
listed BY NAME in gate V36's scan exemption with the reason and its exact
hits.  The R2 vendoring record (pins/phylo_r2_enclosure/PROVENANCE.json)
carries the shipped sha of RIGOR.md: its entry is updated to the scrubbed
sha with a pointer to this record, and the vendoring record is re-pinned.

    python3 scripts/scrub_pinned_notes.py
"""
import hashlib, json, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.dirname(HERE)
sys.path.insert(0, PKG)
sys.path.insert(0, HERE)
import phyloexact                                                    # noqa: E402,F401  (FIRST: the pin finder then governs scripts/, so _producer loads from source, never a stale pyc)
from phyloexact.lanes._pins import PIN_RELPATH                       # noqa: E402
from _producer import git_info                                       # noqa: E402  (the ONE producer helper, through the finder)
from phyloexact.textscan import record_text_scan                     # noqa: E402  (the ONE text rule)

PINS_PY = os.path.join(PKG, "phyloexact", "lanes", "_pins.py")
RECORD_KEY = "pinned_notes_scrub"
RULE = ("fleet run-tree and sibling-tree citations replaced by a description of the record they named (not shipped) or by "
        "the bundle path of the shipped copy; host-size and timing claims of the producing runs removed; the live sibling "
        "and environment sys.path fallbacks of the vendored engines removed (the vendored directory ships every module "
        "imported); every other byte unchanged; the removed spans recorded by sha256 only; each pinned file re-pinned "
        "from the shipped bytes; the R2 vendoring record's RIGOR.md entry updated to the scrubbed sha")

# (relpath, [(removed span, replacement, class), ...])
REWRITES = [
    ("pins/phylo_r2_enclosure/RIGOR.md", [
        ("pipeline (`../realdata_battery/trnaq-anchor-control.exact.json`, two disjoint prime sets).",
         "pipeline (its exact-rational reference record, not shipped; two disjoint prime sets).",
         "sibling-tree citation of a reference record the package does not ship"),
        ("**Result (90 procs, prec=128):** all three trnaq",
         "**Result (prec=128):** all three trnaq",
         "host-size claim of the producing run"),
        ("(12|34), 1.2e-35 (13|24), 6.6e-36 (14|23); wall 13–17 s per case.",
         "(12|34), 1.2e-35 (13|24), 6.6e-36 (14|23).",
         "timing claim of the producing run"),
    ]),
    ("pins/phylo_k2p_engine/ENGINE.md", [
        ("`../phylo_gkz/bigN/…` control below) are the ORIGIN-TREE gate records; they",
         "independent exact result cited below) are the ORIGIN-TREE gate records; they",
         "sibling-tree citation of a record the package does not ship"),
        ("usable sites, shipped at `../phylo_gkz/realdata/trnaq_quartet.fasta`. The",
         "usable sites, shipped at `pins/phylo_gkz/realdata/trnaq_quartet.fasta`. The",
         "sibling-tree citation of a shipped file, replaced by its bundle path"),
        ("(`../phylo_gkz/realdata/counts_trnaq_rf00005.json`). K2P split:",
         "(`pins/phylo_gkz/realdata/counts_trnaq_rf00005.json`). K2P split:",
         "sibling-tree citation of a shipped file, replaced by its bundle path"),
        ("modular/CRT arithmetic (`../phylo_gkz/bigN/trnaq_exact_result.json`)\n"
         "   byte-identically: 188-digit numerator and 302-digit denominator. Wall:\n"
         "   293 s total (172 s array build: 3-D base 61,754 points + 5-D mixed cone\n"
         "   4.42M points; 117 s contraction, 6.0e8 madds). This is a real-data N=68",
         "modular/CRT arithmetic (its exact result record, not shipped)\n"
         "   byte-identically: 188-digit numerator and 302-digit denominator. Work:\n"
         "   3-D base 61,754 points + 5-D mixed cone 4.42M points in the array build;\n"
         "   6.0e8 madds in the contraction. This is a real-data N=68",
         "sibling-tree citation of a record the package does not ship; timing claim of the producing run"),
    ]),
    ("pins/phylo_r3_package/README.md", [
        ("engine (`../phylo_k2p_engine`; normalized = Z*(3/2)^nedge).",
         "engine (`pins/phylo_k2p_engine`; normalized = Z*(3/2)^nedge).",
         "sibling-tree citation of a shipped directory, replaced by its bundle path"),
        ("K2P engine at `../phylo_k2p_engine`, calibrated through N<=32) with the",
         "K2P engine at `pins/phylo_k2p_engine`, calibrated through N<=32) with the",
         "sibling-tree citation of a shipped directory, replaced by its bundle path"),
    ]),
    ("pins/phylo_k2p_engine/engine.py", [
        ("# x0 adversary machinery (common.py -- reused, cited).  Resolution order:\n"
         "# $PHYLOEXACT_K2P_LEMMA_DIR/x0 when set, the vendored copy next to this\n"
         "# file (x0/), then a sibling lemma tree (../phylo_k2p_lemma/x0).  Absent\n"
         "# everywhere -> refuse loudly, naming the override.\n"
         "_HERE = os.path.dirname(os.path.abspath(__file__))\n"
         "_X0_ENV = os.environ.get(\"PHYLOEXACT_K2P_LEMMA_DIR\")\n"
         "_X0_CANDIDATES = ([os.path.join(_X0_ENV, \"x0\")] if _X0_ENV else []) + [\n"
         "    os.path.join(_HERE, \"x0\"),\n"
         "    os.path.join(os.path.dirname(_HERE), \"phylo_k2p_lemma\", \"x0\"),\n"
         "]\n"
         "for _x0 in _X0_CANDIDATES:\n"
         "    if os.path.isfile(os.path.join(_x0, \"common.py\")):\n"
         "        sys.path.insert(0, _x0)\n"
         "        break\n"
         "else:\n"
         "    raise ImportError(\n"
         "        \"engine.py: x0 machinery (common.py) not found; searched \"\n"
         "        + \", \".join(_X0_CANDIDATES)\n"
         "        + \".  Set PHYLOEXACT_K2P_LEMMA_DIR to the K2P lemma tree (the \"\n"
         "        \"directory whose x0/ subdirectory contains common.py).\")\n",
         "# x0 adversary machinery (common.py -- reused, cited): the vendored copy\n"
         "# next to this file (x0/), a pinned module of its own imported through the\n"
         "# pin layer's finder; no sibling tree and no environment override is\n"
         "# consulted (a pinned engine imports through the pin layer only).\n"
         "_HERE = os.path.dirname(os.path.abspath(__file__))\n"
         "_X0 = os.path.join(_HERE, \"x0\")\n"
         "if not os.path.isfile(os.path.join(_X0, \"common.py\")):\n"
         "    raise ImportError(\"engine.py: the vendored x0 machinery (x0/common.py beside this file) is absent\")\n"
         "if _X0 not in sys.path:\n"
         "    sys.path.insert(0, _X0)\n",
         "live sibling-tree and environment sys.path fallbacks of a pinned engine"),
    ]),
    ("pins/phylo_gpu/kit/core_spec.py", [
        ("HERE = os.path.dirname(os.path.abspath(__file__))\n"
         "for _p in (HERE, os.path.dirname(HERE) + '/consA',\n"
         "           os.path.dirname(HERE) + '/consA/bench'):\n"
         "    if _p not in sys.path:\n"
         "        sys.path.insert(0, _p)\n"
         "# the kit directory (HERE, above) ships every module imported below;\n"
         "# $PHYLOEXACT_GKZ_DIR (a phylo-gkz source tree) takes precedence when set.\n"
         "GKZ = os.environ.get('PHYLOEXACT_GKZ_DIR')\n"
         "for _p in ((GKZ, f'{GKZ}/realdata', f'{GKZ}/bigN') if GKZ else ()):\n"
         "    if _p not in sys.path:\n"
         "        sys.path.insert(0, _p)\n",
         "HERE = os.path.dirname(os.path.abspath(__file__))\n"
         "# the kit directory (HERE) ships every module imported below; no sibling\n"
         "# tree and no environment override is consulted (the pin layer's finder\n"
         "# governs the kit)\n"
         "if HERE not in sys.path:\n"
         "    sys.path.insert(0, HERE)\n",
         "live sibling-tree and environment sys.path fallbacks of a pinned engine"),
    ]),
    ("pins/phylo_gpu/kit/core_mc.py", [
        ("# the kit directory (inserted below) ships every module imported here;\n"
         "# $PHYLOEXACT_GKZ_DIR (a phylo-gkz source tree) takes precedence when set.\n"
         "GKZ = os.environ.get('PHYLOEXACT_GKZ_DIR')\n"
         "for _p in ((GKZ, f'{GKZ}/realdata', f'{GKZ}/bigN') if GKZ else ()):\n"
         "    if _p not in sys.path:\n"
         "        sys.path.insert(0, _p)\n"
         "sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))\n"
         "sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + '/consA')\n",
         "# the kit directory (inserted below) ships every module imported here; no\n"
         "# sibling tree and no environment override is consulted (the pin layer's\n"
         "# finder governs the kit)\n"
         "sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))\n",
         "live sibling-tree and environment sys.path fallbacks of a pinned engine"),
    ]),
    ("pins/phylo_gpu/kit/w_spec.py", [
        ("HERE = os.path.dirname(os.path.abspath(__file__))\n"
         "sys.path.insert(0, os.path.dirname(HERE) + '/consA/bench')\n",
         "HERE = os.path.dirname(os.path.abspath(__file__))\n"
         "if HERE not in sys.path:\n"
         "    sys.path.insert(0, HERE)      # the kit directory ships fast_core; no sibling tree is consulted\n",
         "live sibling-tree sys.path fallback of a vendored kit module"),
    ]),
    ("pins/phylo_gpu/kit/parseval_engine.py", [
        ("# module resolution: the kit directory itself ships every module imported\n"
         "# below; $PHYLOEXACT_GKZ_DIR (a phylo-gkz source tree) takes precedence\n"
         "# when set.\n"
         "_HERE = os.path.dirname(os.path.abspath(__file__))\n"
         "_GKZ = os.environ.get('PHYLOEXACT_GKZ_DIR')\n"
         "for _p in [_HERE] + ([f'{_GKZ}/bigN', f'{_GKZ}/realdata', _GKZ]\n"
         "                     if _GKZ else []):\n"
         "    if _p not in sys.path:\n"
         "        sys.path.insert(0, _p)\n",
         "# module resolution: the kit directory itself ships every module imported\n"
         "# below; no environment override is consulted.\n"
         "_HERE = os.path.dirname(os.path.abspath(__file__))\n"
         "if _HERE not in sys.path:\n"
         "    sys.path.insert(0, _HERE)\n",
         "live environment sys.path fallback of a pinned engine"),
    ]),
    ("pins/phylo_gpu/kit/b3_5d_smart.py", [
        ("# module resolution: the kit directory itself ships every module imported\n"
         "# below; $PHYLOEXACT_GKZ_DIR (a phylo-gkz source tree) takes precedence\n"
         "# when set.\n"
         "_HERE = os.path.dirname(os.path.abspath(__file__))\n"
         "_GKZ = os.environ.get('PHYLOEXACT_GKZ_DIR')\n"
         "for _p in [_HERE] + ([f'{_GKZ}/bigN', f'{_GKZ}/realdata', _GKZ]\n"
         "                     if _GKZ else []):\n"
         "    if _p not in sys.path:\n"
         "        sys.path.insert(0, _p)\n",
         "# module resolution: the kit directory itself ships every module imported\n"
         "# below; no environment override is consulted.\n"
         "_HERE = os.path.dirname(os.path.abspath(__file__))\n"
         "if _HERE not in sys.path:\n"
         "    sys.path.insert(0, _HERE)\n",
         "live environment sys.path fallback of a vendored kit module"),
    ]),
    ("pins/phylo_gpu/kit/b3_recurrence.py", [
        ("# module resolution: the kit directory itself ships every module imported\n"
         "# below; $PHYLOEXACT_GKZ_DIR (a phylo-gkz source tree) takes precedence\n"
         "# when set.\n"
         "_HERE = os.path.dirname(os.path.abspath(__file__))\n"
         "_GKZ = os.environ.get('PHYLOEXACT_GKZ_DIR')\n"
         "for _p in [_HERE] + ([f'{_GKZ}/bigN', f'{_GKZ}/realdata', _GKZ]\n"
         "                     if _GKZ else []):\n"
         "    if _p not in sys.path:\n"
         "        sys.path.insert(0, _p)\n",
         "# module resolution: the kit directory itself ships every module imported\n"
         "# below; no environment override is consulted.\n"
         "_HERE = os.path.dirname(os.path.abspath(__file__))\n"
         "if _HERE not in sys.path:\n"
         "    sys.path.insert(0, _HERE)\n",
         "live environment sys.path fallback of a vendored kit module"),
    ]),
    ("pins/phylo_gpu/kit/latent.py", [
        ("# module resolution: the kit directory itself ships every module imported\n"
         "# below; $PHYLOEXACT_GKZ_DIR (a phylo-gkz source tree) takes precedence\n"
         "# when set.\n"
         "_HERE = os.path.dirname(os.path.abspath(__file__))\n"
         "GKZ = os.environ.get('PHYLOEXACT_GKZ_DIR')\n"
         "for _p in [_HERE] + ([f'{GKZ}/bigN', f'{GKZ}/realdata', GKZ] if GKZ else []):\n"
         "    if _p not in sys.path:\n"
         "        sys.path.insert(0, _p)\n",
         "# module resolution: the kit directory itself ships every module imported\n"
         "# below; no environment override is consulted.\n"
         "_HERE = os.path.dirname(os.path.abspath(__file__))\n"
         "if _HERE not in sys.path:\n"
         "    sys.path.insert(0, _HERE)\n",
         "live environment sys.path fallback of a vendored kit module"),
    ]),
    ("pins/phylo_gpu/kit/p0_moment_oracle.py", [
        ("# module resolution: the kit directory itself ships every module imported\n"
         "# below; $PHYLOEXACT_GKZ_DIR (a phylo-gkz source tree, with realdata/ and\n"
         "# the b4 reference bank) takes precedence when set and is REQUIRED for the\n"
         "# __main__ selftest.\n"
         "_HERE = os.path.dirname(os.path.abspath(__file__))\n"
         "GKZ = os.environ.get('PHYLOEXACT_GKZ_DIR')\n"
         "for _p in [_HERE] + ([f'{GKZ}/realdata', GKZ] if GKZ else []):\n"
         "    if _p not in sys.path:\n"
         "        sys.path.insert(0, _p)\n",
         "# module resolution: the kit directory itself ships every module imported\n"
         "# below; no environment override is consulted for CODE.  The b4 reference\n"
         "# bank the __main__ selftest reads is DATA named by $PHYLOEXACT_GKZ_DIR\n"
         "# (the selftest refuses by name without it; nothing is imported from there).\n"
         "_HERE = os.path.dirname(os.path.abspath(__file__))\n"
         "GKZ = os.environ.get('PHYLOEXACT_GKZ_DIR')\n"
         "if _HERE not in sys.path:\n"
         "    sys.path.insert(0, _HERE)\n",
         "live environment sys.path fallback of a vendored kit module (its data reference kept)"),
    ]),
]
# the R2 vendoring record's entry for RIGOR.md (its shipped sha) is updated to
# the scrubbed sha, with a pointer to this record
R2_PROVENANCE = "pins/phylo_r2_enclosure/PROVENANCE.json"


def sha(b):
    return hashlib.sha256(b).hexdigest()


def _key_of(rel):
    return next((k for k, r in PIN_RELPATH.items() if r == rel), None)


def _prior_rows():
    """The rows of the record ALREADY SHIPPED (an idempotent re-run keeps each
    file's historical sha256_before -- the bytes before the one-time scrub,
    which the pin table's HISTORY names -- instead of re-reading the already
    scrubbed bytes as 'before')."""
    dest = os.path.join(PKG, PIN_RELPATH[RECORD_KEY])
    try:
        return {r["relpath"]: r for r in json.load(open(dest)).get("files", []) if isinstance(r, dict) and "relpath" in r}
    except (OSError, ValueError):
        return {}


_PRIOR = None


def _chain_reaches(key, start, target):
    """True when the pin table's HISTORY carries ``start`` as a superseded sha
    of ``key`` and its chain ('by' links) reaches ``target``: the file was
    changed AFTER the scrub under recorded supersessions."""
    from phyloexact.lanes._pins import PIN_HISTORY
    ents = list(PIN_HISTORY.get(key, ()))
    cur, seen = next((e for e in ents if e.get("sha256") == start), None), set()
    while cur is not None and cur.get("sha256") not in seen:
        seen.add(cur.get("sha256"))
        if cur.get("by") == target:
            return True
        cur = next((e for e in ents if e.get("sha256") == cur.get("by")), None)
    return False


def _carry_before(rel, before, after, done):
    """On an idempotent re-run (nothing applied, the bytes already the scrubbed
    ones) the historical row is CARRIED from the shipped record: its
    sha256_before when the row's sha256_after is the current bytes' sha, and
    its (sha256_before, sha256_after) PAIR when the file was changed again
    AFTER the scrub under supersessions the pin table's HISTORY records (the
    chain from the row's sha256_after reaches the current sha) -- the scrub
    row keeps documenting the scrub step, the later change is HISTORY's.
    Returns (before, after_recorded, carried, changed_since_sha | None)."""
    global _PRIOR
    if _PRIOR is None:
        _PRIOR = _prior_rows()
    row = _PRIOR.get(rel)
    idem = before == after and all(not e.get("applied") for e in done) and isinstance(row, dict) and isinstance(row.get("sha256_before"), str)
    if idem and row.get("sha256_after") == after:
        return row["sha256_before"], after, True, None
    key = _key_of(rel)
    if idem and key and isinstance(row.get("sha256_after"), str) and _chain_reaches(key, row["sha256_after"], after):
        return row["sha256_before"], row["sha256_after"], True, after
    return before, after, False, None


def scrub_file(rel, entries):
    path = os.path.join(PKG, rel)
    raw = open(path, "rb").read()
    text = raw.decode("utf-8")
    before = sha(raw)
    done = []
    for old, new, cls in entries:
        n_old, n_new = text.count(old), text.count(new)
        if n_old == 1:
            text = text.replace(old, new, 1)
            done.append({"removed_span_sha256": sha(old.encode("utf-8")), "removed_span_chars": len(old),
                         "replacement": new, "class": cls, "applied": True})
        elif n_old == 0 and n_new >= 1:
            done.append({"removed_span_sha256": sha(old.encode("utf-8")), "removed_span_chars": len(old),
                         "replacement": new, "class": cls, "applied": False, "note": "already applied"})
        else:
            sys.exit(f"{rel}: the span to remove occurs {n_old} times (expected exactly 1); refusing")
    out = text.encode("utf-8")
    if rel.endswith(".py"):
        compile(text, rel, "exec")            # the rewritten engine still parses
    scan_text = text.split("\n", 1)[1] if (rel.endswith(".py") and text.startswith("#!")) else text
    hits = {k: v for k, v in record_text_scan(scan_text, obj=False).items() if v}
    if hits:
        sys.exit(f"{rel}: not clean under the ONE text rule after the scrub: {hits}; refusing")
    if out != raw:
        open(path, "wb").write(out)
    now = sha(out)
    before, after, carried, changed_since = _carry_before(rel, before, now, done)
    print(f"{rel}: {sum(1 for e in done if e['applied'])} rewrite(s) applied, {sum(1 for e in done if not e['applied'])} "
          f"already applied; sha256 {before[:16]} -> {after[:16]}" + (" (before carried from the shipped record: idempotent re-emission)" if carried else "")
          + (f"; CHANGED SINCE the scrub under recorded supersessions, now {changed_since[:16]} (the pin table's HISTORY carries the chain)" if changed_since else ""))
    row = {"relpath": rel, "pin_key": _key_of(rel), "sha256_before": before, "sha256_after": after, "rewrites": done}
    if changed_since:
        row["changed_since_scrub"] = {"sha256_now": changed_since,
                                      "how": "the file changed after the scrub under supersessions recorded in the pin table's HISTORY for its key; "
                                             "the chain from sha256_after reaches sha256_now"}
    return row


def update_r2_provenance(rigor_after):
    path = os.path.join(PKG, R2_PROVENANCE)
    raw = open(path, "rb").read()
    prov = json.loads(raw)
    hit = [f for f in prov["files"] if f.get("relpath") == "pins/phylo_r2_enclosure/RIGOR.md"]
    if len(hit) != 1:
        sys.exit("the R2 vendoring record carries no single RIGOR.md entry; refusing")
    f = hit[0]
    if f.get("sha256") != rigor_after:
        f["sha256_before_notes_scrub"] = f.get("sha256")
        f["size_before_notes_scrub"] = f.get("size")
        f["sha256"] = rigor_after
        f["size"] = os.path.getsize(os.path.join(PKG, "pins/phylo_r2_enclosure/RIGOR.md"))
        f["notes_scrub"] = ("the shipped RIGOR.md was scrubbed of a sibling-tree citation and the producing run's host-size "
                            "and timing claims after this record was written: the rewrites and the span shas are in "
                            f"{PIN_RELPATH[RECORD_KEY]} (pin {RECORD_KEY}); the hunk list above describes the pre-scrub bytes")
        # the record's own formatting kept: indent=1, ASCII escaping as the vendoring
        # script wrote it, a trailing newline only if it had one
        text = json.dumps(prov, indent=1, ensure_ascii=("\\u" in raw.decode("utf-8")))
        if raw.endswith(b"\n"):
            text += "\n"
        open(path, "w", encoding="utf-8").write(text)
        print(f"{R2_PROVENANCE}: RIGOR.md entry updated to {rigor_after[:16]}")
        return {"relpath": R2_PROVENANCE, "pin_key": _key_of(R2_PROVENANCE), "sha256_before": sha(raw),
                "sha256_after": sha(text.encode("utf-8")), "rewrites": [{"class": "the RIGOR.md entry's shipped sha updated to the scrubbed sha (sha256_before_notes_scrub kept), a notes_scrub pointer added", "applied": True}]}
    _rw = [{"class": "the RIGOR.md entry already carries the scrubbed sha", "applied": False}]
    _b, _a, _carried, _cs = _carry_before(R2_PROVENANCE, sha(raw), sha(raw), _rw)
    return {"relpath": R2_PROVENANCE, "pin_key": _key_of(R2_PROVENANCE), "sha256_before": _b, "sha256_after": _a,
            "rewrites": _rw}


def repin(keys):
    src = open(PINS_PY, encoding="utf-8").read()
    out = {}
    for key in keys:
        h = sha(open(os.path.join(PKG, PIN_RELPATH[key]), "rb").read())
        pat = re.compile(r'("%s": \()"[0-9a-f]{40}"\n(\s+)"[0-9a-f]{24}"\)' % re.escape(key))
        src, n = pat.subn(lambda m: '%s"%s"\n%s"%s")' % (m.group(1), h[:40], m.group(2), h[40:]), src)
        if n != 1:
            sys.exit(f"{key}: {n} PIN_SHA256 entries matched in _pins.py (expected exactly 1); refusing")
        out[key] = h
        print(f"PIN_SHA256[{key}] = {h}")
    open(PINS_PY, "w", encoding="utf-8").write(src)
    return out


def main():
    g = git_info()                      # BEFORE any file is written: the head and tree the scrub ran from
    producer = {"script": os.path.relpath(os.path.abspath(__file__), PKG), "script_sha256": sha(open(__file__, "rb").read()),
                "package_git_head": g.get("package_git_head"), "package_git_tree": g.get("package_git_tree"),
                "package_git_dirty": g.get("package_git_dirty")}
    if producer["package_git_dirty"] is not False or not producer["package_git_head"] or not producer["package_git_tree"]:
        sys.exit("refusing: run from a COMMITTED clean tree of the delivered history (the record names its head and tree): "
                 + "; ".join(g.get("package_git_status", [])[:6]))
    files = [scrub_file(rel, entries) for rel, entries in REWRITES]
    rigor = next(f for f in files if f["relpath"] == "pins/phylo_r2_enclosure/RIGOR.md")
    files.append(update_r2_provenance(rigor["sha256_after"]))
    keys = [f["pin_key"] for f in files if f["pin_key"]]
    pinned = repin(keys)
    for f in files:
        if f["pin_key"]:
            assert pinned[f["pin_key"]] == ((f.get("changed_since_scrub") or {}).get("sha256_now") or f["sha256_after"])
    rec = {"record": "the pinned-notes scrub: the fleet citations, host-size and timing claims and live sibling / environment "
                     "sys.path fallbacks scrubbed out of the vendored engine notes and engines under pins/; each file's "
                     "sha before and after, each removed span by sha256 with its replacement and class; gate V36 holds "
                     "every listed file's shipped bytes to sha256_after and this record to its ship script and head",
           "rule": RULE,
           "frozen_by_name": {"pins/phylo_r2_enclosure/RIGOR_V3.md": "not scrubbed: its sha is the rigor_doc.sha256 of every "
                              "leg of the shipped R2 measurement receipts; its remaining hit of the text rule is declared in "
                              "gate V36's exemption table by name"},
           "files": files, "repinned": pinned, "producer": producer}
    dest = os.path.join(PKG, PIN_RELPATH[RECORD_KEY])
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    text = json.dumps(rec, indent=1) + "\n"
    if any(v for v in record_text_scan(text).values()):
        sys.exit("refusing: the record's own text is not clean under the package's text rule")
    open(dest, "w", encoding="utf-8").write(text)
    h = repin([RECORD_KEY])[RECORD_KEY]
    print(f"{PIN_RELPATH[RECORD_KEY]} written: {len(files)} files, {len(pinned)} re-pinned; sha256 {h}")


if __name__ == "__main__":
    main()
