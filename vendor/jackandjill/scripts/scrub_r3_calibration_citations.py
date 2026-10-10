#!/usr/bin/env python3
"""Scrub the producing campaign's run-tree citations out of the shipped R3
calibration tables and their case manifests (pins/phylo_r3_package/
certified_evidence/data/calibration_k2p_v1*/): the tables were graded on a
campaign whose provenance block named its run tree ('runs/<name>') and its
engine's path there, its field-context note cited a benchmark record in
that tree, and each cases/MANIFEST.json row named its case file by a
run-tree path.  A shipped record carries no run-tree citation (the
package's ONE text rule, phyloexact.textscan; gate V36 scans every pinned
record and every JSON file under the pinned R3 package).

The rewrite, one place each:
  provenance.campaign  -> '<the campaign's run tree on the producing host>'
  provenance.engine    -> '<the campaign's exact engine on the producing host (no sha recorded here)>'
  field_context.note   -> the run-tree citation replaced by 'the campaign's
                          benchmark record (not shipped)'
  grading              -> the parenthesised run-tree citation of the micro
                          engine replaced by 'the campaign's exact engine on the
                          producing host'
  cases/MANIFEST.json  -> each row's 'source' reduced to the case file's
                          basename, which must be shipped beside the manifest
                          (asserted)
Every other byte of every file is unchanged (indent=1 formatting, no
trailing newline, kept -- asserted by a round trip); the anchors, runs,
tolerances and cases blocks the estimator reads are untouched, so every
tolerance and banked cell is byte-identical.  Each table gets a 'scrub'
block (this script and its sha, the rule, the rewrites made, the sha256 of
the table before the scrub, the time), and the PIN_SHA256 entries of the
scrubbed tables are regenerated from the shipped bytes (never hand-typed).
Idempotent: a second run finds nothing to rewrite and re-pins the same shas.

    python3 scripts/scrub_r3_calibration_citations.py
"""
import hashlib, json, os, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.dirname(HERE)
sys.path.insert(0, PKG)
from phyloexact.lanes._pins import PIN_RELPATH                      # noqa: E402
from phyloexact.textscan import record_text_scan, record_text_clean  # noqa: E402

PINS_PY = os.path.join(PKG, "phyloexact", "lanes", "_pins.py")
TABLES = ("r3_calibration_table_k2p", "r3_calibration_table_k2p_v1_1", "r3_calibration_table")
CAMPAIGN = "<the campaign's run tree on the producing host>"
ENGINE = "<the campaign's exact engine on the producing host (no sha recorded here)>"
NOTE_CITE = re.compile(r"see runs/[A-Za-z0-9_.@+~-]+/\S+")
NOTE_REPL = "see the campaign's benchmark record (not shipped)"
GRADING_CITE = re.compile(r"runs/[A-Za-z0-9_.@+~-]+(?:/\S*)?")
GRADING_REPL = "the campaign's exact engine on the producing host"
RULE = ("provenance.campaign and provenance.engine replaced by bracketed placeholders; the run-tree citation in "
        "field_context.note replaced by 'the campaign's benchmark record (not shipped)' and the one in grading by "
        "'the campaign's exact engine on the producing host'; each cases/MANIFEST.json "
        "row's source reduced to the case file's basename (shipped beside the manifest, asserted); every other byte "
        "unchanged (indent=1, no trailing newline); the table's text clean under phyloexact.textscan (asserted)")


def sha(b):
    return hashlib.sha256(b).hexdigest()


def dump(o):
    return json.dumps(o, indent=1).encode("utf-8")


def stamp():
    return subprocess.check_output(["date", "-u", "+%Y-%m-%dT%H:%M:%SZ"], text=True).strip()


def load(path):
    raw = open(path, "rb").read()
    d = json.loads(raw)
    if dump(d) != raw:
        sys.exit(f"{os.path.relpath(path, PKG)}: does not round-trip through json (indent=1, no newline); refusing")
    return d, raw


def scrub_table(key):
    path = os.path.join(PKG, PIN_RELPATH[key])
    d, raw = load(path)
    rewrites = []
    prov = d.get("provenance")
    if isinstance(prov, dict):
        for k, repl in (("campaign", CAMPAIGN), ("engine", ENGINE)):
            v = prov.get(k)
            if isinstance(v, str) and not record_text_clean(record_text_scan(v)):
                prov[k] = repl
                rewrites.append(f"provenance.{k}")
    fc = d.get("field_context")
    if isinstance(fc, dict) and isinstance(fc.get("note"), str) and NOTE_CITE.search(fc["note"]):
        fc["note"] = NOTE_CITE.sub(NOTE_REPL, fc["note"])
        rewrites.append("field_context.note")
    if isinstance(d.get("grading"), str) and GRADING_CITE.search(d["grading"]):
        d["grading"] = GRADING_CITE.sub(GRADING_REPL, d["grading"])
        rewrites.append("grading")
    man = os.path.join(os.path.dirname(path), "cases", "MANIFEST.json")
    man_rw = 0
    if os.path.isfile(man):
        rows, mraw = load(man)
        for row in rows:
            src = row.get("source")
            if isinstance(src, str) and not record_text_clean(record_text_scan(src)):
                base = os.path.basename(src)
                if not os.path.isfile(os.path.join(os.path.dirname(man), base)):
                    sys.exit(f"{os.path.relpath(man, PKG)}: {src!r} names a case file not shipped beside the manifest; refusing")
                row["source"] = base
                man_rw += 1
        mout = dump(rows)
        if mout != mraw:
            if not record_text_clean(record_text_scan(mout)):
                sys.exit(f"{os.path.relpath(man, PKG)}: not clean after the rewrite; refusing")
            open(man, "wb").write(mout)
            rewrites.append(f"cases/MANIFEST.json ({man_rw} sources -> basenames)")
    if rewrites:
        prev = d.get("scrub") if isinstance(d.get("scrub"), dict) else None
        d["scrub"] = {"rule": RULE, "script": os.path.relpath(os.path.abspath(__file__), PKG),
                      "script_sha256": sha(open(__file__, "rb").read()),
                      "table_sha256_before_scrub": (prev or {}).get("table_sha256_before_scrub", sha(raw)),
                      "rewrites": sorted(set((prev or {}).get("rewrites", [])) | set(rewrites)),
                      "applied_utc": stamp()}
        out = dump(d)
        if not record_text_clean(record_text_scan(out)):
            sys.exit(f"{os.path.relpath(path, PKG)}: not clean after the rewrite; refusing")
        open(path, "wb").write(out)
    print(f"{PIN_RELPATH[key]}: {len(rewrites)} rewrite(s) {rewrites}; sha256 {sha(open(path, 'rb').read())}")
    return bool(rewrites)


def repin(keys):
    src = open(PINS_PY, encoding="utf-8").read()
    for key in keys:
        h = sha(open(os.path.join(PKG, PIN_RELPATH[key]), "rb").read())
        pat = re.compile(r'("%s": \()"[0-9a-f]{40}"\n(\s+)"[0-9a-f]{24}"\)' % re.escape(key))
        src, n = pat.subn(lambda m: '%s"%s"\n%s"%s")' % (m.group(1), h[:40], m.group(2), h[40:]), src)
        if n != 1:
            sys.exit(f"{key}: {n} PIN_SHA256 entries matched in _pins.py (expected exactly 1); refusing")
        print(f"PIN_SHA256[{key}] = {h}")
    open(PINS_PY, "w", encoding="utf-8").write(src)


def main():
    for key in TABLES:
        scrub_table(key)
    repin(TABLES)


if __name__ == "__main__":
    main()
