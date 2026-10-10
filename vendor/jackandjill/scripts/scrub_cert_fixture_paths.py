#!/usr/bin/env python3
"""Scrub the host paths out of the shipped previous-format certificate fixtures
(pins/cert_format_0_1_0/cert_0_1_0_*.json by default -- gate V36's
certificate-format window legs; the 'previous_format_fixtures' rows -- the
genuinely previous-format R3 certificate emitted at 2c9d3d5 -- by the same
rule, each pinned under the key its PROVENANCE row names; and, with
``--dest pins/cert_format_0_2_0 --prefix cert_0_2_0_``, the genuine 0.2.0
fixtures of the branches whose format changed at 0.2.1).  The fixtures were
emitted by the previous package through its own front door and, as emitted,
carry the producing checkout's absolute paths (engine, rigor document,
calibration file, estimator package dir).
A shipped file carries no internal path: the SAME rule the receipt ship
script applies (scripts/ship_r2_receipts.py: `relativize`) rewrites every
absolute path string under the producing package root to its
bundle-relative 'pins/...' / 'phyloexact/...' form; the root is the
segment before the pins directory in the fixture's own path strings (the ship
script's fallback rule -- the fixtures carry no producer block).  Every
other byte of a fixture is unchanged (the emitted formatting, indent=1 with
a trailing newline, round-trips byte-identical), and after the rewrite no
string in a fixture may start with '/' (asserted).  The gate reads the
format window, not the paths.

pins/cert_format_0_1_0/PROVENANCE.json is updated in place: each fixture
row keeps its emitted sha256 as `sha256_emitted`, `sha256` becomes the
sha256 of the SHIPPED (scrubbed) bytes -- the pin table's authority -- and
`paths_rewritten` lists the bundle-relative forms; a `scrub` block records
the rule, this script and its sha256, the package head the scrub ran from
and the time; `emitting_package` (head 51dccfcd, the 0.1.0 tree) is kept
untouched.  The cert_0_1_0_* entries of phyloexact/lanes/_pins.py
PIN_SHA256 (the six fixtures and the PROVENANCE) are then regenerated from
the shipped bytes (never hand-typed).  Idempotent: a second run finds no
rooted string, rewrites nothing and re-pins the same shas.

    python3 scripts/scrub_cert_fixture_paths.py [--dest pins/cert_format_0_2_0 --prefix cert_0_2_0_]
"""
import hashlib, json, os, re, sys
from datetime import datetime, timezone

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.dirname(HERE)
sys.path.insert(0, PKG)
sys.path.insert(0, HERE)
import phyloexact                      # noqa: E402,F401  (FIRST: the pin finder then governs scripts/, so the helper below loads from source, never a stale pyc)
import ship_r2_receipts as ship        # noqa: E402  the scrub rule of record: relativize / _rooted_strings (through the finder)

import argparse
_ap = argparse.ArgumentParser()
_ap.add_argument("--dest", default="pins/cert_format_0_1_0", help="the fixture directory (bundle-relative)")
_ap.add_argument("--prefix", default="cert_0_1_0_", help="the pin-key prefix of the fixtures in that directory")
_ARGS = _ap.parse_args()
DEST = os.path.join(PKG, _ARGS.dest)
PREFIX = _ARGS.prefix
PINS_PY = os.path.join(PKG, "phyloexact", "lanes", "_pins.py")
PROV = os.path.join(DEST, "PROVENANCE.json")
RULE = ("absolute path strings under the producing package root (the segment before the pins directory in the "
        "fixture's own path strings; scripts/ship_r2_receipts.py relativize) rewritten to bundle-relative "
        "'pins/...' / 'phyloexact/...' paths; every other byte of the fixture unchanged (emitted formatting "
        "kept); no rooted path string survives (asserted); the pin table re-generated from the shipped bytes")


def sha(b):
    return hashlib.sha256(b).hexdigest()


def find_root(o):
    """The producing package root: the segment before the pins directory (ship script's fallback rule)."""
    if isinstance(o, dict):
        for v in o.values():
            r = find_root(v)
            if r:
                return r
    elif isinstance(o, list):
        for v in o:
            r = find_root(v)
            if r:
                return r
    elif isinstance(o, str) and o.startswith("/") and "/pins/" in o:
        return o[:o.index("/pins/")]
    elif isinstance(o, str) and o.startswith("/") and "/phyloexact/lanes/" in o:
        # a package-code lane's own path (the labeled adequacy route records
        # phyloexact/lanes/adequacy.py as its engine): the root is the segment
        # before the package directory
        return o[:o.index("/phyloexact/lanes/")]
    return None


def dump(o):
    return (json.dumps(o, indent=1) + "\n").encode("utf-8")


def git_head(path):
    """The package HEAD through the ONE isolated git reader
    (scripts/_producer.py -> phyloexact.validate._git_isolated)."""
    from _producer import git_head as _gh
    return _gh()


def main():
    prov_raw = open(PROV, "rb").read()
    prov = json.loads(prov_raw)
    assert dump(prov) == prov_raw or json.loads(dump(prov)) == prov, "PROVENANCE.json did not round-trip"
    rows = prov["fixtures"]
    # the genuinely previous-format fixtures (PROVENANCE 'previous_format_fixtures',
    # each row naming its own pin key), the accepted-prior-pin fixtures
    # ('accepted_prior_pin_fixtures': genuine certificates of a previous package
    # whose engine / rigor / table shas are accepted prior pins) and the
    # previous-arithmetic fixtures ('previous_arithmetic_fixtures': genuine
    # certificates of a previous release whose arithmetic or displayed spelling
    # changed since without a format change) and the release-kind fixtures
    # ('release_kind_fixtures': genuine certificates of the release of the kinds
    # the other rows do not cover) and the release-matrix fixtures
    # ('release_matrix_fixtures': the release's certificates across kinds x
    # model spellings x inputs) are scrubbed and re-pinned by the same rule
    prev_rows = (list(prov.get("previous_format_fixtures", [])) + list(prov.get("accepted_prior_pin_fixtures", []))
                 + list(prov.get("previous_arithmetic_fixtures", [])) + list(prov.get("release_kind_fixtures", []))
                 + list(prov.get("release_matrix_fixtures", [])))
    table = []
    for row in rows + prev_rows:
        fp = os.path.join(DEST, row["file"])
        raw = open(fp, "rb").read()
        d = json.loads(raw)
        if dump(d) != raw:
            sys.exit(f"{row['file']}: the file does not round-trip byte-identical through json (indent=1); "
                     "the scrub would change bytes outside the path strings; refusing")
        if "sha256_emitted" not in row:
            if sha(raw) != row["sha256"]:
                sys.exit(f"{row['file']}: on-disk sha {sha(raw)[:16]} != the PROVENANCE's emitted sha "
                         f"{row['sha256'][:16]}; the fixture is not the emitted one; refusing")
            row["sha256_emitted"] = row["sha256"]
        root = find_root(d)
        log = set()
        d2 = ship.relativize(d, [root] if root else [], log)
        rooted = ship._rooted_strings(d2)
        if rooted:
            sys.exit(f"{row['file']}: {len(rooted)} rooted path string(s) survive the rewrite, e.g. "
                     f"{rooted[0][:80]!r}; refusing")
        out = dump(d2)
        if out != raw:
            open(fp, "wb").write(out)
        row["sha256"] = sha(out)
        row["paths_rewritten"] = sorted(set(row.get("paths_rewritten", [])) | log)
        table.append((row["file"], row["sha256_emitted"], sha(raw), row["sha256"], len(log), root))
    changed = any(t[2] != t[3] for t in table)
    prev_scrub = prov.get("scrub") if isinstance(prov.get("scrub"), dict) else None
    keep_event = bool(prev_scrub and not changed and prev_scrub.get("applied_utc"))
    prov["scrub"] = {
        "rule": RULE,
        "script": os.path.relpath(os.path.abspath(__file__), PKG),
        "script_sha256": sha(open(__file__, "rb").read()),
        "rule_source": "scripts/ship_r2_receipts.py (relativize, _rooted_strings)",
        # the EVENT that rewrote bytes: the head it ran from (its tree beside
        # it, by scripts/rebind_producer_heads.py) and its time; a no-op re-run
        # keeps BOTH (the two fields describe one event -- a re-run once
        # rewrote the head alone), refreshing only the script's own name / sha
        "package_git_head_before_scrub": (prev_scrub.get("package_git_head_before_scrub") if keep_event else git_head(PKG)),
        **({"package_git_tree_before_scrub": prev_scrub["package_git_tree_before_scrub"]}
           if (keep_event and prev_scrub.get("package_git_tree_before_scrub")) else {}),
        "applied_utc": (prev_scrub["applied_utc"] if keep_event
                        else datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")),
        "what": "the fixtures' recorded absolute paths (the producing checkout's engine / rigor / calibration / "
                "estimator-package paths) rewritten to bundle-relative form; sha256_emitted on each row is the "
                "sha256 of the bytes the previous package emitted, sha256 the sha256 of the shipped (scrubbed) bytes "
                "that the pin table records; emitting_package is the emitting head, untouched",
    }
    open(PROV, "wb").write(dump(prov))
    # ---- re-pin from the shipped bytes (never hand-typed)
    src = open(PINS_PY, encoding="utf-8").read()
    keys = [(PREFIX + "provenance", "PROVENANCE.json")] + \
           [(PREFIX + r["branch"].replace("-", "_"), r["file"]) for r in rows] + \
           [(r["pin_key"], r["file"]) for r in prev_rows]
    for key, name in keys:
        h = sha(open(os.path.join(DEST, name), "rb").read())
        pat = re.compile(r'("%s": \()"[0-9a-f]{40}"\n(\s+)"[0-9a-f]{24}"\)' % re.escape(key))
        src, n = pat.subn(lambda m: '%s"%s"\n%s"%s")' % (m.group(1), h[:40], m.group(2), h[40:]), src)
        if n != 1:
            sys.exit(f"{key}: {n} PIN_SHA256 entries matched in _pins.py (expected exactly 1); refusing")
        print(f"PIN_SHA256[{key}] = {h}")
    open(PINS_PY, "w", encoding="utf-8").write(src)
    print("\nfile | emitted sha256 | on-disk before | shipped after | paths rewritten | root")
    for t in table:
        print(" | ".join(str(x) for x in t))
    print(f"PROVENANCE.json shipped sha256 {sha(open(PROV, 'rb').read())}")


if __name__ == "__main__":
    main()
