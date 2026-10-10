#!/usr/bin/env python3
"""HILL H3 — certified quartet weight files, weights.py (experimental; see README.md 'Experimental features').

Converts H1 window-scan rows (scan_out.jsonl) into weighted-quartet input
files for two assemblers, each with a sidecar certificate json:

  (a) wASTRAL (ASTER `wastral`) — Newick gene trees, one per line, the
      R3 winner topology per window with the winner posterior as branch
      support on both halves of the internal edge, per the documented
      grammar ``((A,B)100,(C,D)0);`` (support before ``:``).  Run with
      probability support convention ``-x 1 -n 0`` (aka ``-L``),
      support-only weighting ``--mode 2``.
      Format source (verified against the upstream tutorial):
      https://github.com/chaoszhang/ASTER/blob/master/tutorial/wastral.md
  (b) wQFM — one weighted quartet per line, ``((A,B),(C,D)); W`` (Newick
      quartet, semicolon, space, numeric weight).  ALL THREE topologies
      per window are emitted, weight = the R3 3-topology posterior.
      Format source (verified against the upstream README):
      https://github.com/Mahim1997/wQFM-2020 (README, "Input format")

Weight = the R3 3-topology posterior (register R3; error bars are
"measured-empirical off-anchor" — verbatim H1/L5 register wording).

FENCE (binding): these are certified INPUTS, not
certified trees.  Every sidecar certificate carries verbatim:

  "these weights are certified per-quartet inputs; lemma L1 regime (a) is
  proven (FORM-E: expected weights asymptotically favor the true quartet
  under MSC+JC, pinned caterpillar species shape only); no claim about the
  assembled tree follows — finite-N dominance regions, the balanced species
  shape, rate statements, and quintets remain open, and tree-level language
  further waits on L2 (prove pipeline, in progress)"

Refusals are by name, never silent: rows with status != "scored" are
skipped and counted in the certificate; malformed rows refuse the run.

Usage:
    python3 weights.py --scan SCAN_OUT.jsonl --manifest MANIFEST.json \
        --taxa A,B,C,D --out OUTDIR [--label LABEL]

  --taxa maps positions 1,2,3,4 of the H1 topology labels 12|34 / 13|24 /
  14|23 to leaf names; absent, the manifest's source.taxa (the scan's own
  record names) are the default.  Rows that carry their own "taxa" list
  override it.  A --taxa that differs from the manifest's names is served
  and said: verify that sidecar with the same --taxa (``verify_cert
  --manifest`` alone binds the manifest's record names).  Taxa names must
  avoid Newick metacharacters ``(),:; `` and whitespace.

Gate V21: emit + verify_cert round-trip, the L1-conditional sentence
verbatim in EVERY emitted certificate (grep -F gated), tamper battery.
"""

import argparse
import hashlib
import json
import os
import re
import sys
from fractions import Fraction

# ---------------------------------------------------------------------------
# Pinned wording (verbatim; gates grep for these strings)
# ---------------------------------------------------------------------------

L1_CONDITIONAL_SENTENCE = (
    "these weights are certified per-quartet inputs; lemma L1 regime (a) is "
    "proven (FORM-E: expected weights asymptotically favor the true quartet "
    "under MSC+JC, pinned caterpillar species shape only); no claim about "
    "the assembled tree follows — finite-N dominance regions, the balanced "
    "species shape, rate statements, and quintets remain open, and "
    "tree-level language further waits on L2 (prove pipeline, in progress)"
)
REGISTER_LABEL = "R3"
ERROR_BAR_REGISTER = "measured-empirical off-anchor"

WASTRAL_FORMAT = {
    "name": "wASTRAL (ASTER wastral) gene trees, support-annotated Newick",
    "grammar": "one Newick tree per line; non-root internal node labels are "
               "non-negative support numbers, e.g. ((A,B)100,(C,D)0); "
               "here support = R3 winner posterior in [0,1] on both halves "
               "of the quartet internal edge",
    "run_options": "--mode 2 -x 1 -n 0  (support-only weighting, "
                   "probability support convention, aka -L)",
    "verified_url": "https://github.com/chaoszhang/ASTER/blob/master/tutorial/wastral.md",
    "verified_date": "2026-07-11",
}
WQFM_FORMAT = {
    "name": "wQFM weighted quartets",
    "grammar": "one weighted quartet per line: ((A,B),(C,D)); W  "
               "(Newick quartet, semicolon, space, numeric weight); "
               "here W = R3 posterior of that topology, all 3 topologies "
               "emitted per window",
    "run_options": 'java -jar wQFM-v1.3.jar -i INPUT -o OUTPUT',
    "verified_url": "https://github.com/Mahim1997/wQFM-2020",
    "verified_date": "2026-07-11",
}

TOPOLOGIES = ("12|34", "13|24", "14|23")
# topology label -> ((i,j),(k,l)) leaf-position pairs (1-based)
TOPO_SPLIT = {
    "12|34": ((1, 2), (3, 4)),
    "13|24": ((1, 3), (2, 4)),
    "14|23": ((1, 4), (2, 3)),
}

_TAXON_BAD = re.compile(r"[(),:;\s\[\]']")


class RefusedInput(ValueError):
    """Named refusal: the input cannot be converted; reason in args[0]."""


def _sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for blk in iter(lambda: f.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def _check_taxa(taxa):
    if len(taxa) != 4 or len(set(taxa)) != 4:
        raise RefusedInput(f"need 4 distinct taxa, got {taxa!r}")
    for t in taxa:
        if not t or _TAXON_BAD.search(t):
            raise RefusedInput(
                f"taxon name {t!r} contains Newick metacharacters or is empty")
    return list(taxa)


def _fmt_weight(w):
    """Serialize a weight deterministically.

    Accepts float, int, or decimal string.  Strings pass through verbatim
    (exact-register path: no float round-trip — Fraction-checked only).
    Floats use repr (shortest round-trip), so parse-back is byte-stable.
    """
    if isinstance(w, str):
        # validate it parses as an exact rational in [0,1]
        try:
            fw = Fraction(w)
        except (ValueError, ZeroDivisionError):
            raise RefusedInput(f"weight string {w!r} is not a decimal/rational")
        if not (0 <= fw <= 1):
            raise RefusedInput(f"weight {w!r} outside [0,1]")
        return w
    if isinstance(w, bool) or not isinstance(w, (int, float)):
        raise RefusedInput(f"weight {w!r} has unsupported type {type(w).__name__}")
    if not (0.0 <= float(w) <= 1.0):
        raise RefusedInput(f"weight {w!r} outside [0,1]")
    return repr(float(w))


def quartet_newick(taxa, topo, support=None):
    """((A,B)[s],(C,D)[s]); for topology topo over taxa (1-based positions)."""
    (i, j), (k, l) = TOPO_SPLIT[topo]
    s = "" if support is None else _fmt_weight(support)
    return (f"(({taxa[i-1]},{taxa[j-1]}){s},"
            f"({taxa[k-1]},{taxa[l-1]}){s});")


def row_to_wqfm_lines(row, taxa):
    """All 3 topologies with their R3 posterior weights."""
    post = row["r3"]["posterior"]
    lines = []
    for topo in TOPOLOGIES:
        if topo not in post:
            raise RefusedInput(f"row {row.get('id')!r}: posterior missing {topo}")
        w = _fmt_weight(post[topo])
        lines.append(f"{quartet_newick(taxa, topo)} {w}")
    return lines


def row_to_wastral_line(row, taxa):
    """Winner topology as a support-annotated gene tree."""
    winner = row["r3"]["winner"]
    if winner is None:
        raise RefusedInput(f"row {row.get('id')!r}: a TIED window (no winner) reached the wASTRAL emitter; tied rows are "
                           "skipped by name at load time")
    if winner not in TOPO_SPLIT:
        raise RefusedInput(f"row {row.get('id')!r}: unknown winner {winner!r}")
    return quartet_newick(taxa, winner, support=row["r3"]["posterior"][winner])


def load_rows(scan_path):
    """The scan file read ONCE; rows parsed from those bytes (load_rows_text)."""
    with open(scan_path, "rb") as f:
        data = f.read()
    return load_rows_text(data.decode("utf-8"), scan_path)


def load_rows_text(text, scan_path="<text>"):
    """(rows, skipped) parsed from the scan TEXT the caller already holds (the
    bytes it hashed: hash and parse the same bytes)."""
    rows, skipped = [], []
    if True:
        f = str(text).splitlines()
        for ln, line in enumerate(f, 1):
            line = line.strip()
            if not line:
                continue
            try:
                row = json.loads(line)
            except json.JSONDecodeError as e:
                raise RefusedInput(f"{scan_path}:{ln}: not JSON ({e})")
            if row.get("status") == "tied":
                # a provably tied window (its R0 block ties all three topologies,
                # or margin 0): no winner exists and its three weights are equal
                # -- it carries no topological information for wASTRAL / wQFM and
                # is SKIPPED BY NAME (listed in the sidecar), never written as an
                # arbitrary topology at support 1/3
                tie = (row.get("r3") or {}).get("tie") or {}
                skipped.append({"id": row.get("id"), "line": ln, "status": "tied",
                                "reason": "tied window skipped by name: " + str(tie.get("reason") or "no winner named")})
                continue
            if row.get("status") != "scored":
                skipped.append({"id": row.get("id"), "line": ln,
                                "status": row.get("status"),
                                "reason": "row not scored; skipped by name "
                                          "(scope certificate), not silently "
                                          "weighted"})
                continue
            if "r3" not in row or "posterior" not in row["r3"]:
                raise RefusedInput(f"{scan_path}:{ln}: scored row lacks r3.posterior")
            rows.append(row)
    if not rows:
        raise RefusedInput(f"{scan_path}: no scored rows")
    return rows, skipped


def _calibration_reference(rows):
    refs = {json.dumps(r["r3"].get("calibration_reference"), sort_keys=True)
            for r in rows}
    if len(refs) != 1:
        raise RefusedInput(
            f"rows carry {len(refs)} distinct calibration references; "
            "one certificate cannot cover them — split the input")
    return json.loads(refs.pop())


def make_certificate(kind, fmt, out_path, scan_path, manifest_path,
                     rows, skipped, taxa_default, label):
    cert = {
        "certificate": f"H3-weights/{kind}/v1",
        "label": label,
        "scope": "certified per-quartet INPUT file — certified INPUTS, "
                 "not certified trees (binding fence)",
        "l1_conditional": L1_CONDITIONAL_SENTENCE,
        "register": REGISTER_LABEL,
        "error_bars": ERROR_BAR_REGISTER,
        "weight_definition": "R3 3-topology posterior under uniform topology "
                             "prior (H1 scan row field r3.posterior)",
        "calibration_reference": _calibration_reference(rows),
        "source": {
            "scan_out_jsonl": os.path.abspath(scan_path),
            "scan_out_sha256": _sha256_file(scan_path),
            "manifest_json": os.path.abspath(manifest_path),
            "manifest_sha256": _sha256_file(manifest_path),
        },
        "format": fmt,
        "taxa_default": taxa_default,
        "rows_scored": len(rows),
        "rows_skipped": len(skipped),
        "skipped": skipped,
        "output": {
            "path": os.path.abspath(out_path),
            "sha256": _sha256_file(out_path),
            "lines": sum(1 for _ in open(out_path)),
        },
    }
    return cert


def manifest_taxa(manifest_path):
    """The scan manifest's source.taxa (the record names of the scanned
    alignment, in the scan's taxon order), or None when it carries none."""
    try:
        with open(manifest_path) as fh:
            man = json.load(fh)
    except (OSError, ValueError):
        return None
    src = man.get("source") if isinstance(man, dict) else None
    t = src.get("taxa") if isinstance(src, dict) else None
    return [str(x) for x in t] if isinstance(t, list) and len(t) == 4 else None


def emit(scan_path, manifest_path, taxa, outdir, label, notes=None):
    os.makedirs(outdir, exist_ok=True)
    notes = notes if notes is not None else []
    man_taxa = manifest_taxa(manifest_path)
    if not taxa and man_taxa:
        # no --taxa: the manifest handed in NAMES the four taxa (source.taxa, the
        # scan's own record names in its taxon order) -- they are the default,
        # exactly the names `verify_cert --manifest` binds the sidecar to
        taxa = list(man_taxa)
        notes.append("taxa taken from the manifest's source.taxa (no --taxa given): " + ",".join(man_taxa))
    elif taxa and man_taxa and [str(x) for x in taxa] != man_taxa:
        # --taxa RENAMES the leaves away from the manifest's record names: served
        # (its documented purpose), and said -- the sidecar then verifies under
        # the same names (verify_cert ... --taxa), not under --manifest alone,
        # which binds the manifest's names and refuses these by design
        notes.append("--taxa (" + ",".join(map(str, taxa)) + ") differs from the manifest's source.taxa (" + ",".join(man_taxa)
                     + "): verify the sidecar with the same --taxa; `verify_cert --manifest` alone binds the manifest's "
                     "record names and refuses renamed leaves by design")
    taxa_default = _check_taxa(taxa) if taxa else None
    rows, skipped = load_rows(scan_path)
    if taxa_default is None:
        # no --taxa: the sidecar's taxa_default is the ONE leaf list the scored
        # rows carry (present whenever it exists, so a verifier holding the
        # caller's taxa always has a default to hold them to); None only when
        # the rows' own taxa differ (a single default would claim nothing true)
        row_sets = {tuple(_check_taxa(r["taxa"])) for r in rows if "taxa" in r}
        if len(row_sets) == 1 and all("taxa" in r for r in rows):
            taxa_default = list(next(iter(row_sets)))

    def row_taxa(row):
        if "taxa" in row:
            return _check_taxa(row["taxa"])
        if taxa_default is None:
            raise RefusedInput(
                f"row {row.get('id')!r} carries no taxa, no --taxa was given and the manifest names no source.taxa")
        return taxa_default

    kinds = (
        ("wastral", WASTRAL_FORMAT, row_to_wastral_line, f"{label}.wastral.nwk"),
        ("wqfm", WQFM_FORMAT, row_to_wqfm_lines, f"{label}.wqfm.wqt"),
    )
    # render EVERYTHING first: a refusal (hostile taxon name, bad weight)
    # must leave NO partial, uncertified weight file on disk — files are
    # only written once every row has rendered cleanly for every format.
    rendered = {}
    for kind, fmt, render, fname in kinds:
        lines = []
        for row in rows:
            t = row_taxa(row)
            r = render(row, t)
            lines.extend([r] if isinstance(r, str) else r)
        rendered[kind] = lines
    outputs = {}
    for kind, fmt, render, fname in kinds:
        out_path = os.path.join(outdir, fname)
        with open(out_path, "w") as f:
            for line in rendered[kind]:
                f.write(line + "\n")
        cert = make_certificate(kind, fmt, out_path, scan_path, manifest_path,
                                rows, skipped, taxa_default, label)
        cert_path = out_path + ".certificate.json"
        with open(cert_path, "w") as f:
            json.dump(cert, f, indent=1, sort_keys=True, ensure_ascii=False)
            f.write("\n")
        outputs[kind] = {"file": out_path, "certificate": cert_path}
    return outputs


def parse_wqfm_file(path):
    """Parse a wQFM weighted-quartet file back to (newick, weight-str) pairs
    (the file read once; parse_wqfm_text on those bytes)."""
    with open(path, "rb") as f:
        return parse_wqfm_text(f.read().decode("utf-8"), path)


def parse_wqfm_text(text, path="<text>"):
    """Parse wQFM weighted-quartet TEXT (bytes the caller holds) to (newick, weight-str) pairs."""
    out = []
    pat = re.compile(r"^(\(\([^,()]+,[^,()]+\),\([^,()]+,[^,()]+\)\);) (\S+)$")
    if True:
        f = str(text).splitlines()
        for ln, line in enumerate(f, 1):
            m = pat.match(line.rstrip("\n"))
            if not m:
                raise RefusedInput(f"{path}:{ln}: not a wQFM weighted quartet line")
            out.append((m.group(1), m.group(2)))
    return out


def parse_wastral_file(path):
    """Parse a wastral gene-tree file back to (newick, support-str) per line
    (the file read once; parse_wastral_text on those bytes)."""
    with open(path, "rb") as f:
        return parse_wastral_text(f.read().decode("utf-8"), path)


def parse_wastral_text(text, path="<text>"):
    """Parse wastral gene-tree TEXT (bytes the caller holds) to (newick, support-str) per line."""
    out = []
    pat = re.compile(
        r"^\(\(([^,()]+),([^,()]+)\)(\S*?),\(([^,()]+),([^,()]+)\)(\S*?)\);$")
    if True:
        f = str(text).splitlines()
        for ln, line in enumerate(f, 1):
            m = pat.match(line.rstrip("\n"))
            if not m:
                raise RefusedInput(f"{path}:{ln}: not a wastral quartet gene-tree line")
            if m.group(3) != m.group(6):
                raise RefusedInput(f"{path}:{ln}: internal-edge supports differ")
            out.append((line.rstrip("\n"), m.group(3)))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--scan", required=True, help="H1 scan_out.jsonl")
    ap.add_argument("--manifest", required=True, help="H1 MANIFEST.json")
    ap.add_argument("--taxa", default=None,
                    help="comma-separated 4 leaf names for positions 1,2,3,4")
    ap.add_argument("--out", required=True, help="output directory")
    ap.add_argument("--label", default="h3", help="output file label")
    a = ap.parse_args(argv)
    taxa = a.taxa.split(",") if a.taxa else None
    notes = []
    try:
        # a missing / unreadable input file is a NAMED refusal (the same scope
        # certificate as every other refused input), never a raw traceback
        import os as _os
        for _what, _p in (("--scan", a.scan), ("--manifest", a.manifest)):
            if not _os.path.isfile(_p):
                raise RefusedInput(f"{_what} {_p!r}: no such file (nothing read, nothing emitted)")
        outputs = emit(a.scan, a.manifest, taxa, a.out, a.label, notes=notes)
    except RefusedInput as e:
        # scope-certificate vocabulary; machine field
        # 'status: refused' unchanged
        print(json.dumps({"certificate": "scope-certificate/H3-weights/v1",
                          "status": "refused", "reason": str(e),
                          "scope_note": "no weight file was emitted; nothing "
                                        "was silently weighted"},
                         indent=1))
        return 2
    print(json.dumps({"status": "ok", "outputs": outputs, "notes": notes}, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
