#!/usr/bin/env python3
"""HILL H3 — sidecar-certificate verifier (experimental; see README.md 'Experimental features'): the px.verify_certificate
pattern, local to H3.

Rationale (H3:
certificates were emitted but NOTHING could verify them — an unverifiable
certificate is decoration).  This tool re-derives every checkable claim a
`*.certificate.json` sidecar makes about its weight file and its sources:

  1. emitted-file sha256 == certificate.output.sha256 (tamper on either
     the file or the recorded sha fails);
  2. line count == certificate.output.lines, and the format-implied count
     (wastral: rows_scored lines; wqfm: 3 x rows_scored lines);
  3. the file PARSES under the emitted grammar (weights.parse_wastral_file
     / parse_wqfm_file) and every weight/support is a rational in [0,1];
  4. the VALUE binding -- the weight file is the byte-for-byte RENDERING of
     the scan rows (the emitter's own functions) of a scan output THE CALLER
     SUPPLIES (--scan PATH, or --manifest PATH naming it through
     outputs.scan_out_jsonl + outputs.scan_out_sha256): never a file the
     sidecar itself locates; the sidecar's recorded scan_out_sha256 must
     equal the caller's witness (a sidecar naming another scan fails by
     name); the rows are rendered under the CALLER's leaf names (--taxa
     A,B,C,D, else the manifest's source.taxa, else per-row taxa the scan
     rows carry) and the sidecar's taxa_default must EQUAL them (a permuted
     taxa_default fails by name).  Without a caller witness, and under
     --no-sources, NO value is bound and the verdict says so:
     'FORMAT-VERIFIED (no value witness supplied)', exit 3; with a witness
     but no caller-held taxa the value binding is NOT performed (leaf
     labels and weights bound to nothing): 'FORMAT-VERIFIED (no caller-held
     taxa: value binding NOT performed, ...)', exit 4 -- never 'VERIFIED';
     with --scan AND --manifest the manifest's recorded scan sha must exist
     and equal the --scan file's, and --taxa must equal its source.taxa;
  5. the L1-conditional sentence VERBATIM (weights.L1_CONDITIONAL_SENTENCE);
  6. register == 'R3', error_bars == 'measured-empirical off-anchor',
     scope carries 'certified INPUTS, not certified trees';
  7. format block carries name/grammar/verified_url/verified_date;
  8. bookkeeping: rows_scored/rows_skipped are ints, len(skipped) ==
     rows_skipped.

Exit 0: VERIFIED (every check passed, the value bound to the caller's scan).
Exit 1: FAILED — every failed check is named in the output.
Exit 2: cannot verify (missing/unreadable file) — named, never silent.
Exit 3: FORMAT-VERIFIED (no value witness supplied): the format checks
        passed, the weight values are bound to NOTHING — pass --scan / --manifest.
Exit 4: FORMAT-VERIFIED (no caller-held taxa: value binding NOT performed): a
        witness was supplied but nothing to render under — pass --taxa A,B,C,D
        (or a manifest with source.taxa).

Usage:
    python3 verify_cert.py FILE.certificate.json --scan SCAN_OUT.jsonl --taxa A,B,C,D [--json OUT]
    python3 verify_cert.py FILE.certificate.json --manifest MANIFEST.json [--taxa A,B,C,D] [--json OUT]
    python3 verify_cert.py FILE.certificate.json [--no-sources]      (format only, exit 3)
    (absorbed: python -m phyloexact.hill.verify_cert FILE [...])

"""
import argparse
import hashlib
import json
import os
import sys
from fractions import Fraction

from . import weights  # noqa: E402

VERIFIER_VERSION = "H3-verify-cert/v8"


# the manifest bytes read by _witness_from_manifest, keyed by absolute path:
# the manifest's sha is computed from the bytes that were parsed (one read)
_MANIFEST_BYTES = {}


def _sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for blk in iter(lambda: f.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


EXIT_FORMAT_ONLY = 3
VERDICT_FORMAT_ONLY = "FORMAT-VERIFIED (no value witness supplied)"


EXIT_UNBOUND_LABELS = 4


class _LabelsUnbound(Exception):
    """No caller-held taxa: the rendering is not attempted."""


VERDICT_UNBOUND_LABELS = "FORMAT-VERIFIED (no caller-held taxa: value binding NOT performed, leaf labels and weights unbound)"


def _witness_from_manifest(manifest_path):
    """(scan path, expected sha256, taxa | None, why) from a MANIFEST the
    caller supplies.  Reads the layout hill.scan WRITES: outputs.scan_out_jsonl
    with outputs.scan_out_sha256, and source.taxa (rows mode); the older
    top-level keys (scan_out / scan_out_jsonl / scan, scan_out_sha256) are
    read as a fallback.  A manifest that records NO sha for the scan it names
    is refused by name (the witness would be unbound), never silently
    accepted."""
    try:
        with open(manifest_path, "rb") as _mf:
            mbytes = _mf.read()
        _MANIFEST_BYTES[os.path.abspath(manifest_path)] = mbytes      # hashed later from THESE bytes (one read)
        man = json.loads(mbytes.decode("utf-8"))
    except (OSError, ValueError) as e:
        return None, None, None, f"unreadable manifest ({e})"
    if not isinstance(man, dict):
        return None, None, None, "the manifest is not a JSON object"
    outs = man.get("outputs") if isinstance(man.get("outputs"), dict) else {}
    cand, sha = None, None
    if isinstance(outs.get("scan_out_jsonl"), str):
        cand = outs["scan_out_jsonl"]
        sha = outs.get("scan_out_sha256") if isinstance(outs.get("scan_out_sha256"), str) else None
    if cand is None:
        for key in ("scan_out", "scan_out_jsonl", "scan"):
            v = man.get(key)
            if isinstance(v, str):
                cand = v
            elif isinstance(v, dict) and isinstance(v.get("path"), str):
                cand = v["path"]
                if isinstance(v.get("sha256"), str):
                    sha = v["sha256"]
            if cand:
                break
        if sha is None:
            for key in ("scan_out_sha256", "scan_sha256"):
                if isinstance(man.get(key), str):
                    sha = man[key]
    src = man.get("source") if isinstance(man.get("source"), dict) else {}
    taxa = src.get("taxa") if isinstance(src.get("taxa"), list) else None
    if sha is None:
        return None, None, taxa, ("the manifest records no sha256 for the scan output it names (outputs.scan_out_sha256): "
                                  "the witness would be unbound -- refused by name")
    if cand and not os.path.isabs(cand):
        cand = os.path.join(os.path.dirname(os.path.abspath(manifest_path)), cand)
    if not (cand and os.path.exists(cand)):
        beside = os.path.join(os.path.dirname(os.path.abspath(manifest_path)), os.path.basename(cand or "scan_out.jsonl"))
        cand = beside if os.path.exists(beside) else None
    if not cand:
        return None, sha, taxa, "the manifest names no scan output that exists at its recorded path or beside the manifest"
    return cand, sha, taxa, None


def _parse_taxa_arg(taxa):
    """--taxa 'A,B,C,D' (or a list) -> the four leaf names, or None."""
    if taxa is None:
        return None
    if isinstance(taxa, str):
        taxa = [t.strip() for t in taxa.split(",")]
    return list(taxa)


def _held_calibration_tables():
    """(version, sha256) of every R3 calibration table THIS verifier holds
    through its pin layer (the shipped tables, read by read_pin_bytes: the
    sha the pin layer's own)."""
    import json as _json
    from ..lanes._pins import PIN_RELPATH, read_pin_bytes, pin_sha256
    out = []
    for key in PIN_RELPATH:
        if key.startswith("r3_calibration_table"):
            try:
                _p, raw = read_pin_bytes(key)
                doc = _json.loads(raw)
                out.append((doc.get("calibration_version"), pin_sha256(key)))
            except Exception:
                continue
    return out


def verify(cert_path, check_sources=True, scan=None, manifest=None, taxa=None, weight_file=None):
    """Verify one sidecar.  ``scan``: the scan output THE CALLER holds (the
    value witness); ``manifest``: a manifest the caller holds naming it (its
    outputs.scan_out_jsonl + sha, its source.taxa); ``taxa``: the four leaf
    names THE CALLER holds ('A,B,C,D' or a list), in the scan's taxon order;
    ``weight_file``: the weight file THE CALLER holds (default: the sibling of
    the sidecar path the caller passed, <sidecar> minus '.certificate.json')
    -- NEVER the sidecar's own recorded output.path, a path the object
    verified carries (a sidecar copied alone next to a doctored file it names
    once verified that file); output.path is a displayed label held to the
    weight file's basename, nothing is opened at it.
    The weight file is re-rendered from the witness rows under the CALLER's
    taxa (--taxa, else the manifest's source.taxa, else per-row taxa the scan
    rows carry) -- never under the sidecar's own taxa_default, which must
    EQUAL the caller's taxa or the sidecar fails by name (a permuted
    taxa_default once assigned a posterior to the wrong split and verified).
    Without a witness the verdict is VERDICT_FORMAT_ONLY / exit 3; with a
    witness but no caller-held taxa it is VERDICT_UNBOUND_LABELS / exit 4 --
    never VERIFIED."""
    checks = []
    taxa_caller = _parse_taxa_arg(taxa)

    def ck(name, ok, detail=None):
        checks.append({"check": name, "pass": bool(ok),
                       **({"detail": detail} if detail is not None else {})})
        return ok

    try:
        cert = json.load(open(cert_path))
    except (OSError, json.JSONDecodeError) as e:
        return {"verifier": VERIFIER_VERSION, "certificate": cert_path,
                "verdict": f"CANNOT VERIFY — unreadable certificate ({e})",
                "exit": 2}

    kind = None
    cid = cert.get("certificate", "")
    if cid.startswith("H3-weights/"):
        kind = cid.split("/")[1]
    ck("certificate id H3-weights/<kind>/v1", kind in ("wastral", "wqfm"),
       cid)

    # the weight file is the CALLER's: the explicit ``weight_file`` path, else
    # the sibling of the sidecar path the caller passed -- never the
    # sidecar's recorded output.path (a path the object carries selects no
    # bytes here; it is a label, held below to the file's basename)
    wfile = weight_file if weight_file else (cert_path[: -len(".certificate.json")]
                                     if cert_path.endswith(".certificate.json") else None)
    if not (wfile and os.path.exists(wfile)):
        return {"verifier": VERIFIER_VERSION, "certificate": cert_path,
                "verdict": "CANNOT VERIFY — weight file not found (the caller's: the explicit weights path or the "
                           f"sidecar's sibling {wfile!r}; the sidecar's recorded output.path is never opened)",
                "exit": 2}

    out = cert.get("output", {})
    rec_path = out.get("path")
    ck("output.path (a displayed label, never opened) names the weight file's basename",
       isinstance(rec_path, str) and os.path.basename(rec_path) == os.path.basename(wfile),
       {"recorded": rec_path, "weight_file": os.path.basename(wfile)})
    # the weight file is read ONCE: the bytes hashed here are the bytes
    # counted, parsed and compared below (never a second open of the path)
    with open(wfile, "rb") as _wf:
        wbytes = _wf.read()
    wtext = wbytes.decode("utf-8", errors="replace")
    ck("output.sha256 matches the weight file",
       hashlib.sha256(wbytes).hexdigest() == out.get("sha256"),
       {"file": wfile})
    n_lines = len(wtext.splitlines())
    ck("output.lines matches the weight file", n_lines == out.get("lines"),
       {"file_lines": n_lines, "recorded": out.get("lines")})

    rows_scored = cert.get("rows_scored")
    rows_skipped = cert.get("rows_skipped")
    ck("rows_scored/rows_skipped are ints",
       isinstance(rows_scored, int) and isinstance(rows_skipped, int))
    ck("len(skipped) == rows_skipped",
       isinstance(cert.get("skipped"), list)
       and len(cert["skipped"]) == rows_skipped)

    # grammar + weight range + format-implied line count
    try:
        if kind == "wastral":
            parsed = weights.parse_wastral_text(wtext, wfile)
            wvals = [s for _, s in parsed]
            ck("wastral line count == rows_scored",
               len(parsed) == rows_scored,
               {"lines": len(parsed), "rows_scored": rows_scored})
        else:
            parsed = weights.parse_wqfm_text(wtext, wfile)
            wvals = [w for _, w in parsed]
            ck("wqfm line count == 3 x rows_scored",
               len(parsed) == 3 * (rows_scored or 0),
               {"lines": len(parsed), "rows_scored": rows_scored})
        bad = []
        for w in wvals:
            try:
                fw = Fraction(w)
                if not (0 <= fw <= 1):
                    bad.append(w)
            except (ValueError, ZeroDivisionError):
                bad.append(w)
        ck("every weight parses as a rational in [0,1]", not bad, bad[:5])
        ck("file parses under the emitted grammar", True)
    except weights.RefusedInput as e:
        ck("file parses under the emitted grammar", False, str(e))

    # ---- the VALUE binding.  The witness is the CALLER's: the scan output
    # passed as ``scan`` (--scan) or named by the ``manifest`` the caller
    # holds (--manifest) -- never the path the sidecar records for itself
    # (source.scan_out_jsonl: a sidecar once pointed at a doctored copy of
    # the scan, its scan_out_sha256 rewritten to match, and 'verified').
    # The sidecar's recorded scan sha must EQUAL the caller's witness sha (a
    # sidecar naming another scan fails by name), and the weight file must
    # be the byte-for-byte RENDERING of the witness rows by the emitter's
    # own functions.  No witness: no value is bound, and the verdict says so.
    src = cert.get("source", {})
    witness, witness_sha_expected, witness_why, taxa_manifest = None, None, None, None
    manifest_sha, manifest_why = None, None
    if check_sources and scan:
        witness = scan if os.path.exists(scan) else None
        witness_why = None if witness else f"the caller's --scan path does not exist ({scan!r})"
        if manifest:
            # a manifest beside --scan supplies the caller's taxa AND is a held
            # trust anchor: its recorded scan sha must exist and equal the
            # --scan file's (checked below, by name) -- a pinned manifest with
            # a doctored scan handed as --scan once verified
            _w2, manifest_sha, taxa_manifest, manifest_why = _witness_from_manifest(manifest)
            if manifest_sha is not None:
                manifest_why = None       # only the sha's ABSENCE matters here; --scan supplies the file
    elif check_sources and manifest:
        witness, witness_sha_expected, taxa_manifest, witness_why = _witness_from_manifest(manifest)
    taxa_held = taxa_caller or taxa_manifest          # the CALLER's leaf names (never the sidecar's)
    if taxa_caller and taxa_manifest:
        # two caller-held leaf lists must agree (a silent override of one held
        # input by the other is not a verification)
        ck("--taxa equals the manifest's source.taxa (two caller-held leaf lists must agree)",
           list(taxa_caller) == list(taxa_manifest), {"taxa": list(taxa_caller), "manifest_source_taxa": list(taxa_manifest)})
    value_bound = False
    labels_bound = False
    taxa_rows_source = None                   # the rows' own common taxa when no --taxa / manifest taxa were held
    if not check_sources:
        checks.append({"check": "value binding SKIPPED BY NAME (--no-sources): the weight values are bound to nothing",
                       "pass": None, "detail": "named skip, not silent; the verdict is FORMAT-VERIFIED, never VERIFIED"})
    elif witness is None and not (scan or manifest):
        checks.append({"check": "value binding NOT PERFORMED: no value witness supplied (pass --scan SCAN_OUT.jsonl or "
                                "--manifest MANIFEST.json -- the scan output YOU hold; the sidecar's own recorded source "
                                "path is never used as the witness)",
                       "pass": None, "detail": {"sidecar_records": src.get("scan_out_jsonl")}})
    elif witness is None:
        ck("the caller's value witness is readable", False, {"why": witness_why})
    else:
        # the witness is read ONCE: hashed, then parsed from the same bytes
        with open(witness, "rb") as _wt:
            wit_bytes = _wt.read()
        wsha = hashlib.sha256(wit_bytes).hexdigest()
        if witness_sha_expected is not None:
            ck("the manifest's recorded scan sha256 matches the scan file it names", wsha == witness_sha_expected,
               {"manifest": manifest, "scan": witness})
        if scan and manifest:
            ck("the manifest the caller holds records a scan sha256 and it equals the --scan file's (a sha-less manifest, or one "
               "recording another scan than the file handed as --scan, fails by name)",
               manifest_why is None and manifest_sha is not None and manifest_sha == wsha,
               {"why": manifest_why, "manifest_scan_sha256": (str(manifest_sha)[:16] if manifest_sha else None), "scan_sha256": wsha[:16]})
        ck("the sidecar's recorded scan_out_sha256 equals the CALLER's witness (a sidecar naming another scan "
           "output than the one the caller holds fails here)", src.get("scan_out_sha256") == wsha,
           {"witness": witness, "witness_sha256": wsha[:16], "sidecar_records": str(src.get("scan_out_sha256"))[:16]})
        if manifest:
            # the manifest sha the sidecar RECORDS is COMPARED with the manifest
            # the caller holds -- never copied through (a sidecar naming another
            # manifest, or none, once verified beside the caller's)
            try:
                _mb = _MANIFEST_BYTES.get(os.path.abspath(manifest))
                msha_held = hashlib.sha256(_mb).hexdigest() if _mb is not None else _sha256_file(manifest)
            except OSError as e:
                msha_held = None
                ck("the caller's --manifest is readable", False, f"{type(e).__name__}: {str(e)[:120]}")
            if msha_held is not None:
                ck("the sidecar's recorded source.manifest_sha256 equals the sha256 of the MANIFEST THE CALLER HOLDS (a "
                   "sidecar recording another manifest than the caller's, or none, fails by name; the recorded manifest path "
                   "is informational and never opened)", src.get("manifest_sha256") == msha_held,
                   {"caller_manifest_sha256": msha_held[:16], "sidecar_records": str(src.get("manifest_sha256"))[:16]})
        if kind in ("wastral", "wqfm"):
            try:
                rows_b, _skipped_b = weights.load_rows_text(wit_bytes.decode("utf-8", errors="replace"), witness)
                render = weights.row_to_wastral_line if kind == "wastral" else weights.row_to_wqfm_lines
                # the leaf names are the CALLER's: --taxa, else the manifest's
                # source.taxa, else per-row taxa the witness rows carry; the
                # sidecar's taxa_default is a CLAIM held to them, never the
                # mapping the file is rendered under
                t_held = weights._check_taxa(taxa_held) if taxa_held else None
                rows_carry = all("taxa" in row for row in rows_b) and bool(rows_b)
                if t_held is None and not rows_carry:
                    checks.append({"check": "value binding NOT PERFORMED: no caller-held taxa to render under (pass --taxa A,B,C,D in "
                                            "the scan's taxon order, or a --manifest whose source.taxa records them) -- the leaf "
                                            "labels AND the weight values are bound to nothing; the sidecar's own taxa_default is "
                                            "never used as the mapping -- the verdict cannot be VERIFIED",
                                   "pass": None, "detail": {"sidecar_taxa_default": cert.get("taxa_default")}})
                    raise _LabelsUnbound()
                td = cert.get("taxa_default")
                if t_held is not None:
                    ck("the sidecar's taxa_default is PRESENT and EQUALS the caller-held taxa (a sidecar whose leaf mapping differs "
                       "from the taxa the caller holds assigns its weights to other splits; a deleted default is refused by name, "
                       "never a vacuous pass)",
                       isinstance(td, list) and list(td) == list(t_held),
                       {"caller_taxa": list(t_held), "sidecar_taxa_default": td,
                        "source": "--taxa" if taxa_caller else "manifest source.taxa"})
                if rows_carry:
                    # the rows of the CALLER's witness carry their own taxa: the
                    # sidecar's taxa_default is a claim held EQUAL to them (one
                    # common leaf list) -- a default that names another leaf order
                    # than the rows the file was rendered from is refused by name;
                    # over rows with differing taxa a single default claims nothing
                    # true and must be absent
                    row_taxa = {tuple(weights._check_taxa(row["taxa"])) for row in rows_b}
                    ck("the sidecar's taxa_default EQUALS the per-row taxa the caller's witness rows carry (one common leaf "
                       "list: present and equal; ABSENT exactly when the rows' taxa differ) -- the rows' taxa are the caller's, the "
                       "default a claim held to them",
                       ((isinstance(td, list) and len(row_taxa) == 1 and list(td) == list(next(iter(row_taxa))))
                        or (td is None and len(row_taxa) > 1)),
                       {"sidecar_taxa_default": td, "witness_row_taxa": [list(t) for t in sorted(row_taxa)][:3]})
                    if t_held is None and len(row_taxa) == 1:
                        taxa_rows_source = list(next(iter(row_taxa)))
                # the calibration reference BOUND, never a presence test: it must
                # equal the reference the caller's witness rows carry (one across
                # the rows) AND name a calibration table THIS verifier holds
                # through its pin layer (version + sha256 of a shipped table)
                try:
                    cal_rows = weights._calibration_reference(rows_b)
                except weights.RefusedInput as e:
                    cal_rows = None
                    ck("the caller's witness rows carry ONE calibration reference", False, str(e)[:160])
                if cal_rows is not None:
                    calref_c = cert.get("calibration_reference", {})
                    held = _held_calibration_tables()
                    ck("calibration_reference EQUALS the reference the caller's witness rows carry AND names a calibration "
                       "table this verifier holds through its pin layer (version and sha256 of a shipped table) -- bound, "
                       "never a presence test",
                       isinstance(calref_c, dict) and calref_c == cal_rows
                       and any(calref_c.get("sha256") == sha_ and calref_c.get("version") == ver_ for ver_, sha_ in held),
                       {"sidecar": calref_c, "witness_rows": cal_rows, "held_tables": [(v_, s_[:16]) for v_, s_ in held]})
                want_lines = []
                for row in rows_b:
                    t_row = weights._check_taxa(row["taxa"]) if "taxa" in row else None
                    if t_row is not None and t_held is not None and list(t_row) != list(t_held):
                        raise weights.RefusedInput(f"row {row.get('id')!r} carries taxa {list(t_row)} that differ from the "
                                                   f"caller-held taxa {list(t_held)}")
                    r = render(row, t_row if t_row is not None else t_held)
                    want_lines.extend([r] if isinstance(r, str) else r)
                labels_bound = True
                have_lines = [ln.rstrip("\n") for ln in wtext.splitlines()]
                first_diff = next((i + 1 for i, (a, b) in enumerate(zip(have_lines, want_lines)) if a != b), None)
                if first_diff is None and len(have_lines) != len(want_lines):
                    first_diff = min(len(have_lines), len(want_lines)) + 1
                ck("weight file == render(the caller's scan rows) byte for byte (every line re-rendered from the "
                   "witness by the emitter's own functions)", first_diff is None,
                   None if first_diff is None else {"first_differing_line": first_diff,
                                                    "file": (have_lines[first_diff - 1][:120] if first_diff - 1 < len(have_lines) else "<absent>"),
                                                    "rendered": (want_lines[first_diff - 1][:120] if first_diff - 1 < len(want_lines) else "<absent>"),
                                                    "file_lines": len(have_lines), "rendered_lines": len(want_lines)})
                value_bound = first_diff is None
            except _LabelsUnbound:
                pass
            except (weights.RefusedInput, KeyError, TypeError, ValueError, OSError) as e:
                ck("weight file == render(the caller's scan rows) byte for byte (every line re-rendered from the "
                   "witness by the emitter's own functions)", False, f"{type(e).__name__}: {str(e)[:160]}")

    # pinned wording + registers
    ck("L1-conditional sentence verbatim",
       cert.get("l1_conditional") == weights.L1_CONDITIONAL_SENTENCE)
    ck("register == R3", cert.get("register") == weights.REGISTER_LABEL)
    ck("error_bars == measured-empirical off-anchor",
       cert.get("error_bars") == weights.ERROR_BAR_REGISTER)
    ck("scope says certified INPUTS, not certified trees",
       "certified INPUTS, not certified trees" in cert.get("scope", ""))
    fmt = cert.get("format", {})
    ck("format block carries name/grammar/verified_url/verified_date",
       all(fmt.get(k) for k in ("name", "grammar", "verified_url",
                                "verified_date")))
    calref = cert.get("calibration_reference", {})
    ck("calibration reference carries version+sha256 (format; its VALUE is bound to the witness rows and the held "
       "tables in the value-binding block above whenever a witness is given)",
       bool(calref.get("version")) and bool(calref.get("sha256")))

    failed = [c for c in checks if c["pass"] is False]
    unbound = [c for c in checks if c["pass"] is None]
    if failed:
        verdict, code = (f"FAILED — {len(failed)} check(s): " + "; ".join(c["check"] for c in failed)), 1
    elif value_bound and labels_bound:
        verdict, code = "VERIFIED", 0
    elif witness is not None and not labels_bound and check_sources:
        # the witness was supplied but no caller-held taxa: the rendering was
        # NOT performed, so neither the leaf labels nor the weight values are
        # bound -- said in the verdict word, never 'VERIFIED'
        verdict, code = VERDICT_UNBOUND_LABELS, EXIT_UNBOUND_LABELS
    else:
        # every format check passed but NO value was bound to a witness the
        # caller holds: said so in the verdict word and the exit code
        verdict, code = VERDICT_FORMAT_ONLY, EXIT_FORMAT_ONLY
    return {"verifier": VERIFIER_VERSION,
            "certificate": os.path.abspath(cert_path),
            "weight_file": os.path.abspath(wfile),
            "kind": kind,
            "n_checks": len(checks),
            "failed": [c["check"] for c in failed],
            "not_performed": [c["check"] for c in unbound],
            "value_witness": (os.path.abspath(scan) if scan else (os.path.abspath(manifest) if manifest else None)),
            "caller_taxa": (list(taxa_held) if taxa_held else taxa_rows_source),
            "caller_taxa_source": ("--taxa" if taxa_caller else ("manifest source.taxa" if taxa_manifest
                                                             else ("the caller's witness rows (per-row taxa)" if taxa_rows_source else None))),
            "checks": checks,
            "verdict": verdict,
            "exit": code}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("certificate", help="*.certificate.json sidecar path")
    ap.add_argument("--scan", help="the scan output (scan_out.jsonl) YOU hold: the value witness the weight file is "
                                     "re-rendered from")
    ap.add_argument("--manifest", help="a scan MANIFEST you hold (hill.scan's MANIFEST.json: outputs.scan_out_jsonl + "
                                         "outputs.scan_out_sha256, source.taxa)")
    ap.add_argument("--taxa", help="the four leaf names YOU hold, comma-separated, in the scan's taxon order (A,B,C,D): the "
                                   "weight file is re-rendered under them and the sidecar's taxa_default must equal them; "
                                   "without --taxa (or a manifest's source.taxa) the value binding is NOT performed and the "
                                   "verdict is at most 'FORMAT-VERIFIED (no caller-held taxa ...)', exit 4")
    ap.add_argument("--no-sources", action="store_true",
                    help="format checks only, BY NAME: no value is bound (verdict FORMAT-VERIFIED, exit 3)")
    ap.add_argument("--weights", help="the weight file YOU hold (default: the sidecar path minus '.certificate.json'); the "
                                      "sidecar's recorded output.path is never opened")
    ap.add_argument("--json", dest="json_out")
    a = ap.parse_args(argv)
    rep = verify(a.certificate, check_sources=not a.no_sources, scan=a.scan, manifest=a.manifest, taxa=a.taxa, weight_file=a.weights)
    s = json.dumps(rep, indent=1)
    if a.json_out:
        open(a.json_out, "w").write(s + "\n")
    print(s)
    return rep["exit"]


if __name__ == "__main__":
    sys.exit(main())
