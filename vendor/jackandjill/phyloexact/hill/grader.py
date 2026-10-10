"""HILL H2 — the ZERO-DATA impossibility grader.

Parses PUBLISHED output (no alignment needed): IQ-TREE .iqtree report
files, and PAUP*/MrBayes-style text tables, extracting
    (unconstrained lnL, lnL_ML, N sites, K distinct patterns,
     marginal log-likelihoods if reported, gap/ambiguity evidence).

Checks (each labeled with the convention assumptions it RELIES ON):
  (i)   internal: reported lnL_ML <= reported unconstrained lnL
        (their own two numbers).
  (ii)  two-integer ceiling: reported lnL_ML <= the (N,K)-only ceiling
            tight : ln( (N-K+1)^(N-K+1) / N^N )
            simple: (N-K+1) * ln((N-K+1)/N)      [weaker display form]
        (LEMMA_TWO_INTEGER.md; gate V20 (a) of phyloexact.validate brute-force verifies it).
  (iii) any reported marginal likelihood (logZ) <= reported lnL_ML.

REFUSAL DISCIPLINE (the fence: convention audit before ANY impossibility
claim).  Every package has a row in conventions.md with STATUS=pinned or
STATUS=unaudited.  If the package is NOT pinned, the grader still parses
and reports the raw ARITHMETIC of each check (so planted violations are
always flagged at the arithmetic level), but the top-level verdict is

    SCOPE CERTIFICATE — convention-unaudited: <package>

and NO impossibility claim is made.  Only a pinned package can ever yield
verdict IMPOSSIBLE-BY-ARITHMETIC, and only from checks whose applicability
preconditions verified True (a flagged check with unmet/unverified
preconditions — e.g. gaps present — yields a scope certificate instead:
such checks can fail with no error by the package).  v1.0 shipped with
every row unaudited.  v1.1: iqtree row PINNED against source
v2.3.6 + 11 verification runs (conventions.md, conventions_evidence/
iqtree/); check (i) now also requires no-+ASC for applicability and
check (ii) admits codon site units, both per the pinned conventions.
Vocabulary: user-facing refusals are scope certificates;
machine fields unchanged.

Exactness: reported decimals are parsed as exact Fractions (Decimal ->
Fraction; sympy.nsimplify BANNED, not imported).  The two-integer ceiling
is ln of an exact rational a/b; comparisons lnL ? ln(a/b) are done with
mpmath at 50 significant digits with an explicit margin, escalating to
200 digits if within margin (margin note: a reported lnL has <= ~10
decimals, so a genuine tie with an irrational ln(a/b) is impossible; the
escalation path exists so the code never decides inside its own noise).
Rounding slack: a value printed with d decimals is only known to
+-0.5*10^-d; a check only FLAGS when the violation exceeds that slack.

Usage:
    python3 grader.py FILE [--package iqtree|paup|mrbayes|auto] [--json OUT]
    (absorbed: python -m phyloexact.hill.grader FILE [...])

conventions.md ships beside this module (CONVENTIONS_MD stays
module-relative).  Gate V20 runs the grader on a staged consistent report
and on a doctored copy (impossibility flags fire; claim discipline
holds).
"""
import argparse
import json
import os
import re
import sys
from decimal import Decimal
from fractions import Fraction

from mpmath import mp, mpf, log as mplog

HERE = os.path.dirname(os.path.abspath(__file__))
CONVENTIONS_MD = os.path.join(HERE, "conventions.md")
GRADER_VERSION = "hill-h2-grader/v1.1"

# verbatim meter-table caveat (the binding fence:
# headroom caveat verbatim on any cross-N meter comparison)
HEADROOM_CAVEAT = (
    "a sizable share of the sup gap is mechanical finite-N headroom — the "
    "sup ceiling fits K_obs-1 pattern frequencies with no penalty, and that "
    "headroom shrinks with N. So the sup meter conflates JC misfit with "
    "small-N overfitting headroom across different N; the divergence trend "
    "is clean only within similar-N pairs."
    "  [binding fence — applies to ANY cross-N comparison of "
    "per-site gaps]")


# ------------------------------------------------------------- conventions

def load_convention_status(path=CONVENTIONS_MD):
    """conventions.md -> {package_key: 'pinned'|'unaudited'}.  A package is
    pinned ONLY if its section carries STATUS=pinned.  Missing file or
    missing row -> treated as unaudited (refusal is the default)."""
    status = {}
    if not os.path.exists(path):
        return status
    pkg = None
    for ln in open(path, encoding="utf-8"):
        m = re.match(r"##\s+([A-Za-z0-9_*+.-]+)", ln)
        if m:
            pkg = m.group(1).lower().rstrip("*")
            continue
        m = re.search(r"STATUS\s*=\s*(\w+)", ln)
        if m and pkg:
            status[pkg] = m.group(1).lower()
    return status


# ------------------------------------------------------------------ parse

def _dec(s):
    """Reported decimal string -> (exact Fraction, decimals printed)."""
    d = Decimal(s)
    exp = -d.as_tuple().exponent
    return Fraction(d), max(int(exp), 0)


def parse_iqtree(text):
    """IQ-TREE .iqtree report -> field dict.  Format anchors are the
    documented report strings (stable across IQ-TREE 1.x/2.x)."""
    out = {"package": "iqtree", "fields": {}, "provenance": {}}
    f, pv = out["fields"], out["provenance"]

    m = re.search(r"Input data:\s*(\d+)\s+sequences with\s+(\d+)\s+(\S+)\s+"
                  r"sites", text)
    if m:
        f["T"] = int(m.group(1))
        f["N_sites"] = int(m.group(2))
        f["site_unit"] = m.group(3)      # nucleotide / amino-acid / codon...
        pv["N_sites"] = m.group(0)
    m = re.search(r"Number of distinct site patterns:\s*(\d+)", text)
    if m:
        f["K_patterns"] = int(m.group(1))
        pv["K_patterns"] = m.group(0)
    m = re.search(r"Log-likelihood of the tree:\s*(-?\d+\.?\d*)", text)
    if m:
        f["lnL_ML"], f["lnL_ML_decimals"] = _dec(m.group(1))
        pv["lnL_ML"] = m.group(0)
    m = re.search(r"Unconstrained log-likelihood \(without tree\):\s*"
                  r"(-?\d+\.?\d*)", text)
    if m:
        f["lnL_unconstrained"], f["lnL_unc_decimals"] = _dec(m.group(1))
        pv["lnL_unconstrained"] = m.group(0)
    m = re.search(r"Model of substitution:\s*(\S+)", text)
    if m:
        f["model"] = m.group(1)
    # gap/ambiguity evidence: per-sequence composition table column
    gaps = re.findall(r"^\s*\d+\s+\S+\s+(\d+\.\d+)%", text, re.M)
    if gaps:
        f["max_gap_ambiguity_pct"] = max(float(g) for g in gaps)
        pv["gap_source"] = "per-sequence 'Gap/Ambiguity' composition table"
    if re.search(r"ascertainment bias correction|\+ASC", text, re.I):
        f["ascertainment_flag"] = True
    return out


def parse_mrbayes(text):
    """MrBayes-style output: marginal-likelihood tables (harmonic mean /
    stepping-stone) and any reported lnL.  Best-effort field extraction;
    package stays convention-gated regardless."""
    out = {"package": "mrbayes", "fields": {}, "provenance": {}}
    f, pv = out["fields"], out["provenance"]
    margs = []
    for m in re.finditer(r"(?:Mean|Marginal likelihood \(ln\)|"
                         r"Stepping-stone|Harmonic mean)[^\n=:]*[=:]?\s*"
                         r"(-\d+\.?\d*)", text):
        margs.append(m.group(1))
    for m in re.finditer(r"^\s*\d+\s+(-\d+\.\d+)\s+(-\d+\.\d+)\s*$", text,
                         re.M):   # 'Run  Arithmetic mean  Harmonic mean'
        margs.extend([m.group(1), m.group(2)])
    if margs:
        f["marginal_lnZ_reported"] = [_dec(s)[0] for s in margs]
        f["marginal_decimals"] = [_dec(s)[1] for s in margs]
        pv["marginal_lnZ"] = f"{len(margs)} value(s) matched"
    m = re.search(r"ln\s*L\s*[=:]\s*(-\d+\.?\d*)", text, re.I)
    if m:
        f["lnL_ML"], f["lnL_ML_decimals"] = _dec(m.group(1))
    m = re.search(r"(\d+)\s+(?:unique site |distinct site )patterns", text)
    if m:
        f["K_patterns"] = int(m.group(1))
    m = re.search(r"(?:nchar|sites)\s*[=:]\s*(\d+)", text, re.I)
    if m:
        f["N_sites"] = int(m.group(1))
    return out


def parse_paup(text):
    """PAUP*-style output.  NOTE the sign convention trap: PAUP* prints
    '-ln L' as a POSITIVE number; 'Ln likelihood' as negative.  Both are
    captured; the trap itself is a conventions.md row (unaudited)."""
    out = {"package": "paup", "fields": {}, "provenance": {}}
    f, pv = out["fields"], out["provenance"]
    m = re.search(r"-\s*ln\s*L\s*[=:]?\s*(\d+\.?\d*)", text, re.I)
    if m:
        v, d = _dec(m.group(1))
        f["lnL_ML"], f["lnL_ML_decimals"] = -v, d
        pv["lnL_ML"] = m.group(0) + "  [sign: -lnL printed positive]"
    else:
        m = re.search(r"Ln likelihood\s*[=:]?\s*(-\d+\.?\d*)", text, re.I)
        if m:
            f["lnL_ML"], f["lnL_ML_decimals"] = _dec(m.group(1))
            pv["lnL_ML"] = m.group(0)
    m = re.search(r"Number of (?:distinct )?(?:site |character )patterns"
                  r"\s*[=:]?\s*(\d+)", text, re.I)
    if m:
        f["K_patterns"] = int(m.group(1))
    m = re.search(r"(?:characters|sites)\s*[=:]?\s*(\d+)", text, re.I)
    if m:
        f["N_sites"] = int(m.group(1))
    return out


PARSERS = {"iqtree": parse_iqtree, "mrbayes": parse_mrbayes,
           "paup": parse_paup}


def sniff_package(path, text):
    if path.endswith(".iqtree") or "IQ-TREE" in text[:2000]:
        return "iqtree"
    if re.search(r"MrBayes|Stepping-stone|harmonic mean", text, re.I):
        return "mrbayes"
    if re.search(r"PAUP", text):
        return "paup"
    return None


# ---------------------------------------------------- exact-ish comparison

def _cmp_lnL_vs_log_ratio(lnL_frac, num, den, slack):
    """Sign of (lnL - ln(num/den) - slack) decided at 50 then 200 digits.
    Returns (violation_bool, margin_nats_float).  margin > 0 means lnL
    exceeds the ceiling by more than the rounding slack."""
    for dps in (50, 200):
        mp.dps = dps
        margin = (mpf(lnL_frac.numerator) / mpf(lnL_frac.denominator)
                  - (mplog(mpf(num)) - mplog(mpf(den)))
                  - mpf(slack.numerator) / mpf(slack.denominator))
        if abs(margin) > mpf(10) ** (-(dps - 20)):
            return margin > 0, float(margin)
    return False, float(margin)   # inside 200-digit noise: do not flag


def _cmp_fracs(a, b, slack):
    """violation iff a > b + slack, exact Fraction arithmetic."""
    diff = a - b - slack
    return diff > 0, float(diff)


# ------------------------------------------------------------------ checks

def run_checks(parsed):
    f = parsed["fields"]
    checks = []

    def slack(*dec_keys):
        s = Fraction(0)
        for k in dec_keys:
            d = f.get(k)
            if d is not None:
                s += Fraction(1, 2) * Fraction(1, 10 ** d)
        return s

    # (i) internal: lnL_ML <= unconstrained lnL
    c = {"check": "i_internal_lnL_le_unconstrained",
         "statement": "reported lnL_ML <= reported unconstrained lnL",
         "assumptions": [
             "both numbers are natural-log likelihoods of the SAME ordered "
             "product of per-site pattern probabilities over the same sites "
             "(no multinomial coefficient on either side)",
             "unconstrained lnL = sum n_k ln(n_k/N) over the SAME pattern "
             "definition the tree lnL uses",
             "fully observed sites: with gaps/ambiguity the unconstrained "
             "multinomial over full patterns is NOT a valid ceiling for a "
             "marginalizing tree likelihood (mask-stratification effect, "
             "ceiling.py docstring) — the check can legitimately fail on "
             "gappy data without any error by the package",
             "no ascertainment correction (+ASC/Mkv) on the tree side only",
         ]}
    if "lnL_ML" in f and "lnL_unconstrained" in f:
        viol, margin = _cmp_fracs(f["lnL_ML"], f["lnL_unconstrained"],
                                  slack("lnL_ML_decimals",
                                        "lnL_unc_decimals"))
        gaps = f.get("max_gap_ambiguity_pct")
        # +ASC excluded: pinned iqtree convention (conventions.md row,
        # phylokernelnew.h v2.3.6 L3212-3221) — ASC lnL is CONDITIONAL,
        # inflated by -N*ln(1-p_const) > 0, so lnL > unconstrained can
        # occur with no error by the package (verified empirically,
        # conventions_evidence/iqtree/ t4).
        c["applicable"] = (gaps == 0.0 and
                           not f.get("ascertainment_flag"))
        c["gap_evidence"] = ("max per-sequence gap/ambiguity "
                             f"{gaps}%" if gaps is not None else
                             "no gap evidence parsed — assumption unverified")
        c["arithmetic"] = "VIOLATION" if viol else "consistent"
        c["margin_nats_beyond_rounding"] = margin
    else:
        c["arithmetic"] = "SKIP (fields missing)"
    checks.append(c)

    # (ii) two-integer ceiling from (N, K) alone
    c = {"check": "ii_two_integer_ceiling",
         "statement": "reported lnL_ML <= ln((N-K+1)^(N-K+1)/N^N)  [tight]; "
                      "also reported vs (N-K+1)ln((N-K+1)/N)  [simple]",
         "assumptions": [
             "lnL is the natural log of an ordered product of per-site "
             "pattern probabilities over exactly N sites (nats, not log10; "
             "no multinomial coefficient)",
             "K = number of distinct site patterns of those SAME N sites",
             "site unit consistency: N and the likelihood use the same unit "
             "(codon models: N must be codons, not nucleotides)",
             "fully observed sites (zero gaps/ambiguity): with missing "
             "data the (N,K) two-integer bound is NOT a theorem (a "
             "mask-stratified model can exceed it; see ceiling.py)",
             "i.i.d. sites within the likelihood product (per-partition "
             "models need per-partition (N_p, K_p) audit)",
             "LEMMA_TWO_INTEGER.md (brute-force verified N<=30, K<=N)",
         ]}
    if "lnL_ML" in f and "N_sites" in f and "K_patterns" in f and not (
            1 <= f["K_patterns"] <= f["N_sites"]):
        # a real alignment always has 1 <= K <= N; a file reporting
        # otherwise is internally inconsistent — name it, never claim
        # from it (and never crash on it: m = N-K+1 <= 0 has no ceiling)
        c["arithmetic"] = ("SKIP (fields inconsistent: reported K="
                           f"{f['K_patterns']} outside 1..N={f['N_sites']}; "
                           "no ceiling is defined — named, not claimed)")
        c["applicable"] = False
    elif "lnL_ML" in f and "N_sites" in f and "K_patterns" in f:
        N, K = f["N_sites"], f["K_patterns"]
        m_ = N - K + 1
        sl = slack("lnL_ML_decimals")
        viol_t, marg_t = _cmp_lnL_vs_log_ratio(
            f["lnL_ML"], m_ ** m_, N ** N, sl)
        viol_s, marg_s = _cmp_lnL_vs_log_ratio(
            f["lnL_ML"], m_ ** m_, N ** m_, sl)
        gaps = f.get("max_gap_ambiguity_pct")
        # 'codon' admitted for iqtree: pinned convention — N is printed in
        # codon units = the likelihood product length, K = distinct codon
        # patterns (reportAlignment phyloanalysis.cpp v2.3.6 L141-164;
        # verified empirically, conventions_evidence/iqtree/ t9).
        c["applicable"] = (gaps == 0.0 and
                           f.get("site_unit", "nucleotide") in
                           ("nucleotide", "amino-acid", "codon") and
                           not f.get("ascertainment_flag"))
        c["gap_evidence"] = ("max per-sequence gap/ambiguity "
                             f"{gaps}%" if gaps is not None else
                             "no gap evidence parsed — assumption unverified")
        c["N"], c["K"] = N, K
        mp.dps = 50
        c["ceiling_tight_nats"] = float(mplog(mpf(m_ ** m_))
                                        - mplog(mpf(N ** N)))
        c["ceiling_simple_nats"] = float(m_ * (mplog(mpf(m_))
                                               - mplog(mpf(N))))
        c["arithmetic_tight"] = "VIOLATION" if viol_t else "consistent"
        c["arithmetic_simple"] = "VIOLATION" if viol_s else "consistent"
        c["arithmetic"] = c["arithmetic_tight"]
        c["margin_nats_beyond_rounding_tight"] = marg_t
        c["comparison_method"] = ("mpmath 50 digits, escalate 200; margin "
                                  "note in module docstring; rounding slack "
                                  f"= {float(sl):.2e} nats included")
    else:
        c["arithmetic"] = "SKIP (fields missing)"
    checks.append(c)

    # (iii) marginal likelihood <= lnL_ML
    c = {"check": "iii_marginal_le_lnL_ML",
         "statement": "every reported marginal log-likelihood (logZ) <= "
                      "reported lnL_ML",
         "assumptions": [
             "logZ and lnL_ML are over the same data, same likelihood "
             "convention, both in nats",
             "the marginal likelihood integrates the SAME likelihood the "
             "ML value maximizes (Z = int L dpi <= sup L = L_ML); prior "
             "mass anywhere gives Z <= L at the max",
             "no data-cloning / power-posterior temperature != 1 residue "
             "in the reported number",
         ]}
    if "marginal_lnZ_reported" in f and "lnL_ML" in f:
        worst = None
        viol_any = False
        for z, d in zip(f["marginal_lnZ_reported"],
                        f["marginal_decimals"]):
            sl = (Fraction(1, 2) / 10 ** d
                  + Fraction(1, 2) / 10 ** f.get("lnL_ML_decimals", 6))
            v, marg = _cmp_fracs(z, f["lnL_ML"], sl)
            viol_any |= v
            worst = marg if worst is None else max(worst, marg)
        c["arithmetic"] = "VIOLATION" if viol_any else "consistent"
        c["margin_nats_beyond_rounding_worst"] = worst
        c["n_marginals_checked"] = len(f["marginal_lnZ_reported"])
    else:
        c["arithmetic"] = "SKIP (fields missing)"
    checks.append(c)
    return checks


# ------------------------------------------------------------------ grade

def grade(path, package=None):
    text = open(path, encoding="utf-8", errors="replace").read()
    pkg = package or sniff_package(path, text)
    if pkg is None:
        return {"file": path, "verdict": "SCOPE CERTIFICATE — unrecognized "
                "package (no parser matched; refusing to guess)",
                "grader_version": GRADER_VERSION}
    parsed = PARSERS[pkg](text)
    checks = run_checks(parsed)
    status = load_convention_status().get(pkg, "unaudited")

    flags = [c["check"] for c in checks if c.get("arithmetic") == "VIOLATION"]
    # a flag can support an impossibility claim ONLY if the check's own
    # applicability preconditions verified True (e.g. zero gaps): a check
    # whose assumptions are unmet/unverified can legitimately fail without
    # any error by the package (its own assumption text says so), so
    # claiming from it would be a FALSE POSITIVE.
    claimable = [c["check"] for c in checks
                 if c.get("arithmetic") == "VIOLATION"
                 and c.get("applicable", True) is True]
    if status != "pinned":
        verdict = f"SCOPE CERTIFICATE — convention-unaudited: {pkg}"
        claim = ("NO impossibility claim is made. Arithmetic flags below "
                 "are raw number comparisons under the STATED assumptions "
                 "only; none of those assumptions has been pinned for this "
                 "package (conventions.md). The fence 'convention audit "
                 "before ANY impossibility claim' is binding.")
    elif claimable:
        verdict = f"IMPOSSIBLE-BY-ARITHMETIC ({', '.join(claimable)})"
        claim = ("Package conventions pinned in conventions.md; the flagged "
                 "numbers cannot coexist under the pinned conventions.")
    elif flags:
        verdict = ("SCOPE CERTIFICATE — arithmetic flag(s) not claimable: "
                   f"{', '.join(flags)} (check applicability preconditions "
                   "unmet or unverified, e.g. gaps/ambiguity present)")
        claim = ("NO impossibility claim is made even though the package is "
                 "pinned: every flagged check's applicability preconditions "
                 "are unmet or unverified (see each check's 'applicable' and "
                 "'assumptions'), and such checks can fail legitimately.")
    else:
        verdict = "CONSISTENT (all applicable checks pass)"
        claim = "No violation found; consistency is not an endorsement."

    def _json_safe(x):
        if isinstance(x, Fraction):
            return {"num": str(x.numerator), "den": str(x.denominator),
                    "float_view": float(x)}
        if isinstance(x, dict):
            return {k: _json_safe(v) for k, v in x.items()}
        if isinstance(x, list):
            return [_json_safe(v) for v in x]
        return x

    return {
        "grader_version": GRADER_VERSION,
        "file": os.path.abspath(path),
        "package": pkg,
        "convention_status": status,
        "verdict": verdict,
        "claim_discipline": claim,
        "arithmetic_flags": flags,
        "fields_parsed": _json_safe(parsed["fields"]),
        "provenance_lines": parsed["provenance"],
        "checks": _json_safe(checks),
        "headroom_caveat_for_any_cross_N_comparison": HEADROOM_CAVEAT,
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("file")
    ap.add_argument("--package", choices=list(PARSERS) + ["auto"],
                    default="auto")
    ap.add_argument("--json", dest="json_out")
    a = ap.parse_args()
    import os as _os
    if not _os.path.isfile(a.file):
        # a missing report file: a NAMED refusal and exit 2, never a raw traceback
        print(json.dumps({"status": "refused", "reason": f"{a.file!r}: no such file (nothing graded)"}, indent=1))
        raise SystemExit(2)
    rep = grade(a.file, None if a.package == "auto" else a.package)
    s = json.dumps(rep, indent=1)
    if a.json_out:
        open(a.json_out, "w").write(s + "\n")
    print(s)
    sys.exit(0)


if __name__ == "__main__":
    main()
