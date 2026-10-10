"""THE BOUND-FIELD TABLE: every certificate field the verifier binds to a
recomputed quantity, mapped to the ONE function both the producer that
writes it and the verifier that reads it call.

A certificate is checked by recomputation, so a field is safe only when the
WRITER and the READER derive it by the same rule.  Three defects of the
earlier builds were exactly a writer and a reader disagreeing on a rule (the
Beta prior's dimension on an n-taxon tree; the total prior volume of a PAIL
leg under a caller's Beta prior; which rows a compound's dataset block
describes when its legs are recoded).  This module holds each such rule
ONCE; ``BOUND_FIELDS`` names, per field, the function and the producer /
verifier call sites, and ``audit()`` proves on the shipped source (by
parsing it) that every named site calls the function and that no second
implementation of the rule remains (the forbidden patterns of each row).
Gate V28 runs the audit and then PRODUCES-THEN-VERIFIES every certificate
kind under every documented option VALUE.

Only rules live here; no lane arithmetic.  The functions are small and
import their collaborators lazily (this module is imported by the producer
modules and by the verifier alike)."""
from fractions import Fraction
import ast as _ast
import os as _os
import re as _re

# ----------------------------------------------------------------- rules --

def cube_dimension(lane, n_taxa):
    """The estimator's unit-cube dimension for an R3 lane on ``n_taxa``
    taxa -- the number of coordinates a caller's BetaPrior is broadcast to
    by the estimator itself (certified_evidence: model.build_loglik's d):
    the JC69 lane has ONE coordinate per edge of the unrooted tree, 2n-3 of
    them (5 on a quartet, 7 on five taxa, 9 on six); the K2P (D-mech) lane
    has TWO per edge and serves quartets only (10).  The producer writes
    prior_parameters of this length and the verifier rebuilds the prior at
    this length; a certificate recording any other length cannot reproduce."""
    n = int(n_taxa)
    if n < 4:
        raise ValueError(f"cube_dimension: an R3 lane needs at least four taxa, got {n}")
    edges = 2 * n - 3
    if lane == "jc":
        return edges
    if lane == "k2p":
        if n != 4:
            raise ValueError("cube_dimension: the K2P R3 lane serves quartets only (n = 4)")
        return 2 * edges
    raise ValueError(f"cube_dimension: no Beta-prior cube for lane {lane!r} (the JC69 and K2P R3 lanes only)")


def lane_prior_volume(register, family, domain=None, projection=None):
    """Total mass of the parameter prior a certificate leg integrates
    against, by the leg's LANE (register + model family / domain /
    projection) -- the one rule the producers (evidence._prior_volume, the
    PAIL and comparison builders) and the verifier (_leg_prior_volume for
    every compound leg, the PAIL marginal included) share:

      R1 / R3, K2P on the D-mech domain (not the gate projection): the
          UNNORMALIZED Lebesgue measure of the mech domain, (2/3)^5 over the
          five quartet edges -- under ANY proper density on the estimator's
          unit cube too (a caller's Beta prior at R3 multiplies a proper
          density into that measure: the total mass stays (2/3)^5);
      R1, K3ST on the D-phys domain: (1/4)^5;
      every other lane (JC69, JC-SR4, JC+R, the K2P gate projection = the
          JC measure, K2P / K3ST on the rect domain, HKY85, GTR, the zoo, a
          plug-in, GM) and every R2 / one-sided leg: a proper prior, 1."""
    if register in ("R2", "R2-one-sided"):
        return Fraction(1)
    fam = (family or "").upper()
    if fam == "K2P" and projection != "gate" and domain == "mech":
        return Fraction(2, 3) ** 5
    if fam == "K3ST" and domain == "phys" and register == "R1":
        return Fraction(1, 4) ** 5
    return Fraction(1)


COMPOUND_BLOCK_FORMS = ("recoded-rows", "supplied-rows")


def compound_block_form(block, leg_blocks):
    """Which rows a COMPOUND certificate's own dataset block describes, read
    off the blocks' FIELD SETS (never a version label):

      'recoded-rows'   the block carries a 'recoding' sub-block (this
                       package's compounds over recoded legs): it describes
                       the recoded rows every leg saw -- N_used,
                       dropped_columns, the scheme and recoded_sha256 equal
                       the legs';
      'supplied-rows'  the block carries NO 'recoding' sub-block while a leg's
                       block does (a format-0.2.0 compound over JC-SR4
                       legs): it describes the rows AS SUPPLIED,
                       read as nucleotide letters (that format's one
                       reading) -- its N_used + dropped_columns is the legs'
                       column count, and with the dataset in hand N_used /
                       dropped_columns are the supplied rows' under that
                       reading; each leg's block is its own model's reading;
      'recoded-rows'   also when no leg is recoded (plain rows: the block and
                       the legs simply agree)."""
    has = isinstance(block, dict) and isinstance(block.get("recoding"), dict)
    legs_recoded = any(isinstance(b, dict) and isinstance(b.get("recoding"), dict) for b in leg_blocks)
    if not has and legs_recoded:
        return "supplied-rows"
    return "recoded-rows"


def supplied_rows_block(ds):
    """The dataset block an earlier producer wrote for a compound over
    recoded legs: the SUPPLIED rows read as nucleotide letters (a column
    with any other letter dropped as missing data) -- {N_used,
    dropped_columns} of that reading.  ``ds`` is the caller's Dataset (any
    alphabet); the reading is rebuilt from its rows."""
    from .dataset import Dataset
    if getattr(ds, "kind", "sequences") != "sequences":
        return {"N_used": int(ds.N), "dropped_columns": int(ds.dropped)}
    d = Dataset.from_rows(ds.rows, taxa=list(ds.taxa), alphabet="nucleotide")
    return {"N_used": int(d.N), "dropped_columns": int(d.dropped)}


# names a user plug-in may NOT take: a shipped lane's base label (the
# verifier resolves 'plugin:<name>' to the USER lane only when <name> is no
# shipped label and its first word is none) or the empty string
def shipped_model_labels():
    from .evidence import _R3_ZOO_MODEL
    return ({"JC69", "JC-SR4", "K2P", "GTR+Gamma4", "GTR+Gamma4-Yang", "GM", "HKY85", "HKY85-free-kappa", "HKY85-free-kappa-mlpi"}
            | set(_R3_ZOO_MODEL) | set(_R3_ZOO_MODEL.values()))


def plugin_name_refusal(name):
    """None when ``name`` is an admissible user plug-in name; otherwise the
    reason it is refused -- the ONE rule px.PlugIn (before any computation)
    and the verifier's R3 lane resolver share: a non-empty string without
    leading / trailing blanks whose whole text and whose first word are no
    shipped lane's label (a plug-in named 'HKY85' or 'K2P +I' would claim a
    shipped lane's identity on the certificate's model line)."""
    if not isinstance(name, str):
        return f"a plug-in name is a string, not {type(name).__name__}"
    if not name or name.strip() != name or not name.strip():
        return "a plug-in name is a non-empty string with no leading or trailing blanks"
    shipped = shipped_model_labels()
    if name in shipped:
        return f"the name {name!r} is a shipped lane's model label; a user plug-in takes its own name (e.g. 'my {name}')"
    first = name.split(" ")[0]
    if first in shipped:
        return f"the name's first word {first!r} is a shipped lane's model label; a user plug-in takes its own name"
    if name.lower().startswith("plugin:"):
        return "the 'plugin:' prefix is written by the package, not part of the name"
    return None


def ordered_names(x, what="taxa"):
    """A caller's ORDERED sequence of taxon names (subset=, taxa=): a list,
    a tuple, a numpy array (1-D) or a dict's key view (insertion-ordered) is
    read in its order; an UNORDERED container (set, frozenset) is refused
    BY NAME -- its iteration order follows the interpreter's string hashing,
    so the split key '12|34' would name a different tree from run to run;
    a bare string, bytes or any other object is refused by name too.  None
    passes through (the door's default).  Every name must be a str."""
    if x is None:
        return None
    if isinstance(x, (set, frozenset)):
        raise TypeError(f"{what}= is an unordered {type(x).__name__}: its iteration order follows the interpreter's string "
                        f"hashing, so the split key would name a different tree from run to run -- pass a list or tuple "
                        f"in the order the split key refers to (or name the tree as a Newick over the record names)")
    if isinstance(x, (str, bytes, bytearray)):
        raise TypeError(f"{what}= is a single {type(x).__name__}, not a sequence of taxon names -- pass a list or tuple of names")
    tname = type(x).__name__
    if isinstance(x, (list, tuple)) or tname in ("dict_keys", "dict_values", "ndarray"):
        out = [t.item() if hasattr(t, "item") and not isinstance(t, str) else t for t in list(x)]
        out = [str(t) if type(t).__name__ in ("str_", "unicode_") else t for t in out]
        bad = [t for t in out if not isinstance(t, str)]
        if bad:
            raise TypeError(f"{what}= names must be strings; got {type(bad[0]).__name__} {bad[0]!r}")
        return out
    raise TypeError(f"{what}= is a {tname}, not an ordered sequence of taxon names -- pass a list or tuple of names")


def quintet_integer_options(kw):
    """px.quintet.adjudicate's integer options through the ONE integer
    reader (hill.ceiling.as_index): cap / total_budget / nstarts are
    positive integers, seed a non-negative integer -- an int or a numpy
    integer is read as its value; a float (integral or not), a bool or a
    string is refused BY NAME; 'fast' is a bool; any other keyword
    is refused by name (never forwarded unread).  Returns the cleaned dict."""
    from .hill.ceiling import as_index
    allowed = {"cap": 1, "total_budget": 1, "nstarts": 1, "seed": 0}
    out = {}
    for k, v in dict(kw).items():
        if k == "fast":
            if not isinstance(v, bool):
                raise TypeError(f"px.quintet.adjudicate: fast= is a bool, got {type(v).__name__} {v!r}")
            out[k] = v
        elif k in allowed:
            if isinstance(v, bool):
                raise TypeError(f"px.quintet.adjudicate: {k}= is a bool ({v!r}), not an integer -- refused by name")
            try:
                iv = as_index(v)
            except (TypeError, ValueError) as exc:
                raise TypeError(f"px.quintet.adjudicate: {k}= must be an integer (an int or a numpy integer; read by the "
                                f"one integer reader hill.ceiling.as_index -- a float is refused even when integral) -- got {type(v).__name__} "
                                f"{v!r}: {exc}") from None
            if iv < allowed[k]:
                raise ValueError(f"px.quintet.adjudicate: {k}= must be >= {allowed[k]}, got {iv} -- refused by name")
            out[k] = iv
        else:
            raise TypeError(f"px.quintet.adjudicate: unknown option {k}= (the options are cap, total_budget, nstarts, seed, fast)")
    return out


def fold_labels():
    """The ONE public order of the 15 fold classes (px.FOLD_LABELS ==
    dataset.FOLD_LABELS == the keys of Dataset.fold_counts() == the column
    order `python -m phyloexact.hill.scan --windows` reads)."""
    from .dataset import FOLD_LABELS
    return tuple(FOLD_LABELS)


# ------------------------------------------------------------- the table --
# field -> the one function; producers / verifiers: (module relpath, function
# name) sites that must CALL it (proved by audit() on the source); forbidden:
# (module relpath, regex) patterns that would be a second implementation
BOUND_FIELDS = [
    {"field": "prior_parameters (R3 JC69 / K2P lanes: the Beta prior's per-coordinate parameters) and the reproduction prior",
     "function": "bound.cube_dimension",
     "producers": [("phyloexact/evidence.py", "_run_r3")],
     "verifiers": [("phyloexact/verify.py", "_verify_r3")],
     "forbidden": [("phyloexact/evidence.py", r"CUBE_DIM\["), ("phyloexact/verify.py", r"CUBE_DIM\["), ("phyloexact/pail.py", r"CUBE_DIM\[")]},
    {"field": "prior_volume_total (comparison legs, PAIL marginal, model grade, prior predictive) and every proper-prior log Bayes factor",
     "function": "bound.lane_prior_volume",
     "producers": [("phyloexact/evidence.py", "_prior_volume")],
     "verifiers": [("phyloexact/verify.py", "_leg_prior_volume"), ("phyloexact/verify.py", "_pail_prior_volume")],
     "forbidden": [("phyloexact/verify.py", r"PRIOR_VOLUME_OF_PRIOR"), ("phyloexact/pail.py", r"PRIOR_VOLUME_OF_PRIOR"),
                   ("phyloexact/evidence.py", r"PRIOR_VOLUME_OF_PRIOR\.get\(")]},
    {"field": "dataset block of a COMPOUND certificate over recoded legs (which rows it describes)",
     "function": "bound.compound_block_form",
     "producers": [("phyloexact/evidence.py", "_disclose_recoding")],
     "verifiers": [("phyloexact/verify.py", "_bind_one_rowset"), ("phyloexact/verify.py", "_bind_dataset_block")],
     "forbidden": []},
    {"field": "model (a user plug-in's name on the model line 'plugin:<name>')",
     "function": "bound.plugin_name_refusal",
     "producers": [("phyloexact/router.py", "PlugIn")],
     "verifiers": [("phyloexact/verify.py", "_r3_lane_from_label")],
     "forbidden": [("phyloexact/verify.py", r'shipped = \{"JC69"')]},
    {"field": "taxa (the ORDER a split key is read in: subset= / taxa= at every door)",
     "function": "bound.ordered_names",
     "producers": [("phyloexact/dataset.py", "from_rows"), ("phyloexact/dataset.py", "from_counts"),
                   ("phyloexact/evidence.py", "evidence"), ("phyloexact/evidence.py", "_evidence_all_topologies"), ("phyloexact/evidence.py", "compare"),
                   ("phyloexact/evidence.py", "compare_models"), ("phyloexact/evidence.py", "check_adequacy"), ("phyloexact/pail.py", "pail_evidence"),
                   ("phyloexact/pail.py", "pail_row")],
     "verifiers": [("phyloexact/verify.py", "_dataset_argument")],
     "forbidden": [("phyloexact/evidence.py", r"taxa=list\(subset\)"), ("phyloexact/pail.py", r"taxa=list\(subset\)")]},
    {"field": "policy.cap / total_budget / nstarts / seed (the quintet report's integer options)",
     "function": "bound.quintet_integer_options",
     "producers": [("phyloexact/quintet/__init__.py", "adjudicate")],
     "verifiers": [],
     "forbidden": []},
    {"field": "fold-class column order (Dataset.fold_counts keys, px.FOLD_LABELS, scan --windows columns)",
     "function": "bound.fold_labels",
     "producers": [("phyloexact/hill/scan.py", "load_windows")],
     "verifiers": [],
     "forbidden": []},
    # the rules that already lived in ONE place before this table (listed so
    # the audit proves both sides still call them)
    {"field": "model identity (family / domain / projection / rates off any spelling)",
     "function": "router.parse_model",
     "producers": [("phyloexact/evidence.py", "evidence")],
     "verifiers": [("phyloexact/verify.py", "_pail_label_names_model"), ("phyloexact/verify.py", "_r1_lane_from_label")],
     "forbidden": []},
    {"field": "register of a compound (the weakest of its legs)",
     "function": "registers.weakest_register",
     "producers": [("phyloexact/evidence.py", "compare_models"), ("phyloexact/evidence.py", "compare"), ("phyloexact/evidence.py", "_evidence_all_topologies"), ("phyloexact/pail.py", "pail_evidence")],
     "verifiers": [("phyloexact/verify.py", "_pail_marginal_core"), ("phyloexact/verify.py", "_verify_compare"), ("phyloexact/verify.py", "_verify_topology_sum"),
                   ("phyloexact/verify.py", "_verify_pail_row"), ("phyloexact/verify.py", "_verify_gap")],
     "forbidden": [("phyloexact/verify.py", r"max\([^)]*key=[^)]*_REG_ORDER"), ("phyloexact/evidence.py", r"max\([^)]*key=[^)]*_REG_ORDER")]},
    {"field": "logZ / ln views of exact values (the nearest double)",
     "function": "logview.ln_nearest",
     "producers": [("phyloexact/pail.py", "_lnfrac"), ("phyloexact/evidence.py", "_lnfrac"), ("phyloexact/evidence.py", "EvidenceReport")],
     "verifiers": [],
     "forbidden": [("phyloexact/pail.py", r"math\.log\([^)]*numerator\) - math\.log"), ("phyloexact/evidence.py", r"math\.log\([^)]*numerator\) - math\.log")]},
    {"field": "dataset_sha256 (the rows / counts hash under the recorded alphabet)",
     "function": "dataset.Dataset.sha256",
     "producers": [("phyloexact/certs.py", "base_certificate"), ("phyloexact/evidence.py", "_disclose_recoding")],
     "verifiers": [("phyloexact/verify.py", "_dataset_sha_expected"), ("phyloexact/verify.py", "_alphabet_contradiction")],
     "forbidden": []},
    {"field": "dataset.alphabet of a certificate WITHOUT the field (an earlier producer's reading)",
     "function": "verify._legacy_alphabet",
     "producers": [],
     "verifiers": [("phyloexact/verify.py", "_dataset_argument")],
     "forbidden": []},
    {"field": "engine.stage / engine.method of a stage-2 certificate (the displayed route texts)",
     "function": "evidence.r2_stage2_texts",
     "producers": [("phyloexact/evidence.py", "_run_r2_zoo"), ("phyloexact/evidence.py", "_run_r2_gtr"), ("phyloexact/evidence.py", "_run_r2_free")],
     "verifiers": [("phyloexact/verify.py", "_verify_r2"), ("phyloexact/verify.py", "_verify_r2_free")],
     "forbidden": []},
    {"field": "error_nats of a compound's legs (each leg's error figure by ONE rule)",
     "function": "evidence._leg_error_nats",
     "producers": [("phyloexact/evidence.py", "compare_models"), ("phyloexact/evidence.py", "compare"), ("phyloexact/evidence.py", "_evidence_all_topologies"),
                   ("phyloexact/pail.py", "pail_evidence")],
     "verifiers": [],
     "forbidden": []},
    {"field": "seed / budget / prec / count arguments (the ONE integer reader)",
     "function": "hill.ceiling.as_index",
     "producers": [("phyloexact/router.py", "check_r2_prec"), ("phyloexact/hill/ceiling.py", "two_integer_log_ceiling"),
                   ("phyloexact/hill/ceiling.py", "dirichlet_evidence_from_counts")],
     "verifiers": [],
     "forbidden": [("phyloexact/hill/ceiling.py", r"int\(N\), int\(K\)")]},
]


def _func_calls(src, funcname, token):
    """True when the source's def `funcname` (or class) span contains a call
    / reference to `token` (the bound function's short name)."""
    tree = _ast.parse(src)
    for node in _ast.walk(tree):
        if isinstance(node, (_ast.FunctionDef, _ast.AsyncFunctionDef, _ast.ClassDef)) and node.name == funcname:
            seg = "\n".join(src.splitlines()[node.lineno - 1:node.end_lineno])
            if _re.search(r"(?<![A-Za-z0-9])" + _re.escape(token) + r"(?![A-Za-z0-9_])", seg):   # an imported alias '_<name>' counts
                return node.lineno
    return None


def audit(pkg_root=None):
    """The table proved on the SHIPPED SOURCE: for every row, every producer
    and verifier site parses and references the bound function (its line
    reported), and every forbidden pattern (a second implementation of the
    rule) is absent.  Returns {'rows': [...], 'ok': bool, 'failures': [...]}."""
    root = pkg_root or _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
    cache = {}

    def src(rel):
        if rel not in cache:
            with open(_os.path.join(root, rel), encoding="utf-8") as fh:
                cache[rel] = fh.read()
        return cache[rel]
    rows, failures = [], []
    for row in BOUND_FIELDS:
        token = row["function"].split(".")[-1]
        sites = {}
        for side in ("producers", "verifiers"):
            for rel, fn in row[side]:
                line = _func_calls(src(rel), fn, token)
                sites[f"{side}:{rel}:{fn}"] = line
                if line is None:
                    failures.append({"field": row["field"][:60], "site": f"{rel}:{fn}", "why": f"does not reference {token}"})
        forb = {}
        for rel, pat in row["forbidden"]:
            body = src(rel)
            if rel == "phyloexact/bound.py":
                continue
            hits = [i + 1 for i, ln in enumerate(body.splitlines()) if _re.search(pat, ln) and not ln.lstrip().startswith("#")]
            forb[f"{rel}:{pat}"] = hits
            if hits:
                failures.append({"field": row["field"][:60], "second_implementation": f"{rel} lines {hits[:5]}", "pattern": pat})
        rows.append({"field": row["field"], "function": row["function"], "sites": sites, "forbidden_hits": forb})
    return {"rows": rows, "n_fields": len(rows), "n_functions": len({r['function'] for r in BOUND_FIELDS}),
            "second_implementations": sum(len(v) for r in rows for v in r["forbidden_hits"].values()),
            "ok": not failures, "failures": failures}


if __name__ == "__main__":
    import json, sys
    rep = audit()
    if "--md" in sys.argv:
        print("| field | the ONE function | producer call sites | verifier call sites | second implementations |")
        print("|---|---|---|---|---|")
        for r in rep["rows"]:
            p = "; ".join(f"{k.split(':', 1)[1]} L{v}" for k, v in r["sites"].items() if k.startswith("producers")) or "—"
            v_ = "; ".join(f"{k.split(':', 1)[1]} L{v}" for k, v in r["sites"].items() if k.startswith("verifiers")) or "—"
            f_ = "; ".join(f"{k}: {len(h)}" for k, h in r["forbidden_hits"].items()) or "none declared"
            print(f"| {r['field']} | `{r['function']}` | {p} | {v_} | {f_} |")
        print(f"\n{rep['n_fields']} fields x {rep['n_functions']} functions; second implementations remaining: {rep['second_implementations']}; audit ok: {rep['ok']}")
    else:
        print(json.dumps(rep, indent=1))
    sys.exit(0 if rep["ok"] else 1)
