"""phyloexact.parity -- gate V26, the paper-parity sweep.

The front door (px.evidence / px.compare) against every archived exact
value in the paper's orbit.  The inventory
``pins/parity/PAPER_PARITY_INVENTORY.json`` (66 rows over 57 distinct
archived values) names, per row, the bank file and field holding the
value, the dataset, and the register the router SHOULD deliver:

  * rows expected at R1 must reproduce the archived exact rational
    byte-for-byte through the public interface (route law checked too:
    register='auto' must pick R1 on the expected engine, the float views
    must agree with the archived 50-digit logZ, and the printed float in
    the RevBayes manifest must be the rounding of that value);
  * rows outside the exact envelope must be REFUSED BY NAME when R1 is
    forced (a scope certificate whose reason names the inventory's
    fragments) while register='auto' delivers an honestly labeled R3 --
    never a silent fake exact.

Every bank and dataset the inventory names is vendored under
``pins/parity/``; ``PROVENANCE.json`` records, per file, its
record-relative source name, the sha256 of the vendored bytes (what this
gate verifies before it reads a byte -- a mismatch is a FAIL naming the
file) and, for the few records whose absolute source-path fields were
replaced by record-relative names when vendoring, the sha256 of the
original record and the fields replaced.  The gate reads none of those
fields; the values it compares are byte-identical to the records.

Three classes are counted FROM THE INVENTORY OBJECT, never typed:

  runnable         distinct values whose rows the router is expected to
                   serve at R1
  scope-certified  distinct values whose rows are expected REFUSE-BY-NAME
  byte-verified    distinct values reproduced byte-identically in THIS run
                   (the parity tier covers a fixed subset of the runnable
                   values -- the inventory's tier='fast' R1 rows -- and
                   that count is also taken from the object)

together with distinct values (the 9 RevBayes-manifest rows are printed
float views of values archived exactly elsewhere, so 66 rows carry 57
values; the gate's own count must equal the inventory's).

Tiers.  The default battery runs V26's seconds-scale legs only: the
provenance sha checks over both pin sets, the tally from the object, every
scope-certified row (forced-R1 refusal by name + auto -> labeled R3, plus
the labeled-R3 delivery end to end for one row per family) and the
px.compare forced tie (an R0 theorem, no arithmetic).  The exact R1 runs
are the ``parity`` tier and are NOT run by default -- the default run
prints a named tier-exclusion line for them (a declared contract, not a
skip: a skip is a missing fixture).  ``--parity`` runs the inventory's
tier='fast' R1 rows and the px.compare computed pair (the m=25-33 rows
dominate its wall; measured in GUIDE.md); ``--parity --full`` runs every
inventory row (hours -- the exact R1 cost grows like m^5).

Verdict vocabulary (stable machine strings, written to
PAPER_PARITY_RESULTS.json beside the report): reproduced-byte-identical,
REFUSED-BY-NAME, reproduced-as-R0-theorem, reproduced-exact-BF; failure
verdicts MISMATCH, REFUSAL-WRONG-NAME, AUTO-NOT-R3, NO-SCOPE-CERTIFICATE.
The gate FAILS on any failure verdict (a runnable row that disagrees, or a
refusal that does not name its boundary); a REFUSED-BY-NAME row is
scope-certified, not a failure.  Rows the shipped engines do not reproduce
(every scope-certified row, and any MISMATCH) are listed by row and class
as ``not_reproduced``; rows outside the selected tier as ``not_run``, each
with the flag that runs it.
"""
import hashlib
import json
import math
import os
import time

from .capability import CAPABILITIES
from .dataset import Dataset, file_sha256
from .lanes._pins import (PIN_RELPATH, PinIntegrityError, pin_path, read_pin_bytes,
                          resolve_rel, set_pin_root, _pin_root)
from .evidence import compare, evidence
from .registers import RegisterUnavailable
from .router import RouteDecision, parse_model, route
from .version import SUITE_VERSION

_PKG_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PARITY_DIR = os.path.join(_PKG_ROOT, "pins", "parity")
# bundle-relative names; every read goes through the pin layer (the records
# by pin key -- PARITY_PIN_KEY / CERTIFIED_TABLE_PIN_KEY -- and every file a
# record lists by lanes._pins.resolve_rel, the record's layer order), never
# a raw package-root path
PARITY_INVENTORY_REL = "pins/parity/PAPER_PARITY_INVENTORY.json"
PARITY_PIN_KEY = "parity_provenance"
CERTIFIED_TABLE_PIN_KEY = "certified_table_provenance"
# the bundle-local paths, kept for callers that name the records (the pin
# layer resolves the bytes; these are NOT opened by this module)
PARITY_INVENTORY = os.path.join(PARITY_DIR, "PAPER_PARITY_INVENTORY.json")
PARITY_PROVENANCE = os.path.join(PARITY_DIR, "PROVENANCE.json")
CERTIFIED_TABLE_PROVENANCE = os.path.join(_PKG_ROOT, "pins",
                                          "certified_table",
                                          "PROVENANCE.json")
# where the per-row verdict file lands; validate.run() points it beside
# the chosen --report path so a read-only package tree never has to be
# written
# the module default: None -- a direct caller of the parity gate gets its verdict file in a FRESH private
# directory (tempfile.mkdtemp, mode 0700, an unpredictable name: never a fixed name in the shared temporary
# directory that another user could pre-plant as a symlink), created on first write and announced by path;
# validate.run() points RESULTS_PATH beside the chosen --report; a by-product is never written into the bundle
RESULTS_PATH = None


def _results_path():
    """The verdict file's path: RESULTS_PATH when a caller set one, else a
    file in a fresh private directory (created once per process)."""
    global RESULTS_PATH
    if RESULTS_PATH is None:
        import tempfile as _tf_rp
        RESULTS_PATH = os.path.join(_tf_rp.mkdtemp(prefix="phyloexact-parity-"), "PAPER_PARITY_RESULTS.json")
    return RESULTS_PATH

_QUINTET_TAXA = ("human", "chimp", "gorilla", "orangutan", "gibbon")
_MAN_TOPO = {"12-34": "12|34", "13-24": "13|24", "14-23": "14|23"}
REPRODUCED = ("reproduced-byte-identical", "reproduced-as-R0-theorem",
              "reproduced-exact-BF")

# The tier-exclusion line the default run prints for the parity tier (no
# wall figure: walls depend on the host and are read off the run's own
# report, never printed as a property of the package).
PARITY_TIER_LINE = ("paper-parity: tier parity, not run by default; run "
                    "`--parity` (fast tier) or `--parity --full` (all 66 rows); "
                    "the wall is host-dependent, see your run's report")


def _check(details, name, ok, extra=None):
    """One battery row, the battery's ONE row model (validate._check): a
    performed leg's verdict as status 'pass' / 'fail'; the SKIPPED sentinel
    (or the legacy info idiom 'SKIPPED ...') a row of status 'skipped' with
    ok None, never ok:true -- so a parity row a host cannot run is counted
    on the OVERALL line like every other skipped leg."""
    from .validate import _check as _row
    return _row(details, name, ok, extra)


def _nexus_rows(path):
    """Minimal NEXUS data-matrix reader (the archived MrBayes cases): the
    file read once, parsed from those bytes (_nexus_rows_text)."""
    with open(path, "rb") as fh:
        return _nexus_rows_text(fh.read().decode("utf-8", errors="replace"))


def _nexus_rows_text(text):
    """NEXUS data-matrix rows parsed from TEXT the caller holds (the
    PROVENANCE-hashed bytes: hash and parse the same bytes)."""
    rows, inmat = [], False
    for ln in str(text).splitlines():
        s = ln.strip()
        if s.lower().startswith("matrix"):
            inmat = True
            continue
        if inmat:
            if s == ";" or s.lower().startswith("end"):
                break
            if s and not s.startswith("["):
                parts = s.split()
                rows.append((parts[0], "".join(parts[1:])))
    return rows


def _quintet_newick(name):
    """FINAL_TABLE topology name 'ab|cd|e' -> newick on the hominoid-5
    taxa (leaves numbered 1..5 in fasta order)."""
    t = _QUINTET_TAXA
    a, b = int(name[0]) - 1, int(name[1]) - 1
    c, e = int(name[3]) - 1, int(name[4]) - 1
    out = int(name[6]) - 1
    return f"(({t[a]},{t[b]}),{t[out]},({t[c]},{t[e]}));"


# ----------------------------------------------------------------------
# provenance: every vendored file sha-verified before use
# ----------------------------------------------------------------------

def verify_provenance(prov_path=None, pkg_root=None, inventory_key=None,
                      pin_key=None, held=None):
    """(ok, problems, n_checked).  Every file listed in a PROVENANCE.json
    must exist with the recorded sha256; when the record names an inventory
    (inventory_key), that file is checked too.  With ``pin_key`` the record
    ITSELF is opened through the pin layer (lanes._pins.pin_path: the
    pin-root / bundle-local resolution with the record's own sha256 held to
    the shipped pin table), never at its raw path: a forged record -- a
    vendored bank's bytes edited in tandem with its recorded sha256,
    consistent on its face -- fails here BY NAME as a pin integrity error
    (gate V26 (p) runs that plant for both records under a temporary pin
    root; gate V15 runs it through the real CLI under --pin-root; gate V36
    once more).  The listed files are resolved through the SAME layer order
    as the record (lanes._pins.resolve_rel: pin-root first, then
    bundle-local) unless ``pkg_root`` names a root explicitly, so under
    --pin-root the staged bank is the one sha-checked -- the tandem edit is
    never half-inert.  ``prov_path`` is only read when no ``pin_key`` is
    given (a caller checking a record it staged itself)."""
    problems = []
    prov_bytes = None
    if pin_key is not None:
        try:
            # ONE read: the bytes the pin layer hashed against its authority are
            # the bytes parsed below (read_pin_bytes) -- never a second open() of
            # the path after the hash (bytes served to a second read once parsed)
            prov_path, prov_bytes = read_pin_bytes(pin_key)
        except PinIntegrityError as exc:
            return False, [f"pin integrity: the record is opened through the pin layer (key "
                           f"{pin_key!r}) and its own sha256 is not the shipped pin's -- {exc}"], 0
        except KeyError as exc:
            return False, [f"pin integrity: no pin {pin_key!r} in the pin table ({exc}): the record "
                           f"is unpinned, refusing to read it raw"], 0
    if prov_path is None:
        return False, ["verify_provenance: no record named (pass pin_key, or prov_path for a "
                       "record staged by the caller)"], 0
    if not os.path.exists(prov_path):
        return False, [f"PROVENANCE.json missing: {prov_path}"], 0
    prov = json.loads(prov_bytes) if prov_bytes is not None else json.load(open(prov_path))
    entries = list(prov.get("files", []))
    if inventory_key:
        # the inventory entry is REQUIRED when the caller names one: its absence
        # would leave the inventory bound by nothing (never a silent pass)
        if isinstance(prov.get(inventory_key), dict) and prov[inventory_key].get("relpath"):
            entries.append(prov[inventory_key])
        else:
            problems.append(f"the record carries no {inventory_key!r} entry: the inventory would be bound by nothing "
                            "(refused by name, never read raw)")
    # the record's file list is held to the VERIFIER's set: every file under the record's own directory except the
    # record itself (os.walk) must be listed, and every listed file must lie under it -- a re-emitted record listing
    # fewer files would otherwise leave the rest unbound and read raw (corollaries (b) and (c): no record-carried list
    # narrows the check)
    if pin_key is not None and pkg_root is None:
        listed = {e.get("relpath") for e in entries if isinstance(e, dict)}
        rec_rel = PIN_RELPATH.get(pin_key)
        dir_rel = os.path.dirname(rec_rel) if rec_rel else None
        on_disk = set()
        if dir_rel:
            top = os.path.dirname(resolve_rel(rec_rel))
            for r_, _ds, fs in os.walk(top):
                if os.path.basename(r_) == "__pycache__":
                    continue
                for f_ in fs:
                    rel_ = os.path.join(dir_rel, os.path.relpath(os.path.join(r_, f_), top)).replace(os.sep, "/")
                    if rel_ != rec_rel:
                        on_disk.add(rel_)
            missing_from_record = sorted(on_disk - listed)
            outside = sorted(x for x in listed if x and not x.startswith(dir_rel + "/"))
            if missing_from_record:
                problems.append(f"{len(missing_from_record)} file(s) under {dir_rel}/ are NOT listed by the record (a record listing fewer "
                                f"files narrows the binding): {missing_from_record[:6]}")
            if outside:
                problems.append(f"listed file(s) outside the record's directory {dir_rel}/: {outside[:4]}")
    n = 0
    for f in entries:
        p = (os.path.join(pkg_root, f["relpath"]) if pkg_root is not None
             else resolve_rel(f["relpath"]))
        if not os.path.exists(p):
            problems.append(f"missing: {f['relpath']}")
            continue
        with open(p, "rb") as _fh:
            data = _fh.read()
        got = hashlib.sha256(data).hexdigest()
        n += 1
        if got != f["sha256"]:
            problems.append(f"sha256 mismatch: {f['relpath']} recorded "
                            f"{f['sha256'][:16]}... got {got[:16]}...")
        elif held is not None:
            # ``held``: the caller keeps THE BYTES THAT WERE HASHED, so what it
            # parses afterwards is what was verified (never a second open of the
            # path -- executed / parsed bytes == hashed bytes)
            held[f["relpath"]] = data
    if not entries:
        problems.append(f"{os.path.basename(os.path.dirname(prov_path))}: "
                        f"PROVENANCE.json lists no files (empty record is "
                        f"a refusal, never a pass)")
    return not problems, problems, n


# ----------------------------------------------------------------------
# the three classes, counted from the inventory object
# ----------------------------------------------------------------------

def value_key(row):
    """The archived value a row points at: (bank relpath, field).  Manifest
    rows resolve to the exact value they are a printed float view of."""
    g = row["group"]
    if g == "revbayes_manifest":
        case = row["row"].split(":", 1)[1]
        fam, rest = case.split("_", 1)
        bank = row["banked"]["underlying_exact_bank"]
        field = rest.replace("-", "|") if fam == "pheT" else _MAN_TOPO[rest]
        return (bank, field)
    return (row["bank"], row["row"].rsplit(":", 1)[1])


def classify(inv):
    """The tally from the object.  Returns a dict with the distinct value
    keys, the runnable / scope-certified partitions, the rows per value,
    the runnable values the parity tier covers (rows tagged tier='fast'
    and expected at R1), and any value whose rows disagree on the expected
    register."""
    by_value = {}
    for r in inv["rows"]:
        by_value.setdefault(value_key(r), []).append(r)
    runnable, scope, mixed = [], [], []
    for k, rs in by_value.items():
        regs = {r["expected_route"].get("register") for r in rs}
        if regs == {"R1"}:
            runnable.append(k)
        elif regs == {None}:
            scope.append(k)
        else:
            mixed.append((k, sorted(map(str, regs))))
    parity_tier = sorted({value_key(r) for r in inv["rows"]
                          if r["tier"] == "fast"
                          and r["expected_route"].get("register") == "R1"})
    return {"by_value": by_value, "distinct": len(by_value),
            "runnable": sorted(runnable), "scope_certified": sorted(scope),
            "parity_tier": parity_tier, "mixed": mixed}


def row_class(row):
    return ("runnable" if row["expected_route"].get("register") == "R1"
            else "scope-certified")


def tier_name(full=False, parity=False):
    """'fast' (the default battery), 'parity', or 'full' (implies parity)."""
    return "full" if full else ("parity" if parity else "fast")


def rows_in_tier(rows, tier):
    """The inventory rows a tier runs: fast = every scope-certified row
    (instant refusals); parity = the rows the inventory tags tier='fast'
    (the parity R1 rows + the refusals); full = every row."""
    if tier == "full":
        return list(rows)
    if tier == "parity":
        return [r for r in rows if r["tier"] == "fast"]
    return [r for r in rows if row_class(r) == "scope-certified"]


def _runs_it(row, tier):
    """The flag that runs a row left out of `tier`."""
    if row["tier"] == "fast":
        return "--parity"
    return "--parity --full"


# ----------------------------------------------------------------------
# the gate
# ----------------------------------------------------------------------

def _say(msg):
    print(f"        V26 {msg}", flush=True)


def _tandem_plant(pin_key, inventory_key=None):
    """(ok, info): stage, under a temporary pin root, the record named by
    ``pin_key`` with ONE listed file's bytes edited (a trailing newline) and
    its recorded sha256 rewritten to the edited bytes' sha, then hold
    verify_provenance to a pin-integrity refusal naming the key.  The same
    staged pair checked as a raw record (prov_path, pkg_root = the staged
    root, no pin key) must verify -- the forgery is consistent on its
    face, and only the pinned record refuses it."""
    import hashlib
    import shutil
    import tempfile
    rec_rel = PIN_RELPATH[pin_key]
    try:
        prov = json.loads(read_pin_bytes(pin_key)[1])        # exactly the bytes the pin layer verified
    except PinIntegrityError as exc:       # the live record already refuses: no plant to stage
        return False, {"live_record": f"refused at the pin layer, no plant staged: {exc}"[:150]}
    f0 = prov["files"][0]
    raw_b = open(resolve_rel(f0["relpath"]), "rb").read()
    edited_b = raw_b + b"\n"
    f0["sha256"] = hashlib.sha256(edited_b).hexdigest()       # the tandem: bytes AND sha
    work = tempfile.mkdtemp(prefix=f"phyloexact-v26-{pin_key}-")
    saved = _pin_root()
    try:
        dst_b = os.path.join(work, f0["relpath"])
        os.makedirs(os.path.dirname(dst_b), exist_ok=True)
        open(dst_b, "wb").write(edited_b)
        dst_p = os.path.join(work, rec_rel)
        os.makedirs(os.path.dirname(dst_p), exist_ok=True)
        with open(dst_p, "w") as fh:
            json.dump(prov, fh, indent=1)
            fh.write("\n")
        # the face: the SAME edited pair as a one-file raw record (no pin key,
        # the staged root as pkg_root) verifies -- what a raw read accepted
        dst_face = os.path.join(work, "FACE_PROVENANCE.json")
        with open(dst_face, "w") as fh:
            json.dump({"files": [f0]}, fh)
        raw_ok, raw_prob, raw_n = verify_provenance(dst_face, pkg_root=work)
        raw_ok = raw_ok and raw_n == 1 and not raw_prob
        set_pin_root(work)
        p_ok, p_prob, p_n = verify_provenance(inventory_key=inventory_key, pin_key=pin_key)
    finally:
        set_pin_root(saved)
        shutil.rmtree(work, ignore_errors=True)
    named = (not p_ok and p_n == 0 and len(p_prob) == 1
             and "pin integrity" in p_prob[0] and pin_key in p_prob[0])
    return (named and raw_ok), {"file": f0["relpath"], "pinned_refusal": (p_prob or ["none"])[0][:150],
                                "raw_record_consistent_on_its_face": raw_ok}


def run_gate(full=False, parity=False):
    d = []
    ok = True
    tier = tier_name(full, parity)
    exact_runs = tier in ("parity", "full")

    # ---- (p) provenance: sha-verify every vendored file, both pin sets --
    #      both records opened THROUGH the pin layer (pin keys
    #      parity_provenance / certified_table_provenance), every listed file
    #      resolved through the record's own layer order (resolve_rel)
    held = {}                     # the verified banks' BYTES: parsed below from what was hashed, never re-opened
    p_ok, p_prob, n_p = verify_provenance(inventory_key="inventory",
                                          pin_key=PARITY_PIN_KEY, held=held)
    ok &= _check(d, "(p) pins/parity PROVENANCE.json opened THROUGH the pin layer "
                    "(pin 'parity_provenance': the record's own sha256 held to the "
                    "shipped pin table, so a tandem bank-and-sha edit fails BY NAME as "
                    "a pin integrity error): every vendored bank / dataset + the "
                    "inventory present with the recorded sha256 (each resolved through "
                    "the record's own layer order, pin-root first)",
                 p_ok, {"files_checked": n_p, "problems": p_prob or None})
    c_ok, c_prob, n_c = verify_provenance(pin_key=CERTIFIED_TABLE_PIN_KEY)
    ok &= _check(d, "(p) pins/certified_table PROVENANCE.json opened THROUGH the pin "
                    "layer (pin 'certified_table_provenance': the record's own sha256 "
                    "held to the shipped pin table, so its rows' shas are bound by the "
                    "pin table and a tandem table-and-sha edit fails BY NAME as a pin "
                    "integrity error): the certified table + its records present with "
                    "the recorded sha256 (resolved through the record's own layer order)",
                 c_ok, {"files_checked": n_c, "problems": c_prob or None})
    # (p) plants: for EACH record, one listed file's bytes edited AND its
    # recorded sha256 rewritten to match (a consistent record on its face),
    # staged under a temporary pin root -- verify_provenance through the pin
    # layer must FAIL naming the pin key as a pin integrity error; the
    # staged edit is the copy read (resolve_rel), so nothing is half-inert
    for key_, inv_key_ in ((PARITY_PIN_KEY, "inventory"),
                           (CERTIFIED_TABLE_PIN_KEY, None)):
        pl_ok, pl_info = _tandem_plant(key_, inv_key_)
        ok &= _check(d, f"(p) plant: a TANDEM edit of one file listed by pin {key_!r} (its bytes edited "
                        "AND its recorded sha256 rewritten to match) staged under a temporary pin root "
                        "FAILS verify_provenance BY NAME as a pin integrity error naming the pin key -- "
                        "and the SAME staged pair, checked as a raw record (no pin key), is consistent "
                        "on its face (what a raw read once accepted)", pl_ok, pl_info)
    if not (p_ok and c_ok):
        return ok, d          # never read an unverified bank

    # the inventory parsed from the bytes verify_provenance HELD (hashed against the record's inventory entry, which
    # is REQUIRED): never a raw read of the path
    inv = json.loads(held[PARITY_INVENTORY_REL])
    rows = inv["rows"]
    cls = classify(inv)
    counts = inv.get("counts", {})
    tally_ok = (counts.get("rows_total") == len(rows)
                and counts.get("distinct_banked_values") == cls["distinct"]
                and not cls["mixed"]
                and len(cls["runnable"]) + len(cls["scope_certified"])
                == cls["distinct"]
                and set(cls["parity_tier"]) <= set(cls["runnable"]))
    ok &= _check(d, "(t) tally from the object: rows == counts.rows_total; "
                    "distinct values == counts.distinct_banked_values; "
                    "runnable + scope-certified == distinct; parity-tier "
                    "values within runnable; no value with mixed expected "
                    "registers", tally_ok,
                 {"rows": len(rows), "distinct": cls["distinct"],
                  "runnable": len(cls["runnable"]),
                  "scope_certified": len(cls["scope_certified"]),
                  "parity_tier_values": len(cls["parity_tier"]),
                  "mixed": cls["mixed"] or None,
                  "inventory_counts": counts})

    todo = rows_in_tier(rows, tier)
    todo_ids = {r["row"] for r in todo}
    not_run = [{"row": r["row"], "class": row_class(r), "tier": r["tier"],
                "runs_it": _runs_it(r, tier)}
               for r in rows if r["row"] not in todo_ids]
    _say(f"tier={tier}: {len(todo)} of {len(rows)} rows selected; "
         f"{cls['distinct']} distinct values ({len(cls['runnable'])} "
         f"runnable, {len(cls['scope_certified'])} scope-certified; the "
         f"parity tier covers {len(cls['parity_tier'])} of the runnable "
         f"values)")
    if not exact_runs:
        _say(PARITY_TIER_LINE)
        _check(d, "(x) tier exclusion, declared (not a skip): the parity "
                  "tier's exact R1 rows and the px.compare computed pair "
                  "are not run by default", True,
               {"line": "V26 " + PARITY_TIER_LINE,
                "parity_tier_rows_not_run":
                sum(1 for x in not_run if x["runs_it"] == "--parity"),
                "full_tier_rows_not_run":
                sum(1 for x in not_run if x["runs_it"] == "--parity --full")})

    banks, dsets, ecache, results = {}, {}, {}, []

    def _held(rel):
        """The bytes verify_provenance HELD for ``rel`` (hashed against the record's row); a file the record does not
        list is REFUSED by name -- never read raw (the record's list is held to the directory's contents above, so an
        honest record lists every bank and dataset)."""
        if rel not in held:
            raise KeyError(f"{rel}: not listed by pins/parity/PROVENANCE.json (no hashed bytes held) -- refused, never read raw")
        return held[rel]

    def bank(rel):
        if rel not in banks:
            banks[rel] = json.loads(_held(rel))
        return banks[rel]

    def dataset(spec):
        rel = spec["path"]
        if rel not in dsets:
            # parsed from the bytes verify_provenance HELD (hashed against the
            # PROVENANCE row) -- never a second read of the path
            text = _held(rel).decode("utf-8", errors="replace")
            dsets[rel] = (Dataset.from_rows(_nexus_rows_text(text)) if spec["format"] == "nexus"
                          else Dataset.from_fasta_text(text, source=rel))
        return dsets[rel]

    def run_r1(ds, topo):
        key = (ds.sha256, topo)
        if key not in ecache:
            t0 = time.time()
            rep = evidence(ds, topo, "JC69", register="R1")
            ecache[key] = (rep, round(time.time() - t0, 1))
        return ecache[key]

    def record(row, info):
        results.append({"row": row["row"], "class": row_class(row), **info})
        _say(f"{row['row']:44s} {info['verdict']:26s}"
             + (f" {info['wall_s']:8.1f}s m={info.get('m')}"
                if "wall_s" in info else ""))

    def r1_parity(row, topo, exact_bank, logZ50, manifest_float=None):
        """Front-door R1 run vs the archived exact rational.  Byte-identity
        or MISMATCH; also checks the auto route law and the float views."""
        ds = dataset(row["dataset"])
        dec = route(parse_model("JC69"), ds.stats(topo), "auto",
                    CAPABILITIES)
        route_ok = (isinstance(dec, RouteDecision)
                    and dec.register == "R1"
                    and dec.engine == row["expected_route"]["engine"])
        rep, wall = run_r1(ds, topo)
        v = rep.certificate["value"]
        byte_ok = (v["num"] == exact_bank["num"]
                   and v["den"] == exact_bank["den"])
        view_ok = (abs(rep.logZ - float(logZ50)) < 1e-9 if logZ50 else True)
        man_ok = True
        if manifest_float is not None and logZ50:
            dec_places = len(str(manifest_float).split(".")[1])
            man_ok = (abs(float(logZ50) - manifest_float)
                      <= 0.51 * 10.0 ** -dec_places)
        good = route_ok and byte_ok and view_ok and man_ok
        verdict = "reproduced-byte-identical" if good else "MISMATCH"
        info = {"verdict": verdict, "wall_s": wall, "m": row["m"],
                "digits": [len(v["num"]), len(v["den"])]}
        if not good:
            info["route_ok"] = route_ok
            info["byte_ok"] = byte_ok
            info["view_ok"] = view_ok
            info["manifest_view_ok"] = man_ok
        record(row, info)
        return _check(d, f"{row['row']} [{verdict}]", good, info)

    def refusal_parity(row, key):
        """Forced R1 must return a scope certificate naming the inventory's
        fragments; register='auto' must deliver an honestly labeled R3,
        never a silent fake exact."""
        ds = dataset(row["dataset"])
        frags = row["expected_route"].get("refusal_fragments", [])
        try:
            evidence(ds, key, "JC69", register="R1")
            good, info = False, {"verdict": "NO-SCOPE-CERTIFICATE",
                                 "reason": "R1 returned outside envelope"}
        except RegisterUnavailable as e:
            good = all(f.lower() in e.reason.lower() for f in frags)
            info = {"verdict": "REFUSED-BY-NAME" if good else
                    "REFUSAL-WRONG-NAME", "reason": e.reason[:110],
                    "unlock": e.unlock[:60]}
        dec = route(parse_model("JC69"), ds.stats(key), "auto",
                    CAPABILITIES)
        auto_ok = (isinstance(dec, RouteDecision) and dec.register == "R3")
        good = good and auto_ok
        if not auto_ok:
            info = {"verdict": "AUTO-NOT-R3", "got": repr(dec)[:90]}
        record(row, info)
        return _check(d, f"{row['row']} [{info['verdict']}]", good, info)

    for row in todo:
        g = row["group"]
        if g in ("realdata_battery", "lysozyme_consA", "rf00001_consA"):
            topo = row["row"].rsplit(":", 1)[1]
            b = bank(row["bank"])
            if row["expected_route"].get("register") == "R1":
                logZ50 = (b["topologies"][topo].get("logZ")
                          or b.get("oracle_gate", {}).get(topo, {})
                          .get("logZ_exact_50d"))
                ok &= r1_parity(row, topo, b["topologies"][topo], logZ50)
            else:
                ok &= refusal_parity(row, topo)
        elif g == "revbayes_manifest":
            case = row["row"].split(":", 1)[1]
            fam, rest = case.split("_", 1)
            if fam == "pheT":       # quintet: scope-certified as declared
                ok &= refusal_parity(
                    row, _quintet_newick(rest.replace("-", "|")))
            else:
                topo = _MAN_TOPO[rest]
                eb = bank(row["banked"]["underlying_exact_bank"])
                ok &= r1_parity(row, topo, eb["topologies"][topo],
                                eb["topologies"][topo]["logZ"],
                                manifest_float=row["banked"]["value"])
        elif g == "quintet_final_table":
            ok &= refusal_parity(row, _quintet_newick(
                row["row"].rsplit(":", 1)[1]))
        else:
            ok &= _check(d, f"{row['row']} [UNKNOWN-GROUP]", False, g)
            record(row, {"verdict": "UNKNOWN-GROUP"})

    # ---- the honest downgrade path, run end-to-end once per family ----
    lys_row = next((r for r in todo if r["group"] == "lysozyme_consA"),
                   None)
    if lys_row:
        rep = evidence(dataset(lys_row["dataset"]), "12|34", "JC69",
                       register="auto", budget=20000, seed=1)
        ok &= _check(d, "lysozyme auto delivers labeled R3 (survey "
                        "float-class; never a silent fake R1)",
                     rep.register == "R3" and math.isfinite(rep.logZ),
                     {"register": rep.register,
                      "logZ_R3": round(rep.logZ, 4),
                      "logZ_exact_50d(archived)":
                      bank(lys_row["bank"])["oracle_gate"]["12|34"]
                      ["logZ_exact_50d"][:18]})
    qt_row = next((r for r in todo if r["group"] == "quintet_final_table"),
                  None)
    if qt_row:
        name = qt_row["row"].rsplit(":", 1)[1]
        rep = evidence(dataset(qt_row["dataset"]), _quintet_newick(name),
                       "JC69", register="auto", budget=20000, seed=1)
        dev = abs(rep.logZ - float(qt_row["banked"]["logZ_60d"]))
        ok &= _check(d, "quintet auto delivers labeled R3 (survey "
                        "float-class); dev vs archived 60d recorded, not "
                        "gated", rep.register == "R3"
                     and math.isfinite(rep.logZ),
                     {"register": rep.register, "dev_vs_60d": round(dev, 6)})

    # ---- px.compare front door vs the archived exact tie + exact log-BF --
    # The forced tie is an R0 theorem (no arithmetic): every tier.  The
    # computed pair runs the exact R1 engine twice: parity / full tiers.
    phe_id = "battery:hominid-mt-trnaphe:12|34"
    phe_row = next(r for r in rows if r["row"] == phe_id)
    pb = bank(phe_row["bank"])["topologies"]
    ds_phe = dataset(phe_row["dataset"])
    bank_tie = (pb["12|34"]["num"] == pb["14|23"]["num"]
                and pb["12|34"]["den"] == pb["14|23"]["den"])
    r = compare(ds_phe, "12|34", "14|23", model="JC69")
    tie_ok = (r["verdict"] == "forced-tie" and r["register"] == "R0"
              and r["log_bf"] == 0)
    ok &= _check(d, "px.compare reproduces the archived exact tie "
                    "12|34 == 14|23 (trnaphe) as an R0 THEOREM, no "
                    "arithmetic", bank_tie and tie_ok,
                 {"archived_num_den_identical": bank_tie,
                  "verdict": r["verdict"], "tie_register":
                  r.get("tie_register")})
    v_tie = "reproduced-as-R0-theorem" if bank_tie and tie_ok else "MISMATCH"
    results.append({"row": "compare:hominid-mt-trnaphe:12|34-vs-14|23",
                    "class": "runnable", "verdict": v_tie})
    _say(f"{'compare:hominid-mt-trnaphe:12|34-vs-14|23':44s} {v_tie}")
    cmp_id = "compare:hominid-mt-trnaphe:12|34-vs-13|24"
    if exact_runs:
        r2 = compare(ds_phe, "12|34", "13|24", model="JC69")
        from fractions import Fraction as F
        bf_banked = (F(int(pb["12|34"]["num"]), int(pb["12|34"]["den"]))
                     / F(int(pb["13|24"]["num"]), int(pb["13|24"]["den"])))
        lb_banked = float(bank(phe_row["bank"])["log_bfs"]["12|34_vs_13|24"])
        cmp_ok = (r2["verdict"] == "computed" and r2["bf_exact"] == bf_banked
                  and abs(r2["log_bf"] - lb_banked) < 1e-9)
        ok &= _check(d, "px.compare computed pair 12|34 vs 13|24 (trnaphe): "
                        "exact BF fraction == archived ratio; log-BF matches "
                        "archived 50-digit value", cmp_ok,
                     {"log_bf": r2["log_bf"], "archived": lb_banked})
        v_bf = "reproduced-exact-BF" if cmp_ok else "MISMATCH"
        results.append({"row": cmp_id, "class": "runnable", "verdict": v_bf})
        _say(f"{cmp_id:44s} {v_bf}")
    else:
        not_run.append({"row": cmp_id, "class": "runnable", "tier": "fast",
                        "runs_it": "--parity"})

    # ---- the tally of THIS run, from the results + the inventory -------
    verdict_counts = {}
    for x in results:
        verdict_counts[x["verdict"]] = verdict_counts.get(x["verdict"], 0) + 1
    row_by_id = {r["row"]: r for r in rows}
    byte_verified = sorted({value_key(row_by_id[x["row"]])
                            for x in results if x["row"] in row_by_id
                            and x["verdict"] == "reproduced-byte-identical"})
    not_reproduced = [{"row": x["row"], "class": x["class"],
                       "verdict": x["verdict"]}
                      for x in results if x["verdict"] not in REPRODUCED]
    failures = [x for x in results
                if x["verdict"] not in REPRODUCED
                and x["verdict"] != "REFUSED-BY-NAME"]
    tally = {"tier": tier,
             "rows_in_inventory": len(rows),
             "rows_run": len(todo),
             "distinct_values": cls["distinct"],
             "runnable": len(cls["runnable"]),
             "scope_certified": len(cls["scope_certified"]),
             "parity_tier_values": len(cls["parity_tier"]),
             "byte_verified_this_run": len(byte_verified),
             "byte_verified_values": [f"{b}:{f}" for b, f in byte_verified],
             "verdicts": verdict_counts,
             "n_not_reproduced": len(not_reproduced),
             "n_not_run": len(not_run),
             "n_failures": len(failures)}
    _say(f"tally: distinct values {tally['distinct_values']} = runnable "
         f"{tally['runnable']} + scope-certified {tally['scope_certified']}; "
         f"parity tier covers {tally['parity_tier_values']} runnable values; "
         f"byte-verified this run {tally['byte_verified_this_run']}; "
         f"verdicts {verdict_counts}")
    _say(f"not reproduced by the shipped engines ({len(not_reproduced)} "
         f"rows in this tier): "
         + ", ".join(f"{x['row']} [{x['class']}: {x['verdict']}]"
                     for x in not_reproduced))
    for flag in ("--parity", "--parity --full"):
        left = [x["row"] for x in not_run if x["runs_it"] == flag]
        if left:
            _say(f"not run in this tier ({len(left)} rows; `{flag}` runs "
                 f"them): " + ", ".join(left))
    ok &= _check(d, "(t) sweep tally: no failure verdict (MISMATCH / "
                    "REFUSAL-WRONG-NAME / AUTO-NOT-R3 / "
                    "NO-SCOPE-CERTIFICATE) in the selected tier", not failures,
                 {"tally": tally, "failures": failures or None,
                  "not_reproduced": not_reproduced, "not_run": not_run})

    doc = {"tier": tier, "suite_version": SUITE_VERSION,
           "n_rows": len(results), "rows": results, "tally": tally,
           "not_reproduced": not_reproduced, "not_run": not_run}
    try:
        with open(_results_path(), "w") as fh:
            json.dump(doc, fh, indent=1)
        _say(f"results -> {RESULTS_PATH}")
    except OSError as e:          # an unwritable temporary directory: the report carries it
        _say(f"results file not written ({e}); the validation report "
             f"carries every row")
    return ok, d
