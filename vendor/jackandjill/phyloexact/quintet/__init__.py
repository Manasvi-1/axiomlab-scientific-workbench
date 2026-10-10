"""phyloexact.quintet — the exact quintet rung (the certified quintet
engine + the A3 certified-ML production layer).

Two layers, TWO DIFFERENT REGISTERS — the split is load-bearing and must
never be blurred in any claim built on this subpackage:

  quintet.engine()   The EXACT register: `quintet_engine.py` + qe_* helpers
                     — exact-integer / outward-rounded-dyadic certified
                     marginal-likelihood enclosures [I_lo, I_hi] for the 15
                     rooted five-lineage topologies (taxa H,OT,CO,RN and
                     outgroup OG; JC69; per-edge x = exp(-(4/3) t) with
                     x ~ U(0,1) iid, == Exp(1) mean-one prior on (4/3) t;
                     root on OG's pendant edge; P(pattern) = p(x)/2^16 with
                     the 4^8 root+edge factors deferred).  Contract of
                     record: _vendor/ENGINE.md.  This is the only layer
                     whose certified quantities match the toolkit's
                     exact-rational (R1-class) discipline.
  quintet.a3()       The PRODUCTION verdict layer: `ml_rank.py` (+ compiled
                     fastbnb hot loop) — certified MAXIMUM-LIKELIHOOD
                     ranking (profile likelihood, sup over branch lengths;
                     the prior plays no role; there are no marginals here).
                     Bound theorems: _vendor/MATH.md; compiled-port
                     exactness arguments: _vendor/PORT.md; the pinned
                     port-verification fixtures ride gate V23.

Register declarations: REGISTER_NOTE_EXACT, REGISTER_NOTE_A3 and
CALIBRATION_NOTE below (V23 grep-gates them verbatim).

Verdict semantics (A3): abstention-first — CERTIFIED_ML_WINNER /
CERTIFIED_TOP_SET (exact-tie sets) / ABSTAIN, with the banked retry policy
(default caps 25k/100k; retry 75k/300k iff default-ABSTAIN with
2 <= |surviving| <= 4).  No Bayes-factor thresholds anywhere in this layer.
Aggregation downstream of A3 verdicts is licensed as certified-vote POOLING
under the SET-VALUED COUNTING RULE + battery-calibrated inversion
only; single-unit certified verdicts at radiation depth are NOT licensed
(a restriction inherited from the source protocol).

NOT included (deliberate exclusions):
  * A2 window evidence: ANNOTATION ONLY — its
    composite BF is measurably miscalibrated.
    Never a verdict layer; not vendored.
  * Battery-calibration DATA (F_m(t) concordance curves): the
    curves are length- and tree-geometry-specific and non-transferable;
    only the method contract rides here (see CALIBRATION_NOTE below).

PROVENANCE — every vendored file is recorded in the PROVENANCE table
below (filename -> sha256 authority); gate V23 re-hashes every vendored
byte against that table.  The port-verification fixtures (engine
selftest bank + the fuzz locus with both engine-path banks) ship under
pins/hoatzin_quintet/ and gate V23 re-adjudicates against them.
"""
import os
import sys

_VENDOR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_vendor")

# One row per vendored file: sha256 authority; gate V23 re-hashes every
# vendored byte against this table (no external tree is read at validate
# time — the package self-verifies).
PROVENANCE = {
    "quintet_engine.py":
        "acf5bb0a910b6a6ee710b3bb5033048fd81021c2638ff9dea5532180959e3c42",
    "qe_model.py":
        "60efb1f87e03191888c4222aa4fbd21969451494fc2b8d90f60ca4cf6693536d",
    "qe_trees.py":
        "e25ed58d9c971dd8aac5f765686589ae4a8b525c787f7d03b0312ce7f4ade79a",
    "qe_exact.py":
        "13b270e385a82ee8730f5fb182bdbc20b250c001a9bdf86f47912226d2bb7f85",
    "qe_dyadic.py":
        "3df9ca8eb1c06317765f0b64a35c51015947b69c26f63d32dc52d75d697dfd2f",
    "qe_centered.py":
        "b5f94fe5c29b25e39832ba46d3588aa340cdadf865b888e13f59907a23f49356",
    "ENGINE.md":
        "378d176831c2ecab8918f2d9cee4ac522912e558726cbffb5251edba616cfc04",
    "ml_rank.py":
        "b5cdd80a95e2570b0797cef26cc15b0d2c687d39757bc0350264598c8846b84f",
    "fastbnb.c":
        "8f3bbdcc256badd694bff5e6d03a828bb2a9365758b0dafe6df71e76fb608d3e",
    "fastbnb.so":
        "aeec72b2cd88c12e1065bec11a70fd51454ea0f2c53fe070f559932ba50a8911",
    "build_fastbnb.sh":
        "d6feca0c2c36b17422ea7d09ed48e4532b0e778745df6b2028c3a50f1ba30a37",
    "MATH.md":
        "54bde321943ae1784fd5e16ab2df8513b30721af952216a90d4207e0771ccffe",
    "PORT.md":
        "a3a448a678034a0e94965404348fa91533f7badd4b5aae516265b1cdf8d9e03c",
}

# ---------------------------------------------------------------------
# register / fence sentences (V23 grep-gates these VERBATIM; they are the
# subpackage's honest self-description and ride into any downstream doc)
# ---------------------------------------------------------------------
REGISTER_NOTE_EXACT = (
    "The exact quintet register is WINDOW-SCALE ONLY: enclosure width "
    "grows like exp(L*boxwidth), and at production locus lengths (L=500, "
    "cap 20000) it returns all-15-surviving UNDECIDED by design.  Do not "
    "advertise an exact full-locus quintet capability; the production "
    "quintet rung is A3 + fastbnb.")
REGISTER_NOTE_A3 = (
    "The A3 verdict layer is certified MAXIMUM-LIKELIHOOD ranking in an "
    "IEEE-754-doubles-with-outward-pads register (K_EPS=1e-13, "
    "LOG_PAD=1e-8, exact-integer anchors; 'exact modulo the IEEE "
    "round-to-nearest model').  That is WEAKER than the toolkit's R1 "
    "exact-rational register and is not classical R2 either; it is its "
    "own rung and must be declared as such in any register ladder.")
CALIBRATION_NOTE = (
    "Battery calibration is NOT transferable: the source-battery concordance "
    "curves F_m(t) are per-length, per-tree-geometry (caterpillar only; "
    "measured floors 0.326/0.275/0.234/0.340, not 1/3) and per-retry-"
    "policy.  Any new campaign needs its own battery and corner-floor "
    "sizing check; the textbook MSC inversion 1-(2/3)e^-t is an "
    "UNCALIBRATED REFERENCE only, never the reported number.")

_QE_MODULES = ("qe_dyadic", "qe_trees", "qe_model", "qe_centered",
               "qe_exact")


class QuintetBindingError(RuntimeError):
    """A bare qe_* module name is already bound to a NON-vendored file
    (e.g. a foreign engine checkout).  Refused loudly: the package must never
    silently compute on foreign engine bytes."""


def _load_file_module(name, path):
    """Execute a vendored file as a module under ``name`` through the pin
    layer's loader (lanes._pins.PinSourceLoader: compiled from its SOURCE
    bytes with bytecode caching off while its body runs -- never a cached
    .pyc beside it, none written, __cached__ None, the module recorded as
    executed by the pin layer), the very bytes compiled held to the
    PROVENANCE table by file name: an edited or unlisted vendored file is
    refused BY NAME before anything of it runs (QuintetBindingError).  The
    engine's by-path loads are under the bytecode law like every other
    module of the package (a load through the standard source loader once
    read a matching stale .pyc beside the vendored source and wrote one)."""
    import hashlib
    import importlib.util
    from ..lanes._pins import PinSourceLoader

    class _VendoredLoader(PinSourceLoader):
        def get_code(self, fullname=None):
            data = self.get_data(self.path)
            base = os.path.basename(self.path)
            want = PROVENANCE.get(base)
            got = hashlib.sha256(data).hexdigest()
            if want is None:
                raise QuintetBindingError(
                    f"vendored file {base!r} ({self.path}) is not in the PROVENANCE table; refusing to execute it")
            if got != want:
                raise QuintetBindingError(
                    f"vendored file {base!r} ({self.path}) is not the recorded bytes: sha256 {got[:16]}... != the "
                    f"PROVENANCE authority {want[:16]}...; refusing to execute it")
            return compile(data, self.path, "exec", dont_inherit=True)

    loader = _VendoredLoader(name, path)
    spec = importlib.util.spec_from_loader(name, loader, origin=path)
    spec.has_location = True
    spec.cached = None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    try:
        loader.exec_module(mod)
    except BaseException:
        sys.modules.pop(name, None)
        raise
    return mod


def _bind_vendored():
    """Pre-seed sys.modules with the VENDORED qe_* helpers under their
    bare names (quintet_engine.py / ml_rank.py import them bare).  This
    makes ml_rank's hardcoded ENGINE_DIR sys.path insertion inert — the
    portability shim of record for the incorporation."""
    for name in _QE_MODULES:
        mod = sys.modules.get(name)
        if mod is not None:
            got = os.path.abspath(getattr(mod, "__file__", "") or "")
            if os.path.dirname(got) != _VENDOR:
                raise QuintetBindingError(
                    f"module {name!r} is already imported from {got!r}, "
                    f"not from the vendored tree {_VENDOR!r}; refusing to "
                    f"mix engine sources.")
            continue
        _load_file_module(name, os.path.join(_VENDOR, name + ".py"))


_engine = None
_a3 = None


def engine():
    """The EXACT register: the vendored quintet_engine module (builds the
    15 x 51 pattern-class tables on first call, ~0.1 s)."""
    global _engine
    if _engine is None:
        _bind_vendored()
        mod = _load_file_module("phyloexact_quintet_engine",
                                os.path.join(_VENDOR, "quintet_engine.py"))
        # its own convenience sys.path insert is not needed once qe_* are
        # seeded; drop it to keep sys.path clean
        try:
            sys.path.remove(str(_VENDOR))
        except ValueError:
            pass
        _engine = mod
    return _engine


def a3():
    """The A3 production verdict layer: the vendored ml_rank module.
    The vendored _vendor/fastbnb.so is auto-used when loadable AND
    runnable here (it is built for x86-64-v3/AVX2; on an older x86-64
    CPU a named architecture check refuses it and the prototype numpy
    path runs -- same verdicts, slower).  The vendored .so is sha-pinned
    (gate V23a), so never rebuild it in place: for a compiled path on a
    machine the vendored library does not serve, rebuild with
    build_fastbnb.sh to a path outside the vendored tree (the
    -ffp-contract=off / no-fast-math flags are load-bearing, see PORT.md
    sec 3+6), point $PHYLOEXACT_FASTBNB_SO at the result, and re-run
    validate -- gate V23(d) re-adjudicates whichever library loads
    against the pinned fixture banks while the vendored bytes keep
    their pin."""
    global _a3
    if _a3 is None:
        _bind_vendored()
        mod = _load_file_module("phyloexact_quintet_a3",
                                os.path.join(_VENDOR, "ml_rank.py"))
        # ml_rank inserts its own ENGINE_DIR into sys.path; with qe_*
        # pre-seeded the insert is inert — remove it so nothing else can
        # resolve bare names there.
        for p in (getattr(mod, "ENGINE_DIR", None), str(_VENDOR)):
            try:
                sys.path.remove(p)
            except ValueError:
                pass
        _bind_fastlib_provenance(mod)
        _a3 = mod
    return _a3


def _bind_fastlib_provenance(mod):
    """The vendored compiled library under the PROVENANCE law AT LOAD: the
    module's _load_fastlib (the one function every compiled path calls --
    fast_available, exclude_rival_fast, adjudicate(fast=True)) is bound so
    the vendored fastbnb.so's bytes are hashed against the PROVENANCE
    table BEFORE ctypes executes them; an edited, truncated or appended
    library is refused BY NAME (QuintetBindingError), never loaded and
    never silently degraded to the prototype path (appended bytes once
    loaded and adjudicated with engine 'fastbnb-c' while only gate V23a
    hashed the file).  An explicit $PHYLOEXACT_FASTBNB_SO override -- a
    library the user rebuilt outside the vendored tree, by design not the
    pinned bytes -- is the module's own named path (gate V23(d)
    re-adjudicates whichever library loads against the pinned banks)."""
    import hashlib
    inner = mod._load_fastlib

    def _load_fastlib_pinned():
        if getattr(mod, "_FASTLIB", None) is not None:
            return mod._FASTLIB                      # decided once per process (loaded, or refused / degraded by name)
        if os.environ.get("PHYLOEXACT_FASTBNB_SO"):
            return inner()                           # the user's own rebuilt library: the module's named override path
        path = os.path.join(str(_VENDOR), "fastbnb.so")
        if not os.path.exists(path):
            return inner()
        isa_ok, _reason = mod._vendored_so_isa_ok()
        if not isa_ok:
            return inner()                           # degraded BY NAME by the module (wrong ISA for this host)
        with open(path, "rb") as fh:
            data = fh.read()
        want = PROVENANCE["fastbnb.so"]
        got = hashlib.sha256(data).hexdigest()
        if got != want:
            raise QuintetBindingError(
                f"vendored library 'fastbnb.so' ({path}) is not the recorded bytes: sha256 {got[:16]}... != the "
                f"PROVENANCE authority {want[:16]}...; refusing to load it (rebuild OUTSIDE the vendored tree and "
                "point $PHYLOEXACT_FASTBNB_SO at the result)")
        # EXECUTED BYTES == HASHED BYTES: the dynamic loader opens a path of
        # its own, so it is handed a PRIVATE copy of exactly the bytes hashed
        # above -- an anonymous memory file where the platform has one
        # (memfd: no path anyone else can write), else a file in a fresh
        # private directory (mode 0700) -- whose sha256 is verified AFTER the
        # copy is complete and immediately before dlopen; the vendored path
        # itself is never dlopen'ed (a swap between the hash and the load
        # cannot reach the loader)
        priv, keep = None, None
        try:
            if hasattr(os, "memfd_create"):
                fd = os.memfd_create("phyloexact-fastbnb", 0)
                os.write(fd, data)
                priv, keep = f"/proc/self/fd/{fd}", fd
                if not os.path.exists(priv):        # no procfs: fall back to the private file
                    os.close(fd); priv, keep = None, None
            if priv is None:
                import tempfile
                try:
                    dtmp = tempfile.mkdtemp(prefix="phyloexact-fastbnb-")
                    os.chmod(dtmp, 0o700)
                    priv = os.path.join(dtmp, "fastbnb.so")
                    with open(priv, "wb") as out:
                        out.write(data); out.flush(); os.fsync(out.fileno())
                    keep = dtmp
                except OSError as exc:
                    # no anonymous memory file on this platform AND no writable private directory for the verified
                    # copy: the compiled engine is DEGRADED BY NAME to the prototype path (never a raw dlopen of the
                    # vendored path, never an uncaught PermissionError) -- the reason recorded on the module
                    mod._FASTLIB_DEGRADED = (f"the verified private copy of fastbnb.so could not be written (no memfd on this platform; "
                                             f"the temporary directory refused: {type(exc).__name__}: {str(exc)[:120]}); the compiled "
                                             "engine is not loaded and the prototype engine adjudicates -- point TMPDIR at a writable "
                                             "directory or $PHYLOEXACT_FASTBNB_SO at your own rebuilt library")
                    import warnings
                    mod._FASTLIB = False               # decided: degraded (the vendored loader's own 'not loadable' state)
                    mod._FASTLIB_SKIP = mod._FASTLIB_DEGRADED
                    warnings.warn(mod._FASTLIB_DEGRADED, RuntimeWarning)
                    return False
            with open(priv, "rb") as chk:
                after = hashlib.sha256(chk.read()).hexdigest()
            if after != want:
                raise QuintetBindingError(f"the private copy of fastbnb.so ({priv}) does not hash to the PROVENANCE authority "
                                          f"after the copy ({after[:16]}... != {want[:16]}...); refusing to load it")
            os.environ["PHYLOEXACT_FASTBNB_SO"] = priv
            try:
                res = inner()                        # ctypes.CDLL on the verified private copy
            finally:
                os.environ.pop("PHYLOEXACT_FASTBNB_SO", None)
            mod._FASTLIB_LOADED_FROM = {"vendored": path, "executed": priv, "sha256": want,
                                        "law": "executed bytes == hashed bytes (private copy verified after the copy)"}
            return res
        finally:
            # the mapping stays valid after the descriptor / file goes; nothing is left behind
            try:
                if isinstance(keep, int):
                    os.close(keep)
                elif isinstance(keep, str):
                    import shutil
                    shutil.rmtree(keep, ignore_errors=True)
            except OSError:
                pass

    _load_fastlib_pinned.__wrapped__ = inner
    mod._load_fastlib = _load_fastlib_pinned


# the banked A3 budget policy (the docstring above and _vendor/MATH.md's
# measurements of record): the DEFAULT pass at cap 25000 evaluations per
# rival and 100000 per call; ONE retry at cap 75000 / 300000 iff the default
# pass ABSTAINS with 2 <= |surviving| <= 4 (a near-resolved locus whose last
# rivals ran out of budget, never a wide abstention).  A caller who passes
# cap= or total_budget= runs exactly that single pass (no retry).
DEFAULT_CAPS = (25000, 100000)
RETRY_CAPS = (75000, 300000)
RETRY_SURVIVING_RANGE = (2, 4)


def adjudicate(fasta, name_map=None, retry=True, **kw):
    """A3 adjudication with an optional taxon mapping (the package-level
    front door for arbitrary five-taxon data), under the banked budget
    policy: the default pass at cap=DEFAULT_CAPS[0] evaluations per rival and
    total_budget=DEFAULT_CAPS[1] per call, then -- iff that pass ABSTAINS with
    RETRY_SURVIVING_RANGE[0] <= |surviving| <= RETRY_SURVIVING_RANGE[1] and
    ``retry`` is true -- ONE retry at RETRY_CAPS; the report's ``policy``
    block records the caps used and, when retried, the first pass's verdict.
    Passing cap= or total_budget= runs that single pass only.

    The vendored ``ml_rank.adjudicate`` reads fasta records by the five
    SEAT labels (H, OT, CO, RN, OG) verbatim — its per-locus contract, and
    the vendored bytes are sha-pinned, so the mapping surface lives HERE.

    name_map : dict seat label -> fasta record name, covering EXACTLY the
        five seats (the vendored loader's ``load_alignment(fasta,
        name_map)`` contract); record names must be distinct.  ``None``
        (default) = the records already carry the seat labels, and the
        call is the unchanged vendored path.
    **kw : passed through to ``ml_rank.adjudicate`` (cap, total_budget,
        nstarts, seed, fast); cap / total_budget / nstarts are tuning options (experimental; see README.md 'Experimental features').

    With a mapping, the alignment is loaded through the vendored
    ``qe_model.load_alignment`` (which refuses missing records and unequal
    lengths BY NAME), re-emitted seat-labeled to a temporary fasta, and
    adjudicated by the untouched vendored layer — the column counter is
    identical, so the verdict is exactly what a mapping-aware vendored
    adjudicate would return.  The report's ``fasta`` field names the
    ORIGINAL file and a ``name_map`` field records the mapping used.
    """
    # the integer options through the ONE integer reader before anything
    # runs (bound.quintet_integer_options -> hill.ceiling.as_index): a
    # float, a bool or a string cap / total_budget / nstarts / seed is refused
    # BY NAME, a numpy integer read as its value, an unknown
    # keyword refused -- never forwarded unread to the vendored layer
    from ..bound import quintet_integer_options
    kw = quintet_integer_options(kw)
    mod = a3()
    explicit = ("cap" in kw) or ("total_budget" in kw)
    try:
        if explicit:
            # a caller's caps: that single pass; a cap the caller leaves out is
            # the default pass's (never the vendored command line's own default)
            kw = dict(kw)
            kw.setdefault("cap", DEFAULT_CAPS[0])
            kw.setdefault("total_budget", DEFAULT_CAPS[1])
            rep = _adjudicate(mod, fasta, name_map, **kw)
            rep["policy"] = {"pass": "caller", "cap": kw["cap"], "total_budget": kw["total_budget"], "retried": False,
                             "rule": "cap= / total_budget= given: that single pass, no retry (an omitted one takes the "
                                     "default pass's value)"}
            return rep
        rep = _adjudicate(mod, fasta, name_map, cap=DEFAULT_CAPS[0], total_budget=DEFAULT_CAPS[1], **kw)
        surv = rep.get("surviving") or []
        pol = {"pass": "default", "cap": DEFAULT_CAPS[0], "total_budget": DEFAULT_CAPS[1], "retried": False,
               "rule": (f"default pass cap {DEFAULT_CAPS[0]} / total {DEFAULT_CAPS[1]}; one retry at cap {RETRY_CAPS[0]} / "
                        f"total {RETRY_CAPS[1]} iff the default pass ABSTAINS with {RETRY_SURVIVING_RANGE[0]} <= |surviving| "
                        f"<= {RETRY_SURVIVING_RANGE[1]}")}
        if (retry and rep.get("verdict") == "ABSTAIN"
                and RETRY_SURVIVING_RANGE[0] <= len(surv) <= RETRY_SURVIVING_RANGE[1]):
            first = {k: rep.get(k) for k in ("verdict", "leader", "surviving", "box_evals_total", "min_rival_gap_nats")}
            rep = _adjudicate(mod, fasta, name_map, cap=RETRY_CAPS[0], total_budget=RETRY_CAPS[1], **kw)
            pol.update({"pass": "retry", "cap": RETRY_CAPS[0], "total_budget": RETRY_CAPS[1], "retried": True,
                        "first_pass": first})
        rep["policy"] = pol
        return rep
    except SystemExit as exc:
        # the sha-pinned vendored loader refuses a missing record, unequal
        # lengths and an unknown character by name but with SystemExit (its
        # per-locus command-line contract); the package front door re-raises
        # the same message as a ValueError -- an exception a caller's
        # `except Exception` catches, never a process exit
        raise ValueError(f"px.quintet.adjudicate: {exc}") from None


def _adjudicate(mod, fasta, name_map=None, **kw):
    """The file is read ONCE through the package's ONE FASTA parser
    (fastaio: a byte-order mark dropped, a bare '>', text before the first
    header and a DUPLICATE record name refused by name -- a repeated name
    would otherwise fill a seat with the last record and certify data the
    caller did not knowingly supply), the five seats resolved (the seat
    labels themselves, or the caller's name_map), their rows held to one
    length and the nucleotide alphabet, and the vendored layer handed a
    CLEAN seat-labelled temporary file of exactly those five records -- so
    its verdict is on the records named, whatever else the file carries."""
    import tempfile
    from ..fastaio import parse_fasta_records, decode_fasta_bytes
    from ..dataset import detect_alphabet, _norm_seq
    seats = tuple(mod.TAXA)
    with open(fasta, "rb") as fh:
        records = parse_fasta_records(decode_fasta_bytes(fh.read()), source=str(fasta))
    by_name = dict(records)
    if name_map is None:
        mapping = {t: t for t in seats}
    else:
        if sorted(name_map) != sorted(seats):
            raise ValueError(
                f"name_map must cover exactly the five seat labels "
                f"{list(seats)}; got {sorted(name_map)}")
        mapping = {t: str(name_map[t]) for t in seats}
        if len(set(mapping.values())) != len(seats):
            raise ValueError(
                f"name_map record names must be distinct; got {[mapping[t] for t in seats]}")
    missing = [f"{t} -> {mapping[t]!r}" for t in seats if mapping[t] not in by_name]
    if missing:
        raise ValueError(f"px.quintet.adjudicate: seat record(s) not found in {os.path.basename(str(fasta))}: {missing} "
                         f"(records present: {sorted(by_name)[:12]})")
    rows = {t: _norm_seq(by_name[mapping[t]], "nucleotide") for t in seats}
    if detect_alphabet(by_name[mapping[t]] for t in seats) != "nucleotide":
        raise ValueError("px.quintet.adjudicate: the five records are not a nucleotide alignment (a letter outside the "
                         "IUPAC nucleotide set): the quintet rung reads DNA / RNA")
    lens = {t: len(s) for t, s in rows.items()}
    if len(set(lens.values())) != 1:
        raise ValueError(f"px.quintet.adjudicate: unequal sequence lengths among the five seats: {lens}")
    fd, tmp = tempfile.mkstemp(prefix="phyloexact-quintet-", suffix=".fasta")
    try:
        with os.fdopen(fd, "w") as fh:
            for t in seats:
                fh.write(f">{t}\n{rows[t]}\n")
        rep = mod.adjudicate(tmp, **kw)
    finally:
        os.unlink(tmp)
    rep["fasta"] = os.path.basename(str(fasta))
    rep["n_records_in_file"] = len(records)
    # the rung's MISSING-DATA convention, stated in the report (MODELS.md,
    # 'Missing data'): a gap / N / ambiguity code is MARGINALISED per tip (its
    # partial likelihood summed over the states it admits) and the column
    # COUNTS in L -- unlike the quartet doors and the R0 statement, which DROP
    # such a column; the two counts are printed side by side so a reader never
    # compares the rung's L with a quartet door's N unawares
    _L = len(next(iter(rows.values())))
    _with_missing = sum(1 for j in range(_L) if any(rows[t][j] not in "ACGT" for t in seats))
    rep["gap_policy"] = {"convention": "marginalised per tip over the states a gap / N / IUPAC code admits; every column counts in L",
                         "columns": _L, "columns_with_a_gap_or_ambiguity_code": _with_missing,
                         "quartet_doors_and_R0_would_use": _L - _with_missing,
                         "note": "the quartet doors and the R0 statement DROP a column with a gap or ambiguity code in any row "
                                 "(their N); this rung keeps it (MODELS.md, 'Missing data')"}
    if name_map is not None:
        rep["name_map"] = {t: mapping[t] for t in seats}
        # the verdict's trees in the CALLER's record names as well (the seat-
        # labelled newick is the vendored layer's own field and stays; the
        # named field is the same tree with every seat label replaced by the
        # record the caller mapped it to -- no inversion by hand)
        if isinstance(rep.get("leader_newick"), str):
            rep["leader_newick_named"] = _newick_in_names(rep["leader_newick"], mapping)
        named = {}
        for topo in getattr(mod, "TOPOLOGIES", ()):
            tid, nwk = getattr(topo, "tid", None) or getattr(topo, "name", None), getattr(topo, "newick", None)
            if isinstance(tid, str) and isinstance(nwk, str):
                named[tid] = _newick_in_names(nwk, mapping)
        if named:
            keep = {t for t in (list(rep.get("surviving") or []) + [rep.get("leader"), rep.get("winner")]) if isinstance(t, str)}
            rep["surviving_newick_named"] = {t: named[t] for t in sorted(keep) if t in named}
    return rep


def _newick_in_names(newick, mapping):
    """A seat-labelled newick with every seat label (H, OT, CO, RN, OG as a
    whole token) replaced by the caller's record name."""
    import re as _re
    return _re.sub(r"(?<![A-Za-z0-9_])(H|OT|CO|RN|OG)(?![A-Za-z0-9_])", lambda m_: mapping.get(m_.group(1), m_.group(1)), newick)


def vendor_path(fname):
    """Absolute path of a vendored file (PROVENANCE key)."""
    if fname not in PROVENANCE:
        raise KeyError(f"not a vendored quintet file: {fname!r}")
    return os.path.join(_VENDOR, fname)


__all__ = ["engine", "a3", "adjudicate", "vendor_path", "PROVENANCE",
           "REGISTER_NOTE_EXACT", "REGISTER_NOTE_A3", "CALIBRATION_NOTE",
           "QuintetBindingError"]
