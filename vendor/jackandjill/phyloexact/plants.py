"""phyloexact.plants -- the planted-defect registry of the verifier (gate
V37; the matrix pins/verifier_coverage/COVERAGE_MATRIX.json).

Every VALUE-class check row of verify.py (phyloexact.coverage) has at
least one PLANT here: a deterministic mutation of an honest certificate
that makes exactly that row FAIL BY NAME.  A plant is

    Plant(id, rows, fixture, mutate, verify, fragment, extras, source, note)

  rows      the check rows expected to fail -- (function, template prefix)
            pairs resolved against the enumeration (a prefix that names no
            unique row fails the gate by name)
  fixture   the name of an honest certificate: built by the front door
            (px.evidence / compare_models / grade_model / check_adequacy /
            prior_predictive / pail_evidence / pail_row / decidability /
            compare) on a small dataset, or read from a pinned fixture
            under pins/ through the pin layer (the shipped receipts'
            embedded certificates); a fixture declares the capability
            CLASSES it needs (phyloexact.capability: 'flint' for a live R2
            certificate; 'flint' AND 'fork' for a route that drives a
            fork-inherited worker pool -- the zoo v3 stage-2 engine and the
            free-kappa lane, which refuse by name under any other start
            method; 'numba' for the kit): without a class its plants are
            NOT RUN, listed by name with the class and its unlock
  mutate    mutate(cert, dataset) -> None | cert: a deterministic function
            of the certificate (no clock, no allocator state, no sampling)
  verify    the verify_certificate arguments: dataset (True: the fixture's
            dataset; False: none), recompute ('auto' | True | False),
            strict
  fragment  a text fragment the failing row's check text or info carries
  extras    rows that flip beside the target as a side effect, each with
            the reason (an extra that needs python-flint is expected only
            where it is present: a named skip without it) -- the plant's
            FULL flip set is rows + extras and gate V37 holds it to
            exactly that
  needs     a capability the plant itself needs beyond its fixture's (a
            target row that is the lane's re-run needs python-flint even
            on a pinned fixture): without it the plant is NOT RUN by name
  source    the gate legs the plant re-expresses (V9 (s10), V29 (c''),
            ...) or 'new' for a plant added by the coverage gate

The POSITIVE TWIN of every plant is the unmutated fixture verified with
the same arguments: it must verify ok=True and every target row must read
'pass' there -- the positive control of the planted row BY NAME.  Where
the plant's own fixture does not reach a target row's pass arm, the plant
NAMES the fixture on which it does (``twin``: {row prefix: fixture name};
that fixture's honest report is read with the same arguments and the row
must read 'pass' there -- a twin fixture this install cannot build is
the plant's twin check NOT RUN by name, a SKIPPED row of the gate); a
row whose emit sites have no pass arm (a fail-only refusal) is 'absent'
or 'skipped' on the honest twin, read from the enumeration; a row that
only the mutated path reaches (a refusal arm of a check whose honest arm
is another row) is DECLARED with its reason (``twin_absent``: {row
prefix: why}) and must be absent from the honest report; and a fixture
whose honest verification fails rows the PACKAGE cannot pass (the GM
lane's calibration rows: the package ships no GM calibration table)
DECLARES those rows (``twin_fails``: {row prefix: why}) -- the honest
twin must fail exactly them and nothing else, and the mutated report's
flip set is the target rows + extras + the declared failures.  Every
other reading of a target row on the honest twin FAILS the plant.

The plants of gates V9, V29, V30, V31, V32, V33, V34, V35 and V36 are
re-expressed here (their legs stand in those gates; the registry calls
the same front-door fixtures); the remaining VALUE rows have new plants.
Cost: every fixture is a small dataset; the heavy fixtures (a live
stage-2 v1 box path, the sixteen enclosures of an R2-adequacy compound,
a stage-1 enclosure beyond RECOMPUTE_N_MAX) are memoised per process and
the plants that re-run an engine are marked ``heavy``.
"""
import copy
import math
from . import certs as _cx
from fractions import Fraction

from .dataset import Dataset

F = Fraction


class Unavailable(RuntimeError):
    """A fixture this install cannot build (an engine absent); the plant
    is NOT RUN, by name."""


class Fixture:
    __slots__ = ("name", "build", "needs", "desc")

    def __init__(self, name, build, needs, desc):
        self.name, self.build, self.needs, self.desc = name, build, tuple(needs), desc


class Plant:
    __slots__ = ("id", "rows", "fixture", "mutate", "verify", "fragment", "extras", "source", "note", "heavy", "needs",
                 "twin", "twin_absent", "twin_fails")

    def __init__(self, id, rows, fixture, mutate, verify=None, fragment="", extras=(), source="new", note="", heavy=False,
                 needs=(), twin=None, twin_absent=None, twin_fails=None):
        self.id, self.rows, self.fixture, self.mutate = id, list(rows), fixture, mutate
        v = {"dataset": True, "recompute": "auto", "strict": False}
        v.update(verify or {})
        self.verify, self.fragment, self.extras = v, fragment, list(extras)
        self.source, self.note, self.heavy, self.needs = source, note, heavy, tuple(needs)
        # the positive-twin declarations (module docstring): {(function, prefix): fixture name},
        # {(function, prefix): why}, {(function, prefix): why}
        self.twin = dict(twin or {})
        self.twin_absent = dict(twin_absent or {})
        self.twin_fails = dict(twin_fails or {})


FIXTURES = {}


def _cx_inf(v):
    """An infinite error view in the certificate's spelling ('inf', certs.INF_POS) or a legacy real infinity."""
    return v == _cx.INF_POS or (isinstance(v, float) and v == float("inf"))

PLANTS = []
_CACHE = {}


def fixture(name, needs=(), desc=""):
    def deco(fn):
        FIXTURES[name] = Fixture(name, fn, needs, desc or (fn.__doc__ or "").strip())
        return fn
    return deco


def plant(id, rows, fixture, mutate, **kw):
    if any(p.id == id for p in PLANTS):
        raise ValueError(f"duplicate plant id {id!r}")
    PLANTS.append(Plant(id, rows, fixture, mutate, **kw))


def unmet_needs(needs):
    """The capability classes of ``needs`` this install lacks NOW
    (capability.have: 'fork' read live, the rest the import snapshot)."""
    from .capability import have
    return [cap for cap in needs if not have(cap)]


def unavailable_text(unmet):
    """The ONE text of a fixture / plant NOT RUN for want of capability
    classes: each class named with its unlock (capability.unlock); the
    start method here named for the fork class."""
    from .capability import unlock, start_method
    parts = []
    for cap in unmet:
        extra = f"; the start method here is {start_method()!r}" if cap == "fork" else ""
        parts.append(f"{cap} ({unlock(cap)}{extra})")
    return "needs " + " and ".join(parts)


def build_fixture(name):
    """(certificate, dataset) of a fixture, built once per process; the
    certificate is deep-copied for every caller.  A fixture whose
    capability classes this install lacks raises Unavailable naming every
    missing class with its unlock (never entering the front door: a
    refusal there would be a failure by name, not a NOT RUN)."""
    if name not in _CACHE:
        fx = FIXTURES[name]
        unmet = unmet_needs(fx.needs)
        if unmet:
            raise Unavailable(unavailable_text(unmet))
        _CACHE[name] = fx.build()
    cert, ds = _CACHE[name]
    return copy.deepcopy(cert), ds


def R(function, prefix, why=None, needs=()):
    """A target row (function, template prefix); with ``why`` an EXTRA row
    the plant flips beside its targets, with the reason -- and, with
    ``needs``, only on an install carrying that capability (an extra that
    is a named skip without python-flint)."""
    return (function, prefix) if why is None else (function, prefix, why, tuple(needs))


# ====================================================================
# the datasets
# ====================================================================
DS4_COUNTS = {"AAAA": 2, "AGCT": 1, "AACC": 1}
DS12_COUNTS = {"AAAA": 3, "AGCT": 1, "AACC": 2, "ACAC": 1, "GGTT": 1, "CCCC": 2, "TTTT": 1, "AATT": 1}
# amino-acid rows whose SR4 recoding CHANGES them (a non-degenerate recoding
# control): read as DNA the rows keep 3 usable columns (A/C/G/T are residue
# letters too) of fold class xxyy and drop 3; SR4-recoded (AGNPST|CHWY|DEKQR|
# FILMV -> A C G T) all 6 columns are usable -- 4 constant, 2 xxyy -- so the
# recoded rows' sha, site count and pattern-class multiset all differ from the
# raw reading's (a verifier that bound a recoded certificate to the RAW rows
# would fail the honest twin; the 2-column 'AC' rows once used were identical
# under SR4 and could not tell the two apart)
AA_ROWS = {"t1": "ADFCKT", "t2": "AELCRT", "t3": "GDFAKC", "t4": "GQVAEC"}
KIT_COUNTS = {"AAAA": 3, "AACG": 2, "AAGG": 2, "ACAC": 1}
ADEQ_K2P_COUNTS = {"AAAA": 2, "AGCT": 1}


def ds4():
    return Dataset.from_counts(DS4_COUNTS)


def ds12():
    return Dataset.from_counts(DS12_COUNTS)


def ds_rows4():
    """Sequence rows carrying the same fold counts as DS4 (a rows dataset
    for the lanes that need raw columns and rows)."""
    return Dataset.from_rows({"t1": "AAAA", "t2": "AGAA", "t3": "ACAC", "t4": "ATAC"})


def trnaq_prefix(L):
    """The first L usable sites of the pinned tRNA-Gln quartet (the
    datasets of the shipped JC+R ladder receipt)."""
    from .lanes._pins import pinned_fasta
    from .lanes import r1 as l1
    ds = pinned_fasta("trnaq_fasta")
    rows = ds.rows_list()
    e = l1._eng()
    keep = [i for i in range(len(rows[0])) if all(r[i] in e.S2I for r in rows)][:L]
    return Dataset.from_rows({t: "".join(ds.rows[t][i] for i in keep) for t in ds.taxa})


def _rat(s):
    return F(s) if "/" in str(s) else F(int(s))


def _fstr(q):
    return f"{q.numerator}/{q.denominator}"


def rewrite_enclosure(c, lo, hi):
    """A CONSISTENT rewrite of an R2 enclosure to [lo, hi] (exact
    Fractions): the four exact endpoints, both float views, the register
    and one_sided by the label law, and -- with python-flint -- the text
    views through the lanes' own formatter (the honest strings for the
    new endpoints), so only the VALUE differs from the honest run."""
    enc = c["enclosure"]
    mid = (lo + hi) / 2
    rad = (hi - lo) / 2
    enc["Z_lo"], enc["Z_hi"], enc["Z_mid"], enc["Z_rad"] = _fstr(lo), _fstr(hi), _fstr(mid), _fstr(rad)
    # the float views DIRECTED from the new exact endpoints, exactly as the
    # producer writes them (lanes.r2.enclosure_views through phyloexact.logview)
    from .logview import ln_down as _ln_down, ln_up as _ln_up
    enc["logZ_hi_float"] = _ln_up(hi.numerator, hi.denominator) if hi > 0 else _cx.INF_NEG
    enc["logZ_lo_float"] = _ln_down(lo.numerator, lo.denominator) if lo > 0 else _cx.INF_NEG
    one = lo <= 0
    c["one_sided"] = bool(one)
    c["register"] = "R2-one-sided" if one else "R2"
    try:
        from flint import fmpq
        from .lanes import r2 as l2
        views = l2.enclosure_views(fmpq(mid.numerator, mid.denominator), fmpq(rad.numerator, rad.denominator))
        enc["logZ_enclosure"] = views["logZ_enclosure"]
        enc["endpoint_encoding"] = views["endpoint_encoding"]
    except ImportError:
        pass
    return c


# ====================================================================
# the fixtures
# ====================================================================
@fixture("r1_jc", desc="px.evidence(ds4, '12|34', 'JC69', register='R1')")
def _fx_r1_jc():
    from .evidence import evidence
    ds = ds4()
    return evidence(ds, "12|34", "JC69", register="R1").certificate, ds


@fixture("r1_k2p_mech", desc="px.evidence(ds4, '12|34', 'K2P', register='R1') -- the K2P pair lane, mech domain")
def _fx_r1_k2p_mech():
    from .evidence import evidence
    ds = ds4()
    return evidence(ds, "12|34", "K2P", register="R1").certificate, ds


@fixture("r1_k2p_rect", desc="px.evidence(ds4, '12|34', 'K2P-rect', register='R1') -- the K2P pair lane, rect domain")
def _fx_r1_k2p_rect():
    from .evidence import evidence
    ds = ds4()
    return evidence(ds, "12|34", "K2P-rect", register="R1").certificate, ds


@fixture("r1_k2p_gate", desc="px.evidence(ds4, '12|34', 'K2P-gate', register='R1') -- the K2P gate projection")
def _fx_r1_k2p_gate():
    from .evidence import evidence
    ds = ds4()
    return evidence(ds, "12|34", "K2P-gate", register="R1").certificate, ds


@fixture("r1_jcr2", desc="px.evidence(ds4, '12|34', 'JC+R2', register='R1') -- the exact JC+R micro engine")
def _fx_r1_jcr2():
    from .evidence import evidence
    ds = ds4()
    return evidence(ds, "12|34", "JC+R2", register="R1").certificate, ds


@fixture("r1_k3st", desc="px.evidence(ds_rows4, '12|34', 'K3ST', register='R1') -- the K3ST micro engine, phys domain")
def _fx_r1_k3st():
    from .evidence import evidence
    ds = ds_rows4()
    return evidence(ds, "12|34", "K3ST", register="R1").certificate, ds


@fixture("r1_jcsr4", desc="px.evidence(Dataset.from_rows(AA_ROWS), '12|34', 'JC-SR4', register='R1') -- SR4-recoded amino-acid rows")
def _fx_r1_jcsr4():
    from .evidence import evidence
    ds = Dataset.from_rows(AA_ROWS)
    return evidence(ds, "12|34", "JC-SR4", register="R1").certificate, ds


@fixture("r1_jcsr4_rows_mapping", desc="px.evidence(Dataset.from_rows(AA_ROWS), '12|34', 'JC-SR4', register='R1') verified against the {taxon: row} MAPPING of the same amino-acid rows (the verifier re-reads it under the certificate's RECORDED alphabet)")
def _fx_r1_jcsr4_rows_mapping():
    from .evidence import evidence
    ds = Dataset.from_rows(AA_ROWS)
    return evidence(ds, "12|34", "JC-SR4", register="R1").certificate, dict(AA_ROWS)



@fixture("tsum_r1_sr4", desc="px.evidence(Dataset.from_rows(AA_ROWS), 'all', 'JC-SR4', register='R1') -- the JC-SR4 topology sum: a compound over RECODED legs (its own dataset block describes the recoded rows as the legs' blocks do)")
def _fx_tsum_r1_sr4():
    from .evidence import evidence
    ds = Dataset.from_rows(AA_ROWS)
    return evidence(ds, "all", "JC-SR4", register="R1").certificate, ds


@fixture("cmp_r1_sr4", desc="px.compare_models(Dataset.from_rows(AA_ROWS), '12|34', models=('JC-SR4', 'JC-SR4'), register='R1') -- an HONEST comparison of two SR4-recoded legs on amino-acid rows (one row set): the base the mixed-recoding SPLICE is built on")
def _fx_cmp_r1_sr4():
    from .evidence import compare_models
    ds = Dataset.from_rows(AA_ROWS)
    return compare_models(ds, "12|34", models=("JC-SR4", "JC-SR4"), register="R1").certificate, ds


@fixture("pail_r1_sr4", desc="px.pail_evidence(Dataset.from_rows(AA_ROWS), model='JC-SR4') -- an HONEST PAIL marginal of three SR4-recoded legs on amino-acid rows: the base of the PAIL mixed-recoding splice")
def _fx_pail_r1_sr4():
    from .pail import pail_evidence
    ds = Dataset.from_rows(AA_ROWS)
    return pail_evidence(ds, model="JC-SR4").certificate, ds


@fixture("r0_sr4", desc="px.evidence(Dataset.from_rows(AA_ROWS), '12|34', 'JC-SR4', register='R0') -- the R0 certificate of SR4-recoded amino-acid rows (the recoding disclosed, dataset_sha256 the supplied rows')")
def _fx_r0_sr4():
    from .evidence import evidence
    from .dataset import Dataset
    ds = Dataset.from_rows(AA_ROWS)
    return evidence(ds, "12|34", "JC-SR4", register="R0").certificate, ds

@fixture("r1_kit", needs=("numba",),
         desc="the spectral farm kit's R1 certificate through the kit's CPU reference engine (evidence._run_r1_gpu(engine='cpu')) on KIT_COUNTS")
def _fx_r1_kit():
    from .evidence import _run_r1_gpu
    from . import certs
    from .router import parse_model
    from .dataset import TOPO_PERM
    kd = Dataset.from_counts(KIT_COUNTS)
    block, Z, reg, mdl, pri = _run_r1_gpu(kd, TOPO_PERM["12|34"], kd.stats("12|34"), parse_model("JC69"), [], engine="cpu")
    ck = certs.base_certificate(register=reg, model=mdl, prior=pri, ds=kd, topology="12|34", wall_seconds=0.0)
    ck.update(block)
    return ck, kd


@fixture("r3_jc", desc="px.evidence(ds4, '12|34', 'JC69', register='R3', budget=2000, seed=1)")
def _fx_r3_jc():
    from .evidence import evidence
    ds = ds4()
    return evidence(ds, "12|34", "JC69", register="R3", budget=2000, seed=1).certificate, ds


@fixture("r3_jc_five", desc="px.evidence(ds5, '((t1,t2),(t3,t4),t5);', 'JC69', register='R3', budget=2000, seed=1) -- the JC69 estimator lane on FIVE taxa (canonical key '12|34|5')")
def _fx_r3_jc_five():
    from .evidence import evidence
    ds = Dataset.from_rows({"t1": "ACGTACGTACGA", "t2": "ACGTACGAACGA", "t3": "ACTTACGTACGT", "t4": "AGGTACGTTCGT", "t5": "AGGTACCTTCGC"})
    return evidence(ds, "((t1,t2),(t3,t4),t5);", "JC69", register="R3", budget=2000, seed=1).certificate, ds


@fixture("r3_k2p_prior", desc="px.evidence(ds4, '12|34', 'K2P', register='R3', budget=2000, seed=0, mode='v2', prior=BetaPrior(2, 3))")
def _fx_r3_k2p_prior():
    from .evidence import evidence
    from .lanes import r3 as l3
    ds = ds4()
    BetaPrior = l3._ce().BetaPrior
    return evidence(ds, "12|34", "K2P", register="R3", budget=2000, seed=0, mode="v2", prior=BetaPrior(2, 3)).certificate, ds


@fixture("r3_hky", desc="px.evidence(ds4, '12|34', 'HKY85', register='R3', budget=2000, seed=0) -- the zoo plug-in")
def _fx_r3_hky():
    from .evidence import evidence
    ds = ds4()
    return evidence(ds, "12|34", "HKY85", register="R3", budget=2000, seed=0).certificate, ds


@fixture("r3_plugin", desc="px.evidence(ds4, '12|34', PlugIn(fn, 3, name='toy'), register='R3', budget=2000, seed=0) -- a user plug-in")
def _fx_r3_plugin():
    from .evidence import evidence
    from .router import PlugIn
    ds = ds4()
    fn = lambda U: -0.5 * ((U - 0.5) ** 2).sum(axis=1)   # noqa: E731
    return evidence(ds, "12|34", model=PlugIn(fn, 3, name="toy"), register="R3", budget=2000, seed=0).certificate, ds


@fixture("r0_n4", desc="px.decidability(ds4, topology='12|34') -- the four-taxon R0 certificate with the pinned S_4 cross-check and a requested orbit")
def _fx_r0_n4():
    from .evidence import decidability
    ds = ds4()
    return decidability(ds, topology="12|34"), ds


def r0_rows(seed, n, L):
    """n rows of L letters from a seeded generator (the R0 gate's own
    fixture recipe): deterministic, never the clock."""
    import random
    rng = random.Random(seed)
    return ["".join(rng.choice("ACGT") for _ in range(L)) for _ in range(n)]


def r0_ds(rows):
    return Dataset.from_rows({f"t{i}": r for i, r in enumerate(rows)})


_GSW = {"A": "G", "G": "A", "C": "T", "T": "C"}



@fixture("r0_fold", desc="px.decidability(Dataset.from_counts({'xxxx': 2, 'xxyy': 1, 'xyxy': 1}), topology='12|34') -- the R0 certificate of a FOLD-COUNT quartet dataset: the folded register alone")
def _fx_r0_fold():
    from .evidence import decidability
    ds = Dataset.from_counts({"xxxx": 2, "xxyy": 1, "xyxy": 1})
    return decidability(ds, topology="12|34"), ds

@fixture("r0_n6", desc="px.decidability(six rows with t1 = t0, topology=a caterpillar Newick) -- n = 6: |G| = 2, 105 topologies listed, brute-force stabilizer, a requested orbit")
def _fx_r0_n6():
    from .evidence import decidability
    rows = r0_rows(6001, 6, 30)
    rows[1] = rows[0]
    ds = r0_ds(rows)
    return decidability(ds, topology="(t0,(t1,(t2,(t3,(t4,t5)))));"), ds


@fixture("r0_n7s", desc="px.decidability(seven rows with a planted S_3 symmetry) -- n = 7: 945 topologies listed, the fresh stabilizer search")
def _fx_r0_n7s():
    from .evidence import decidability
    from .lanes import r0_general as G
    H = G.enumerate_group([(1, 2, 0, 3, 4, 5, 6), (1, 0, 2, 3, 4, 5, 6)], 7)
    base = [tuple(r0_rows(7000 + j, 7, 1)) for j in range(12)]
    cols = [tuple(c[h[i]] for i in range(7)) for c in base for h in H]
    ds = r0_ds(["".join(c[i] for c in cols) for i in range(7)])
    return decidability(ds), ds


@fixture("r0_n8", desc="px.decidability(eight rows in complement pairs, topology=a caterpillar Newick) -- n = 8: the full topology set refused by name, a requested orbit listed")
def _fx_r0_n8():
    from .evidence import decidability
    r8 = r0_rows(8001, 3, 40)
    sw = lambda r: "".join(_GSW[x] for x in r)   # noqa: E731
    rows = [r8[0], sw(r8[0]), r8[1], sw(r8[1]), r8[2], sw(r8[2]), r8[2], sw(r8[2])]
    ds = r0_ds(rows)
    return decidability(ds, topology="(t0,(t1,(t2,(t3,(t4,(t5,(t6,t7)))))));"), ds


@fixture("r0_n7i", desc="px.decidability(seven identical rows) -- |G| = 5040 > ELEMENT_LIST_MAX: elements not listed, the group enumerated for the recount")
def _fx_r0_n7i():
    from .evidence import decidability
    ds = Dataset.from_rows({f"t{i}": "ACGTAC" for i in range(7)})
    return decidability(ds), ds


@fixture("r0_n9", desc="px.decidability(nine identical rows, topology=a caterpillar Newick) -- |G| = 9!: the requested orbit refused by name with the proven lower bound")
def _fx_r0_n9():
    from .evidence import decidability
    ds = Dataset.from_rows({f"t{i}": "ACGTAC" for i in range(9)})
    return decidability(ds, topology="(t0,(t1,(t2,(t3,(t4,(t5,(t6,(t7,t8))))))));"), ds


@fixture("r0_n9_cap", desc="px.decidability(eight identical rows and one distinct, topology=a tree with two cherries) -- |G| = 8!: the requested orbit's proven bound inside ORBIT_MAX, the closure past it")
def _fx_r0_n9_cap():
    from .evidence import decidability
    rows = {f"t{i}": "ACGTAC" for i in range(8)}
    rows["t8"] = "ACGTAA"
    ds = Dataset.from_rows(rows)
    c = decidability(ds, topology="((t0,t8),(t1,(t2,(t3,(t4,(t5,(t6,t7)))))));")
    req = c["stabilizer"]["raw"].get("requested") or {}
    if req.get("orbit") is not None or "orbit_size_at_least" in req:
        raise Unavailable("the requested orbit is not refused past ORBIT_MAX on this lane")
    return c, ds


@fixture("r0_tie", desc="px.compare(four rows with t1 = t0, '13|24', '14|23', model='GTR+G', register='R0') -- the R0 certificate carrying a forced-tie witness")
def _fx_r0_tie():
    from .evidence import compare
    rows = r0_rows(6004, 4, 6)
    rows[1] = rows[0]
    ds = r0_ds(rows)
    out = compare(ds, "13|24", "14|23", model="GTR+G", register="R0")
    if out.get("verdict") != "forced-tie":
        raise Unavailable("the tie fixture's comparison is not forced-tied on this lane")
    return out["certificate"], ds


@fixture("cmp_r1", desc="px.compare_models(ds4, '12|34', models=('K2P', 'JC69')) -- both legs R1, the exact ratio claimed")
def _fx_cmp_r1():
    from .evidence import compare_models
    ds = ds4()
    return compare_models(ds, "12|34", models=("K2P", "JC69")).certificate, ds


@fixture("tsum_r3_graded", desc="px.evidence(ds4, 'all', model='JC69', register='R3', budget=10000, seed=1, mode='survey') -- the topology sum whose three R3 legs sit at the FIRST GRADED rung of the JC69 lane's survey mode in the seed-sweep record (error bounds stated: the measured tolerance there): the positive twin of the ungraded law")
def _fx_tsum_r3_graded():
    from .evidence import evidence
    ds = ds4()
    return evidence(ds, "all", model="JC69", register="R3", budget=10000, seed=1, mode="survey").certificate, ds


@fixture("cmp_r3", desc="px.compare_models(ds4, '12|34', models=('K2P', 'GTR+G'), budget=2000, seed=1) -- both legs R3, no exact ratio")
def _fx_cmp_r3():
    from .evidence import compare_models
    ds = ds4()
    return compare_models(ds, "12|34", models=("K2P", "GTR+G"), budget=2000, seed=1).certificate, ds


@fixture("cmp_r3_beta", desc="px.compare_models(ds4, '12|34', models=('K2P', 'JC69'), register='R3', budget=2000, seed=1, mode='v2', prior=BetaPrior(1.001, 1.0)) -- both legs R3 under a caller's Beta prior on the estimator cube (the K2P lane's Lebesgue mass (2/3)^5 carried): a hostile probe's escaped shape")
def _fx_cmp_r3_beta():
    from .evidence import compare_models
    from .lanes import r3 as l3
    ds = ds4()
    return compare_models(ds, "12|34", models=("K2P", "JC69"), register="R3", budget=2000, seed=1, mode="v2",
                          prior=l3._ce().BetaPrior(1.001, 1.0)).certificate, ds


@fixture("cmp_r3_beta_rev", desc="px.compare_models(ds4, '12|34', models=('JC69', 'K2P'), register='R3', budget=2000, seed=1, mode='v2', prior=BetaPrior(2.0, 1.0)) -- the reversed order under another Beta prior (the Lebesgue leg on side B)")
def _fx_cmp_r3_beta_rev():
    from .evidence import compare_models
    from .lanes import r3 as l3
    ds = ds4()
    return compare_models(ds, "12|34", models=("JC69", "K2P"), register="R3", budget=2000, seed=1, mode="v2",
                          prior=l3._ce().BetaPrior(2.0, 1.0)).certificate, ds


@fixture("cmp_mixed", desc="px.compare_models(Dataset.from_counts({'AAAA': 2, 'AGCT': 1}), '12|34', models=('JC+R1', 'GTR+G'), allow_mixed_registers=True, budget=20000, seed=1) -- the mixed R1/R3 comparison (the log BF its only headline)")
def _fx_cmp_mixed():
    from .evidence import compare_models
    ds = Dataset.from_counts({"AAAA": 2, "AGCT": 1})
    return compare_models(ds, "12|34", models=("JC+R1", "GTR+G"), allow_mixed_registers=True, budget=20000, seed=1).certificate, ds


@fixture("cmp_r2_zoo", needs=("flint", "fork"), desc="px.compare_models(ds4, '12|34', models=('HKY85', 'JC69'), register='R2') -- a zoo stage-2 leg (a STRUCTURED prior) beside a stage-1 leg, both R2, the BF enclosure")
def _fx_cmp_r2_zoo():
    from .evidence import compare_models
    ds = ds4()
    return compare_models(ds, "12|34", models=("HKY85", "JC69"), register="R2", minutes=0.03, procs=4).certificate, ds


@fixture("cmp_r2_free", needs=("flint", "fork"), desc="px.compare_models(ds4, '12|34', models=('HKY85-free-kappa', 'JC69'), register='R2') -- the free-kappa lane (a STRUCTURED prior, one-sided) beside a stage-1 leg")
def _fx_cmp_r2_free():
    from .evidence import compare_models
    ds = ds4()
    return compare_models(ds, "12|34", models=("HKY85-free-kappa", "JC69"), register="R2", minutes=0.01, procs=2).certificate, ds


@fixture("tsum_r1", desc="px.evidence(ds4, 'all', model='JC69', register='R1') -- the exact topology sum")
def _fx_tsum_r1():
    from .evidence import evidence
    ds = ds4()
    return evidence(ds, "all", model="JC69", register="R1").certificate, ds


@fixture("tsum_r3", desc="px.evidence(ds4, 'all', model='JC69', register='R3', budget=2000, seed=0) -- the float topology sum")
def _fx_tsum_r3():
    from .evidence import evidence
    ds = ds4()
    return evidence(ds, "all", model="JC69", register="R3", budget=2000, seed=0).certificate, ds


@fixture("grade_r1", desc="px.grade_model(ds4, px.evidence(ds4, '12|34', 'JC69', register='R1')) -- the model-grade compound with exact ratios")
def _fx_grade_r1():
    from .evidence import evidence, grade_model
    ds = ds4()
    return grade_model(ds, evidence(ds, "12|34", "JC69", register="R1")), ds


@fixture("grade_r3", desc="px.grade_model(ds4, px.evidence(ds4, '12|34', 'JC69', register='R3', budget=2000, seed=1)) -- the float gap path")
def _fx_grade_r3():
    from .evidence import evidence, grade_model
    ds = ds4()
    return grade_model(ds, evidence(ds, "12|34", "JC69", register="R3", budget=2000, seed=1)), ds


@fixture("grade_r2", needs=("flint",), desc="px.grade_model(ds4, px.evidence(ds4, '12|34', 'JC69', register='R2')) -- the model-grade compound whose model leg is an R2 enclosure (the gap bound to the leg's exact endpoints)")
def _fx_grade_r2():
    from .evidence import evidence, grade_model
    ds = ds4()
    return grade_model(ds, evidence(ds, "12|34", "JC69", register="R2", procs=2)), ds


@fixture("adeq_r1_jc", desc="px.check_adequacy(ds4, '12|34', 'JC69', register='R1') -- the exact fold-15 route")
def _fx_adeq_r1_jc():
    from .evidence import check_adequacy
    ds = ds4()
    return check_adequacy(ds, "12|34", "JC69", register="R1"), ds


@fixture("adeq_r1_k2p", desc="px.check_adequacy(Dataset.from_counts(ADEQ_K2P_COUNTS), '13|24', 'K2P', register='R1') -- the exact D4-orbit route")
def _fx_adeq_r1_k2p():
    from .evidence import check_adequacy
    ds = Dataset.from_counts(ADEQ_K2P_COUNTS)
    return check_adequacy(ds, "13|24", "K2P", register="R1"), ds


@fixture("adeq_r3", desc="px.check_adequacy(ds4, '12|34', 'JC69', register='R3', budget=2000, seed=3) -- the labeled importance-sampling route")
def _fx_adeq_r3():
    from .evidence import check_adequacy
    ds = ds4()
    return check_adequacy(ds, "12|34", "JC69", register="R3", budget=2000, seed=3), ds


@fixture("adeq_r3_low", desc="px.check_adequacy(ds12, '12|34', 'HKY85', register='R3', budget=500, seed=3) -- a LOW-ESS table (ESS below router.R3_ADEQUACY_ESS_MIN; the lane's flag present)")
def _fx_adeq_r3_low():
    from .evidence import check_adequacy
    ds = ds12()
    return check_adequacy(ds, "12|34", "HKY85", register="R3", budget=500, seed=3), ds


@fixture("pp_jc", desc="px.prior_predictive('JC69', '12|34') -- the zero-site prior predictive (no dataset)")
def _fx_pp_jc():
    from .evidence import prior_predictive
    return prior_predictive("JC69", "12|34")[1], None


@fixture("pp_k2p", desc="px.prior_predictive('K2P', '13|24')")
def _fx_pp_k2p():
    from .evidence import prior_predictive
    return prior_predictive("K2P", "13|24")[1], None


@fixture("pail_r1", desc="px.pail_evidence(ds4, model='JC69') -- three R1 legs")
def _fx_pail_r1():
    from .pail import pail_evidence
    ds = ds4()
    return pail_evidence(ds, model="JC69").certificate, ds


@fixture("pail_r3", desc="px.pail_evidence(ds4, model='JC69', register='R3', budget=10000, seed=1, mode='survey') -- three R3 legs at a graded rung (the survey mode's first graded rung in the seed-sweep record)")
def _fx_pail_r3():
    from .pail import pail_evidence
    ds = ds4()
    return pail_evidence(ds, model="JC69", register="R3", budget=10000, seed=1, mode="survey").certificate, ds


@fixture("pail_row_r1", desc="px.pail_row(ds4, models=('JC69', 'K2P')) -- two R1 marginals, exact Deltas")
def _fx_pail_row_r1():
    from .pail import pail_row
    ds = ds4()
    return pail_row(ds, models=("JC69", "K2P")).certificate, ds


@fixture("pail_row_mixed", desc="px.pail_row(ds4, models=('JC69', 'GTR+G'), budget=2000, seed=1, allow_mixed_registers=True) -- mixed registers (R1 and R3)")
def _fx_pail_row_mixed():
    from .pail import pail_row
    ds = ds4()
    return pail_row(ds, models=("JC69", "GTR+G"), budget=2000, seed=1, allow_mixed_registers=True).certificate, ds


# ---- pinned R2 fixtures (the shipped receipts' embedded certificates; no flint needed to READ them)
def _receipt_leg(key, index):
    import json
    from .lanes._pins import read_pin_bytes
    rec = json.loads(read_pin_bytes(key)[1])        # exactly the bytes the pin layer verified
    legs = rec["legs"]
    legs = list(legs.values()) if isinstance(legs, dict) else legs
    return copy.deepcopy(legs[index]["certificate"])


@fixture("r2_v3_jc", desc="pin r2_measure_5min, leg 0: the caller-pinned HKY85 v3 enclosure AT the JC point (two-sided R2) on DS12")
def _fx_r2_v3_jc():
    return _receipt_leg("r2_measure_5min", 0), ds12()


@fixture("r2_v3_ml", desc="pin r2_measure_5min, leg 1: the ML-fitted HKY85 v3 enclosure (two-sided R2) on DS12")
def _fx_r2_v3_ml():
    return _receipt_leg("r2_measure_5min", 1), ds12()


@fixture("r2_v3_gtrg4", desc="pin r2_measure_5min, leg 2: the ML-fitted GTR+Gamma4-Yang v3 enclosure (a discrete-Gamma point, ncat 4, alpha named; two-sided R2) on DS12")
def _fx_r2_v3_gtrg4():
    return _receipt_leg("r2_measure_5min", 2), ds12()


@fixture("r2_v3_engine", desc="pin r2_measure_long_12site, leg 0: the pinned engine's own GTR+Gamma4 point on the v3 path (two-sided R2) on DS12")
def _fx_r2_v3_engine():
    return _receipt_leg("r2_measure_long_12site", 0), ds12()


@fixture("r2_v3_one_sided", desc="pin r2_measure_1min, leg 1: the ML-fitted HKY85 v3 enclosure, R2-one-sided, on DS12")
def _fx_r2_v3_one_sided():
    return _receipt_leg("r2_measure_1min", 1), ds12()


def _ladder_cert(key):
    import json
    from .lanes._pins import read_pin_bytes
    rec = json.loads(read_pin_bytes("jcr_r2_measure_ladder")[1])   # exactly the bytes the pin layer verified
    return copy.deepcopy(rec["certificates"][key])


@fixture("r2_jcr_N8r2", desc="pin jcr_r2_measure_ladder, certificate N8_r2: the JC+R enclosure lane at N = 8, r = 2 on the tRNA-Gln prefix")
def _fx_r2_jcr_n8():
    return _ladder_cert("N8_r2"), trnaq_prefix(8)


@fixture("r2_jcr_N14r1", desc="pin jcr_r2_measure_ladder, certificate N14_r1: the JC+R enclosure lane at N = 14, r = 1 on the tRNA-Gln prefix")
def _fx_r2_jcr_n14():
    return _ladder_cert("N14_r1"), trnaq_prefix(14)


# ---- live R2 fixtures (python-flint)
@fixture("r2_s1", needs=("flint",), desc="px.evidence(ds4, '12|34', 'JC69', register='R2') -- the stage-1 JC enclosure")
def _fx_r2_s1():
    from .evidence import evidence
    ds = ds4()
    return evidence(ds, "12|34", "JC69", register="R2", procs=2).certificate, ds


@fixture("r2_s1_sr4", needs=("flint",), desc="px.evidence(Dataset.from_rows(AA_ROWS), '12|34', 'JC-SR4', register='R2') -- the stage-1 enclosure on SR4-recoded rows")
def _fx_r2_s1_sr4():
    from .evidence import evidence
    ds = Dataset.from_rows(AA_ROWS)
    return evidence(ds, "12|34", "JC-SR4", register="R2", procs=2).certificate, ds


@fixture("r2_s1_one_sided", needs=("flint",), desc="px.evidence(ds4, '12|34', 'JC69', register='R2', prec=4) -- a low-precision stage-1 enclosure, one-sided by the label law")
def _fx_r2_s1_one_sided():
    from .evidence import evidence
    ds = ds4()
    c = evidence(ds, "12|34", "JC69", register="R2", prec=4, procs=2).certificate
    if c["register"] != "R2-one-sided":
        raise Unavailable("the low-precision stage-1 enclosure is two-sided on this install")
    return c, ds


@fixture("r2_s1_N41", needs=("flint",), desc="px.evidence(trnaq_prefix(41), '12|34', 'JC69', register='R2') -- a stage-1 enclosure beyond RECOMPUTE_N_MAX (re-run under recompute=True)")
def _fx_r2_s1_n41():
    from .evidence import evidence
    ds = trnaq_prefix(41)
    return evidence(ds, "12|34", "JC69", register="R2", procs=4).certificate, ds


@fixture("r2_v1_gtr", needs=("flint",), desc="px.evidence(Dataset.from_counts({'AAAA': 1}), '12|34', 'GTR+G', register='R2', box_path='v1') -- the stage-2 v1 box path at the engine's own point")
def _fx_r2_v1_gtr():
    from .evidence import evidence
    ds = Dataset.from_counts({"AAAA": 1})
    return evidence(ds, "12|34", "GTR+G", register="R2", box_path="v1", minutes=0.03, procs=4).certificate, ds


@fixture("r2_v1_hky_ml", needs=("flint",), desc="px.evidence(ds12, '12|34', 'HKY85', register='R2', box_path='v1') -- the zoo's ML-fitted HKY85 point on the v1 path")
def _fx_r2_v1_hky_ml():
    from .evidence import evidence
    ds = ds12()
    return evidence(ds, "12|34", "HKY85", register="R2", box_path="v1", minutes=0.02, procs=4).certificate, ds


@fixture("r2_v1_gtrg4", needs=("flint",), desc="px.evidence(Dataset.from_counts({'AAAA': 1}), '12|34', 'GTR+G4-Yang', register='R2', box_path='v1', pinned_point=a caller point with alpha 1) -- a caller-pinned discrete-Gamma point on the v1 path")
def _fx_r2_v1_gtrg4():
    from .evidence import evidence
    ds = Dataset.from_counts({"AAAA": 1})
    c = evidence(ds, "12|34", "GTR+G4-Yang", register="R2", box_path="v1", minutes=0.03, procs=4,
                 pinned_point={"s": ["1", "2", "1", "1", "2", "1"], "pi": ["3/10", "1/4", "1/5", "1/4"], "alpha": "1"}).certificate
    return c, ds


@fixture("r2_v1_jc_point", needs=("flint",), desc="px.evidence(ds4, '12|34', 'HKY85', register='R2', box_path='v1', pinned_point=the JC point) -- a caller-pinned zoo point AT the JC point on the v1 path")
def _fx_r2_v1_jc_point():
    from .evidence import evidence
    ds = ds4()
    c = evidence(ds, "12|34", "HKY85", register="R2", box_path="v1", minutes=0.02, procs=4,
                 pinned_point={"kappa": "1", "pi": ["1/4"] * 4}).certificate
    return c, ds


@fixture("r2_v3_one_sided_jc", needs=("flint", "fork"), desc="px.evidence(ds4, '12|34', 'HKY85', register='R2', pinned_point=the JC point) -- a caller-pinned zoo point AT the JC point on the v3 path at a small budget, one-sided")
def _fx_r2_v3_one_sided_jc():
    from .evidence import evidence
    ds = ds4()
    c = evidence(ds, "12|34", "HKY85", register="R2", minutes=0.02, procs=4,
                 pinned_point={"kappa": "1", "pi": ["1/4"] * 4}).certificate
    if c["register"] != "R2-one-sided":
        raise Unavailable("the short-clock v3 enclosure at the JC point is two-sided on this install")
    return c, ds


@fixture("r2_jcr_live", needs=("flint",), desc="px.evidence(ds4, '12|34', 'JC+R2', register='R2') -- the JC+R enclosure lane, live")
def _fx_r2_jcr_live():
    from .evidence import evidence
    ds = ds4()
    return evidence(ds, "12|34", "JC+R2", register="R2", procs=2).certificate, ds


@fixture("r2_jcr_one_sided", needs=("flint",), desc="px.evidence(ds4, '12|34', 'JC+R2', register='R2', prec=4) -- the JC+R enclosure lane at low precision, one-sided by the label law")
def _fx_r2_jcr_one_sided():
    from .evidence import evidence
    ds = ds4()
    c = evidence(ds, "12|34", "JC+R2", register="R2", prec=4, procs=2).certificate
    if c["register"] != "R2-one-sided":
        raise Unavailable("the low-precision JC+R enclosure is two-sided on this install")
    return c, ds


@fixture("r3_gm_staged", needs=("numba",),
         desc="px.evidence(ds, '12|34', 'GM', register='R3', budget=64, seed=1) under a STAGED synthetic calibration record and the "
              "lane's deterministic stub sampler (gate V17 (d)'s construction: the lane's record SHAPE with replicate values a "
              "function of the seed and the replicate index only, the certificate's point their numpy mean, the SD their numpy "
              "sample SD); the package ships no GM calibration table, so the honest certificate fails the three calibration rows "
              "by name (declared twin_fails on its plants) and every other row reads as the lane emits it")
def _fx_r3_gm_staged():
    import json as _json
    import os as _os
    import tempfile as _tf
    import numpy as _np
    from .lanes import gm as lgm
    from .evidence import evidence
    ds = Dataset.from_counts({"AAAA": 2, "AGCT": 1, "AACC": 1})
    work = _tf.mkdtemp(prefix="phyloexact-plants-gm-")
    rec_path = _os.path.join(work, "calibration_gm_synthetic.json")
    record = {"calibration_version": "R3-cal-gm-synthetic-plants", "anchor_register": "R1", "cases": [],
              "design": {"budgets": [64]}, "runs": [],
              "summary": {"64": {"n": 0, "mean_abs_dev": 0.0, "max_abs_dev": 0.0}},
              "tolerances": {"run_abs_dev": {"64": 0.25}}}
    with open(rec_path, "w") as fh:
        _json.dump(record, fh)

    def _stub(pattern_counts, budget=1024, seed=0, n_rep=lgm.GM_NREP):
        off = (sum(ord(ch) * (k + 1) for k, ch in enumerate("".join(sorted(pattern_counts)))) % 97) / 100.0
        rl = _np.array([-40.0 + off + 0.001 * int(seed) - 0.05 * r for r in range(int(n_rep))])
        m = float(rl.max())
        return {"logZ_mean": float(rl.mean()), "seed_replicate_sd": float(rl.std(ddof=1)),
                "logZ_pooled_lme": float(m + _np.log(_np.exp(rl - m).mean())),
                "replicate_logZ": [float(v) for v in rl], "replicate_seeds": [lgm._rep_seed(seed, r) for r in range(int(n_rep))],
                "n_rep": int(n_rep), "budget_particles": int(budget), "config": dict(lgm.GM_SMC),
                "site_updates_total": 4 * int(budget), "n_temps": [3] * int(n_rep), "wall_s": 0.0}
    saved = (lgm.calibration_path, lgm.gm_evidence, lgm._cal_cache, lgm._cal_path_cache, lgm.RELEASE_OFFERS_GM_R3)
    try:
        lgm.calibration_path = lambda: rec_path
        lgm.gm_evidence = _stub
        lgm._cal_cache = None
        # the GM R3 route is WITHHELD in this release (lanes.gm.RELEASE_OFFERS_GM_R3 False: the front door refuses by name);
        # the fixture flips the constant in this process only, so the verifier's GM branch -- its record rows and its
        # point-refusal row -- still has a certificate to be planted on
        lgm.RELEASE_OFFERS_GM_R3 = True
        c = evidence(ds, "12|34", model="GM", register="R3", budget=64, seed=1).certificate
    finally:
        lgm.calibration_path, lgm.gm_evidence, lgm._cal_cache, lgm._cal_path_cache, lgm.RELEASE_OFFERS_GM_R3 = saved
        import shutil as _shu
        _shu.rmtree(work, ignore_errors=True)
    return c, ds


@fixture("r3_gm_pinned", desc="pin gm_staged_certificate: the STAGED GM certificate (gate V17 (d)'s construction: the lane's deterministic "
                               "stub sampler under a staged synthetic calibration record) as the front door emitted it on an install with numba, "
                               "read through the pin layer with its dataset's counts -- no capability class: the GM lane's record row is "
                               "reached and planted on every install; the three calibration rows fail by name (declared twin_fails)")
def _fx_r3_gm_pinned():
    import json as _json
    from .lanes._pins import read_pin_bytes
    _p, raw = read_pin_bytes("gm_staged_certificate")
    rec = _json.loads(raw.decode("utf-8"))
    ds = Dataset.from_counts(dict(rec["dataset"]["counts"]), list(rec["dataset"]["taxa"]))
    return rec["certificate"], ds


@fixture("r2_free", needs=("flint", "fork"), desc="px.evidence(ds4, '12|34', 'HKY85-free-kappa', register='R2') -- the free-kappa lane")
def _fx_r2_free():
    from .evidence import evidence
    ds = ds4()
    return evidence(ds, "12|34", "HKY85-free-kappa", register="R2", minutes=0.01, procs=2).certificate, ds


@fixture("r2_free_n3", needs=("flint", "fork"), desc="px.evidence(Dataset.from_counts({'AAAA': 2, 'AGCT': 1}), '12|34', 'HKY85-free-kappa', register='R2', n_kappa=1) -- the free-kappa lane on three sites (pi = 1/4; the 16^N exact oracle is re-run inside its envelope under recompute=True)")
def _fx_r2_free_n3():
    from .evidence import evidence
    ds = Dataset.from_counts({"AAAA": 2, "AGCT": 1})
    return evidence(ds, "12|34", "HKY85-free-kappa", register="R2", minutes=0.01, procs=2, n_kappa=1).certificate, ds


@fixture("adeq_r2", needs=("flint",), desc="px.check_adequacy(ds4, '12|34', 'JC69', register='R2') -- the R2-adequacy compound (sixteen stage-1 enclosures)")
def _fx_adeq_r2():
    from .evidence import check_adequacy
    ds = ds4()
    return check_adequacy(ds, "12|34", "JC69", register="R2", procs=4), ds


@fixture("cmp_r2", needs=("flint",), desc="px.compare_models(ds4, '12|34', models=('JC69', 'JC+R2'), register='R2') -- the stage-1 JC enclosure vs the JC+R lane's enclosure ON ONE ROW SET (log BF != 0), the BF enclosure; a JC-SR4 leg beside a JC69 leg is refused by name (it binds the recoded rows)")
def _fx_cmp_r2():
    from .evidence import compare_models
    ds = ds4()
    return compare_models(ds, "12|34", models=("JC69", "JC+R2"), register="R2", procs=2).certificate, ds


@fixture("tsum_r2", needs=("flint",), desc="px.evidence(ds4, 'all', model='JC69', register='R2') -- the interval topology sum")
def _fx_tsum_r2():
    from .evidence import evidence
    ds = ds4()
    return evidence(ds, "all", model="JC69", register="R2", procs=2).certificate, ds


@fixture("pail_r2_one_sided", needs=("flint",), desc="px.pail_evidence(ds4, model='JC69', register='R2', prec=4) -- three low-precision stage-1 legs, one-sided: the unbounded error")
def _fx_pail_r2_one_sided():
    from .pail import pail_evidence
    ds = ds4()
    c = pail_evidence(ds, model="JC69", register="R2", prec=4, procs=2).certificate
    if not _cx_inf(c["marginal"].get("error_nats")):
        raise Unavailable("the low-precision pail marginal carries a finite error on this install")
    return c, ds


@fixture("pail_row_r2_one_sided", needs=("flint",), desc="px.pail_row(ds4, models=('JC69', 'JC+R2'), register='R2', prec=4) -- two marginals on one-sided stage-1 legs")
def _fx_pail_row_r2_one_sided():
    from .pail import pail_row
    ds = ds4()
    c = pail_row(ds, models=("JC69", "JC+R2"), register="R2", prec=4, procs=2).certificate
    if not any(_cx_inf(m.get("error_nats")) for m in c["row"]["models"].values()):
        raise Unavailable("the low-precision pail row carries finite errors on this install")
    return c, ds


# ====================================================================
# the plants: the base checks (every register), R1, R3, R0
# ====================================================================
def _set(path, value):
    """mutate: set cert[path...] = value (a path of keys / indices)."""
    def m(c, ds):
        o = c
        for k in path[:-1]:
            o = o[k]
        o[path[-1]] = value
    return m


def _bump_num(path):
    """mutate: the rational at cert[path...] (a {num, den} mapping or a
    'num/den' string) gets its numerator raised by one."""
    def m(c, ds):
        o = c
        for k in path[:-1]:
            o = o[k]
        v = o[path[-1]]
        if isinstance(v, dict):
            v["num"] = str(int(v["num"]) + 1)
        else:
            q = _rat(v)
            o[path[-1]] = f"{q.numerator + 1}/{q.denominator}"
    return m


VC = "verify_certificate"

plant("base.taxa_count", [R(VC, "taxa count bound to the split label's arity")], "r1_jc",
      _set(("taxa",), ["t1", "t2", "t3", "t4", "t5"]), verify={"dataset": False},
      fragment="n_taxa", source="V9 (taxa arity battery)",
      extras=[R("_lane_arity", "arity derived from the resolved lane", "the lane's own arity check reads the same five names")])
plant("base.dataset_sha", [R(VC, "dataset_sha256 matches the provided dataset")], "r1_jc",
      _set(("dataset_sha256",), "f" * 64), fragment="recomputed", source="V9 (dataset_sha256 tamper)")
plant("base.taxa_order", [R(VC, "taxa order identical to the provided dataset's")], "r1_jc",
      lambda c, ds: c.__setitem__("taxa", list(reversed(c["taxa"]))), fragment="taxa= in the certificate's order",
      source="new")
plant("base.lane_arity", [R("_lane_arity", "arity derived from the resolved lane")], "r1_jc",
      lambda c, ds: (c.__setitem__("topology", "1234"), c.__setitem__("taxa", ["t1", "t2", "t3", "t4", "t5"])),
      verify={"dataset": False}, fragment="quartet_keys", source="V9 (non-key topology relabel)")
plant("r3five.arity", [R("_lane_arity", "general-n arity derived from the resolved lane")], "r3_jc_five",
      _set(("topology",), "((t1,t2),(t3,t4),t5);"), verify={"dataset": False}, fragment="canonical",
      source="V6 (t2'): the five-taxon JC69 R3 certificate's topology relabelled to a non-canonical spelling of the same tree")
plant("base.engine_sha", [R("_engine_identity", "engine identity resolved from the shipped pin table")], "r1_jc",
      _set(("engine", "sha256"), "0" * 64), fragment="not a shipped pin", source="V9 (R0 engine sha edited; hatch battery)")
plant("base.engine_pin_label", [R("_engine_identity", "engine identity resolved from the shipped pin table")], "r1_jc",
      _set(("engine", "pin"), "r2_enclosure"), fragment="contradicts the sha-resolved identity", source="new")


def _doc_pin_sha(c, ds):
    """engine.sha256 := the sha of a pinned DOCUMENT (the R2 rigor note): a
    pin-table sha that is not an ENGINE pin -- refused by name on that arm."""
    from .lanes._pins import pin_sha256
    c["engine"]["sha256"] = pin_sha256("r2_rigor")


plant("base.engine_doc_sha", [R("_engine_identity", "engine identity resolved from the shipped pin table")], "r1_jc",
      _doc_pin_sha, verify={"dataset": False}, fragment="not an ENGINE pin",
      source="new: the document-pin arm of the identity row (a rigor note's sha dressed as the engine's)")

# ---- R1
R1 = "_verify_r1"
plant("r1.label", [R(R1, "model and prior labels admissible for the sha-resolved engine identity")], "r1_jc",
      _set(("model",), "JC69 (GPU spectral farm)"), fragment="identity", source="V9 (farm label relabel)")
plant("r1.kit_gates", [R(R1, "spectral farm self-gates recorded and all passed")], "r1_kit",
      _set(("engine", "farm_gates", "holdout_residues_ok"), False), fragment="farm_gates", source="new")
plant("r1.kit_files", [R(R1, "kit module graph: every recorded kit file sha")], "r1_kit",
      _set(("engine", "kit_files", "core_mc.py"), "0" * 64), fragment="recorded", source="new")
plant("r1.stats_N", [R(R1, "engine stats N == the usable-site count of the dataset the lane saw"),
                     R(R1, "denominator-bound recheck (a-priori lattice bound)")], "r1_jc",
      _set(("engine", "stats", "N"), 5), fragment="dataset_N", source="V9 (s16) / V36 (N relabel)",
      note="the bound row fails beside the count row: the a-priori bound is built at the dataset's N only",
      extras=[R(R1, "certificate dataset block N_used == engine stats N", "N_used is bound to the same stats.N"),
              R("_bind_r1_engine_stats", "engine.stats (the lane's displayed summary) held key by key", "the edited stats.N is not the recomputation's")])
plant("r1.N_used", [R(R1, "certificate dataset block N_used == engine stats N")], "r1_jc",
      _set(("dataset", "N_used"), 5), fragment="N_used", source="new",
      extras=[R("_bind_dataset_block", "dataset block (kind, N_used, dropped_columns) is the provided dataset's", "the same N_used is held to the provided dataset's site count")])
plant("r1.dataset_block", [R("_bind_dataset_block", "dataset block (kind, N_used, dropped_columns) is the provided dataset's")], "r1_jc",
      _set(("dataset", "dropped_columns"), 7), fragment="dropped_columns",
      source="new: the single R1 branch's dataset block bound to the provided dataset like every compound's (dropped_columns 0 -> 7 once rode a verified certificate)")
plant("r1.den", [R(R1, "denominator-bound recheck (a-priori lattice bound)"),
                 R(R1, "full exact recomputation byte-identical")], "r1_jc",
      lambda c, ds: c["value"].__setitem__("den", str(int(c["value"]["den"]) * 101)),
      fragment="recomputed", source="V9 (R1 denominator tamper)",
      note="a denominator off the lattice fails the bound recheck and the exact recompute",
      extras=[R(R1, "the displayed denominator_bound block {bound, divides} == the verifier's own recomputed bound", "the displayed block's verdict / text no longer equals the recomputation on the edited value")])
plant("r1.den_kit", [R(R1, "denominator-bound recheck (Lemma-1, spectral farm)"),
                     R(R1, "full exact recomputation byte-identical (the exact JC evaluator; the farm computes the same JC69 evidence)")],
      "r1_kit", lambda c, ds: c["value"].__setitem__("den", str(int(c["value"]["den"]) * 101)),
      fragment="recomputed", source="new",
      extras=[R(R1, "the displayed denominator_bound block {bound, divides} == the verifier's own recomputed bound",
                "the displayed block's verdict no longer equals the recomputation on the edited value (the kit displays the same "
                "shipped Lemma-1 bound_check block every JC gate certificate displays)")])
plant("r1.den_jcr", [R(R1, "denominator-bound recheck (a-priori lattice bound)"),
                     R(R1, "full exact recomputation byte-identical")], "r1_jcr2",
      lambda c, ds: c["value"].__setitem__("den", str(int(c["value"]["den"]) * 101)),
      fragment="recomputed", source="new", note="the JC+R lane's own bound check (lanes.jcr.bound_check) refuses the denominator",
      extras=[R(R1, "the displayed denominator_bound block {bound, divides} == the verifier's own recomputed bound", "the displayed block's verdict / text no longer equals the recomputation on the edited value")])
plant("r1.den_k3st", [R(R1, "denominator-bound recheck (a-priori lattice bound)"),
                      R(R1, "full exact recomputation byte-identical")], "r1_k3st",
      lambda c, ds: c["value"].__setitem__("den", str(int(c["value"]["den"]) * 101)),
      fragment="recomputed", source="new", note="the K3ST lane's own bound check (lanes.k3st.bound_check) refuses the denominator",
      extras=[R(R1, "the displayed denominator_bound block {bound, divides} == the verifier's own recomputed bound", "the displayed block's verdict / text no longer equals the recomputation on the edited value")])
plant("r1.negative", [R(R1, "value positive (Z > 0")], "r1_jc",
      lambda c, ds: c["value"].__setitem__("num", "-" + c["value"]["num"]), verify={"dataset": False},
      fragment="-", source="new")
plant("r1.sup_ceiling", [R(R1, "value below the sup ceiling of the data the lane saw"),
                         R(R1, "full exact recomputation byte-identical")], "r1_jc",
      _set(("value",), {"num": "1", "den": "1"}), fragment="ceiling", source="V9 (sup ceiling)",
      note="a value of 1 lies above the theorem ceiling and differs from the exact recompute")
plant("r1.num", [R(R1, "full exact recomputation byte-identical")], "r1_jc",
      _bump_num(("value",)), fragment="recomputed", source="V9 (R1 numerator tamper)")
plant("r1.num_jcr", [R(R1, "full exact recomputation byte-identical")], "r1_jcr2",
      _bump_num(("value",)), fragment="recomputed", source="V32 (d'') / V24")
plant("r1.num_k3st", [R(R1, "full exact recomputation byte-identical")], "r1_k3st",
      _bump_num(("value",)), fragment="recomputed", source="V35 (e) value.num")
plant("r1.num_pair", [R(R1, "full exact recomputation byte-identical")], "r1_k2p_mech",
      _bump_num(("value",)), fragment="recomputed", source="new")
plant("r1.num_sr4", [R(R1, "full exact recomputation byte-identical")], "r1_jcsr4",
      _bump_num(("value",)), fragment="recomputed", source="new")
plant("r1.num_kit", [R(R1, "full exact recomputation byte-identical (the exact JC evaluator; the farm computes the same JC69 evidence)")], "r1_kit",
      _bump_num(("value",)), fragment="recomputed", source="V9 (farm value dressed)")


def _relabel_jc_as_pair(c, ds):
    from .evidence import evidence, _K2P_PRIOR
    ck = evidence(Dataset.from_counts(DS4_COUNTS), "12|34", "K2P", register="R1").certificate
    c["model"] = ck["model"]
    c["prior"] = _K2P_PRIOR["mech"]
    c["engine"]["mode"] = ck["engine"]["mode"]
    c["engine"]["entry"] = ck["engine"]["entry"]
    c["engine"]["domain"] = "mech"


@fixture("r1_jc_N30", desc="px.evidence(N = 30 counts with m = 13 mixed sites, '12|34', 'JC69', register='R1') -- inside the JC recompute ceiling, outside the K2P pair envelope")
def _fx_r1_jc_n30():
    from .evidence import evidence
    ds = Dataset.from_counts({"AAAA": 9, "CCCC": 6, "AGCT": 5, "ACAC": 3, "ACGT": 2, "AAGG": 2, "CTCT": 3})
    return evidence(ds, "12|34", "JC69", register="R1").certificate, ds


plant("r1.jc_as_pair", [R(R1, "K2P pair certificate inside the pair lane's own feasibility envelope"),
                        R(R1, "a JC gate value relabelled as a K2P pair value is refused")], "r1_jc_N30",
      _relabel_jc_as_pair, fragment="jc_gate_value", source="V36 (N=30 JC -> K2P pair relabel)",
      note="the pair envelope (a refusal by name) fails beside the negative-reference value row",
      twin={R(R1, "K2P pair certificate inside the pair lane's own feasibility envelope"): "r1_k2p_mech"},
      twin_absent={R(R1, "a JC gate value relabelled as a K2P pair value is refused"):
                   "reached only for a pair certificate OUTSIDE the pair lane's feasibility envelope (the front door "
                   "preflights every pair call on it: no shipped route emits one), where the exact JC evaluator runs as "
                   "the negative reference; an honest pair certificate passes the envelope row (its twin) and never "
                   "reaches this one"},
      extras=[R("_bind_r0_precheck", "the displayed r0_precheck block", "the relabelled K2P family's applicable registers differ from the JC certificate's recorded summary"),
              R(R1, "the displayed denominator_bound block {bound, divides} == the verifier's own recomputed bound", "the displayed block's verdict / text no longer equals the recomputation on the edited value")])

# ---- R3
R3 = "_verify_r3"
plant("r3.grading_claim_space", [R("_r3_grading_rows", "{}no certificate claim contradicts the verifier's grading fact")], "r3_jc",
      lambda c, ds: c.__setitem__("notes", list(c["notes"]) + [" R3-certified-calibrated: float-class, graded against R1 anchors"]),
      verify={"dataset": False}, fragment="first_graded_budget",
      source="new: the graded claim with a LEADING SPACE -- matched by claim family on the normalised text, fails by name")
plant("r3.grading_claim_lower", [R("_r3_grading_rows", "{}no certificate claim contradicts the verifier's grading fact")], "r3_jc",
      lambda c, ds: c.__setitem__("notes", list(c["notes"]) + ["r3-certified-calibrated: graded against r1 anchors"]),
      verify={"dataset": False}, fragment="first_graded_budget",
      source="new: the graded claim in LOWER CASE -- matched by claim family, fails by name")
plant("r3.grading_claim_errbound", [R("_r3_grading_rows", "{}no certificate claim contradicts the verifier's grading fact")], "r3_jc",
      lambda c, ds: c.__setitem__("notes", list(c["notes"]) + ["graded: this point carries an error bound 0.03 nats"]),
      verify={"dataset": False}, fragment="first_graded_budget",
      source="new: a numeric error-bound claim ('graded: ... error bound 0.03 nats') on an ungraded point -- the graded family, fails by name")
plant("r3.grading_claim", [R("_r3_grading_rows", "{}no certificate claim contradicts the verifier's grading fact")], "r3_jc",
      lambda c, ds: c.__setitem__("notes", [n for n in c["notes"] if not str(n).startswith("ungraded:")]
                                  + ["R3-certified-calibrated: float-class, graded against R1 anchors; carries its calibration file reference"]),
      verify={"dataset": False}, fragment="first_graded_budget",
      source="new (SPEC 'Verifier-stated disclosures'): the grading fact is the VERIFIER's own row on every R3 "
             "certificate (budget 2000 against the shipped table's first graded budget: UNGRADED); the graded-route note planted "
             "on the ungraded leg CONTRADICTS the fact and fails by name -- the 'ungraded:' note merely deleted is NOT a failure "
             "(an absent claim: the verifier's row states the fact), and nothing reads the suite label or the recorded engine sha")
plant("r3.regime_inside", [R(R3, "calibration regime bound: calibration.regime.declared == the regime of the lane's swept cases")], "r3_jc",
      lambda c, ds: c["calibration"]["regime"].__setitem__("inside", not c["calibration"]["regime"]["inside"]), source="new",
      note="the regime verdict flipped: the verifier recomputes it from the pin-held seed-sweep record and the dataset")
plant("r3.regime_m", [R(R3, "calibration regime bound: calibration.regime.declared == the regime of the lane's swept cases")], "r3_jc",
      lambda c, ds: c["calibration"]["regime"]["this"].__setitem__("m", int(c["calibration"]["regime"]["this"]["m"]) + 1), source="new",
      note="this request's mixed-site count edited: recounted from the dataset in the certificate's topology frame")
plant("r3.regime_declared", [R(R3, "calibration regime bound: calibration.regime.declared == the regime of the lane's swept cases")], "r3_jc",
      lambda c, ds: c["calibration"]["regime"]["declared"].__setitem__("m_max", 10 ** 6), verify={"dataset": False}, source="new",
      note="the declared regime widened: the verifier reads the regime off the pin-held seed-sweep record, never the block")
plant("r3.dataset_block_shape", [R("_bind_dataset_block", "dataset block (kind, N_used, dropped_columns) is the provided dataset's")], "r3_jc",
      lambda c, ds: c["dataset"].pop("dropped_columns"), fragment="not EXACTLY",
      source="new: the SHAPE arm of the one dataset-block binding (a block missing dropped_columns is not the lanes' block)")
plant("r3.dataset_block", [R("_bind_dataset_block", "dataset block (kind, N_used, dropped_columns) is the provided dataset's")], "r3_jc",
      _set(("dataset", "N_used"), 999), fragment="N_used",
      source="new: the R3 branch's dataset block bound to the provided dataset like the R1 branch's (a block naming 999 sites once rode a verified certificate)",
      extras=[R("_bind_r3_lane_options", "R3 by-route options held to the LANE the verifier resolved", "the router names no R2 route at N_used 999, so the recorded r2_available block no longer equals the router's")])
plant("r3.recoding_planted", [R("_bind_dataset_block", "dataset block (kind, N_used, dropped_columns) is the provided dataset's")], "r3_jc",
      lambda c, ds: c["dataset"].__setitem__("recoding", {"scheme": "SR4"}), fragment="not a recoded model",
      source="new: a 'recoding' sub-block planted on a JC69 R3 certificate -- a recoding that never happened once selected "
             "the reference the block was compared against; the recoding is decided on the model the VERIFIER resolves, so the block "
             "is refused by name")
plant("r1sr4.recoding_scheme", [R("_bind_dataset_block", "dataset block (kind, N_used, dropped_columns) is the provided dataset's")], "r1_jcsr4",
      lambda c, ds: c["dataset"]["recoding"].__setitem__("scheme", "XY9"), fragment="must be",
      source="new: under the recoded model JC-SR4 the block's recoding scheme must be the model's (SR4)")
plant("r1sr4.recoded_sha", [R("_bind_dataset_block", "dataset block (kind, N_used, dropped_columns) is the provided dataset's")], "r1_jcsr4",
      lambda c, ds: c["dataset"]["recoding"].__setitem__("recoded_sha256", "0" * 64), fragment="recoded_sha256",
      source="new: recoding.recoded_sha256 BOUND to the sha of the provided rows recoded by the verifier")
# the RECORDED alphabet (dataset.alphabet) is bound to the provided dataset's
# reading: a nucleotide-quartet certificate relabelled 'protein', verified
# against its own (counts) Dataset, fails the alphabet row by name and nothing
# else (a counts quartet's hash has no alphabet line: the sha row stands)
plant("base.alphabet", [R("_bind_dataset_block", "dataset block alphabet (the reading the rows were counted under) is the provided dataset's")], "r1_jc",
      _set(("dataset", "alphabet"), "protein"), fragment="alphabet",
      source="V28 (the dataset door leg: the recorded alphabet edited fails by name)")
# a recorded alphabet that is NOT one of the two readings: the block's shape
# law refuses it by name with or without a dataset (dataset.ALPHABETS is the
# verifier's own constant, never a value the certificate may extend)
plant("base.alphabet_unknown", [R("_bind_dataset_block", "dataset block (kind, N_used, dropped_columns) is the provided dataset's")], "r1_jc",
      _set(("dataset", "alphabet"), "martian"), fragment="must be one of",
      source="new: the dataset block's alphabet outside dataset.ALPHABETS fails the block's shape law by name")
# the recorded alphabet CONTRADICTING THE ROWS: the amino-acid rows' JC-SR4
# certificate relabelled 'nucleotide' and verified against the rows MAPPING
# -- the verifier re-reads the mapping under the (edited) record, the hash no
# longer matches (the bare nucleotide form, not the certificate's
# alphabet-tagged one), and the row naming the contradiction fires because
# the same rows read as 'protein' reproduce dataset_sha256 exactly
plant("r1sr4.alphabet_contradiction",
      [R("verify_certificate", "dataset block alphabet is the reading the certificate's rows were hashed under")], "r1_jcsr4_rows_mapping",
      _set(("dataset", "alphabet"), "nucleotide"), fragment="recorded_alphabet",
      extras=[R("verify_certificate", "dataset_sha256 matches the provided dataset",
                "the rows re-read under the edited record hash to the bare nucleotide form, not the certificate's alphabet-tagged value")],
      source="V28 (the dataset door leg: the recorded alphabet edited, verified from the re-read rows, fails naming the contradiction)")
plant("r3.plugin_relabel_zoo", [R(R3, "model label is EXACTLY one the R3 lanes emit")], "r3_hky",
      lambda c, ds: (c.__setitem__("model", "plugin:HKY85"), c.__setitem__("prior", __import__("phyloexact.evidence", fromlist=["x"])._R3_PLUGIN_PRIOR), None)[2],
      verify={"dataset": True, "recompute": True}, fragment="engine.zoo",
      source="new: an honest zoo HKY85 R3 certificate (its point REPRODUCED under recompute) relabelled 'plugin:HKY85' with "
             "the plug-in prior string, engine.zoo kept -- once verified non-strict with the reproduction turned into the user plug-in's "
             "named skip; the user lane is refused by name when engine.zoo is present or the name is a shipped base label",
      extras=[R("_bind_r3_lane_options", "R3 by-route options held to the LANE the verifier resolved", "the relabelled user-plug-in lane has no R2 route: the honest zoo certificate's r2_available block is foreign to it")])
plant("r3.label", [R(R3, "model label is EXACTLY one the R3 lanes emit")], "r3_jc",
      _set(("model",), "JC69 (float)"), fragment="calibration_id", source="V9 (R3 relabels)")
plant("r3.package_files", [R(R3, "engine identity is the lane's")], "r3_jc",
      _set(("engine", "package_files", "engine.py"), "0" * 64), fragment="package_files", source="V9 (s14)")
plant("r3.cal_sha", [R(R3, "calibration table is the lane's SHIPPED table")], "r3_jc",
      _set(("calibration", "calibration_sha256"), "0" * 64), fragment="pin_table_sha256", source="V9 (calibration-hash tamper)")
plant("r3.cal_id", [R(R3, "calibration id + anchor-grading summary match the shipped table"),
                    R(R3, "embedded estimator record bound to the certificate")], "r3_jc",
      _set(("calibration", "calibration_id"), "R3-cal-synth-v9"), fragment="shipped_id", source="new",
      note="the estimator record's calibration_version is bound to the same id")
plant("r3.cal_tol", [R(R3, "calibration tolerances block byte-equal to the shipped table's")], "r3_jc",
      lambda c, ds: c["calibration"]["tolerances"].__setitem__("planted", 1), fragment="file", source="V36 (calibration table plant)")
plant("r3.prior", [R(R3, "prior string bound to the lane")], "r3_jc",
      _set(("prior",), "some other prior"), fragment="want", source="V35 (prior relabel)")
plant("r3.prior_params", [R(R3, "prior string bound to the lane")], "r3_k2p_prior",
      lambda c, ds: c.__setitem__("prior", c["prior"] + " (planted)"), fragment="prior_parameters", source="new",
      note="the prior string no longer equals the description recomputed from the exact Beta parameters")
plant("r3.estimator_record", [R(R3, "embedded estimator record bound to the certificate")], "r3_jc",
      _set(("engine", "estimator_certificate", "seed"), 7), fragment="estimator_record", source="V9 (estimator record swapped)")
plant("r3.point", [R(R3, "point bit-reproduction from budget+seed")], "r3_jc",
      lambda c, ds: (c.__setitem__("point", float(c["point"]) + 1e-3),
                     c["engine"]["estimator_certificate"].__setitem__("logZ", c["point"])),
      fragment="recomputed", source="V9 (R3 point tamper)")
# ---- the R3 ESTIMATE's replicate block and its ONE label (format 0.2.2)
plant("r3.replicates_forged", [R(R3, "replicates reproduced: the recorded replicate block")], "r3_jc",
      lambda c, ds: c["replicates"]["logZ"].__setitem__(0, float(c["replicates"]["logZ"][0]) + 1e-6),
      fragment="logZ[0]", source="new: one recorded replicate log-evidence moved by 1e-6 (the point and the spread untouched) -- the seeded re-run's own replicate refuses it under law F1's bound")
plant("r3.replicates_spread_forged", [R(R3, "replicates reproduced: the recorded replicate block")], "r3_jc",
      lambda c, ds: c["replicates"].__setitem__("spread_nats", float(c["replicates"]["spread_nats"]) * 0.5),
      fragment="spread_nats", source="new: the recorded spread halved (the replicates untouched) -- the spread is recomputed from the re-run's replicates and refuses",
      extras=[R("_r3_grading_rows", "{}the R3 label (the certificate's first note) is the ONE label", "the label quotes the recorded spread; the licensed label carries the re-derived one")])
plant("r3.replicates_absent", [R("_r3_grading_rows", "{}the R3 label (the certificate's first note) is the ONE label")], "r3_jc",
      lambda c, ds: _drop(c, "replicates"), fragment="licensed",
      source="new: the replicates block deleted from a 0.2.2 R3 certificate -- the licensed label carries the spread the block recorded, so the label row refuses (with the dataset), and the replicates row names the absent block (structure)",
      extras=[R(R3, "replicates reproduced: the recorded replicate block", "the block itself is absent: refused by name on its own row")])
plant("r3.label_upgraded_nods", [R("_r3_grading_rows", "{}no certificate claim contradicts the verifier's grading fact")], "r3_jc",
      lambda c, ds: c["notes"].__setitem__(0, "R3 estimate (float Monte Carlo), calibration class X/jc/v1/rung 2000: measured max|dev| x3 = 0.001 nats on the swept class (indicative accuracy measured on the calibration class, not a bound); replicate spread 0 nats over 4 internal replicates; error_nats = max(class tolerance, 3 x replicate spread) = 0.001"),
      verify={"dataset": False}, fragment="first_graded_budget",
      source="new: the GRADED label planted on an UNGRADED point, verified WITHOUT the dataset -- the claim-family row refuses the graded claim, and the label row (its grade kind held without the dataset) fails beside it",
      extras=[R("_r3_grading_rows", "{}the R3 label (the certificate's first note) is the ONE label", "without the dataset the label's grade kind is held to the verifier's fact: a graded label on an ungraded point")])
plant("r3.label_upgraded", [R("_r3_grading_rows", "{}the R3 label (the certificate's first note) is the ONE label")], "r3_jc",
      lambda c, ds: c["notes"].__setitem__(0, "R3 estimate (float Monte Carlo), calibration class X/jc/v1/rung 2000: measured max|dev| x3 = 0.001 nats on the swept class (indicative accuracy measured on the calibration class, not a bound); replicate spread 0 nats over 4 internal replicates; error_nats = max(class tolerance, 3 x replicate spread) = 0.001"),
      fragment="licensed", source="new: the label of an UNGRADED point (budget 2000, below the first swept rung) replaced by a GRADED label -- the verifier rebuilds the label the pin-held record licenses and refuses the upgrade by name (with the dataset: equality)",
      extras=[R("_r3_grading_rows", "{}no certificate claim contradicts the verifier's grading fact", "a graded label on an ungraded point is a graded claim: the claim-family row fails beside it")])
plant("r3.point_zoo", [R(R3, "point bit-reproduction from budget+seed")], "r3_hky",
      lambda c, ds: (c.__setitem__("point", float(c["point"]) + 0.5),
                     c["engine"]["estimator_certificate"].__setitem__("logZ", c["point"])),
      fragment="recomputed", source="V9 (zoo point shifted)")
plant("r3.point_prior", [R(R3, "point bit-reproduction from budget+seed")], "r3_k2p_prior",
      lambda c, ds: (c.__setitem__("point", float(c["point"]) + 1e-3),
                     c["engine"]["estimator_certificate"].__setitem__("logZ", c["point"])),
      fragment="recomputed", source="new")
plant("r3.point_5e-10", [R(R3, "point bit-reproduction from budget+seed")], "r3_jc",
      lambda c, ds: (c.__setitem__("point", float(c["point"]) + 5e-10),
                     c["engine"]["estimator_certificate"].__setitem__("logZ", c["point"])),
      fragment="derived reproduction bound",
      source="new (13): the point moved by 5e-10 ABSOLUTE with the record moved with it -- two orders above the float "
             "law's DERIVED bound B (F1), refused by name on every build")
plant("r3.point_3e-10_nobuild", [R(R3, "point bit-reproduction from budget+seed")], "r3_jc",
      lambda c, ds: (c.__setitem__("point", float(c["point"]) * (1 + 3e-10)),
                     c["engine"]["estimator_certificate"].__setitem__("logZ", c["point"]),
                     c["capability_snapshot"].pop("build", None)),
      fragment="derived reproduction bound",
      source="new: the point nudged 3e-10 RELATIVE with the record moved with it AND the recorded build DELETED from the "
             "capability snapshot -- refused by name: no field the certificate carries about itself selects the comparison (a "
             "deleted build once opted a nudged point out of the exact comparison into a 1e-9 band)")
plant("r3.point_3e-10_otherbuild", [R(R3, "point bit-reproduction from budget+seed")], "r3_jc",
      lambda c, ds: (c.__setitem__("point", float(c["point"]) * (1 + 3e-10)),
                     c["engine"]["estimator_certificate"].__setitem__("logZ", c["point"]),
                     c["capability_snapshot"].__setitem__("build", {"numpy": "9.9.9", "scipy": "elsewhere"})),
      fragment="derived reproduction bound",
      source="new: the same nudge with the recorded build EDITED to name another install -- refused by name (the "
             "snapshot is printed in the row, read by nothing)")


def _jc_as_plugin(c, ds):
    from .evidence import _R3_PLUGIN_PRIOR
    c["model"] = "plugin:toy"
    c["prior"] = _R3_PLUGIN_PRIOR
    est = c["engine"]["estimator_certificate"]
    est["meta"]["plug_in"] = True
    est["meta"]["model"] = "toy"
    est["model"] = "toy"


def _plugin_point_from_jc(c, ds):
    """The user plug-in certificate carrying the JC lane's point at its own
    recorded budget + seed + mode: the negative reference reproduces it."""
    from .lanes import r3 as l3
    res = l3.evidence_jc(ds, c["topology"], budget=int(c["budget"]), seed=int(c["seed"]), mode=c["estimator_mode"])
    c["point"] = float(res.logZ)
    c["engine"]["estimator_certificate"]["logZ"] = c["point"]


plant("r3.jc_as_plugin", [R(R3, "a user plug-in's point is NOT the JC estimator's point")], "r3_plugin",
      _plugin_point_from_jc, fragment="reproduces this point", source="V9 (JC relabelled as a user plug-in)")

# ---- R0
R0 = "_verify_r0"


def _plant_folded_k2p_on_fold(c, ds):
    """A folded_k2p stabilizer block PLANTED on a fold-count certificate: the
    folded block relabelled with the lane's own folded_k2p strings (base
    group, register statement, invariant description) and the subgroup
    chain extended -- consistent on its face."""
    import copy as _cp
    from .lanes import r0_general as G
    blk = _cp.deepcopy(c["stabilizer"]["folded"])
    blk["base_group"] = G.BASE_GROUP_DESC["folded_k2p"]
    blk["register_statement"] = G.REGISTER_STATEMENT["folded_k2p"]
    blk["invariant"]["description"] = G.INVARIANT_DESC["folded_k2p"]
    c["stabilizer"]["folded_k2p"] = blk
    c["subgroup_chain_orders"] = [blk["order"]] + list(c["subgroup_chain_orders"])


plant("r0f.register_not_supported", [R(R0, "the register SET is the one the HELD dataset supports"),
                                     R(R0, "{}: stabilizer recomputation from the data")], "r0_fold",
      _plant_folded_k2p_on_fold, fragment="blocks_not_supported",
      source="new: a folded_k2p stabilizer block planted on a FOLD-COUNT quartet certificate (relabelled with the lane's own "
             "folded_k2p strings, the subgroup chain extended: consistent on its face) -- lanes.r0 refuses that register for fold counts "
             "and the held data cannot support its tie; the register set is bound to the held dataset, so the block fails by name and "
             "its recount row says why (once verified strict on its internal-consistency rows alone)")
plant("r0f.register_not_supported_nods", [R(R0, "the register set against the certificate's OWN dataset kind")], "r0_fold",
      _plant_folded_k2p_on_fold, verify={"dataset": False}, fragment="blocks_not_supported",
      source="new: the same plant verified WITHOUT the dataset: the certificate's own dataset kind (counts_fold) admits the "
             "folded register alone")
plant("r0.block_deleted", [R(R0, "the register SET is the one the HELD dataset supports")], "r0_n4",
      lambda c, ds: (c["stabilizer"].__setitem__("folded_k2p", None), None)[1], fragment="blocks_missing",
      source="new: the folded_k2p block DELETED from a raw-pattern certificate: every register the held dataset supports "
             "must be present",
      extras=[R(R0, "subgroup_chain_orders == the verified orders",
                "the recorded three-entry chain no longer equals the verified orders of the two remaining blocks")])
plant("r0.requested_deleted", [R(R0, "the requested topology bound")], "r0_n4",
      lambda c, ds: ([b.pop("requested", None) for b in c["stabilizer"].values() if isinstance(b, dict)], None)[1], fragment="blocks_without",
      source="new: every per-register 'requested' verdict DELETED while the certificate's topology stays '12|34' -- a "
             "non-null topology requires a requested verdict in every block")
plant("r0.topology_relabelled", [R(R0, "the requested topology bound")], "r0_n4",
      _set(("topology",), "13|24"), fragment="parsed_key",
      source="new: the certificate's top-level topology relabelled 12|34 -> 13|24 with the requested verdicts untouched")
plant("r0.sr4_recoded_sha", [R(R0, "the R0 verdict binds the SR4-RECODED rows of the provided dataset"),
                             R("_bind_dataset_block", "dataset block (kind, N_used, dropped_columns) is the provided dataset's")], "r0_sr4",
      lambda c, ds: c["dataset"]["recoding"].__setitem__("recoded_sha256", "f" * 64), fragment="recoded_sha256",
      source="new: an R0 certificate of a RECODED request (JC-SR4) names the supplied rows (dataset_sha256) and discloses "
             "the recoding; the verifier recodes the supplied rows itself, binds recoded_sha256 and recomputes every generator on them "
             "-- a wrong recoded sha fails the dataset-block row and the R0 binding row by name")
plant("r0.identity", [R(R0, "engine identity is the R0 general-n stabilizer lane")], "r0_n4",
      lambda c, ds: (c["engine"].__setitem__("sha256", c["engine"]["pinned_cross_check"]["sha256"]),
                     c["engine"].__setitem__("pin", "r0_decidability")),
      fragment="identity", source="new", verify={"dataset": False},
      note="the pinned S_4 engine's sha resolves in the pin table but is not the lane's")
plant("r0.cross_pin", [R(R0, "the pinned S_4 / S_5 decidability engine's identity recorded beside the lane")], "r0_n4",
      _set(("engine", "pinned_cross_check", "sha256"), "0" * 64), fragment="sha256", source="new", verify={"dataset": False})
plant("r0.labels", [R(R0, "model and prior labels are EXACTLY the R0 lane's")], "r0_n6",
      _set(("model",), "GM (general Markov): forced ties hold for GM too"), fragment="model", source="V33 (h) model relabelled to GM",
      verify={"dataset": False})
plant("r0.action", [R(R0, "action convention is EXACTLY the lane's ACTION_CONVENTION")], "r0_n6",
      _set(("action_convention",), "sigma[i] is the row that row i becomes"), source="V33 (h) action convention inverted",
      verify={"dataset": False})
plant("r0.generators", [R(R0, "{}: generators are non-identity permutations of 0..{}")], "r0_n6",
      lambda c, ds: c["stabilizer"]["raw"]["generators"].__setitem__(0, [0, 0, 2, 3, 4, 5]), source="new",
      verify={"dataset": False},
      extras=[R(R0, "subgroup_chain_orders == the verified orders", "the raw register drops out of the verified chain")])
def _chain_swap(c, ds):
    from .lanes import r0_general as G
    b = c["stabilizer"]["raw"]
    b["chain_orbit_sizes"] = list(reversed(b["chain_orbit_sizes"]))
    b["order_identity"] = G.order_identity_text(b["chain_orbit_sizes"], b["order"])


def r0_relabel_n_taxa(c, n):
    """The R0 certificate relabelled to n taxa with the two S_n generators
    (an n-cycle and a transposition) in every register block, the
    requested orbit and the topology dropped: only the verifier's cost
    ceiling stands between the certificate and a Schreier-Sims chain at n
    (gate V33 holds a call sentinel on the chain routine to 0 calls)."""
    c["n_taxa"] = n
    c["taxa"] = [f"t{i}" for i in range(n)]
    c["topology"] = None
    cyc = [(i + 1) % n for i in range(n)]
    tr = [1, 0] + list(range(2, n))
    for b in c["stabilizer"].values():
        if isinstance(b, dict):
            b["generators"] = [cyc, tr]
            b["requested"] = None
    return c


def _r0_generators_over(c, ds):
    """The raw register's generator list padded (with copies of its first
    entry) to n(n-1)/2 + 1 entries: above the lane's own maximum."""
    n = c["n_taxa"]
    b = c["stabilizer"]["raw"]
    b["generators"] = list(b["generators"]) + [list(b["generators"][0])] * (n * (n - 1) // 2 + 1 - len(b["generators"]))


plant("r0.n_taxa_ceiling", [R(R0, "R0 cost ceiling BEFORE any recomputation")], "r0_n4",
      lambda c, ds: r0_relabel_n_taxa(c, 160), verify={"dataset": False}, fragment="R0_N_TAXA_MAX",
      source="new: n_taxa 160 with S_160 generators refused BY NAME before any Schreier-Sims chain is built (gate V33 holds the call sentinel)")
plant("r0.generator_ceiling", [R(R0, "R0 cost ceiling BEFORE any recomputation")], "r0_n8",
      _r0_generators_over, verify={"dataset": False}, fragment="generators_max",
      source="new: a register's generator list above the lane's own maximum n(n-1)/2 refused BY NAME before any chain is built")
plant("r0.chain", [R(R0, "{}: chain orbit sizes == an independent Schreier-Sims chain")], "r0_n8",
      _chain_swap, fragment="recomputed", source="V33 (h) chain_orbit_sizes reversed", verify={"dataset": False},
      note="the group order is held to the product of the RECOMPUTED chain only, so a chain that fails its row "
           "refuses the closure-order and identity-text rows beside it (never a product built from the claimed list)",
      extras=[R(R0, "{}: group closure of the generators has the claimed order", "the order is held to the product of the recomputed chain, and the chain row failed"),
              R(R0, "{}: order identity text is EXACTLY the lane's", "the identity text is built from the recomputed chain, and the closure row failed"),
              R(R0, "subgroup_chain_orders == the verified orders", "the verified orders rest on the closure rows, and one failed")])
plant("r0.order", [R(R0, "{}: group closure of the generators has the claimed order"),
                   R(R0, "{}: order identity text is EXACTLY the lane's")], "r0_n8",
      lambda c, ds: c["stabilizer"]["folded"].__setitem__("order", c["stabilizer"]["folded"]["order"] + 2),
      fragment="closure", source="V9 (R0 stabilizer-order tamper) / V33 (h) order edit", verify={"dataset": False},
      note="the order-identity text names the order, so it fails beside the closure row",
      extras=[R(R0, "subgroup_chain_orders == the verified orders", "the recorded chain orders no longer equal the verified ones")])
plant("r0.order_text", [R(R0, "{}: order identity text is EXACTLY the lane's")], "r0_n8",
      _set(("stabilizer", "raw", "order_identity"), "|G| = 1"), source="V33 (h) order_identity text", verify={"dataset": False})
plant("r0.elements_flag", [R(R0, "{}: elements listed iff order <= ELEMENT_LIST_MAX")], "r0_n6",
      _set(("stabilizer", "raw", "elements_listed"), False), source="new", verify={"dataset": False})
plant("r0.elements", [R(R0, "{}: listed elements == the closure of the generators")], "r0_n6",
      lambda c, ds: c["stabilizer"]["raw"]["nontrivial"].append([1, 2, 3, 4, 5, 0]), source="V33 (h) brute-force disagreement",
      verify={"dataset": False})
plant("r0.register_labels", [R(R0, "{}: base group, register statement and invariant description are EXACTLY the lane's")], "r0_n6",
      _set(("stabilizer", "folded", "register_statement"), "forced ties hold under ANY model"), source="V33 (h) register_statement relabelled",
      verify={"dataset": False})
plant("r0.invariant", [R(R0, "{}: invariant classes partition the taxa and every generator maps each class onto itself")], "r0_n6",
      lambda c, ds: c["stabilizer"]["raw"]["invariant"].__setitem__("classes", [[t] for t in c["taxa"]]),
      source="V33 (h) invariant classes -> singletons", verify={"dataset": False})


def _r0_subgroup_break(c, ds):
    # the raw register's generators rewritten to a permutation outside the folded group
    b = c["stabilizer"]["raw"]
    b["generators"] = [[1, 0, 2, 3, 4, 5, 6, 7]]


def _folded_trivial(c, ds):
    """The folded (coarsest) register rewritten to the trivial group
    consistently: the raw generators no longer lie in it."""
    from .lanes import r0_general as G
    n = c["n_taxa"]
    b = c["stabilizer"]["folded"]
    b["generators"], b["nontrivial"], b["order"] = [], [], 1
    b["chain_orbit_sizes"] = [1] * n
    b["order_identity"] = G.order_identity_text(b["chain_orbit_sizes"], 1)
    b["elements_listed"], b["elements_note"] = True, None


plant("r0.subgroup", [R(R0, "subgroup chain: {} generators lie in the {} group")], "r0_n6",
      _folded_trivial, verify={"dataset": False}, fragment="", source="new",
      extras=[R(R0, "subgroup_chain_orders == the verified orders", "the verified folded order is one"),
              R(R0, "{}: every listed orbit is exactly the closure of its first member", "the listed folded orbits are the honest group's"),
              R(R0, "{}: orbits cover all {} topologies exactly once", "the folded orbit rows no longer cover"),
              R(R0, "{}: orbit-stabilizer identity per orbit checked as ARITHMETIC", "the identity rows read the honest order"),
              R(R0, "{}: |Stab_G(T)| RECOUNTED over the group enumerated from the generators", "the recount runs over the trivial group"),
              R(R0, "{}: requested orbit's orbit-stabilizer identity checked as ARITHMETIC", "the identity reads the honest order"),
              R(R0, "{}: requested orbit's |Stab_G(T)| RECOUNTED", "the recount runs over the trivial group")])
plant("r0.chain_orders", [R(R0, "subgroup_chain_orders == the verified orders")], "r0_n8",
      _set(("subgroup_chain_orders",), [1, 1, 1]), source="V33 (h) subgroup_chain_orders", verify={"dataset": False})
plant("r0.n_topologies", [R(R0, "n_topologies == (2n-5)!! = {}")], "r0_n6",
      _set(("n_topologies",), 1), source="new", verify={"dataset": False})


def _bad_orbit(c, ds):
    b = c["stabilizer"]["folded"]
    b["orbits"][0].append(b["orbits"][1].pop())
    if not b["orbits"][1]:
        b["orbits"].pop(1)
        b["n_orbits"] -= 1


plant("r0.orbit", [R(R0, "{}: every listed orbit is exactly the closure of its first member"),
                   R(R0, "{}: orbits cover all {} topologies exactly once")], "r0_n6",
      _bad_orbit, fragment="closure", source="V33 (h) orbit that is not an orbit", verify={"dataset": False},
      note="a topology moved between orbits breaks the closure and the cover at once",
      extras=[R(R0, "{}: orbit-stabilizer identity per orbit checked as ARITHMETIC", "the moved topology changes the orbit sizes the identity reads"),
              R(R0, "{}: |Stab_G(T)| RECOUNTED over the group enumerated from the generators", "the recount reads the same rows")])
plant("r0.cover_flag", [R(R0, "{}: orbits cover all {} topologies exactly once")], "r0_n6",
      _set(("stabilizer", "raw", "orbit_sizes_sum_to_total"), False), source="V33 (h) orbit_sizes_sum_to_total", verify={"dataset": False})
plant("r0.arith", [R(R0, "{}: orbit-stabilizer identity per orbit checked as ARITHMETIC")], "r0_n7i",
      _set(("stabilizer", "raw", "orbit_stabilizer_identity", 0, "product"), 1), source="V33 (i) product field edited",
      verify={"dataset": False})
plant("r0.recount", [R(R0, "{}: |Stab_G(T)| RECOUNTED over the group enumerated from the generators"),
                     R(R0, "{}: orbit-stabilizer identity per orbit checked as ARITHMETIC")], "r0_n7i",
      _set(("stabilizer", "raw", "orbit_stabilizer_identity", 0, "topology_stabilizer_order"), 999999),
      source="V33 (h) topology_stabilizer_order lie", verify={"dataset": False},
      note="the arithmetic leg fails on the same row, independently")
plant("r0.forced_pairs", [R(R0, "{}: forced pairs == exactly the within-orbit pairs")], "r0_n4",
      lambda c, ds: c["stabilizer"]["folded"]["forced_ties"].append(["12|34", "13|24"]) if ["12|34", "13|24"] not in c["stabilizer"]["folded"]["forced_ties"] else c["stabilizer"]["folded"]["forced_ties"].pop(),
      source="V33 (h) forced pair across orbits", verify={"dataset": False})
plant("r0.pairs_note", [R(R0, "{}: forced pairs not listed beyond five taxa")], "r0_n6",
      _set(("stabilizer", "raw", "forced_ties_note"), "not listed"), source="new", verify={"dataset": False})
plant("r0.full_set", [R(R0, "{}: full topology set refused by name beyond n = {}")], "r0_n8",
      _set(("stabilizer", "raw", "orbit_enumeration"), "refused"), source="new", verify={"dataset": False})
plant("r0.bound", [R(R0, "{}: requested orbit refused by name with the proven lower bound")], "r0_n9",
      lambda c, ds: (c["stabilizer"]["raw"]["requested"].__setitem__("orbit_size_at_least", 1),
                     c["stabilizer"]["raw"]["requested"].__setitem__("refused", "refused: made-up reason")),
      fragment="recomputed", source="V33 (h) refused orbit's lower bound edited", verify={"dataset": False})
plant("r0.cap", [R(R0, "{}: requested orbit refused by name past ORBIT_MAX")], "r0_n9_cap",
      _set(("stabilizer", "raw", "requested", "refused"), "refused: made-up reason"), source="new",
      verify={"dataset": False},
      note="the closure of the requested orbit is re-run to the cap on every register")
plant("r0.requested_orbit", [R(R0, "{}: requested topology's orbit == its closure under the generators"),
                             R(R0, "{}: requested orbit's orbit-stabilizer identity checked as ARITHMETIC")], "r0_n8",
      lambda c, ds: (c["stabilizer"]["folded"]["requested"]["orbit"].pop(),
                     c["stabilizer"]["folded"]["requested"].__setitem__("orbit_size", c["stabilizer"]["folded"]["requested"]["orbit_size"] - 1)),
      source="V33 (h) requested orbit edit", verify={"dataset": False},
      note="a member dropped changes the size the arithmetic and the recount rows read")
plant("r0.requested_arith", [R(R0, "{}: requested orbit's orbit-stabilizer identity checked as ARITHMETIC"),
                             R(R0, "{}: requested orbit's |Stab_G(T)| RECOUNTED")], "r0_n8",
      _set(("stabilizer", "folded", "requested", "orbit_stabilizer_identity", "topology_stabilizer_order"), 999999),
      source="V33 (h) requested orbit's topology_stabilizer_order lie", verify={"dataset": False},
      note="the arithmetic and the recount read the same lied row, independently")
plant("r0.tie_witness", [R(R0, "forced tie: the witness is a permutation IN the tie register's group")], "r0_tie",
      _set(("forced_tie", "witness"), [0, 1, 2, 3]), source="V33 (h) forced-tie witness edited to the identity",
      verify={"dataset": False},
      extras=[R(R0, "forced tie: the register statement and the witness statement are EXACTLY the lane's", "the witness statement names the witness")])
plant("r0.tie_statement", [R(R0, "forced tie: the register statement and the witness statement are EXACTLY the lane's")], "r0_tie",
      _set(("forced_tie", "statement"), "tied"), source="new", verify={"dataset": False})
plant("r0.tie_fence", [R(R0, "forced tie: the tie register is one the compared model admits")], "r0_tie",
      _set(("forced_tie", "model_compared"), "GM"), source="V33 (h) model_compared -> GM", verify={"dataset": False})
plant("r0.cross_check", [R(R0, "cross_check: at n = 4, 5 the pinned engine's agreement is recorded")], "r0_n4",
      _set(("cross_check", "agrees"), False), source="V33 (h) cross_check.agrees -> False", verify={"dataset": False})


def _lie_generator(c, ds, j=2):
    """Every register's block rewritten to the group <(0 j)> consistently
    (the R0 gate's own plant): a structural lie the recount refutes."""
    from .lanes import r0_general as G
    n = c["n_taxa"]
    bad = list(range(n))
    bad[0], bad[j] = j, 0
    for r in ("raw", "folded_k2p", "folded"):
        b = c["stabilizer"].get(r)
        if not b:
            continue
        b["generators"] = [bad]
        b["nontrivial"] = [bad]
        b["order"] = 2
        b["chain_orbit_sizes"] = G.chain_orbit_sizes([tuple(bad)], n)
        b["order_identity"] = G.order_identity_text(b["chain_orbit_sizes"], 2)
        b["elements_listed"] = True
        b["elements_note"] = None
    c["subgroup_chain_orders"] = [2] * len([r for r in ("raw", "folded_k2p", "folded") if c["stabilizer"].get(r)])


plant("r0.generator_lie", [R(R0, "{}: every generator fixes the pattern-class multiset"),
                           R(R0, "{}: brute-force stabilizer over S_{}")], "r0_n6",
      _lie_generator, fragment="independent recount", source="V33 (h) generator that does not fix the data",
      note="the group <(0 2)> is consistent as an object; the recount and the brute force refute it",
      extras=[R(R0, "{}: invariant classes partition the taxa and every generator maps each class onto itself", "the planted generator moves taxa across the recorded classes"),
              R(R0, "{}: every listed orbit is exactly the closure of its first member", "the listed orbits are the honest group's, not the planted one's"),
              R(R0, "{}: orbits cover all {} topologies exactly once", "the orbit rows no longer cover under the planted generator"),
              R(R0, "{}: requested topology's orbit == its closure under the generators", "the requested orbit is the honest group's"),
              R(R0, "{}: requested orbit's |Stab_G(T)| RECOUNTED", "the recount runs over the planted group")])
plant("r0.invariant_data", [R(R0, "{}: invariant classes == the recomputed row invariants' partition"),
                            R(R0, "{}: invariant classes partition the taxa and every generator maps each class onto itself")], "r0_n6",
      lambda c, ds: c["stabilizer"]["raw"]["invariant"].__setitem__("classes", [[t] for t in c["taxa"]]),
      source="V33 (h) invariant classes -> singletons (with the dataset)",
      note="the singleton partition is not the recomputed one and the generators do not map it onto itself")
plant("r0.fresh_search", [R(R0, "{}: every generator fixes the pattern-class multiset"),
                          R(R0, "{}: fresh stabilizer search agrees in order ({})")], "r0_n7s",
      lambda c, ds: _lie_generator(c, ds, j=3), fragment="independent recount", source="V33 (h) generator that does not fix the data, at n = 7",
      note="at n = 7 the fresh search (never the brute force) refutes the planted group",
      extras=[R(R0, "{}: invariant classes partition the taxa and every generator maps each class onto itself", "the planted generator moves taxa across the recorded classes"),
              R(R0, "{}: every listed orbit is exactly the closure of its first member", "the listed orbits are the honest group's, not the planted one's"),
              R(R0, "{}: orbits cover all {} topologies exactly once", "the orbit rows no longer cover under the planted generator")])
plant("r0.tie_data", [R(R0, "forced tie: the witness fixes the tie register's pattern-class multiset")], "r0_tie",
      lambda c, ds: (c["forced_tie"].__setitem__("register", "raw"),
                     c["forced_tie"].__setitem__("witness", [1, 0, 3, 2]),
                     c["forced_tie"].__setitem__("witness_statement",
                                                 __import__("phyloexact.lanes.r0_general", fromlist=["x"]).witness_statement_text(
                                                     "raw", (1, 0, 3, 2), c["forced_tie"]["topologies"][0], c["forced_tie"]["topologies"][1]))),
      source="V33 (h) witness in the group not fixing the data",
      extras=[R(R0, "forced tie: the witness is a permutation IN the tie register's group", "the D4 witness is not in the raw group of this dataset")])
plant("r0.pinned_rerun", [R(R0, "pinned brute-force engine (S_4 / S_5) re-run")], "r0_n4",
      _set(("cross_check", "differences"), ["planted"]), source="new",
      extras=[R(R0, "cross_check: at n = 4, 5 the pinned engine's agreement is recorded", "the recorded block is read by both rows")])


# ====================================================================
# the plants: the compounds (comparison, topology sum, grade, adequacy,
# prior predictive, PAIL)
# ====================================================================
CMP = "_verify_compare"
LEG = "_leg_report"
AGG = R(LEG, "{} verifies ({} checks, {} skipped)", "the aggregate row of the leg whose field was planted")


def AGG_FOR(why):
    """The leg's aggregate row as an EXTRA with a specific reason."""
    return R(LEG, "{} verifies ({} checks, {} skipped)", why)

plant("cmp.dataset_sha", [R(CMP, "dataset_sha256 identical across compound and both sub-certificates")], "cmp_r1",
      _set(("dataset_sha256",), "f" * 64), verify={"dataset": False}, source="V11 / new",
      extras=[R("_bind_one_rowset", "{}ONE row set across the compound's legs", "the compound's dataset_sha256 is held to the legs' one row set too")])
plant("cmp.topology", [R(CMP, "topology identical across compound and both sub-certificates")], "cmp_r1",
      _set(("topology",), "13|24"), verify={"dataset": False}, source="new")
plant("cmp.log_bf_kind", [R(CMP, "comparison.log_bf_kind (what the headline is")], "cmp_r3",
      lambda c, ds: c["comparison"].__setitem__("log_bf_kind", "exact: the ln of the exact proper-prior Bayes factor (bayes_factor_A_over_B)"),
      verify={"dataset": False}, source="new", note="an R3/R3 point view relabelled 'exact'")
plant("cmp.register", [R(CMP, "claim-register law (claim == weaker sub-register")], "cmp_r3",
      lambda c, ds: (c.__setitem__("register", "R1"), c["comparison"].__setitem__("claim_register", "R1")),
      verify={"dataset": False}, fragment="claim", source="V11 (register upgrade)")
plant("cmp.ratio_claimed", [R(CMP, "exact ratio recheck")], "cmp_r3",
      lambda c, ds: c["comparison"].__setitem__("evidence_ratio_A_over_B", {"num": "1", "den": "1"}),
      verify={"dataset": False}, fragment="only R1/R1 may claim one", source="new")
plant("cmp.ratio", [R(CMP, "exact ratio recheck (Fraction arithmetic from the sub-certificates' own num/den; the Bayes factor")], "cmp_r1",
      _bump_num(("comparison", "evidence_ratio_A_over_B")), verify={"dataset": False}, source="V11 (BF tamper)")
plant("cmp.log_bf", [R(CMP, "log BF float view consistent with the exact fraction"),
                     R(CMP, "comparison.log_bf_A_over_B BOUND to the legs on every compound")], "cmp_r1",
      lambda c, ds: c["comparison"].__setitem__("log_bf_A_over_B", float(c["comparison"]["log_bf_A_over_B"]) + 1e-3),
      verify={"dataset": False}, source="new",
      note="the R1/R1 headline is bound twice: the float view of the carried fraction and the every-compound binding on the recomputed volumes")
plant("cmp.log_bf_5e-10", [R(CMP, "log BF float view consistent with the exact fraction"),
                           R(CMP, "comparison.log_bf_A_over_B BOUND to the legs on every compound")], "cmp_r1",
      lambda c, ds: c["comparison"].__setitem__("log_bf_A_over_B", float(c["comparison"]["log_bf_A_over_B"]) + 5e-10),
      verify={"dataset": False}, source="new: tolerance 0 on the float view -- a shift inside the retired 1e-9 band")
plant("cmp.withheld", [R(CMP, "exact-ratio-withheld law")], "cmp_r1",
      lambda c, ds: (c["comparison"].__setitem__("bayes_factor_A_over_B", None),
                     c["comparison"].__setitem__("evidence_ratio_A_over_B", None)),
      verify={"dataset": False}, fragment="withheld", source="new: an R1/R1 comparison withholding both exact fractions",
      twin={R(CMP, "exact-ratio-withheld law"): "cmp_r3"})
plant("cmp.withheld_log_bf", [R(CMP, "exact-ratio-withheld law"),
                              R(CMP, "comparison.log_bf_A_over_B BOUND to the legs on every compound")], "cmp_r1",
      lambda c, ds: (c["comparison"].__setitem__("bayes_factor_A_over_B", None),
                     c["comparison"].__setitem__("evidence_ratio_A_over_B", None),
                     c["comparison"].__setitem__("log_bf_A_over_B", float(c["comparison"]["log_bf_A_over_B"]) + 5.0)),
      verify={"dataset": False}, fragment="withheld",
      source="new: the forged headline behind the withheld fractions -- the log BF is bound to the legs' exact values on the recomputed volumes whether or not the fraction is carried",
      twin={R(CMP, "exact-ratio-withheld law"): "cmp_r3"})
for _fx, _tag, _needs in (("cmp_r3", "R3/R3", ()), ("cmp_mixed", "mixed R1/R3", ()), ("cmp_r2", "stage-1 R2/R2", ("flint",)),
                          ("cmp_r3_beta", "R3/R3 under a caller's Beta prior (the K2P lane's Lebesgue mass carried on side A)", ()),
                          ("cmp_r3_beta_rev", "R3/R3 under a caller's Beta prior (the Lebesgue leg on side B)", ()),
                          ("cmp_r2_zoo", "zoo v3 R2 / stage-1 R2 (a structured prior)", ("flint",)),
                          ("cmp_r2_free", "free-kappa R2-one-sided / stage-1 R2 (a structured prior)", ("flint",))):
    plant(f"cmp.log_bf_{_fx}", [R(CMP, "comparison.log_bf_A_over_B BOUND to the legs on every compound")], _fx,
          lambda c, ds: c["comparison"].__setitem__("log_bf_A_over_B", float(c["comparison"]["log_bf_A_over_B"]) + 5.0),
          verify={"dataset": False}, fragment="recomputed",
          source=f"new: the headline log BF of a {_tag} compound shifted by +5 nats (no exact fraction: the legs' own views bind it)")
plant("cmp.volume_structured", [R(CMP, "comparison.A/B.prior_volume_total == the volume bound to each leg's pinned prior")], "cmp_r2_zoo",
      lambda c, ds: c["comparison"]["A"].__setitem__("prior_volume_total", "2"), verify={"dataset": False}, fragment="resolved",
      source="new: the zoo leg's STRUCTURED prior resolved to volume 1 by its type, never a table key",
      extras=[R(CMP, "BF enclosure endpoints recomputed from the sub-enclosures (exact; the prior volumes", "the interval identity is not recomputed on an unbound volume (the volume row names why)"),
              R(CMP, "comparison.log_bf_A_over_B BOUND to the legs on every compound", "the proper-prior log BF is not recomputed on an unbound volume (the volume row names why; the headline law divides the volumes out on every compound)")])
plant("cmp.bf_interval", [R(CMP, "BF enclosure endpoints recomputed from the sub-enclosures (exact; the prior volumes")], "cmp_r2",
      _bump_num(("comparison", "bf_interval_A_over_B", "hi")), verify={"dataset": False}, source="new")
plant("cmp.bf_interval_withheld", [R(CMP, "BF-interval-withheld law")], "cmp_r2",
      lambda c, ds: c["comparison"].__setitem__("bf_interval_A_over_B", None), verify={"dataset": False}, fragment="withheld",
      source="new: an R2/R2 comparison of two-sided legs withholding its BF interval -- a shape no lane emits, once admitted with the claim register left R2",
      twin={R(CMP, "BF-interval-withheld law"): "cmp_r3"})
plant("cmp.bf_interval_deleted", [R(CMP, "BF-interval-withheld law")], "cmp_r2",
      lambda c, ds: (c["comparison"].pop("bf_interval_A_over_B", None), None)[1], verify={"dataset": False}, fragment="withheld",
      source="new: the same with the key deleted",
      twin={R(CMP, "BF-interval-withheld law"): "cmp_r3"})
plant("cmp.prior_note", [R(CMP, "comparison.prior_note is the ONE statement of the headline law")], "cmp_r1",
      lambda c, ds: c["comparison"].__setitem__("prior_note", "the raw pinned-prior evidence ratio (no prior volume divided out)"),
      verify={"dataset": False}, fragment="prior_note",
      source="new: the compound's reader-facing statement of the headline law reworded with every number untouched (once verified ok=True in every mode: the note was never read)")
plant("cmp.error_note_graded_claim", [R("_error_bound_disclosure", "{}no certificate claim contradicts the verifier's error-bound fact")], "cmp_r1",
      lambda c, ds: c["comparison"].__setitem__("error_note", "Graded: error bound 0.02 nats on the log BF"), verify={"dataset": False},
      fragment="graded",
      source="new: an error_note of the GRADED claim family (any case) -- not the one shape a lane emits, and a contradiction of the note's purpose: fails by name")
plant("cmp.error_note_contradiction", [R("_error_bound_disclosure", "{}no certificate claim contradicts the verifier's error-bound fact")], "cmp_r1",
      lambda c, ds: c["comparison"].__setitem__("error_note", "ungraded: A -- the log BF carries no error bound"), verify={"dataset": False},
      fragment="no leg of this compound is ungraded",
      source="new (SPEC 'Verifier-stated disclosures'): the error-bound fact (which legs are ungraded) is the VERIFIER's "
             "own row on every compound; an 'ungraded:' error_note planted on an R1/R1 comparison CONTRADICTS it and fails by name "
             "-- a note dropped from an ungraded R3/R3 comparison is NOT a failure (the verifier's row states 'NO error bound')")
plant("cmp.prior_note_deleted", [R(CMP, "comparison.prior_note is the ONE statement of the headline law")], "cmp_r3",
      lambda c, ds: (c["comparison"].pop("prior_note", None), None)[1], verify={"dataset": False}, fragment="prior_note",
      source="new: the same with the note deleted, on the R3/R3 compound")
plant("cmp.volume", [R(CMP, "comparison.A/B.prior_volume_total == the volume bound to each leg's pinned prior")], "cmp_r3",
      lambda c, ds: c["comparison"]["A"].__setitem__("prior_volume_total", "2"), verify={"dataset": False},
      source="V11 (g) volume relabelled", note="the Bayes-factor identities are rebuilt on the RECOMPUTED volumes; the log-BF row flips beside the volume row because its recomputation needs the bound volumes",
      extras=[R(CMP, "comparison.log_bf_A_over_B BOUND to the legs on every compound", "the proper-prior log BF is not recomputed on an unbound volume (the volume row names why; the headline law divides the volumes out on every compound)")])

# ---- ONE row set across a compound's legs (verify._bind_one_rowset),
# the grade's theorem-grade sign row, and the binder's SHAPE law WITHOUT the
# dataset (the values NOT BOUND by a named skip, the shape held)
ORS = "_bind_one_rowset"
ORS_ROW = "{}ONE row set across the compound's legs"


def _plant_leg_recoding(leg):
    leg["dataset"]["recoding"] = {"scheme": "SR4", "recoded_sha256": "0" * 64}


plant("cmp.one_rowset_taxa", [R(ORS, ORS_ROW)], "cmp_r1",
      lambda c, ds: c.__setitem__("taxa", [c["taxa"][1], c["taxa"][0]] + list(c["taxa"][2:])), verify={"dataset": False}, fragment="compound_taxa",
      source="new: the model comparison's OWN taxa reordered (legs honest) -- the compound's taxa are the legs' (once free text)")
plant("cmp.one_rowset_recoding", [R(ORS, ORS_ROW)], "cmp_r1",
      lambda c, ds: _plant_leg_recoding(c["sub_certificates"]["A"]), verify={"dataset": False}, fragment="recoding",
      source="new: a recoding sub-block planted on leg A (a 'recoded' leg beside a raw leg: two row sets) -- refused by name; "
             "the leg's own shape law refuses the sub-block under its unrecoded label too",
      extras=[R("_leg_report", "{} verifies ({} checks, {} skipped)", "the leg's shape law (a recoding sub-block under an unrecoded model) fails inside leg A's report")])
def _honest_jc69_leg(ds, topology):
    """The HONEST JC69 R1 certificate of the SAME supplied rows for ``topology``
    (the raw reading of the amino-acid rows: the caller DECLARES them
    nucleotide -- the only way a nucleotide model reads such letters -- and
    the non-ACGT columns drop) -- individually honest, its label naming NO
    recoding, its dataset sha the same rows'."""
    from .evidence import evidence
    from .dataset import Dataset
    ds_n = Dataset.from_rows(list(ds.rows.items()), alphabet="nucleotide")
    return evidence(ds_n, topology, "JC69", register="R1").certificate


def _splice_cmp_mixed(c, ds):
    """The mixed-recoding object built by SPLICE (the producers refuse it by name): leg B
    of an honest JC-SR4 / JC-SR4 comparison replaced by the honest JC69 leg
    of the same rows, and the compound's own arithmetic REBUILT exactly from
    the two legs (ratio, Bayes factor on the JC priors' unit volumes, the log
    view, the B labels, the order text, the compound's model text) -- every
    row but the one-row-set law and the compound's own dataset block (which
    can describe only ONE of the two row sets) reads consistent numbers."""
    import math
    from fractions import Fraction as _F
    legB = _honest_jc69_leg(ds, "12|34")
    c["sub_certificates"]["B"] = legB
    ZA = _F(int(c["sub_certificates"]["A"]["value"]["num"]), int(c["sub_certificates"]["A"]["value"]["den"]))
    ZB = _F(int(legB["value"]["num"]), int(legB["value"]["den"]))
    q = ZA / ZB
    comp = c["comparison"]
    comp["B"] = {"model": legB["model"], "register": "R1", "prior_volume_total": {"num": "1", "den": "1"}}
    comp["order"] = "BF = evidence[A=JC-SR4] : evidence[B=JC69]"
    comp["evidence_ratio_A_over_B"] = {"num": str(q.numerator), "den": str(q.denominator)}
    comp["bayes_factor_A_over_B"] = {"num": str(q.numerator), "den": str(q.denominator)}
    comp["log_bf_A_over_B"] = math.log(q.numerator) - math.log(q.denominator)
    c["model"] = "JC-SR4 vs JC69 (model comparison)"


def _splice_sum_mixed(c, ds, block_key):
    """A topology sum's / PAIL marginal's 13|24 leg replaced by the honest
    JC69 leg of the same rows and every number of the summary REBUILT exactly
    from the three legs (Z_total / Zbar, the posteriors, the winner, the log
    views, the margin) -- the one-row-set law, the compound's model-identity
    row and its own dataset block are the rows the object itself contradicts."""
    import math
    from fractions import Fraction as _F
    leg = _honest_jc69_leg(ds, "13|24")
    c["sub_certificates"]["13|24"] = leg
    blk = c[block_key]
    Z = {}
    for t in ("12|34", "13|24", "14|23"):
        lc = c["sub_certificates"][t]
        Z[t] = _F(int(lc["value"]["num"]), int(lc["value"]["den"]))
        pt = blk["per_topology"][t]
        pt["value"] = {"num": str(Z[t].numerator), "den": str(Z[t].denominator)}
        pt["logZ"] = math.log(Z[t].numerator) - math.log(Z[t].denominator)
    tot = sum(Z.values(), _F(0)) / 3
    order = ("12|34", "13|24", "14|23")
    winner = max(order, key=lambda t: (Z[t], -order.index(t)))
    if block_key == "summary":
        for t in order:
            post = (Z[t] / 3) / tot
            blk["per_topology"][t]["posterior"] = f"{post.numerator}/{post.denominator}"
        blk["Z_total"] = f"{tot.numerator}/{tot.denominator}"
        blk["ln_Z_total"] = math.log(tot.numerator) - math.log(tot.denominator)
        blk["winner"] = winner
    else:
        blk["Zbar"] = {"num": str(tot.numerator), "den": str(tot.denominator)}
        blk["ln_Zbar"] = math.log(tot.numerator) - math.log(tot.denominator)
        blk["Zbar_normalized"] = dict(blk["Zbar"])
        blk["ln_Zbar_normalized"] = blk["ln_Zbar"]
        blk["winner"] = winner
        lz = sorted((math.log(Z[t].numerator) - math.log(Z[t].denominator) for t in order), reverse=True)
        blk["top_margin"] = lz[0] - lz[1]
        blk["forced_tie_all3"] = (Z["12|34"] == Z["13|24"] == Z["14|23"])


plant("cmpsr4.mixed_recoding_splice", [R(ORS, ORS_ROW)], "cmp_r1_sr4", _splice_cmp_mixed, verify={"dataset": False},
      fragment="recoding",
      extras=[R("_bind_dataset_block", "dataset block (kind, N_used, dropped_columns) is",
                "the compound's own dataset block describes ONE row set (the recoded rows) and the spliced JC69 leg binds the other: the "
                "block cannot match both legs -- the object itself, named a second time"),
              R("_verify_compare", "dataset_sha256 identical across compound and both sub-certificates", "the spliced JC69 leg read the SAME amino-acid rows under the nucleotide alphabet and its dataset_sha256 is the bare form, while the JC-SR4 certificates' hash carries the protein reading's alphabet line (SPEC, THE DATASET HASH): two readings of one file are two datasets by hash too")],
      source="new (the mixed-recoding object as a SHIPPED twin, built by splice): an honest JC-SR4 leg and an honest JC69 leg of the SAME amino-acid "
             "rows (two individually honest certificates whose labels name DIFFERENT recodings) spliced into one comparison with its "
             "ratio / Bayes factor / log view / labels REBUILT consistently from the legs -- the one-row-set law fails it by name "
             "(the legs' recodings differ), with or without the dataset")
plant("tsumsr4.mixed_recoding_splice", [R(ORS, ORS_ROW)], "tsum_r1_sr4",
      lambda c, ds: _splice_sum_mixed(c, ds, "summary"), verify={"dataset": False}, fragment="recoding",
      extras=[R("_bind_dataset_block", "dataset block (kind, N_used, dropped_columns) is",
                "the compound's own dataset block describes the recoded rows; the spliced JC69 leg binds the raw reading"),
              R("_verify_topology_sum", "model identical across legs and compound",
                "the spliced leg's label is JC69, the sum's JC-SR4: the object's two labels, named by the model-identity row too"),
              R("_verify_topology_sum", "dataset_sha256 identical across compound and every leg", "the spliced JC69 leg read the SAME amino-acid rows under the nucleotide alphabet and its dataset_sha256 is the bare form, while the JC-SR4 certificates' hash carries the protein reading's alphabet line (SPEC, THE DATASET HASH): two readings of one file are two datasets by hash too")],
      source="new (the mixed-recoding object as a SHIPPED twin, built by splice): the honest JC69 R1 leg of the same amino-acid rows spliced into an "
             "honest JC-SR4 topology sum in place of its 13|24 leg, every summary number (Z_total, posteriors, log views, winner) REBUILT "
             "exactly from the three legs -- the one-row-set law fails by name")
plant("pailsr4.mixed_recoding_splice", [R(ORS, ORS_ROW)], "pail_r1_sr4",
      lambda c, ds: _splice_sum_mixed(c, ds, "marginal"), verify={"dataset": False}, fragment="recoding",
      extras=[R("_bind_dataset_block", "dataset block (kind, N_used, dropped_columns) is",
                "the compound's own dataset block describes the recoded rows; the spliced JC69 leg binds the raw reading"),
              R("_pail_marginal_core", "{}model identical across the legs and the compound",
                "the spliced leg's label is JC69, the marginal's JC-SR4: the object's two labels"),
              R("_pail_marginal_core", "{}dataset_sha256 identical across the compound and every leg", "the spliced JC69 leg read the SAME amino-acid rows under the nucleotide alphabet and its dataset_sha256 is the bare form, while the JC-SR4 certificates' hash carries the protein reading's alphabet line (SPEC, THE DATASET HASH): two readings of one file are two datasets by hash too")],
      source="new (the mixed-recoding object as a SHIPPED twin, built by splice): the honest JC69 R1 leg of the same amino-acid rows spliced into an "
             "honest JC-SR4 PAIL marginal in place of its 13|24 leg, every marginal number REBUILT exactly from the legs -- the "
             "one-row-set law fails by name")
plant("cmp.one_rowset_n_used", [R(ORS, ORS_ROW)], "cmp_r1",
      lambda c, ds: c["sub_certificates"]["B"]["dataset"].__setitem__("N_used", c["sub_certificates"]["B"]["dataset"]["N_used"] + 1),
      verify={"dataset": False}, fragment="N_used",
      source="new: leg B's N_used differs from leg A's -- the legs bind different row counts: refused by name (values NOT BOUND "
             "without the dataset, the cross-leg equality still held)",
      extras=[R("_leg_report", "{} verifies ({} checks, {} skipped)", "leg B's own engine-stats N no longer matches its block inside the leg's report")])
plant("ts.one_rowset_recoding", [R(ORS, ORS_ROW)], "tsum_r1",
      lambda c, ds: _plant_leg_recoding(c["sub_certificates"]["13|24"]), verify={"dataset": False}, fragment="recoding",
      source="new: a recoding sub-block planted on one topology leg of a topology sum",
      extras=[R("_leg_report", "{} verifies ({} checks, {} skipped)", "the leg's shape law fails inside the 13|24 leg's report")])
plant("grade.one_rowset_recoded_model", [R(ORS, ORS_ROW)], "grade_r1",
      lambda c, ds: (c["sub_certificates"]["model"].__setitem__("model", "JC-SR4"),
                     c["sub_certificates"]["model"]["dataset"].__setitem__("recoding", {"scheme": "SR4", "recoded_sha256": c["dataset_sha256"]})),
      verify={"dataset": False}, fragment="recoded_legs_refused",
      source="new: the model leg relabelled JC-SR4 with a CONSISTENT recoding block (shape-honest for that label) -- a recoded model "
             "leg beside the raw saturated ceilings is refused by name (the theorem holds on one row set only) and the compound's label row "
             "refuses the relabel too; the leg's OWN rows do not separate JC69 from JC-SR4 without the dataset (the two labels share the "
             "JC gate engine's identity), so in this no-dataset mode the one-row-set law and the compound label row are the discriminators",
      extras=[R("_verify_grade", "compound labels bound to the model leg", "cert.model no longer names the leg's model")])
plant("grade.headline_sign", [R("_verify_grade", "theorem-grade HEADLINE sign: the sup ceiling gap ln Z_sup - ln Z_M >= 0")], "grade_r1",
      lambda c, ds: (c["meter"]["gaps"]["sup"]["exact_ratio_sat_over_model"].update(
                         {"num": c["meter"]["gaps"]["sup"]["exact_ratio_sat_over_model"]["den"], "den": c["meter"]["gaps"]["sup"]["exact_ratio_sat_over_model"]["num"]})),
      verify={"dataset": False}, fragment="exact_ratio_sat_over_model_ge_1",
      source="new: the sup gap's exact ratio INVERTED (Z_sup/Z_M < 1: a NEGATIVE theorem-grade headline) -- refused by name on the "
             "sign row; the ratio's recomputation row refuses the edit too",
      extras=[R("_verify_gap", "gap '{}': exact ratio Z_sat/Z_model recomputed in Fraction arithmetic", "the inverted ratio is not the legs' Z_sat/Z_model"),
              R("_verify_gap", "gap '{}': gap_nats is a consistent float VIEW of the exact ratio", "the recorded gap_nats is the honest log view, not the inverted ratio's")])
plant("pail.one_rowset_recoding", [R(ORS, ORS_ROW)], "pail_r1",
      lambda c, ds: _plant_leg_recoding(_leg(c)), verify={"dataset": False}, fragment="recoding",
      source="new: a recoding sub-block planted on one topology leg of a PAIL marginal",
      extras=[R("_leg_report", "{} verifies ({} checks, {} skipped)", "the leg's shape law fails inside that leg's report")])
plant("prow.one_rowset_across_models", [R(ORS, ORS_ROW)], "pail_row_r1",
      lambda c, ds: [lg["dataset"].__setitem__("N_used", lg["dataset"]["N_used"] + 1) for lg in c["sub_certificates"][list(c["sub_certificates"])[1]].values()],
      verify={"dataset": False}, fragment="N_used",
      source="new: every leg of the SECOND model given another N_used (consistent within that model, so its own per-model row set "
             "holds) -- ACROSS the row's models the legs bind different rows: refused by name",
      extras=[R("_leg_report", "{} verifies ({} checks, {} skipped)", "each edited leg's engine-stats N no longer matches its block inside the leg's report")])
plant("r1.block_n_used_type", [R("_bind_dataset_block", "dataset block (kind, N_used, dropped_columns) is the provided dataset's")], "r1_jc",
      lambda c, ds: c["dataset"].__setitem__("N_used", str(c["dataset"]["N_used"])), fragment="not non-negative integers",
      source="new: N_used as a STRING -- the block's type law (kind a string, N_used / dropped_columns non-negative integers) fails by name")
# the binder's SHAPE law without the dataset (S19): a key-extended / recoding-planted / truncated block FAILS by name; honest values are
# NOT BOUND by a named skip
plant("r1.block_shape_nods", [R("_bind_dataset_block", "dataset block (kind, N_used, dropped_columns) is the provided dataset's")], "r1_jc",
      _set(("dataset", "planted"), 1), verify={"dataset": False}, fragment="EXACTLY",
      source="new: an extra key on the dataset block WITHOUT the dataset -- the shape is held in every mode (once silent)",
      twin_absent={R("_bind_dataset_block", "dataset block (kind, N_used, dropped_columns) is the provided dataset's"): "WITHOUT the dataset an honest block's values are NOT BOUND (the named skip row) and the shape row is emitted only when the SHAPE fails -- reached on the mutated path only"})
plant("r3.block_recoding_nods", [R("_bind_dataset_block", "dataset block (kind, N_used, dropped_columns) is the provided dataset's")], "r3_jc",
      lambda c, ds: c["dataset"].__setitem__("recoding", {"scheme": "SR4", "recoded_sha256": "0" * 64}), verify={"dataset": False}, fragment="recoding",
      source="new: a recoding sub-block planted on an unrecoded R3 certificate WITHOUT the dataset -- refused by name on the resolved label",
      twin_absent={R("_bind_dataset_block", "dataset block (kind, N_used, dropped_columns) is the provided dataset's"): "WITHOUT the dataset an honest block's values are NOT BOUND (the named skip row) and the shape row is emitted only when the SHAPE fails -- reached on the mutated path only"})
plant("cmp.block_truncated_nods", [R("_bind_dataset_block", "dataset block (kind, N_used, dropped_columns) is the provided dataset's")], "cmp_r1",
      lambda c, ds: c.__setitem__("dataset", {"N_used": c["dataset"]["N_used"]}), verify={"dataset": False}, fragment="EXACTLY",
      source="new: a compound's block reduced to {N_used} WITHOUT the dataset -- the shape law fails by name",
      extras=[R(ORS, ORS_ROW, "the truncated compound block no longer carries the legs' dropped_columns (the compound block is held to the legs' one row set)")],
      twin_absent={R("_bind_dataset_block", "dataset block (kind, N_used, dropped_columns) is the provided dataset's"): "WITHOUT the dataset an honest block's values are NOT BOUND (the named skip row) and the shape row is emitted only when the SHAPE fails -- reached on the mutated path only"})


SRU = "_strict_refuse_ungraded"
TSUM14 = "_verify_topology_sum"


def _leg_budget_to_ungraded(c, ds):
    """The 12|34 leg re-labelled to an UNGRADED budget CONSISTENTLY (the leg's
    budget and its estimator record's budget both 2000 < the survey mode's
    first swept rung 10000 in the seed-sweep record): only the verifier's own
    grading fact changes."""
    leg = c["sub_certificates"]["12|34"]
    leg["budget"] = 2000
    est = (leg.get("engine") or {}).get("estimator_certificate")
    if isinstance(est, dict) and "budget" in est:
        est["budget"] = 2000


plant("tsum.strict_ungraded", [R(SRU, "strict mode (strict=True): {} read off an UNGRADED R3 leg is refused")], "tsum_r3_graded",
      _leg_budget_to_ungraded, verify={"dataset": True, "strict": True, "recompute": False}, fragment="ungraded_legs",
      extras=[R(TSUM14, "per_topology error bounds == each leg's own bound", "the leg's bound is derived from its (now ungraded) budget: none"),
              R(TSUM14, "propagated error bound == max leg bound", "the propagated bound follows the re-derived leg bounds")],
      source="new: the ONE ungraded law under strict held by a plant -- a graded topology sum's 12|34 leg re-labelled to "
             "an ungraded budget (leg budget and estimator-record budget consistently 2000, below the first swept rung 10000): "
             "the compound is REFUSED by name under strict; the honest graded twin passes the law (its strict-mode row, refused "
             "under recompute=False for the unreproduced points, is the declared twin failure shared by twin and plant)",
      twin_fails={R("_leg_report", "strict mode (strict=True): {}: value not verified"): "recompute=False under strict: each leg's point is not reproduced, refused by design inside the leg's report on twin and plant alike",
                  R("_leg_report", "{} verifies ({} checks, {} skipped)"): "the leg reports carry that strict refusal, so the legs' aggregate rows read fail on twin and plant alike"})



def _beta_raw_relabel(side):
    """a hostile relabel of a Beta-prior R3/R3 compound to the
    verifier's former string-keyed table: the Lebesgue leg's volume := 1
    and the headline := the raw point difference (2.03 nats off the
    proper-prior log BF), every other number untouched."""
    def _mut(c, ds):
        c["comparison"][side]["prior_volume_total"] = {"num": "1", "den": "1"}
        c["comparison"]["log_bf_A_over_B"] = float(c["sub_certificates"]["A"]["point"]) - float(c["sub_certificates"]["B"]["point"])
    return _mut


plant("cmp.volume_beta", [R(CMP, "comparison.A/B.prior_volume_total == the volume bound to each leg's pinned prior")], "cmp_r3_beta",
      _beta_raw_relabel("A"), verify={"dataset": False}, fragment="resolved",
      source="new: the escaped shape -- a K2P R3 leg under a caller's Beta prior, its volume relabelled to 1 with the headline the raw point difference (the verifier's former string-keyed lookup read 1 on the Beta description and accepted this in every mode); the volume is resolved by the leg's LANE identity",
      extras=[R(CMP, "comparison.log_bf_A_over_B BOUND to the legs on every compound", "the proper-prior log BF is not recomputed on an unbound volume (the volume row names why)")])
plant("cmp.volume_beta_rev", [R(CMP, "comparison.A/B.prior_volume_total == the volume bound to each leg's pinned prior")], "cmp_r3_beta_rev",
      _beta_raw_relabel("B"), verify={"dataset": False}, fragment="resolved",
      source="new: the same relabel with the Lebesgue leg on side B (the reversed order, another Beta prior)",
      extras=[R(CMP, "comparison.log_bf_A_over_B BOUND to the legs on every compound", "the proper-prior log BF is not recomputed on an unbound volume (the volume row names why)")])


def _swap_model_names(c, ds):
    """cert.model '<A> vs <B> (model comparison)' with the two names swapped (the legs untouched)."""
    import re as _re
    m = _re.match(r"^(.+) vs (.+) \(model comparison\)$", c["model"])
    c["model"] = f"{m.group(2)} vs {m.group(1)} (model comparison)"


plant("cmp.labels_model", [R(CMP, "model-comparison labels bound to the legs: cert.model == '<A> vs <B> (model comparison)'")], "cmp_r1",
      _swap_model_names, verify={"dataset": False}, source="V11 (g) the headline names swapped")
plant("cmp.labels_order", [R(CMP, "model-comparison labels bound to the legs: cert.model == '<A> vs <B> (model comparison)'")], "cmp_r1",
      lambda c, ds: c["comparison"].__setitem__("order", c["comparison"]["order"].replace("A=", "A=x")), verify={"dataset": False},
      source="V11 (g) comparison.order relabelled")
plant("cmp.labels_register", [R(CMP, "model-comparison labels bound to the legs: cert.model == '<A> vs <B> (model comparison)'")], "cmp_r1",
      lambda c, ds: c["comparison"]["A"].__setitem__("register", "R3"), verify={"dataset": False},
      source="V11 (g) comparison.A.register relabelled")
plant("cmp.labels_prior", [R(CMP, "model-comparison labels bound to the legs: cert.model == '<A> vs <B> (model comparison)'")], "cmp_r1",
      lambda c, ds: c.__setitem__("prior", {"A": c["prior"]["B"], "B": c["prior"]["A"]}), verify={"dataset": False},
      source="V11 (g) cert.prior swapped against the legs")

TS = "_verify_topology_sum"
plant("ts.dataset_sha", [R(TS, "dataset_sha256 identical across compound and every leg")], "tsum_r1",
      _set(("dataset_sha256",), "f" * 64), verify={"dataset": False}, source="V28 (tamper battery)",
      extras=[R("_bind_one_rowset", "{}ONE row set across the compound's legs", "the compound's dataset_sha256 is held to the legs' one row set too")])
plant("ts.topology", [R(TS, "each leg carries its own topology exactly once")], "tsum_r1",
      _set(("topology",), "all"), verify={"dataset": False}, source="new")
plant("ts.taxa", [R(TS, "taxa identical (same order) across compound and every leg")], "tsum_r1",
      lambda c, ds: c["sub_certificates"]["12|34"].__setitem__("taxa", list(reversed(c["taxa"]))), verify={"dataset": False},
      fragment="legs", source="new",
      extras=[R("_bind_one_rowset", "{}ONE row set across the compound's legs", "a leg whose taxa differ breaks the one row set")])
plant("ts.model", [R(TS, "model identical across legs and compound")], "tsum_r1",
      _set(("model",), "JC-SR4"), verify={"dataset": False}, source="new")
plant("ts.param_prior", [R(TS, "parameter prior identical across legs and compound")], "tsum_r1",
      lambda c, ds: c["prior"].__setitem__("parameters", "another prior"), verify={"dataset": False}, source="new")
plant("ts.topology_prior", [R(TS, "topology prior: non-negative exact weights summing to 1")], "tsum_r1",
      lambda c, ds: c["summary"]["topology_prior"].__setitem__("12|34", "1/2"), verify={"dataset": False},
      source="V28 (tamper battery) / V9 (s4)")
plant("ts.per_register", [R(TS, "per_topology register labels bound to the legs")], "tsum_r1",
      lambda c, ds: c["summary"]["per_topology"]["12|34"].__setitem__("register", "R2"), verify={"dataset": False}, source="new")
plant("ts.claim", [R(TS, "claim-register law (claim == weakest leg")], "tsum_r3",
      lambda c, ds: (c.__setitem__("register", "R1"), c["summary"].__setitem__("claim_register", "R1")),
      verify={"dataset": False}, fragment="expect", source="V28 (register upgrade)")
plant("ts.arith_label", [R(TS, "arithmetic label bound to the leg registers")], "tsum_r1",
      lambda c, ds: c["summary"].__setitem__("arithmetic", "float"), verify={"dataset": False}, source="new")
plant("ts.arith_suffix", [R(TS, "arithmetic label bound to the leg registers")], "tsum_r1",
      _set(("summary", "arithmetic"), "exactly NOT exact (planted: float log-sum-exp was used)"), verify={"dataset": False},
      fragment="want", source="new: the label bound EXACTLY -- a planted suffix behind the honest prefix")
plant("ts.prior_desc_suffix", [R(TS, "topology prior: non-negative exact weights summing to 1")], "tsum_r1",
      lambda c, ds: (c["prior"].__setitem__("topology", "uniform (planted: the weights actually used were 1/2, 1/4, 1/4)"),
                     c["summary"].__setitem__("topology_prior_desc", "uniform (planted: the weights actually used were 1/2, 1/4, 1/4)")),
      verify={"dataset": False}, fragment="topology_prior_desc",
      source="new: the description bound EXACTLY to the lane's string -- a planted suffix behind the honest prefix")


def _ts_negative_leg(c, ds):
    leg = c["sub_certificates"]["12|34"]
    leg["value"]["num"] = "-" + leg["value"]["num"]
    c["summary"]["per_topology"]["12|34"]["value"] = dict(leg["value"])


plant("ts.positive", [R(TS, "every leg with positive prior weight has positive evidence")], "tsum_r1",
      _ts_negative_leg, verify={"dataset": False}, source="new",
      extras=[AGG,
              R(TS, "exact sum identity Z_total == sum_T prior_T Z_T > 0", "the sum no longer equals the recorded total"),
              R(TS, "posterior identities P(T) == prior_T Z_T / Z_total", "the posteriors no longer follow from the legs")])
plant("ts.per_value", [R(TS, "per_topology value / logZ bound to the legs' num/den")], "tsum_r1",
      lambda c, ds: c["summary"]["per_topology"]["12|34"].__setitem__("logZ", float(c["summary"]["per_topology"]["12|34"]["logZ"]) + 1e-3),
      verify={"dataset": False}, source="new")
plant("ts.sum", [R(TS, "exact sum identity Z_total == sum_T prior_T Z_T > 0")], "tsum_r1",
      _bump_num(("summary", "Z_total")), verify={"dataset": False}, source="V28 (tamper battery)")
plant("ts.posterior", [R(TS, "posterior identities P(T) == prior_T Z_T / Z_total")], "tsum_r1",
      _bump_num(("summary", "per_topology", "12|34", "posterior")), verify={"dataset": False}, source="V28 (tamper battery)")
plant("ts.ln_total", [R(TS, "ln Z_total float view consistent with the exact sum")], "tsum_r1",
      lambda c, ds: c["summary"].__setitem__("ln_Z_total", float(c["summary"]["ln_Z_total"]) + 1e-3),
      verify={"dataset": False}, source="new")
plant("ts.winner", [R(TS, "winner == posterior mode (exact; ties -> the first topology)")], "tsum_r1",
      lambda c, ds: c["summary"].__setitem__("winner", "14|23" if c["summary"]["winner"] != "14|23" else "13|24"),
      verify={"dataset": False}, fragment="recomputed", source="V28 (winner tamper)")
plant("ts.iv_per_bounds", [R(TS, "per_topology Z_lo / Z_hi bound to the legs")], "tsum_r2",
      _bump_num(("summary", "per_topology", "12|34", "Z_hi")), verify={"dataset": False}, source="new")
plant("ts.iv_per_logZ", [R(TS, "per_topology logZ bound to each leg's own view")], "tsum_r2",
      lambda c, ds: c["summary"]["per_topology"]["12|34"].__setitem__("logZ", float(c["summary"]["per_topology"]["12|34"]["logZ"]) + 1e-3),
      verify={"dataset": False}, source="new")
plant("ts.iv_sum", [R(TS, "interval sum identity [Z_total_lo, Z_total_hi]")], "tsum_r2",
      _bump_num(("summary", "Z_total_hi")), verify={"dataset": False}, source="V28 (interval tamper)")
plant("ts.iv_ln", [R(TS, "ln views (lo, hi, midpoint) consistent with the exact interval sum")], "tsum_r2",
      lambda c, ds: c["summary"].__setitem__("ln_Z_total_hi", float(c["summary"]["ln_Z_total_hi"]) + 1e-3),
      verify={"dataset": False}, source="new")
plant("ts.iv_posterior", [R(TS, "sharp posterior bounds recomputed from the legs")], "tsum_r2",
      lambda c, ds: c["summary"]["per_topology"]["12|34"]["posterior_bounds"].__setitem__("hi", "1"),
      verify={"dataset": False}, source="V9 (s4) / V28")
plant("ts.iv_winner", [R(TS, "winner == the dominating topology (or None)")], "tsum_r2",
      lambda c, ds: c["summary"].__setitem__("winner", "13|24" if c["summary"]["winner"] != "13|24" else "14|23"),
      verify={"dataset": False}, source="new")
plant("ts.fl_point", [R(TS, "per_topology point / logZ bound to the legs' own values")], "tsum_r3",
      lambda c, ds: c["summary"]["per_topology"]["12|34"].__setitem__("point", float(c["summary"]["per_topology"]["12|34"]["point"]) + 1e-3),
      verify={"dataset": False}, source="new")
plant("ts.fl_lse", [R(TS, "float log-sum-exp identity recomputed from the legs")], "tsum_r3",
      lambda c, ds: c["summary"].__setitem__("ln_Z_total", float(c["summary"]["ln_Z_total"]) + 1e-3),
      verify={"dataset": False}, source="V28 (float route tamper)")
plant("ts.fl_posterior", [R(TS, "posteriors and their sum recomputed from the legs")], "tsum_r3",
      lambda c, ds: c["summary"]["per_topology"]["12|34"].__setitem__("posterior", float(c["summary"]["per_topology"]["12|34"]["posterior"]) + 1e-3),
      verify={"dataset": False}, source="new")
plant("ts.fl_winner", [R(TS, "winner == posterior mode (ties -> the first topology)")], "tsum_r3",
      lambda c, ds: c["summary"].__setitem__("winner", "14|23" if c["summary"]["winner"] != "14|23" else "13|24"),
      verify={"dataset": False}, source="new")
plant("ts.fl_leg_error", [R(TS, "per_topology error bounds == each leg's own bound from the SHIPPED calibration file")], "tsum_r3",
      lambda c, ds: c["summary"]["per_topology"]["12|34"].__setitem__("error_nats", 0.5), verify={"dataset": False},
      fragment="live", source="V28 (error tamper)")
plant("ts.fl_error", [R(TS, "propagated error bound == max leg bound from the shipped calibration files")], "tsum_r3",
      lambda c, ds: c["summary"].__setitem__("error_nats", 0.5), verify={"dataset": False}, fragment="recomputed",
      source="V28 (error tamper)")

# ---- model grade: the saturated legs, the gaps, the compound
SAT = "_verify_saturated"
GAP = "_verify_gap"
GRD = "_verify_grade"


def _sat(name):
    return ("sub_certificates", name)


plant("sat.register", [R(SAT, "{}: register + convention name ({}, {})")], "grade_r1",
      _set(_sat("saturated_sup") + ("register",), "R1-saturated"), verify={"dataset": False}, source="new",
      extras=[R(GAP, "gap '{}': input registers match the embedded sub-certificates", "the sup gap's input register no longer matches the leg")])
plant("sat.logZ", [R(SAT, "{}: logZ float view consistent with the exact value")], "grade_r1",
      lambda c, ds: c["sub_certificates"]["saturated_sup"].__setitem__("logZ", float(c["sub_certificates"]["saturated_sup"]["logZ"]) + 1e-3),
      verify={"dataset": False}, source="new",
      extras=[R(GAP, "gap '{}': input logZ values trace to the sub-certificates", "the gap's input logZ no longer traces to the leg"),
              R(SAT, "{}: logZ_per_site == logZ / N_used", "the per-site view is bound to the (moved) total: it no longer equals logZ / N_used")])
plant("sat.logZ_per_site", [R(SAT, "{}: logZ_per_site == logZ / N_used")], "grade_r1",
      _set(("sub_certificates", "saturated_sup", "logZ_per_site"), -0.5), verify={"dataset": False}, fragment="logZ_per_site",
      source="new: the DISPLAYED per-site view of a saturated reference bound to logZ / N_used (it once accepted any number)")
plant("sat.sup_bind", [R(SAT, "{}: convention block BOUND to the dataset -- the dataset block's N_used")], "grade_r1",
      _set(_sat("saturated_sup") + ("dataset", "N_used"), 8), verify={"recompute": False}, fragment="N_used_recorded",
      source="V9 (s13) sup N_used doubled",
      extras=[R(GAP, "gap '{}': per-site view (gap_nats / N", "the sup gap's per-site view reads N from the sup leg's dataset block"),
              R(SAT, "{}: logZ_per_site == logZ / N_used", "the per-site view is bound to logZ / N_used and N_used moved"),
              R(SAT, "{}: the leg's dataset block is EXACTLY", "the leg's dataset block is bound to the dataset's site count: the doubled N_used fails it too"),
              R("_bind_one_rowset", "{}ONE row set across the compound's legs", "the sup leg's N_used no longer matches the other legs': the one row set breaks")])
plant("sat.k_book", [R(SAT, "{}: K bookkeeping self-consistent")], "grade_r1",
      _set(_sat("saturated_ambient") + ("convention", "K_used"), 64), verify={"dataset": False}, source="V9 (s18)",
      extras=[R(GRD, "compound prior block bound to the legs", "the Dirichlet string is recomputed from the ambient K_used")])


def _ambient_k64(c, ds):
    """The R1 gate's plant: the ambient reference re-emitted by the lane on
    the three-taxon simplex, the gap and the meter float rebuilt consistently."""
    from .lanes import saturated as lsat
    amb = c["sub_certificates"]["saturated_ambient"]
    counts = ds.raw_pattern_counts()
    Z, sub = lsat.exact_saturated_evidence(list(counts.values()), alpha=1, convention="ambient", n_taxa=3, dataset_sha=ds.sha256)
    sub["dataset"]["kind"] = amb["dataset"]["kind"]
    cm = c["sub_certificates"]["model"]
    gap = lsat.misspec_gap((F(int(cm["value"]["num"]), int(cm["value"]["den"])), cm), (Z, sub), N=ds.N,
                           model_register=cm["register"], model_name=str(cm["model"]))
    c["sub_certificates"]["saturated_ambient"] = sub
    c["meter"]["gaps"]["ambient"] = gap
    c["meter"]["gap_bayes_ambient_nats_per_site"] = gap["gap_nats_per_site"]
    c["prior"]["saturated"] = sub["prior"]


plant("sat.ambient_bind", [R(SAT, "{}: convention block BOUND to the dataset -- n_taxa")], "grade_r1",
      _ambient_k64, fragment="dataset", source="V9 (AMBIENT-SIMPLEX plant)")
plant("sat.alpha", [R(SAT, "{}: alpha is the declared Dirichlet concentration")], "grade_r1",
      _set(_sat("saturated_ambient") + ("prior",), "Dirichlet(alpha=2) symmetric on the (K-1)-simplex, K=256"),
      verify={"dataset": False}, fragment="prior", source="V9 (s15) / (s18)",
      extras=[R(GRD, "compound prior block bound to the legs", "the compound's prior.saturated no longer equals the ambient leg's")])
plant("sat.closed_form", [R(SAT, "{}: closed-form recomputation byte-identical")], "grade_r1",
      _bump_num(_sat("saturated_sup") + ("value",)), fragment="recomputed", source="new",
      extras=[R(SAT, "{}: logZ float view consistent with the exact value", "the logZ view of the edited value"),
              R(SAT, "{}: logZ_per_site == logZ / N_used", "the per-site row requires the logZ view row (it reads the bound total)"),
              R(GAP, "gap '{}': exact ratio Z_sat/Z_model recomputed", "the ratio was the honest value's"),
              R(GAP, "gap '{}': gap_nats is a consistent float VIEW of the exact ratio", "the float view is read against the edited value's ratio")])
plant("grade.prec_floor", [R(GRD, "graded R2 model leg at or above the graded-leg precision floor")], "grade_r2",
      _set(("sub_certificates", "model", "prec_bits"), 8), verify={"dataset": False}, fragment="floor",
      source="new: the graded leg's prec_bits relabelled below router.R2_PREC_BITS_MIN (a low-precision honest enclosure moves the point headline inside its own width; the front door refuses it by name)",
      extras=[AGG_FOR("the leg's own structural floor: its rad / mid is at least 2^-prec_bits, false for the relabelled precision")])
plant("gap.registers", [R(GAP, "gap '{}': input registers match the embedded sub-certificates")], "grade_r1",
      lambda c, ds: c["meter"]["gaps"]["sup"]["inputs"]["saturated"].__setitem__("register", "R3"), verify={"dataset": False},
      source="new")
plant("gap.weaker", [R(GAP, "gap '{}': weaker-of-two register law")], "grade_r3",
      lambda c, ds: c["meter"]["gaps"]["ambient"].__setitem__("register", "R1"), verify={"dataset": False},
      source="V9 (register upgrade)")
plant("gap.logZ", [R(GAP, "gap '{}': input logZ values trace to the sub-certificates")], "grade_r1",
      lambda c, ds: c["meter"]["gaps"]["sup"]["inputs"]["saturated"].__setitem__("logZ", float(c["meter"]["gaps"]["sup"]["inputs"]["saturated"]["logZ"]) + 1e-3),
      verify={"dataset": False}, source="new")
plant("gap.flags", [R(GAP, "gap '{}': exactness flags match the sub-certificates")], "grade_r1",
      lambda c, ds: c["meter"]["gaps"]["sup"]["inputs"]["saturated"].__setitem__("exact", False), verify={"dataset": False},
      source="new")
plant("gap.ratio_claimed", [R(GAP, "gap '{}': exact ratio recheck")], "grade_r3",
      lambda c, ds: c["meter"]["gaps"]["sup"].__setitem__("exact_ratio_sat_over_model", {"num": "1", "den": "1"}),
      verify={"dataset": False}, fragment="withheld", source="new")
plant("gap.ratio", [R(GAP, "gap '{}': exact ratio Z_sat/Z_model recomputed")], "grade_r1",
      _bump_num(("meter", "gaps", "sup", "exact_ratio_sat_over_model")), verify={"dataset": False},
      source="V9 (GAP-VALUE tamper)",
      extras=[R(GAP, "gap '{}': gap_nats is a consistent float VIEW of the exact ratio", "the float view is read against the edited ratio")])
plant("gap.nats_view", [R(GAP, "gap '{}': gap_nats is a consistent float VIEW of the exact ratio")], "grade_r1",
      lambda c, ds: c["meter"]["gaps"]["sup"].__setitem__("gap_nats", float(c["meter"]["gaps"]["sup"]["gap_nats"]) + 1e-3),
      verify={"dataset": False}, source="new",
      extras=[R(GAP, "gap '{}': per-site view (gap_nats / N", "the per-site view divides the edited gap")])
def _drop_ratio(c, ds):
    c["meter"]["gaps"]["sup"].pop("exact_ratio_sat_over_model")


plant("gap.withheld", [R(GAP, "gap '{}': exact-ratio-withheld law")], "grade_r1",
      _drop_ratio, verify={"dataset": False}, source="new",
      twin={R(GAP, "gap '{}': exact-ratio-withheld law"): "grade_r3"},
      extras=[R(GAP, "gap '{}': gap_nats == logZ_saturated - logZ_model (float path)",
                "with the ratio withheld the gap is read on the float path, where gap_nats must be the EXACT float difference of the two "
                "bound inputs (law F2) -- the log view of the exact ratio the honest compound carried is not that difference to the bit")])
plant("gap.float_path", [R(GAP, "gap '{}': gap_nats == logZ_saturated - logZ_model (float path)")], "grade_r3",
      lambda c, ds: c["meter"]["gaps"]["sup"].__setitem__("gap_nats", float(c["meter"]["gaps"]["sup"]["gap_nats"]) + 1e-3),
      verify={"dataset": False}, source="new",
      extras=[R(GAP, "gap '{}': per-site view (gap_nats / N", "the per-site view divides the edited gap")])
def _shift_gaps(c, ds, delta=-5.0):
    """inputs.<model>.logZ of every gap shifted by delta with every mirror
    rebuilt (gap_nats, gap_nats_per_site, the HEADLINE and both Bayesian
    meter floats; the leg untouched): only the binding of the gap's
    model-side logZ to the leg's exact endpoints catches it."""
    for gname in ("sup", "ambient", "observed"):
        gg = c["meter"]["gaps"][gname]
        k = [k for k in gg["inputs"] if k != "saturated"][0]
        gg["inputs"][k]["logZ"] += delta
        gg["gap_nats"] = gg["inputs"]["saturated"]["logZ"] - gg["inputs"][k]["logZ"]
        gg["gap_nats_per_site"] = gg["gap_nats"] / gg["N"]
    c["meter"]["gap_sup_nats_per_site_HEADLINE"] = c["meter"]["gaps"]["sup"]["gap_nats_per_site"]
    c["meter"]["gap_bayes_ambient_nats_per_site"] = c["meter"]["gaps"]["ambient"]["gap_nats_per_site"]
    c["meter"]["gap_bayes_observed_nats_per_site"] = c["meter"]["gaps"]["observed"]["gap_nats_per_site"]


plant("gap.logZ_r2", [R(GAP, "gap '{}': input logZ values trace to the sub-certificates")], "grade_r2",
      _shift_gaps, verify={"dataset": False}, source="V9 (g2) the R2 leg's gap shifted with every mirror rebuilt",
      note="the model leg is an R2 enclosure: the gap's model-side logZ is bound to the leg's exact endpoints by the producer's rule")
plant("gap.logZ_r2_recompute", [R(GAP, "gap '{}': input logZ values trace to the sub-certificates")], "grade_r2",
      _shift_gaps, verify={"dataset": True, "recompute": True, "strict": True},
      source="V9 (g2) the same under recompute=True, strict=True")


def grade_leg_widen(lo_factor=1, hi_factor=1, lo_zero=False, hi_abs=None):
    """mutate: the model-grade compound's stage-1 leg REWRITTEN consistently
    to a wider enclosure that still contains the exact value (Z_lo scaled
    down / set to 0, Z_hi scaled up / set to hi_abs; the views, the label
    and the register by the label law), the gap's model-side logZ set by
    the producer's own rule from the new endpoints, every mirror (gap_nats,
    the per-site view, the HEADLINE and the two Bayesian meter floats) and
    every register field rebuilt: nothing but the reproduction of the leg
    and the gap's binding to the REPRODUCED endpoints can refute it."""
    def m(c, ds):
        from .lanes import saturated as lsat
        cm = c["sub_certificates"]["model"]
        lo, hi = _lo_hi(cm)
        nlo = F(0) if lo_zero else lo * lo_factor
        nhi = hi_abs if hi_abs is not None else hi * hi_factor
        rewrite_enclosure(cm, nlo, nhi)
        want = (0.5 * (lsat.log_fraction(nlo) + lsat.log_fraction(nhi)) if nlo > 0 else lsat.log_fraction(nhi))
        reg = cm["register"]
        for gname in ("sup", "ambient", "observed"):
            gg = c["meter"]["gaps"][gname]
            k = [k for k in gg["inputs"] if k != "saturated"][0]
            gg["inputs"][k]["logZ"] = want
            gg["inputs"][k]["register"] = reg
            gg["register"] = reg
            gg["gap_nats"] = gg["inputs"]["saturated"]["logZ"] - gg["inputs"][k]["logZ"]
            gg["gap_nats_per_site"] = gg["gap_nats"] / gg["N"]
        c["register"] = reg
        c["meter"]["gap_sup_nats_per_site_HEADLINE"] = c["meter"]["gaps"]["sup"]["gap_nats_per_site"]
        c["meter"]["gap_bayes_ambient_nats_per_site"] = c["meter"]["gaps"]["ambient"]["gap_nats_per_site"]
        c["meter"]["gap_bayes_observed_nats_per_site"] = c["meter"]["gaps"]["observed"]["gap_nats_per_site"]
    return m


_GAPROW = R(GAP, "gap '{}': input logZ values trace to the sub-certificates")
for _id, _mut, _src in (("gap.leg_widened_lo", grade_leg_widen(lo_factor=F(1, 1000)), "Z_lo / 1000, Z_hi kept"),
                        ("gap.leg_widened_hi", grade_leg_widen(hi_factor=1000), "Z_hi x 1000, Z_lo kept"),
                        ("gap.leg_zlo_zero", grade_leg_widen(lo_zero=True, hi_factor=10 ** 6), "Z_lo := 0 and Z_hi x 1e6 relabelled R2-one-sided everywhere, the gap's logZ := ln Z_hi")):
    plant(_id, [_GAPROW], "grade_r2", _mut, verify={"recompute": True}, fragment="REPRODUCED",
          source=f"new: the ELASTIC LEG -- the stage-1 leg widened with containment kept ({_src}), the gap's logZ by the producer's rule, every mirror rebuilt; under recompute=True the gap binds to the endpoints the verifier REPRODUCED",
          extras=[AGG])
plant("gap.leg_widened_lo_recompute", [_GAPROW], "grade_r2", grade_leg_widen(lo_factor=F(1, 1000)),
      verify={"dataset": True, "recompute": True, "strict": True}, fragment="REPRODUCED",
      source="new: the elastic leg under recompute=True, strict=True (0 skipped: the leg's reproduction and the gap's binding both fail by name)",
      extras=[AGG])
plant("gap.per_site", [R(GAP, "gap '{}': per-site view (gap_nats / N")], "grade_r1",
      lambda c, ds: c["meter"]["gaps"]["sup"].__setitem__("gap_nats_per_site", float(c["meter"]["gaps"]["sup"]["gap_nats_per_site"]) + 1e-3),
      verify={"dataset": False}, source="new",
      extras=[R(GRD, "meter summary floats mirror the gap certificates", "the meter mirrors the edited per-site gap")])
plant("grade.dataset_sha", [R(GRD, "dataset_sha256 linkage identical across the compound")], "grade_r1",
      lambda c, ds: c["meter"]["gaps"]["sup"].__setitem__("dataset_sha256", "f" * 64), verify={"dataset": False},
      source="V9 (SUB-CERT SHA-LINKAGE tamper)")
plant("grade.labels", [R(GRD, "compound labels bound to the model leg")], "grade_r1",
      _set(("topology",), "13|24"), verify={"dataset": False}, source="V9 (s15)")
plant("grade.convention", [R(GRD, "meter convention fields (declared_convention")], "grade_r1",
      _set(("meter", "declared_convention"), "sup"), verify={"dataset": False}, source="V9 (CONVENTION-field tamper)",
      extras=[R(GRD, "compound prior block bound to the legs", "the Dirichlet string is recomputed only under a known convention")])
plant("grade.prior_block", [R(GRD, "compound prior block bound to the legs")], "grade_r1",
      lambda c, ds: c["prior"].__setitem__("model", "another prior"), verify={"dataset": False}, source="V9 (s15)")
plant("grade.prior_normalisation", [R(GRD, "prior normalisation bound: meter.prior_normalisation.model_prior_volume == the total mass"),
                                    R(GAP, "gap '{}': exact ratio Z_sat/Z_model recomputed in Fraction arithmetic")],
      "grade_r1", lambda c, ds: c["meter"]["prior_normalisation"].__setitem__("model_prior_volume", {"num": "32", "den": "243"}),
      verify={"dataset": False}, fragment="resolved_mass",
      source="V13 (n): the model leg's prior mass relabelled (a JC69 leg's mass is 1, not the K2P (2/3)^5); no exact ratio is recomputed on an unbound mass",
      extras=[R(GAP, "gap '{}': input logZ values trace to the sub-certificates",
                "the model side of every gap is bound through the RESOLVED mass; an unbound mass binds no gap")])
plant("grade.prior_normalisation_absent", [R(GRD, "prior normalisation bound: meter.prior_normalisation.model_prior_volume == the total mass")],
      "grade_r3", lambda c, ds: c["meter"].__delitem__("prior_normalisation"), verify={"dataset": False}, fragment="re-grade",
      source="V13 (n): the block absent -- the previous form whose K2P / K3ST headline carried the prior mass",
      extras=[R(GAP, "gap '{}': input logZ values trace to the sub-certificates",
                "the model side of every gap is bound through the RESOLVED mass; an unbound mass binds no gap")])
plant("grade.claim", [R(GRD, "compound claim register equals the sup (HEADLINE) gap register")], "grade_r3",
      _set(("register",), "R1"), verify={"dataset": False}, source="V9 (REGISTER-UPGRADE tamper)")
plant("grade.meter", [R(GRD, "meter summary floats mirror the gap certificates")], "grade_r1",
      lambda c, ds: c["meter"].__setitem__("gap_sup_nats_per_site_HEADLINE", float(c["meter"]["gap_sup_nats_per_site_HEADLINE"]) + 1e-3),
      verify={"dataset": False}, source="V9 (HEADLINE-float tamper)")

# ---- the adequacy kinds and the prior predictive
DIG = "_digest_battery"
ADQ = "_verify_adequacy"
AEX = "_verify_adequacy_exact"
AFL = "_verify_adequacy_float"
AFR = "_adequacy_float_reproduce"     # the R3 table's ceilings, dataset binding and seeded re-run
PPR = "_verify_prior_predictive"


def _digest(c, key=None):
    subs = c["evidence_subcerts"]
    return subs["Z_data"] if key is None else subs["Z_plus_class"][key]


plant("digest.value", [R(DIG, "{}: every evidence digest is an R1 digest")], "adeq_r1_jc",
      lambda c, ds: _digest(c).__setitem__("logZ", float(_digest(c)["logZ"]) + 1e-3), verify={"dataset": False},
      fragment="value", source="V31 (digest battery)")
plant("digest.engine", [R(DIG, "{}: every digest's engine is the pinned R1 engine")], "adeq_r1_jc",
      lambda c, ds: _digest(c)["engine"].__setitem__("sha256", "0" * 64), verify={"dataset": False}, source="V31 (digest battery)")
plant("digest.bound", [R(DIG, "{}: denominator-bound recheck from first principles on every digest")], "adeq_r1_jc",
      lambda c, ds: _digest(c)["denominator_bound"].__setitem__("divides", False), verify={"dataset": False},
      source="V31 (digest battery) / V9 (s17)")
plant("adeq.register", [R(ADQ, "adequacy register is 'R1-adequacy' or 'R3-adequacy'")], "adeq_r1_jc",
      _set(("register",), "R1-adequate"), verify={"dataset": False}, source="new")
plant("adeq.law", [R(ADQ, "register-law statement and module version are the adequacy lane's")], "adeq_r1_jc",
      _set(("module_version",), "jill-adequacy/v1"), verify={"dataset": False}, fragment="re-emit",
      source="V36 (previous module version)")
plant("adeq.topology", [R(ADQ, "topology is a quartet key")], "adeq_r1_jc",
      _set(("topology",), "1|234"), verify={"dataset": False}, source="new")
plant("adeq.model", [R(AEX, "model label is EXACTLY one the exact route emits")], "adeq_r1_jc",
      _set(("model",), "K2P-gate"), verify={"dataset": False}, source="V31 (label law)")
plant("adeq.class_system", [R(AEX, "class system (name, compression, sufficiency)")], "adeq_r1_jc",
      lambda c, ds: c["table"][1].__setitem__("multiplicity", 24), verify={"dataset": False}, source="V31 (multiplicity)")
plant("adeq.N", [R(AEX, "N == the table's site total")], "adeq_r1_jc",
      _set(("dataset", "N_used"), 9), verify={"dataset": False}, source="V31 (N_used)")
plant("adeq.rows", [R(AEX, "every table row recomputed from the digests")], "adeq_r1_jc",
      _bump_num(("table", 0, "predictive")), verify={"dataset": False}, source="V31 (table row tamper)")
plant("adeq.sum", [R(AEX, "sum identity sum_k p_k == 1")], "adeq_r1_jc",
      _set(("predictive_sum_identity", "holds"), False), verify={"dataset": False}, source="V31 (sum identity)")
plant("adeq.D", [R(AEX, "discrepancy D recomputed from the table")], "adeq_r1_jc",
      _bump_num(("discrepancy", "exact_backing_exp_N_D")), verify={"dataset": False}, source="V31 (discrepancy)")


def _adeq_move_count(c, ds):
    c["table"][0]["n"] -= 1
    c["table"][1]["n"] += 1


plant("adeq.counts", [R(AEX, "class counts n_k and N recomputed from the dataset")], "adeq_r1_jc",
      _set(("topology",), "13|24"), fragment="", source="V31 (a count moved) / new",
      note="the table stays self-consistent; the fold-class counts recomputed in the relabelled frame differ")
plant("adeq.rows_moved", [R(AEX, "every table row recomputed from the digests")], "adeq_r1_jc",
      _adeq_move_count, verify={"dataset": False}, source="V31 (a count moved)")
def _scale_digests(c, ds):
    """Every evidence digest doubled (numerator and logZ view): the table's
    ratios p_k = w_k Z(n+e_k) / Z(n) are unchanged, so every table identity
    still holds and only the fresh engine calls refute the digests."""
    subs = c["evidence_subcerts"]
    for dg in [subs["Z_data"]] + list(subs["Z_plus_class"].values()):
        dg["value"]["num"] = str(2 * int(dg["value"]["num"]))
        dg["logZ"] = float(dg["logZ"]) + math.log(2)


plant("adeq.recompute", [R(AEX, "full exact recomputation: Z(n) and every Z(n+e_k)")], "adeq_r1_jc",
      _scale_digests, fragment="Z_data", source="V31 (digest edited consistently)")
plant("aex.dataset_block", [R("_bind_dataset_block", "dataset block (kind, N_used, dropped_columns) is the provided dataset's")], "adeq_r1_jc",
      lambda c, ds: c["dataset"].__setitem__("recoding", {"scheme": "SR4"}), fragment="recoding",
      source="new: the R1-adequacy kind's dataset block through the ONE binder (a planted recoding sub-block / extra key / "
             "wrong kind once rode this kind alone)")
plant("sat.dataset_block", [R(SAT, "{}: the leg's dataset block is EXACTLY")], "grade_r1",
      lambda c, ds: c["sub_certificates"]["saturated_sup"]["dataset"].__setitem__("K_observed", c["sub_certificates"]["saturated_sup"]["dataset"]["K_observed"] + 1),
      fragment="K_observed",
      source="new: a saturated leg's dataset block bound to EXACTLY {kind, N_used, K_observed} == ('counts_raw', the "
             "dataset's site count, its distinct-pattern count); K_observed + 1 once verified strict")
plant("adeq.recompute_k2p", [R(AEX, "full exact recomputation: Z(n) and every Z(n+e_k)")], "adeq_r1_k2p",
      _scale_digests, fragment="Z_data", source="V31 (K2P route)")
plant("afl.ess_flag_lower", [R("_adequacy_ess_disclosure", "no certificate claim contradicts the verifier's effective-draw fact")], "adeq_r3",
      lambda c, ds: c.__setitem__("notes", list(c.get("notes") or []) + [" Low Effective Sample Size -- forged, leading space, capitalised"]),
      verify={"dataset": True}, fragment="low effective sample size",
      source="new: the low-ESS claim matched by FAMILY on the normalised note (case / spacing do not exempt it); the "
             "fact determined by the verifier's own re-run (with the dataset)")
plant("afl.ess_flag_phrase", [R("_adequacy_ess_disclosure", "no certificate claim contradicts the verifier's effective-draw fact")], "adeq_r3",
      lambda c, ds: c.__setitem__("notes", list(c.get("notes") or []) + ["the estimator ESS is low for this table"]),
      verify={"dataset": True}, fragment="low effective sample size",
      source="new: another phrasing of the low-ESS claim family ('ESS is low')")
plant("afl.ess_flag", [R("_adequacy_ess_disclosure", "no certificate claim contradicts the verifier's effective-draw fact")], "adeq_r3",
      lambda c, ds: c.__setitem__("notes", list(c.get("notes") or []) + ["low effective sample size: forged flag on a table whose ESS is above the floor"]),
      verify={"dataset": True}, fragment="low effective sample size",
      source="new (SPEC 'Verifier-stated disclosures'): the effective-draw fact (estimator.ess against "
             "router.R3_ADEQUACY_ESS_MIN) is the VERIFIER's own row on every R3 adequacy table; a 'low effective sample size' "
             "flag planted on a table above the floor CONTRADICTS it and fails by name -- a flag stripped from a low-ESS table "
             "is NOT a failure (the verifier's row states 'LOW ESS'), whatever engine sha or suite label the certificate records")
plant("afl.model", [R(AFL, "model family has a declared cube prior on the labeled route")], "adeq_r3",
      _set(("float_class",), False), verify={"dataset": False}, source="new")
plant("afl.identity", [R(AFL, "engine identity is the adequacy lane's own module pin")], "adeq_r3",
      lambda c, ds: (c["engine"].__setitem__("sha256", __import__("phyloexact.lanes._pins", fromlist=["x"]).PIN_SHA256["r3_estimator"]),
                     c["engine"].__setitem__("pin", "r3_estimator")),
      verify={"dataset": False}, source="new")
plant("afl.class_system", [R(AFL, "class system is the site-pattern statistic")], "adeq_r3",
      _set(("class_system", "name"), "fold15"), verify={"dataset": False}, source="new")
plant("afl.estimator", [R(AFL, "estimator block: the lane's importance-sampling method and warning strings")], "adeq_r3",
      _set(("estimator", "method"), "x"), verify={"dataset": False}, source="V31 (estimator block)")
plant("afl.table", [R(AFL, "table: every observed row a distinct raw ACGT pattern")], "adeq_r3",
      _set(("table", 0, "multiplicity"), 2), verify={"dataset": False}, source="V31 (float table)")
plant("afl.sum", [R(AFL, "table rows plus the unseen row sum to 1")], "adeq_r3",
      _set(("predictive_sum_identity", "holds"), False), verify={"dataset": False}, source="V31 (sum identity)")
plant("afl.fold_view", [R(AFL, "fold-class view recomputed from the site-pattern rows")], "adeq_r3",
      lambda c, ds: c["fold_class_view"].__setitem__("unseen_mass_float", float(c["fold_class_view"]["unseen_mass_float"]) + 1e-3),
      verify={"dataset": False}, source="new")
plant("afl.D", [R(AFL, "discrepancy D recomputed from the table (float route")], "adeq_r3",
      lambda c, ds: c["discrepancy"].__setitem__("D_site_pattern_nats_per_site", float(c["discrepancy"]["D_site_pattern_nats_per_site"]) + 1e-3),
      verify={"dataset": False}, source="V31 (discrepancy)")
plant("afl.D_foldname", [R(AFL, "discrepancy D recomputed from the table (float route")], "adeq_r3",
      lambda c, ds: c["discrepancy"].__setitem__("D_nats_per_site", float(c["discrepancy"]["D_site_pattern_nats_per_site"])),
      verify={"dataset": False}, source="new",
      note="the site-pattern statistic re-labelled with the fold-class field name of the exact routes")
plant("afl.counts", [R(AFR, "site-pattern counts recomputed from the dataset in the certificate's topology frame")], "adeq_r3",
      _set(("topology",), "13|24"), source="V31 (a count moved, float route) / new",
      note="the table stays self-consistent; the site patterns recomputed in the relabelled frame differ")
plant("afl.rerun", [R(AFR, "importance-sampling pass re-run from the recorded budget + seed reproduces")], "adeq_r3",
      lambda c, ds: c["estimator"].__setitem__("seed", int(c["estimator"]["seed"]) + 1), fragment="", source="V31 (seed edited)")
plant("afl.mc_se_1e-10", [R(AFR, "importance-sampling pass re-run from the recorded budget + seed reproduces")], "adeq_r3",
      lambda c, ds: c["table"][0]["predictive"].__setitem__("mc_se", float(c["table"][0]["predictive"]["mc_se"]) + 1e-10),
      fragment="derived reproduction bound",
      source="new (13): a row's MC standard error moved by 1e-10 absolute -- orders above the float law's derived bound "
             "2B(se + p) (F1), refused by name on every build")
plant("afl.ess_3e-10", [R(AFR, "importance-sampling pass re-run from the recorded budget + seed reproduces")], "adeq_r3",
      lambda c, ds: c["estimator"].__setitem__("ess", float(c["estimator"]["ess"]) * (1 + 3e-10)), fragment="derived reproduction bound",
      source="new: the ESS nudged 3e-10 RELATIVE -- above the float law's derived bound 4B on the ESS (F1), refused by name "
             "on every build (a 1e-10 ABSOLUTE move on an ESS of hundreds of draws lies inside 4B and is no longer a plant)")
plant("pp.register", [R(PPR, "register is 'R1-adequacy' (the exact prior predictive)")], "pp_jc",
      _set(("register",), "R3-adequacy"), verify={"dataset": False}, source="new")
plant("pp.model", [R(PPR, "model label is EXACTLY one the prior predictive emits")], "pp_jc",
      _set(("model",), "K2P-gate"), verify={"dataset": False}, source="V31 (b) label law")
plant("pp.no_dataset", [R(PPR, "the certificate names no dataset")], "pp_jc",
      _set(("dataset", "N_used"), 1), verify={"dataset": False}, source="new",
      extras=[R(PPR, "the dataset block is EXACTLY the lane's zero-site block", "N_used 1 is not the lane's constant either")])
plant("pp.dataset_block", [R(PPR, "the dataset block is EXACTLY the lane's zero-site block")], "pp_jc",
      lambda c, ds: c["dataset"].__setitem__("planted", 1), verify={"dataset": False}, fragment="planted",
      source="new: an extra key on the zero-site block -- the block is held EXACTLY equal to "
             "lanes.adequacy.PRIOR_PREDICTIVE_DATASET_BLOCK (note optional), no partial bind")
plant("pp.dataset_block_kind", [R(PPR, "the dataset block is EXACTLY the lane's zero-site block")], "pp_jc",
      lambda c, ds: c["dataset"].__setitem__("kind", "sequences"), verify={"dataset": False}, fragment="sequences",
      source="new: the zero-site block's kind flipped")
plant("pp.dataset_block_recoding", [R(PPR, "the dataset block is EXACTLY the lane's zero-site block")], "pp_jc",
      lambda c, ds: c["dataset"].__setitem__("recoding", {"scheme": "SR4"}), verify={"dataset": False}, fragment="recoding",
      source="new: a recoding sub-block planted on the zero-site block")
plant("pp.module", [R(PPR, "module version is the adequacy lane's")], "pp_jc",
      _set(("module_version",), "jill-adequacy/v1"), verify={"dataset": False}, fragment="re-emit", source="new")
plant("pp.topology", [R(PPR, "topology is a quartet key")], "pp_jc",
      _set(("topology",), "1|234"), verify={"dataset": False}, source="new")
plant("pp.class_system", [R(PPR, "class system bound to the family")], "pp_jc",
      _set(("class_system",), "d4-orbit36"), verify={"dataset": False}, source="new")
plant("pp.volume", [R(PPR, "prior_volume_total == the pinned prior's total mass")], "pp_k2p",
      _bump_num(("prior_volume_total",)), verify={"dataset": False}, source="V31 (b) volume")
plant("pp.probs", [R(PPR, "every probability recomputed from its digest")], "pp_jc",
      lambda c, ds: c["probs"]["xxxx"].__setitem__("num", str(int(c["probs"]["xxxx"]["num"]) + 1)), verify={"dataset": False},
      source="V31 (b) probability tamper")
plant("pp.sum", [R(PPR, "sum identity sum_k pi_k == 1")], "pp_jc",
      _set(("sum_identity", "holds"), False), verify={"dataset": False}, source="V31 (b) sum identity")
plant("pp.recompute", [R(PPR, "full exact recomputation: every one-site evidence")], "pp_jc",
      lambda c, ds: (c["evidence_subcerts"]["xxxx"]["value"].__setitem__("num", str(int(c["evidence_subcerts"]["xxxx"]["value"]["num"]) + 1)),
                     c["evidence_subcerts"]["xxxx"].__setitem__("logZ", __import__("math").log(int(c["evidence_subcerts"]["xxxx"]["value"]["num"])) - __import__("math").log(int(c["evidence_subcerts"]["xxxx"]["value"]["den"])))),
      verify={"dataset": False}, fragment="xxxx", source="V31 (b) digest edited",
      extras=[R(PPR, "every probability recomputed from its digest", "the probability was the honest digest's"),
              R(PPR, "sum identity sum_k pi_k == 1", "the recomputed probabilities no longer sum to one")])

# ---- PAIL
PMC = "_pail_marginal_core"
PM = "_verify_pail_marginal"
PR = "_verify_pail_row"


def _leg(c, t="12|34", model=None):
    subs = c["sub_certificates"]
    return subs[t] if model is None else subs[model][t]


plant("pail.dataset_sha", [R(PMC, "{}dataset_sha256 identical across the compound and every leg")], "pail_r1",
      _set(("dataset_sha256",), "f" * 64), verify={"dataset": False}, source="V31 (pail tamper)",
      extras=[R("_bind_one_rowset", "{}ONE row set across the compound's legs", "the compound's dataset_sha256 is held to the legs' one row set too")])
plant("pail.leg_topology", [R(PMC, "{}each leg carries its own topology exactly once")], "pail_r1",
      lambda c, ds: _leg(c).__setitem__("topology", "13|24"), verify={"dataset": False}, source="new")
plant("pail.taxa", [R(PMC, "{}taxa identical (same order) across the compound and every leg")], "pail_r1",
      lambda c, ds: _leg(c).__setitem__("taxa", list(reversed(c["taxa"]))), verify={"dataset": False}, source="new",
      extras=[R("_bind_one_rowset", "{}ONE row set across the compound's legs", "a leg whose taxa differ breaks the one row set")])
plant("pail.model", [R(PMC, "{}model identical across the legs and the compound")], "pail_r1",
      _set(("model",), "JC-SR4"), verify={"dataset": False}, source="V31 (label law)")
plant("pail.param_prior", [R(PMC, "{}parameter prior identical across the legs and the compound")], "pail_r1",
      lambda c, ds: c["prior"].__setitem__("parameters", "another prior"), verify={"dataset": False}, source="new")
plant("pail.topology_prior", [R(PMC, "{}topology prior is the protocol's uniform 1/3")], "pail_r1",
      _set(("marginal", "protocol"), "x"), verify={"dataset": False}, source="new")
plant("pail.topology_prior_suffix", [R(PMC, "{}topology prior is the protocol's uniform 1/3")], "pail_r1",
      _set(("marginal", "topology_prior"), "uniform 1/3 (planted: the weights actually used were 1/2, 1/4, 1/4)"),
      verify={"dataset": False}, fragment="want",
      source="new: the label bound EXACTLY to the lane's one string -- a planted suffix behind the honest prefix")
plant("pail.per_register", [R(PMC, "{}per_topology register labels bound to the legs")], "pail_r1",
      lambda c, ds: c["marginal"]["per_topology"]["12|34"].__setitem__("register", "R3"), verify={"dataset": False}, source="new")
plant("pail.unknown_register", [R(PMC, "{}every leg register known to the register ladder")], "pail_r1",
      lambda c, ds: (_leg(c).__setitem__("register", "R9"), c["marginal"]["per_topology"]["12|34"].__setitem__("register", "R9")),
      verify={"dataset": False}, source="new", extras=[AGG])
plant("pail.volume", [R(PMC, "{}prior_volume_total bound to the parameter prior")], "pail_r1",
      _bump_num(("marginal", "prior_volume_total")), verify={"dataset": False}, source="V31 (volume)")


def _pail_negative(c, ds):
    leg = _leg(c)
    leg["value"]["num"] = "-" + leg["value"]["num"]
    c["marginal"]["per_topology"]["12|34"]["value"] = dict(leg["value"])


plant("pail.positive", [R(PMC, "{}every leg's exact evidence is positive")], "pail_r1",
      _pail_negative, verify={"dataset": False}, source="new", extras=[AGG])
plant("pail.per_value", [R(PMC, "{}per_topology value / logZ bound to the legs' num/den")], "pail_r1",
      lambda c, ds: c["marginal"]["per_topology"]["12|34"].__setitem__("logZ", float(c["marginal"]["per_topology"]["12|34"]["logZ"]) + 1e-3),
      verify={"dataset": False}, source="new")
plant("pail.zbar", [R(PMC, "{}Zbar == (1/3) sum_T Z_T")], "pail_r1",
      _bump_num(("marginal", "Zbar")), verify={"dataset": False}, source="V31 (Zbar tamper)")
plant("pail.winner", [R(PMC, "{}winner == the exact argmax")], "pail_r1",
      lambda c, ds: c["marginal"].__setitem__("winner", "14|23" if c["marginal"]["winner"] != "14|23" else "13|24"),
      verify={"dataset": False}, fragment="recomputed", source="V31 (winner tamper)")
plant("pail.fl_point", [R(PMC, "{}per_topology point / logZ bound to each leg's own view")], "pail_r3",
      lambda c, ds: c["marginal"]["per_topology"]["12|34"].__setitem__("point", float(c["marginal"]["per_topology"]["12|34"]["point"]) + 1e-3),
      verify={"dataset": False}, source="new")
plant("pail.fl_lme", [R(PMC, "{}ln Zbar == the protocol's log-mean-exp")], "pail_r3",
      lambda c, ds: c["marginal"].__setitem__("ln_Zbar", float(c["marginal"]["ln_Zbar"]) + 1e-3), verify={"dataset": False},
      source="V31 (float marginal tamper)")
plant("pail.fl_winner", [R(PMC, "{}winner == the float argmax")], "pail_r3",
      lambda c, ds: c["marginal"].__setitem__("winner", "14|23" if c["marginal"]["winner"] != "14|23" else "13|24"),
      verify={"dataset": False}, fragment="recomputed", source="new")
plant("pail.gm_block", [R(PMC, "{}seed-replicate SD blocks appear only on legs whose engine identity resolves to the GM lane pin")], "pail_r3",
      lambda c, ds: _leg(c)["engine"].__setitem__("gm_csmc", {"seed_replicate_sd": 0.1}), verify={"dataset": False},
      source="V31 (planted gm_csmc block)",
      extras=[R(PMC, "{}top margin (recomputed from the leg logs), the seed-replicate SD diagnostics", "the diagnostics row refuses the planted block too")])
plant("pail.margin", [R(PMC, "{}top margin (recomputed from the leg logs), the seed-replicate SD diagnostics")], "pail_r3",
      lambda c, ds: c["marginal"].__setitem__("top_margin", float(c["marginal"]["top_margin"]) + 1e-3), verify={"dataset": False},
      source="V31 (margin tamper)")
plant("pail.error", [R(PMC, "{}per-leg error bounds == each leg's own bound from the SHIPPED calibration file")], "pail_r3",
      lambda c, ds: c["marginal"].__setitem__("error_nats", 0.5), verify={"dataset": False}, fragment="live",
      source="V31 (error tamper)")
plant("pail.inf", [R(PMC, "{}unbounded legs {} (one-sided R2: lower endpoint -inf) propagate an INFINITE error")], "pail_r2_one_sided",
      lambda c, ds: c["marginal"].__setitem__("error_nats", 1e308), verify={"dataset": False}, fragment="1e+308",
      source="V31 (inf stand-in)",
      extras=[R(PMC, "{}per-leg error bounds == each leg's own bound from the SHIPPED calibration file", "the propagated error no longer equals the max leg bound")])
plant("pail.labels", [R(PM, "compound topology label and topology-prior label are the protocol's")], "pail_r1",
      _set(("topology",), "12|34"), verify={"dataset": False}, source="new")
plant("pail.claim", [R(PM, "claim register == the weakest leg register")], "pail_r3",
      _set(("register",), "R1"), verify={"dataset": False}, source="V31 (register upgrade)")
plant("row.deltas", [R(PR, "deltas cover every unordered pair of models exactly once")], "pail_row_r1",
      lambda c, ds: c["row"]["deltas"].__setitem__("planted", {}), verify={"dataset": False}, source="new")
plant("row.labels", [R(PR, "topology label, per-model prior blocks")], "pail_row_r1",
      lambda c, ds: c["row"].__setitem__("protocol", "x"), verify={"dataset": False}, source="new")
plant("row.model_labels", [R(PR, "row labels bound to the model families")], "pail_row_r1",
      _set(("model",), "JC69 vs K2P"), verify={"dataset": False}, source="V31 (row label law)")
plant("row.displayed", [R(PR, "every model's displayed register, ln Zbar_normalized, winner")], "pail_row_r1",
      lambda c, ds: c["row"]["models"]["JC"].__setitem__("ln_Zbar_normalized", float(c["row"]["models"]["JC"]["ln_Zbar_normalized"]) + 1e-3),
      verify={"dataset": False}, source="V31 (displayed marginal tamper)",
      extras=[R(PR, "every Delta recomputed from the marginals",
                "a Delta is the EXACT float difference of the two models' displayed ln Zbar_normalized (law F2): a moved display moves "
                "the difference the Delta must equal")])
plant("row.inf", [R(PR, "models {} rest on unbounded legs (one-sided R2)")], "pail_row_r2_one_sided",
      lambda c, ds: c["row"]["models"]["JC"].__setitem__("error_nats", 1e308), verify={"dataset": False}, fragment="1e+308",
      source="V31 (inf stand-in, row)",
      extras=[R(PR, "every model's displayed register, ln Zbar_normalized, winner", "the displayed error no longer equals the recomputed marginal's")])
plant("row.claim", [R(PR, "claim-register law (claim == weakest model register")], "pail_row_mixed",
      _set(("register",), "R1"), verify={"dataset": False}, source="V31 (mixed register law)")
plant("row.delta", [R(PR, "every Delta recomputed from the marginals")], "pail_row_r1",
      lambda c, ds: c["row"]["deltas"]["JC_minus_K2P"].__setitem__("ln", float(c["row"]["deltas"]["JC_minus_K2P"]["ln"]) + 1e-3),
      verify={"dataset": False}, source="V31 (Delta tamper)")
plant("row.delta_inf", [R(PR, "every Delta over an unbounded marginal")], "pail_row_r2_one_sided",
      lambda c, ds: c["row"]["deltas"][list(c["row"]["deltas"])[0]].__setitem__("error_nats", 1e308), verify={"dataset": False}, fragment="1e+308",
      source="V31 (inf stand-in, Delta)",
      extras=[R(PR, "every Delta recomputed from the marginals", "the Delta's error no longer equals the sum of the two")])


# ====================================================================
# the plants: R2 (the pinned receipts' certificates; the live lanes)
# ====================================================================
R2 = "_verify_r2"
V1 = "_verify_r2_stage2_v1"
S1 = "_verify_r2_stage1"
AR2 = "_verify_adequacy_r2"
FR = "_verify_r2_free"
JS = "_verify_r2_jcr_structure"
JCC = "_verify_r2_jcr_containment"
RR = "_rerun_register_row"


def _enc(c):
    return c["enclosure"]


def _lo_hi(c):
    return _rat(_enc(c)["Z_lo"]), _rat(_enc(c)["Z_hi"])


def _scale(factor, keep_lo=False):
    """mutate: the enclosure rewritten consistently to [lo, hi * factor]
    (or [lo * factor, hi * factor])."""
    def m(c, ds):
        lo, hi = _lo_hi(c)
        rewrite_enclosure(c, lo if keep_lo else lo * factor, hi * factor)
    return m


def _shift_up(c, ds):
    lo, hi = _lo_hi(c)
    d = (hi - lo) / 2 if hi > lo else F(1, 10 ** 9)
    rewrite_enclosure(c, lo + d, hi + d)


def _narrow(c, ds):
    lo, hi = _lo_hi(c)
    mid, rad = (lo + hi) / 2, (hi - lo) / 2
    rewrite_enclosure(c, mid - rad / 4, mid + rad / 4)


plant("r2.arith", [R(R2, "endpoint arithmetic (lo = mid-rad, hi = mid+rad, rad >= 0), exact")], "r2_v3_jc",
      _set(("enclosure", "Z_rad"), "1/3"), verify={"dataset": False}, source="V29 (c) / V32 (c) endpoint edits",
      extras=[R(R2, "enclosure text views bound to the exact endpoints", "under python-flint the formatter's string for the edited radius differs from the recorded text", needs=("flint",))])
plant("r2.label_law", [R(R2, "label-by-measurement law: register and one_sided DERIVED")], "r2_v3_jc",
      lambda c, ds: (c.__setitem__("register", "R2-one-sided"), c.__setitem__("one_sided", True)), verify={"dataset": False},
      fragment="Z_lo_positive", source="V29 (c) two-sided relabelled one-sided")
plant("r2.float_views", [R(R2, "log float views consistent with exact endpoints")], "r2_v3_jc",
      lambda c, ds: _enc(c).__setitem__("logZ_hi_float", float(_enc(c)["logZ_hi_float"]) + 1e-3), verify={"dataset": False},
      source="V32 (c) shifted endpoints")
plant("r2.text_views", [R(R2, "enclosure text views bound to the exact endpoints")], "r2_v3_jc",
      _set(("enclosure", "logZ_enclosure"), "[-0.100000, -0.099999]"), verify={"dataset": False}, source="V29 (c'') text views",
      needs=("flint",))
plant("r2.lane_witness", [R(R2, "lane RESOLVED from the pinned v1 module's own engine witnesses")], "r2_s1",
      _set(("engine", "stage"), "stage-2 relabel"), verify={"dataset": False}, fragment="stage1_witnesses",
      source="V9 (s2) engine.stage rewritten")
plant("r2.not_r2_engine", [R(R2, "engine identity is an R2 enclosure engine")], "r2_v3_jc",
      lambda c, ds: (c["engine"].__setitem__("sha256", __import__("phyloexact.lanes._pins", fromlist=["x"]).PIN_SHA256["r1_engine"]),
                     c["engine"].__setitem__("pin", "r1_engine")),
      verify={"dataset": False}, fragment="r1_engine", source="new")
plant("r2.rigor", [R(R2, "rigor document bound to the lane")], "r2_v3_jc",
      _set(("rigor_doc", "sha256"), "0" * 64), verify={"dataset": False}, source="V32 (c) rigor-doc sha edited")
plant("r2.v3_gate", [R(R2, "v3 box path: box_path 'v3' present; the certificate DECLARES")], "r2_v3_jc",
      _set(("partition_gate",), {"passed": False, "deficit": "1/2"}), verify={"dataset": False},
      source="V29 (c) partition gate edited to failed")
plant("r2.v3_gate_typed", [R(R2, "v3 box path: box_path 'v3' present; the certificate DECLARES")], "r2_v3_jc",
      _set(("partition_gate",), {"passed": True, "deficit": "0"}), verify={"dataset": False},
      source="V29 (c') the typed gate without the lane's leaf count")
plant("r2.v3_gate_leaves", [R(R2, "v3 box path: box_path 'v3' present; the certificate DECLARES")], "r2_v3_jc",
      lambda c, ds: c["partition_gate"].__setitem__("leaves", 1), verify={"dataset": False},
      source="V29 (c') partition_gate.leaves := 1 (node_count.leaves kept)")
plant("r2.v3_node_leaves", [R(R2, "v3 box path: box_path 'v3' present; the certificate DECLARES")], "r2_v3_jc",
      lambda c, ds: c["node_count"].__setitem__("leaves", int(c["partition_gate"]["leaves"]) + 1), verify={"dataset": False},
      source="V29 (c') node_count.leaves := partition_gate.leaves + 1 (the gate's count kept)")
plant("ml.fit_pi", [R("_ml_fit_pi_binding", "{}: the label's provenance BOUND to the certificate's own fit record")], "r2_v3_ml",
      lambda c, ds: c["ml_fit"].__setitem__("pi", [0.7, 0.1, 0.1, 0.1]), verify={"dataset": False},
      source="V29 (c') / V9 (g5) ml_fit.pi := frequencies rounding to another 1/1000-simplex point (the pinned point and the label untouched)")
plant("ml.fit_pi_swapped", [R("_ml_fit_pi_binding", "{}: the label's provenance BOUND to the certificate's own fit record")], "r2_v3_ml",
      lambda c, ds: c["ml_fit"].__setitem__("pi", [c["ml_fit"]["pi"][1], c["ml_fit"]["pi"][0], c["ml_fit"]["pi"][3], c["ml_fit"]["pi"][2]]),
      verify={"dataset": False}, source="V9 (g5) the fitted frequencies permuted")
plant("r2.v3_graph", [R(R2, "v3 module graph: the recorded v2 and v1 module shas are their shipped pins")], "r2_v3_jc",
      _set(("engine", "v2_sha256"), "0" * 64), verify={"dataset": False}, source="new")
plant("r2.free_gate", [R(R2, "free-kappa lane: box_path 'v3' present and the certificate DECLARES")], "r2_free",
      _set(("partition_gate",), {"passed": False, "deficit": "1/2"}), verify={"dataset": False}, source="V34 (tamper battery)")
plant("r2.free_engine", [R(R2, "free-kappa lane drove the pinned v3 per-box engine")], "r2_free",
      _set(("engine", "v3_engine", "sha256"), "0" * 64), verify={"dataset": False}, source="V34 (tamper battery)")
plant("r2.v1_path", [R(R2, "v1 box path: box_path absent or 'v1'")], "r2_v1_gtr",
      _set(("box_path",), "v9"), verify={"dataset": False}, source="V29 (c) box_path edited to an unknown path")
plant("r2.free_claim", [R(R2, "free-parameter certificate: identity == the free-kappa lane's own pin")], "r2_v3_jc",
      _set(("free_parameters",), ["kappa"]), verify={"dataset": False}, source="V34 (free_parameters on a pinned-point identity)",
      twin={R(R2, "free-parameter certificate: identity == the free-kappa lane's own pin"): "r2_free"})
plant("r2.jcr_labels", [R(R2, "JC+R enclosure labels: exactly 'JC+R (r=R integer rate classes")], "r2_jcr_N8r2",
      _set(("prior",), "some other prior"), verify={"dataset": False}, source="V32 (c') label battery")
plant("r2.s1_labels", [R(R2, "stage-1 labels: exactly 'JC69' or 'JC-SR4' with the JC prior")], "r2_s1",
      _set(("model",), "HKY85"), verify={"dataset": False}, source="V36 (stage-1 relabel)")


def _zoo_kappa_relabel(c, ds):
    from .lanes import zoo_r2 as lz2
    pp = c["pinned_point"]
    pp["kappa"] = str(2 * _rat(pp["kappa"]))
    pp["s"] = None
    c["model"] = lz2.model_desc("HKY", pp)


plant("r2.zoo_labels", [R(R2, "zoo pinned-point labels: the model description recomputed from the pinned_point block")], "r2_v3_ml",
      lambda c, ds: c.__setitem__("model", c["model"].replace("HKY85", "HKY-85")), verify={"dataset": False},
      fragment="recomputed", source="V29 (c'') kappa relabel")
plant("r2.engine_labels", [R(R2, "engine pinned-point labels: the model description equals the pinned engine's own GTR+Gamma point")], "r2_v3_engine",
      _set(("prior",), "some other prior"), verify={"dataset": False}, fragment="recomputed", source="new")
plant("r2.engine_point", [R(R2, "engine pinned_point block bound to the pinned module's own GTR+Gamma point")], "r2_v1_gtr",
      lambda c, ds: c["pinned_point"].__setitem__("alpha", "1/3"), verify={"dataset": False}, fragment="engine",
      source="V9 (s10) forged engine pinned_point")
plant("r2.contain_one_sided", [R(R2, "independently recomputed R1 exact value lies below the certified upper bound Z_hi")], "r2_v3_one_sided_jc",
      _scale(F(1, 10 ** 30)), fragment="", source="V29 (c'') forged Z_hi / 1e30 at the JC point")
plant("r2.contain", [R(R2, "independently recomputed R1 exact value contained in [Z_lo, Z_hi] (exact arithmetic)")], "r2_v3_jc",
      _scale(F(1, 10 ** 30)), fragment="", source="V29 (c'') forged Z_hi / 1e30 at the JC point")


def _s1_doubled(c, ds):
    s6 = list(c["pinned_point"]["s"])
    s6[1] = _fstr(_rat(s6[1]) * 2)
    c["pinned_point"]["s"] = s6


def _kappa_relabel(c, ds):
    from .lanes import zoo_r2 as lz2
    c["pinned_point"]["kappa"] = _fstr(_rat(c["pinned_point"]["kappa"]) * 2)
    c["model"] = lz2.model_desc("HKY", c["pinned_point"])


plant("r2.s_binding", [R(R2, "stage-2 pinned_point.s BOUND to the exchangeability vector DERIVED from pinned_point.kappa")], "r2_v3_jc",
      _s1_doubled, verify={"dataset": False}, fragment="derived",
      source="V29 (c'') s[1] doubled with kappa kept (the binding emitted as its own VALUE row)")
plant("r2.s_binding_kappa", [R(R2, "stage-2 pinned_point.s BOUND to the exchangeability vector DERIVED from pinned_point.kappa")], "r2_v3_jc",
      _kappa_relabel, verify={"dataset": False}, fragment="derived",
      source="V29 (c'') kappa relabelled with s kept, the model string recomputed (the binding as its own VALUE row)")
plant("r2.zhi_above_1", [R(R2, "certified upper bound Z_hi at most 1")], "r2_v3_jc",
      lambda c, ds: rewrite_enclosure(c, _lo_hi(c)[0], F(10 ** 6)), verify={"dataset": False}, fragment="Z_hi",
      source="new: a certified upper bound above 1 refused by name in every mode (no lane certifies one)")

# ---- stage-2 v1
plant("v1.lattice", [R(V1, "stage-2 v1 structure: node_count.leaves lies on the pinned engine's OWN round lattice")], "r2_v1_gtr",
      lambda c, ds: c["node_count"].__setitem__("leaves", c["node_count"]["leaves"] + 1), verify={"dataset": False},
      fragment="leaves", source="V9 (s10) leaf witness off the lattice")
plant("v1.ncat", [R(V1, "stage-2 v1 structure: the zoo point's rate-category count is one of the lane's own families")], "r2_v1_gtrg4",
      _set(("pinned_point", "ncat"), 8), verify={"dataset": False}, fragment="families", source="V29 (c'') ncat := 8",
      extras=[R(R2, "zoo pinned-point labels: the model description recomputed from the pinned_point block", "the model description names the rate-category count"),
              R(R2, "stage-2 displayed texts BOUND", "ncat 8 is no zoo family: the route's stage / method texts cannot be recomputed for it, and the row fails by name")])
plant("v1.ml_form", [R(V1, "stage-2 v1 structure: an ML-fitted pinned point has the zoo's rationalization form")], "r2_v1_hky_ml",
      lambda c, ds: c["pinned_point"].__setitem__("pi", ["1/3", "1/3", "1/6", "1/6"]), verify={"dataset": False},
      fragment="pi", source="new",
      extras=[R(R2, "zoo pinned-point labels: the model description recomputed from the pinned_point block", "the model description names the pinned pi"),
              R("_ml_fit_pi_binding", "{}: the label's provenance BOUND to the certificate's own fit record", "the pinned pi no longer rationalizes from the fit record")])
plant("v1.contain_jc", [R(V1, "independently recomputed R1 exact value {} -- the zoo point pinned AT the JC point")], "r2_v1_jc_point",
      _scale(F(1, 10 ** 30)), fragment="", source="V29 (c'') forged Z_hi / 1e30 at the JC point (v1)")
plant("v1.rerun_scaled", [R(V1, "{} recompute: the pinned v1 engine REPRODUCED")], "r2_v1_gtr",
      _scale(F(1, 10 ** 30)), verify={"recompute": True}, fragment="disjoint", heavy=False,
      source="V9 (s10) the bound scaled by 1e-30 / V29 (c'')")
plant("v1.rerun_narrow", [R(V1, "{} recompute: the pinned v1 engine REPRODUCED")], "r2_v1_gtr",
      _narrow, verify={"recompute": True}, fragment="narrower", source="V9 (s10) narrower enclosure")
def _next_round(c, ds):
    """node_count.leaves := the NEXT round's count on the engine's lattice
    (the R1 gate's plant): the reproduction stops elsewhere or reproduces a
    different state -- the value row fails by name either way."""
    from .lanes import r2 as l2
    _init, batch = l2.v1_round_witness()
    c["node_count"]["leaves"] = c["node_count"]["leaves"] + batch


plant("v1.rerun_next_round", [R(V1, "{} recompute: the pinned v1 engine REPRODUCED")], "r2_v1_gtr",
      _next_round, verify={"recompute": True}, fragment="", source="V9 (s10) leaves := honest + batch (the next round)")
plant("v1.register", [R(V1, "{}: the register BOUND to the reproduction")], "r2_v1_hky_ml",
      lambda c, ds: rewrite_enclosure(c, F(1, 10 ** 12), _lo_hi(c)[1]), verify={"recompute": True},
      fragment="lower bound not certified by the reproduction", source="V29 (c'') Z_lo := 1e-12 relabelled R2",
      extras=[R(V1, "{} recompute: the pinned v1 engine REPRODUCED", "the lifted lower endpoint differs from the re-run's")])
plant("v1.register_one_sided", [R(V1, "{}: the register BOUND to the reproduction")], "r2_v1_gtr",
      lambda c, ds: rewrite_enclosure(c, F(0), _lo_hi(c)[1]), verify={"recompute": True},
      fragment="certified one-sided, reproduction two-sided",
      source="new: the converse arm -- a two-sided v1 enclosure's lower endpoint ZEROED and the certificate "
             "relabelled one-sided consistently: the re-run certifies a positive lower endpoint, so the one-sided certificate "
             "is not the engine's state at this round (the arm a coverage pass named as reachable and unplanted)",
      extras=[R(V1, "{} recompute: the pinned v1 engine REPRODUCED", "the zeroed lower endpoint differs from the re-run's")])

# ---- stage-1
plant("s1.N_used", [R(S1, "stage-1 structure: the dataset block's N_used is a positive integer")], "r2_s1",
      _set(("dataset", "N_used"), 9), source="new",
      extras=[R("_bind_dataset_block", "dataset block (kind, N_used, dropped_columns) is the provided dataset's", "the same N_used is held to the provided dataset's site count")])
plant("s1.dataset_kind", [R("_bind_dataset_block", "dataset block (kind, N_used, dropped_columns) is the provided dataset's")], "r2_s1",
      _set(("dataset", "kind"), "zzz"), fragment="kind",
      source="new: a single R2 branch's dataset block bound to the provided dataset (kind 'counts_raw' -> 'zzz' once rode a verified stage-1 certificate)")
plant("s1.grid", [R(S1, "stage-1 structure: node_count is EXACTLY the tensor grid the lane forces for N")], "r2_s1",
      _set(("node_count", "gl_nodes_per_axis"), 1), verify={"dataset": False}, fragment="want", source="V9 (s2) gl_nodes_per_axis := 1")
plant("s1.floor", [R(S1, "stage-1 structure: prec_bits a positive integer at most the shared precision ceiling")], "r2_s1",
      _set(("prec_bits",), 8), verify={"dataset": False}, fragment="rounding floor", source="V32 (c') prec_bits understated")
plant("s1.contain_one_sided", [R(S1, "independently recomputed R1 exact value lies below the certified upper bound Z_hi")], "r2_s1_one_sided",
      _scale(F(1, 10 ** 30)), fragment="", source="V9 (s2) narrowed interval",
      extras=[R(S1, "stage-1 enclosure value recompute: the lane re-run at the certificate's prec_bits",
                "the scaled enclosure differs from the re-run (REPRODUCED inside RECOMPUTE_N_MAX in the default mode as well)")])
plant("s1.contain", [R(S1, "independently recomputed R1 exact value contained in [Z_lo, Z_hi] (exact arithmetic)")], "r2_s1",
      _scale(F(1, 10 ** 30)), fragment="", source="V9 (R2 Z_lo tamper)",
      extras=[R(S1, "stage-1 enclosure value recompute: the lane re-run at the certificate's prec_bits",
                "the scaled enclosure differs from the re-run (REPRODUCED inside RECOMPUTE_N_MAX in the default mode as well)")])
plant("s1.rerun", [R(S1, "stage-1 enclosure value recompute: the lane re-run at the certificate's prec_bits")], "r2_s1_N41",
      _narrow, verify={"recompute": True}, fragment="narrower", heavy=False, source="V9 (s2) / (s19) N=41 re-run")
plant("s1.widen_lo", [R(S1, "stage-1 enclosure value recompute: the lane re-run at the certificate's prec_bits")], "r2_s1",
      lambda c, ds: rewrite_enclosure(c, _lo_hi(c)[0] / 1000, _lo_hi(c)[1]), verify={"recompute": True}, fragment="",
      source="new: Z_lo / 1000 with Z_hi kept -- the exact value stays contained; only the reproduction inside RECOMPUTE_N_MAX (recompute=True) refutes the wider-but-true enclosure")
plant("s1.widen_hi", [R(S1, "stage-1 enclosure value recompute: the lane re-run at the certificate's prec_bits")], "r2_s1",
      lambda c, ds: rewrite_enclosure(c, _lo_hi(c)[0], _lo_hi(c)[1] * 1000), verify={"recompute": True}, fragment="",
      source="new: Z_hi x 1000 with Z_lo kept -- containment kept, the reproduction refutes it")
plant("s1.widen_hi_1e6", [R(S1, "stage-1 enclosure value recompute: the lane re-run at the certificate's prec_bits")], "r2_s1",
      lambda c, ds: rewrite_enclosure(c, _lo_hi(c)[0], F(10 ** 6)), verify={"recompute": True}, fragment="",
      source="new: Z_hi := 1e6 -- a Z above 1 refused by name beside the reproduction",
      extras=[R(R2, "certified upper bound Z_hi at most 1", "an upper bound above 1 is one no lane certifies")])
plant("s1.zlo_zero", [R(RR, "{} enclosure register BOUND to the re-run")], "r2_s1",
      lambda c, ds: rewrite_enclosure(c, F(0), _lo_hi(c)[1]), verify={"recompute": True}, fragment="certified one-sided, reproduction two-sided",
      source="new: Z_lo := 0 relabelled R2-one-sided consistently -- the reproduction inside RECOMPUTE_N_MAX certifies a positive lower endpoint",
      extras=[R(S1, "stage-1 enclosure value recompute: the lane re-run at the certificate's prec_bits", "the lower endpoint moved to zero differs from the re-run's")])
plant("s1.zlo_lifted", [R(RR, "{} enclosure register BOUND to the re-run")], "r2_s1_one_sided",
      lambda c, ds: rewrite_enclosure(c, _lo_hi(c)[1] / F(10 ** 6), _lo_hi(c)[1]), verify={"recompute": True},
      fragment="lower bound not certified by the reproduction",
      source="new: the converse arm -- a positive certified lower bound relabelled two-sided R2 consistently where the "
             "re-run's lower endpoint is non-positive (a lower bound no run of the lane made)",
      extras=[R(S1, "stage-1 enclosure value recompute: the lane re-run at the certificate's prec_bits", "the lifted lower endpoint differs from the re-run's")])
plant("s1.rerun_register", [R(RR, "{} enclosure register BOUND to the re-run")], "r2_s1_N41",
      lambda c, ds: rewrite_enclosure(c, F(0), _lo_hi(c)[1]), verify={"recompute": True},
      fragment="certified one-sided, reproduction two-sided", source="V9 (s19) / V32 register bound to the re-run",
      extras=[R(S1, "stage-1 enclosure value recompute: the lane re-run at the certificate's prec_bits", "the lower endpoint moved to zero differs from the re-run's")])

# ---- R2-adequacy
def _legs(c):
    return [c["enclosure_legs"]["Z_data"]] + list(c["enclosure_legs"]["Z_plus_class"].values())


plant("ar2.kind", [R(AR2, "kind is 'adequacy-check' on the R2-adequacy register")], "adeq_r2",
      _set(("kind",), "model-grade"), verify={"dataset": False}, source="new",
      extras=[R("_bind_top_level_keys", "the certificate's TOP-LEVEL key set is CLOSED for its kind / register", "relabelled 'model-grade', the adequacy certificate's own keys are foreign to the grade kind's closed set")])
plant("ar2.observed_float", [R(AR2, "observed_freq.float views == n_k / N")], "adeq_r2",
      _set(("table", 0, "observed_freq", "float"), 0.9),
      source="new: the DISPLAYED float of an observed frequency on the R2 route bound to n_k / N as on the R1 / R3 routes (0.5 -> 0.9 once verified)")
plant("ar2.model", [R(AR2, "model label is EXACTLY 'JC69' with the JC prior")], "adeq_r2",
      _set(("model",), "K2P"), verify={"dataset": False}, source="V30 (e') model relabelled 'K2P'")
plant("ar2.law", [R(AR2, "register-law statement and module version are the adequacy lane's")], "adeq_r2",
      _set(("register_law",), "R2-adequacy = float estimates"), verify={"dataset": False}, source="V30 (e') register_law rewritten")
plant("ar2.class_system", [R(AR2, "class system is the JC fold-15 system")], "adeq_r2",
      _set(("table", 1, "multiplicity"), 24), verify={"dataset": False}, source="V30 (e) a class multiplicity")
plant("ar2.observed", [R(AR2, "observed frequencies are the exact n_k / N")], "adeq_r2",
      _bump_num(("table", 0, "observed_freq")), verify={"dataset": False}, source="new")
plant("ar2.leg_bound", [R(AR2, "every leg bound to the compound")], "adeq_r2",
      lambda c, ds: c["enclosure_legs"]["Z_plus_class"]["xxyy"].__setitem__("prior", "x"), verify={"dataset": False},
      source="V30 (e) leg binding", extras=[R(AR2, "every leg verifies as an R2 certificate", "the leg's own label row fails inside the leg report")])
plant("ar2.summary", [R(AR2, "one precision and one engine across the legs")], "adeq_r2",
      _set(("enclosure", "legs"), 15), verify={"dataset": False}, source="V30 (e') enclosure summary edits")
plant("ar2.leg_relabel", [R(AR2, "every leg bound to the compound")], "adeq_r2",
      lambda c, ds: (c["enclosure_legs"]["Z_plus_class"]["xxxx"].__setitem__("register", "R2-one-sided"),
                     c["enclosure_legs"]["Z_plus_class"]["xxxx"].__setitem__("one_sided", True)),
      verify={"dataset": False}, source="V30 (e) a leg relabelled R2-one-sided",
      extras=[R(AR2, "every leg verifies as an R2 certificate", "the leg's own label law fails inside the leg report")])
def _leg_one_sided(c, ds):
    leg = c["enclosure_legs"]["Z_plus_class"]["xxxx"]
    rewrite_enclosure(leg, F(0), _lo_hi(leg)[1])


plant("ar2.label_law", [R(AR2, "label law: R2-adequacy iff every leg is two-sided")], "adeq_r2",
      _leg_one_sided, verify={"dataset": False}, fragment="two_sided_legs", source="V30 (e) a leg made one-sided consistently",
      extras=[R(AR2, "every leg bound to the compound", "a one-sided leg is not two-sided R2")])


def _double_leg(c, ds):
    e = c["enclosure_legs"]["Z_data"]["enclosure"]
    for k in ("Z_lo", "Z_hi", "Z_mid", "Z_rad"):
        q = _rat(e[k])
        e[k] = f"{2 * q.numerator}/{q.denominator}"
    from .logview import ln_down as _ln_down, ln_up as _ln_up
    _lo2, _hi2 = _rat(e["Z_lo"]), _rat(e["Z_hi"])
    e["logZ_lo_float"] = _ln_down(_lo2.numerator, _lo2.denominator) if _lo2 > 0 else _cx.INF_NEG
    e["logZ_hi_float"] = _ln_up(_hi2.numerator, _hi2.denominator)
    try:
        from flint import fmpq
        from .lanes import r2 as l2
        mid, rad = _rat(e["Z_mid"]), _rat(e["Z_rad"])
        v = l2.enclosure_views(fmpq(mid.numerator, mid.denominator), fmpq(rad.numerator, rad.denominator))
        e["logZ_enclosure"], e["endpoint_encoding"] = v["logZ_enclosure"], v["endpoint_encoding"]
    except ImportError:
        pass


plant("ar2.sum_identity", [R(AR2, "legs consistent with the sum identity (1 in [sum lo, sum hi])")], "adeq_r2",
      _double_leg, verify={"dataset": False}, fragment="", source="V30 (e) Z_data leg enclosure doubled consistently")
plant("ar2.table", [R(AR2, "table, sum bounds and discrepancy backing recomputed from the legs")], "adeq_r2",
      lambda c, ds: c["table"][0]["predictive"].__setitem__("lo", dict(c["table"][0]["predictive"]["hi"])), verify={"dataset": False},
      source="V30 (e) predictive lower bound raised")
plant("ar2.float_views", [R(AR2, "probability / residual / sum float views are outward views")], "adeq_r2",
      lambda c, ds: c["table"][0]["predictive"].__setitem__("hi_float", 7.0), fragment="hi_float",
      source="new (law F3 exact): a probability view WIDENED to 7.0 -- still 'outward' of the certified bound, and "
             "once verified -- is refused by name: every view is recomputed from the certified exact bound with the lane's one "
             "rounding function (the correctly rounded float, one ulp outward) and compared EXACTLY", needs=("flint",))
plant("ar2.float_views_inward", [R(AR2, "probability / residual / sum float views are outward views")], "adeq_r2",
      lambda c, ds: c["predictive_sum_identity"]["sum_bounds"].__setitem__("hi_float", 0.5), fragment="sum_bounds.hi_float",
      source="V31 (an inward sum view)", needs=("flint",))
plant("ar2.log_views", [R(AR2, "log float views (D, predictive and saturated log-loss per site) are outward views")], "adeq_r2",
      lambda c, ds: c["discrepancy"].__setitem__("D_hi_nats_per_site", c["discrepancy"]["D_hi_nats_per_site"] * 2.0), fragment="D_hi_nats_per_site",
      source="new (law F3 exact): the headline D's upper view DOUBLED -- still outward, once verified -- is refused by "
             "name: each log view is recomputed with the lane's one rounding function (the arb ball of the log, its directed bound, "
             "one ulp outward) and compared EXACTLY", needs=("flint",))
plant("ar2.sentence", [R(AR2, "the certified sentence is present verbatim")], "adeq_r2",
      lambda c, ds: c.__setitem__("certified_statement", c["certified_statement"].replace("Certified", "Estimated")),
      verify={"dataset": False}, source="V30 (e) the certified sentence reworded")
plant("ar2.note", [R(AR2, "the route note is present naming the sixteen stage-1 enclosures")], "adeq_r2",
      _set(("notes",), ["nothing certified"]), verify={"dataset": False}, source="V30 (e') the route note replaced",
      extras=[R(AR2, "summary prec_bits at most the shared precision ceiling", "the ceiling row reads the note row's verdict")])
plant("ar2.counts", [R(AR2, "table counts n_k equal the dataset's fold-class counts")], "adeq_r2",
      _set(("topology",), "13|24"), fragment="", source="V30 (e) one count moved / new",
      extras=[R(AR2, "every leg bound to the compound", "the legs carry the honest split"),
              R(AR2, "every leg's dataset_sha256 is the hash of the base counts", "the legs' hashes were derived under the honest split")])
plant("ar2.dataset_block", [R("_bind_dataset_block", "dataset block (kind, N_used, dropped_columns) is the provided dataset's")], "adeq_r2",
      _set(("dataset", "dropped_columns"), 1), fragment="dropped_columns", needs=("flint",),
      source="V30 (the compound's dataset block edited); through the ONE binder like every kind")
plant("ar2.leg_dataset_block", [R(AR2, "every enclosure leg's dataset block through the ONE binder")], "adeq_r2",
      lambda c, ds: c["enclosure_legs"]["Z_data"]["dataset"].__setitem__("planted", 1), fragment="Z_data",
      source="new: an extra key on the Z_data leg's dataset block -- every enclosure leg's block goes through the ONE "
             "binder against the fold-count dataset the compound's own table implies, in every mode (N_used alone once was bound)",
      extras=[R(AR2, "every leg verifies as an R2 certificate", "the leg's own shape law (an extra key) fails inside the leg's report too")])
plant("ar2.leg_dataset_block_nods", [R(AR2, "every enclosure leg's dataset block through the ONE binder")], "adeq_r2",
      lambda c, ds: c["enclosure_legs"]["Z_data"]["dataset"].__setitem__("planted", 1), fragment="Z_data", verify={"dataset": False},
      source="new: the same extra key WITHOUT the dataset -- the legs' datasets are built from the table, so the binder runs",
      extras=[R(AR2, "every leg verifies as an R2 certificate", "the leg's own shape law (an extra key) fails inside the leg's report too")])
plant("ar2.leg_dataset_block_plus", [R(AR2, "every enclosure leg's dataset block through the ONE binder")], "adeq_r2",
      lambda c, ds: c["enclosure_legs"]["Z_plus_class"]["xxxy"]["dataset"].__setitem__("planted", 1), fragment="xxxy",
      source="new: an extra key on one Z_plus_class leg's dataset block",
      extras=[R(AR2, "every leg verifies as an R2 certificate", "the leg's own shape law (an extra key) fails inside the leg's report too")])
plant("ar2.leg_dataset_kind", [R(AR2, "every enclosure leg's dataset block through the ONE binder")], "adeq_r2",
      lambda c, ds: c["enclosure_legs"]["Z_plus_class"]["xxyy"]["dataset"].__setitem__("kind", "sequences"), fragment="xxyy",
      source="new: a Z_plus_class leg's dataset kind flipped ('counts_fold' -> 'sequences')")
plant("ar2.leg_dataset_recoding", [R(AR2, "every enclosure leg's dataset block through the ONE binder")], "adeq_r2",
      lambda c, ds: c["enclosure_legs"]["Z_data"]["dataset"].__setitem__("recoding", {"scheme": "SR4"}), fragment="recoding",
      source="new: a recoding sub-block planted on the Z_data leg's block (refused under the JC69 label by the binder)",
      extras=[R(AR2, "every leg verifies as an R2 certificate", "the leg's own shape law (a recoding sub-block under JC69) fails inside the leg's report too")])
plant("ar2.leg_sha", [R(AR2, "every leg's dataset_sha256 is the hash of the base counts")], "adeq_r2",
      lambda c, ds: c["enclosure_legs"]["Z_plus_class"]["xyzw"].__setitem__("dataset_sha256", "f" * 64), source="V30 (e) a leg's dataset_sha256")


def _narrow_leg(c, ds):
    """The Z_data leg narrowed consistently (the R2-adequacy gate's own
    plant) and the table rebuilt through the lane's own arithmetic."""
    from .lanes import adequacy as lad
    leg = c["enclosure_legs"]["Z_data"]
    lo, hi = _rat(leg["enclosure"]["Z_lo"]), _rat(leg["enclosure"]["Z_hi"])
    mid, rad = (lo + hi) / 2, (hi - lo) / 4
    rewrite_enclosure(leg, mid - rad, mid + rad)
    system = lad._jc_class_system()
    counts = {r["class"]: int(r["n"]) for r in c["table"]}
    N = c["N"]
    Z0 = (mid - rad, mid + rad)
    Zk = {lab: (_rat(l["enclosure"]["Z_lo"]), _rat(l["enclosure"]["Z_hi"])) for lab, l in c["enclosure_legs"]["Z_plus_class"].items()}
    b = lad.r2_bounds_from_legs(system, counts, N, Z0, Zk)
    for r in c["table"]:
        lab = r["class"]
        for key, src in (("ratio_bounds", b["raw"][lab]), ("predictive", b["sharp"][lab]), ("residual_pred_minus_obs", b["resid"][lab])):
            tgt = r["predictive"]["ratio_bounds"] if key == "ratio_bounds" else r[key]
            tgt["lo"], tgt["hi"] = {"num": str(src[0].numerator), "den": str(src[0].denominator)}, {"num": str(src[1].numerator), "den": str(src[1].denominator)}
            if "lo_float" in tgt:
                tgt["lo_float"], tgt["hi_float"] = math.nextafter(float(src[0]), -math.inf), math.nextafter(float(src[1]), math.inf)
    psi = c["predictive_sum_identity"]["sum_bounds"]
    psi["lo"], psi["hi"] = {"num": str(b["sum"][0].numerator), "den": str(b["sum"][0].denominator)}, {"num": str(b["sum"][1].numerator), "den": str(b["sum"][1].denominator)}
    psi["lo_float"], psi["hi_float"] = math.nextafter(float(b["sum"][0]), -math.inf), math.nextafter(float(b["sum"][1]), math.inf)
    disc = c["discrepancy"]
    for key, src in (("exact_backing_exp_N_D", b["ratio"]), ("exact_backing_prod_p_pow_n", b["P"])):
        disc[key]["lo"], disc[key]["hi"] = {"num": str(src[0].numerator), "den": str(src[0].denominator)}, {"num": str(src[1].numerator), "den": str(src[1].denominator)}
    disc["gibbs_floor_applied"] = bool(b["gibbs_floor_applied"])


plant("ar2.rerun", [R(AR2, "the sixteen enclosures re-run at prec={} bits reproduce the certified legs")], "adeq_r2",
      _narrow_leg, fragment="narrower", source="V30 (e'') consistent narrowing of the Z_data leg")
def _scale_legs(c, ds):
    """Every one of the sixteen legs scaled by 1e-30 consistently: every
    ratio the table reads is unchanged, so the table identities hold and
    the re-run and the exact containment alone refute the legs."""
    for leg in _legs(c):
        lo, hi = _lo_hi(leg)
        rewrite_enclosure(leg, lo * F(1, 10 ** 30), hi * F(1, 10 ** 30))


plant("ar2.contain", [R(AR2, "independently recomputed exact R1 values contained")], "adeq_r2",
      _scale_legs, fragment="legs", source="V30 (d) / new",
      extras=[R(AR2, "the sixteen enclosures re-run at prec={} bits reproduce the certified legs", "every scaled leg differs from its re-run")])

# ---- free-kappa
# ---- the DIRECTED float views (format 0.2.2): a view INSIDE its exact endpoint is refused by name
plant("s1.view_inside", [R("_verify_r2", "float views DIRECTED: logZ_lo_float <= ln Z_lo and ln Z_hi <= logZ_hi_float")], "r2_s1",
      lambda c, ds: c["enclosure"].__setitem__("logZ_lo_float", math.nextafter(math.nextafter(math.nextafter(float(c["enclosure"]["logZ_lo_float"]), math.inf), math.inf), math.inf)),
      verify={"dataset": False}, fragment="INSIDE", source="new: logZ_lo_float moved three ulps UP (inside the exact lower endpoint; law F3's envelope still holds) -- the directed-view row refuses it by name")
plant("ts.view_inside", [R(TS, "summary float views DIRECTED: ln_Z_total_lo <= ln(Z_total_lo)")], "tsum_r2",
      lambda c, ds: c["summary"].__setitem__("ln_Z_total_hi", math.nextafter(math.nextafter(math.nextafter(float(c["summary"]["ln_Z_total_hi"]), -math.inf), -math.inf), -math.inf)),
      verify={"dataset": False}, fragment="inside", source="new: the sum's ln_Z_total_hi moved three ulps DOWN (inside the exact upper endpoint) -- refused by name")
# ---- the model comparison's error figure (format 0.2.2)
plant("cmp.error_nats", [R(CMP, "comparison.error_nats is the two legs' live error figures summed")], "cmp_r1",
      lambda c, ds: c["comparison"].__setitem__("error_nats", 0.5), verify={"dataset": False}, fragment="live",
      source="new: comparison.error_nats := 0.5 on an R1 / R1 comparison (the legs' figures sum to 0) -- refused by name")
plant("cmp.error_nats_none", [R(CMP, "comparison.error_nats is the two legs' live error figures summed")], "cmp_r3",
      lambda c, ds: c["comparison"].__setitem__("error_nats", 0.01), verify={"dataset": False}, fragment="live",
      source="new: comparison.error_nats := 0.01 on a comparison whose R3 legs are UNGRADED (budget 2000: the field is None with an error_note) -- refused by name")
plant("free.parameter", [R(FR, "free-kappa certificate names its one free parameter")], "r2_free",
      _set(("free_parameters",), ["alpha"]), verify={"dataset": False}, source="new")
plant("free.labels", [R(FR, "free-kappa labels: the model description and the prior recomputed")], "r2_free",
      _set(("pinned_point", "ncat"), 4), verify={"dataset": False}, source="V34 (tamper battery) / V9 (s4)")
plant("free.tiling", [R(FR, "kappa tiling identity: the boxes tile [0, inf) exactly")], "r2_free",
      lambda c, ds: c["theta_partition"]["boxes"][0].__setitem__("kappa_lo", "1/2"), verify={"dataset": False},
      source="V34 (tamper battery) / V9 (s4) kappa_lo",
      extras=[R(FR, "prior masses recomputed from the exact kappa endpoints (arb", "the box's mass was computed for the honest endpoints")])
plant("free.legs", [R(FR, "every kappa-box leg: exact mass bounds in [0,1]")], "r2_free",
      lambda c, ds: c["theta_partition"]["boxes"][0].__setitem__("mass_hi", "2"), verify={"dataset": False}, source="V34 (tamper battery)",
      extras=[R(FR, "assembled total recomputed from the legs", "the total reads the edited mass"),
              R(FR, "prior masses recomputed from the exact kappa endpoints (arb", "the recorded mass no longer equals the recomputed")])
plant("free.total", [R(FR, "assembled total recomputed from the legs")], "r2_free",
      _bump_num(("theta_partition", "total_from_boxes", "Z_hi")), verify={"dataset": False}, source="V34 (tamper battery)")
plant("free.masses", [R(FR, "prior masses recomputed from the exact kappa endpoints (arb")], "r2_free",
      lambda c, ds: c["theta_partition"]["boxes"][0].__setitem__("mass_lo", "0"), verify={"dataset": False}, source="V34 (tamper battery)")
plant("free.engine_block", [R(FR, "free-kappa engine block: pin label 'free_r2_lane'")], "r2_free",
      _set(("engine", "lane"), "phyloexact/lanes/r2.py"), verify={"dataset": False}, source="new")
plant("free.leg_leaves", [R(FR, "every kappa-box leg: exact mass bounds in [0,1]")], "r2_free",
      lambda c, ds: c["theta_partition"]["boxes"][0]["partition_gate"].__setitem__("leaves", int(c["theta_partition"]["boxes"][0]["leaves"]) + 1),
      verify={"dataset": False}, source="V34 (d') a box's partition_gate.leaves contradicting the box's own leaf count")
plant("free.leaves_total", [R(FR, "every kappa-box leg: exact mass bounds in [0,1]")], "r2_free",
      lambda c, ds: c["node_count"].__setitem__("leaves", int(c["node_count"]["leaves"]) + 1),
      verify={"dataset": False}, source="V34 (d') the boxes' leaf counts contradicting node_count.leaves")


def _free_rebuild(cc):
    """The free-kappa totals and the enclosure (endpoints, views, the
    one-sided flag and register) rebuilt from the boxes' bounds, exactly
    as the lane assembles them -- so only a reference row can catch the
    edited bounds."""
    from flint import fmpq
    from .lanes import r2 as _l2
    tp = cc["theta_partition"]
    lo = sum(Fraction(b["mass_lo"]) * Fraction(b["Z_lo"]) for b in tp["boxes"])
    hi = sum(Fraction(b["mass_hi"]) * Fraction(b["Z_hi"]) for b in tp["boxes"])
    tp["total_from_boxes"] = {"Z_lo": str(lo), "Z_hi": str(hi)}
    mid, rad = (lo + hi) / 2, (hi - lo) / 2
    e = cc["enclosure"]
    e["Z_lo"], e["Z_hi"], e["Z_mid"], e["Z_rad"] = str(lo), str(hi), str(mid), str(rad)
    v = _l2.enclosure_views(fmpq(mid.numerator, mid.denominator), fmpq(rad.numerator, rad.denominator))
    for k_ in ("logZ_lo_float", "logZ_hi_float", "logZ_enclosure"):
        e[k_] = v[k_]
    cc["one_sided"] = lo <= 0
    cc["register"] = "R2-one-sided" if lo <= 0 else "R2"
    return cc


def _free_scale_all(c, ds):
    """every box's Z bounds scaled by 1e-3 with the totals and the enclosure rebuilt."""
    for b in c["theta_partition"]["boxes"]:
        b["Z_lo"] = str(Fraction(b["Z_lo"]) / 1000)
        b["Z_hi"] = str(Fraction(b["Z_hi"]) / 1000)
    return _free_rebuild(c)


def _free_lower_one(c, ds):
    """one box's Z_hi (the first box NOT containing kappa = 1) lowered
    below the lane's exact Z(kappa) at that box's probe kappa, the totals
    rebuilt: only the exact oracle (recompute=True) catches it."""
    from .lanes import free_r2 as _lf
    pats = _lf._patterns(ds, c["topology"])
    pi = [Fraction(x) for x in c["pinned_point"]["pi"]]
    for b in c["theta_partition"]["boxes"]:
        a = Fraction(b["kappa_lo"])
        hi_ = None if b["kappa_hi"] == "inf" else Fraction(b["kappa_hi"])
        if a <= 1 and (hi_ is None or 1 <= hi_):
            continue
        kappa = (a + 1) if hi_ is None else ((a + hi_) / 2 if a > 0 else hi_ / 2)
        Z = _lf.exact_Z_at_kappa(pats, pi, kappa)
        b["Z_hi"] = str(Z / 2)
        if Fraction(b["Z_lo"]) > Z / 2:
            b["Z_lo"] = str(Z / 4)
        break
    return _free_rebuild(c)


plant("free.jc_point", [R(FR, "free-kappa exact reference at the JC point")], "r2_free_n3",
      _free_scale_all, verify={"dataset": True}, source="V34 (d') every box's Z bounds scaled by 1e-3 with the totals and the enclosure rebuilt (recompute 'auto')")
plant("free.jc_point_r2_free", [R(FR, "free-kappa exact reference at the JC point")], "r2_free",
      _free_scale_all, verify={"dataset": True}, source="V34 (d') the same on the four-site fixture (recompute 'auto')")
plant("free.jc_point_and_oracle", [R(FR, "free-kappa exact reference at the JC point"), R(FR, "free-kappa exact oracle cross-check")], "r2_free_n3",
      _free_scale_all, verify={"dataset": True, "recompute": True},
      source="V34 (d') every box's Z bounds scaled by 1e-3 with the totals and the enclosure rebuilt (recompute=True: both references)")
plant("free.oracle", [R(FR, "free-kappa exact oracle cross-check")], "r2_free_n3",
      _free_lower_one, verify={"dataset": True, "recompute": True},
      source="V34 (d') one box's Z_hi lowered below the oracle's exact Z at that box's probe kappa (totals rebuilt)")

# ---- JC+R enclosure (the shipped ladder's certificates on the tRNA-Gln prefixes)
def _relabel_r(c, ds, R2_):
    """The JC+R gate's FULLY consistent rate-class relabel."""
    from .lanes import jcr_r2 as lj2
    st = c["engine"]["stats"]
    N = int(st["N"])
    n_want, outer = lj2.grid_shape(N, R2_)
    g = lj2.grid_points(N, R2_)
    st["R"], st["gl_nodes"], st["outer_stick_nodes"], st["grid_points"] = R2_, n_want, list(outer), g
    nc = c["node_count"]
    nc["gl_nodes_per_axis"], nc["outer_stick_nodes"], nc["total_grid_points"] = n_want, list(outer), g
    c["model"] = f"JC+R (r={R2_} integer rate classes, ladder 1..{R2_}, Dirichlet(1,..,1) weights)"
    mode = f"jcr-r2 (integer-rate mixture, r={R2_}, ladder 1..{R2_}; tensor-GL x exact weight integral)"
    c["engine"]["mode"] = mode
    ident = lj2.lane_id(mode)
    c["engine"]["lane"], c["engine"]["stage"] = ident["lane"], ident["stage"]
    c["method"] = (f"tensor Gauss-Legendre over the 5 branch variables (n = ceil(({R2_}N+1)/2) = "
                   f"{n_want} nodes per axis, exact for per-axis degree <= 2n-1 >= {R2_}N) x the "
                   f"Dirichlet(1,..,1) weight integral in stick-breaking coordinates (outer sticks "
                   f"by certified GL, the last stick integrated exactly in arb_poly); arb balls "
                   f"throughout; exact fmpq interval assembly")


plant("jcr.nodes", [R(JS, "JC+R enclosure structure: node_count and engine.stats carry the node counts")], "r2_jcr_N8r2",
      _set(("node_count", "gl_nodes_per_axis"), 1), verify={"dataset": False}, source="V32 (c') node_count edited")
plant("jcr.N_used", [R(JS, "JC+R enclosure structure: engine.stats.N == the dataset block's N_used")], "r2_jcr_N8r2",
      _set(("dataset", "N_used"), 1), verify={"dataset": False}, source="V32 (c') N_used edited")
plant("jcr.strings", [R(JS, "JC+R enclosure structure: engine.mode, engine.lane, engine.stage and method")], "r2_jcr_N8r2",
      _set(("method",), ""), verify={"dataset": False}, source="V32 (c') method blanked")
plant("jcr.topology", [R(JS, "JC+R enclosure structure: the topology is a quartet split key")], "r2_jcr_N8r2",
      _set(("topology",), "1|234"), verify={"dataset": False}, source="V32 (c') non-quartet key",
      extras=[R("_lane_arity", "arity derived from the resolved lane", "the lane's arity check reads the same key"),
              R(JS, "JC+R enclosure structure: the split bound by the class digest", "no split can be read from the key")])
plant("jcr.digest", [R(JS, "JC+R enclosure structure: the split bound by the class digest")], "r2_jcr_N14r1",
      _set(("topology",), "13|24"), fragment="recomputed", source="V32 (c'') topology relabel with the dataset",
      extras=[R(JS, "JC+R enclosure value recompute: the lane re-run under the certificate's split", "the lane re-run under the relabelled split is a different integral", needs=("flint",)),
              R(JCC, "independently recomputed exact JC+R value ({}) contained in [Z_lo, Z_hi]", "the exact value under the relabelled split lies outside")])
plant("jcr.floor", [R(JS, "JC+R enclosure structure: prec_bits is a positive integer at most JCR_R2_PREC_BITS_MAX")], "r2_jcr_N8r2",
      _set(("prec_bits",), 8), verify={"dataset": False}, fragment="rad_over_mid", source="V32 (c') prec_bits understated")
plant("jcr.rerun", [R(JS, "JC+R enclosure value recompute: the lane re-run under the certificate's split")], "r2_jcr_N8r2",
      _narrow, fragment="narrower", source="V32 (c'') enclosure shape plants", needs=("flint",))
plant("jcr.rerun_relabel_r", [R(JS, "JC+R enclosure value recompute: the lane re-run under the certificate's split")], "r2_jcr_N8r2",
      lambda c, ds: _relabel_r(c, ds, 1), fragment="", source="V32 (c') consistent r-relabel r=2 -> r=1", needs=("flint",),
      extras=[R(JCC, "independently recomputed exact JC+R value ({}) contained in [Z_lo, Z_hi]", "the exact JC+R value at r = 1 lies outside the r = 2 enclosure")])
plant("jcr.rerun_register", [R(RR, "{} enclosure register BOUND to the re-run")], "r2_jcr_N8r2",
      lambda c, ds: rewrite_enclosure(c, F(0), _lo_hi(c)[1]), fragment="certified one-sided, reproduction two-sided",
      source="V32 (c'') register bound to the re-run", needs=("flint",),
      extras=[R(JS, "JC+R enclosure value recompute: the lane re-run under the certificate's split", "the lower endpoint moved to zero differs from the re-run's")])
plant("jcr.contain_one_sided", [R(JCC, "independently recomputed exact JC+R value ({}) lies below the certified upper bound Z_hi")], "r2_jcr_N8r2",
      lambda c, ds: rewrite_enclosure(c, F(0), _lo_hi(c)[1] * F(1, 10 ** 30)), fragment="", source="V32 (c'') scaled one-sided",
      twin={R(JCC, "independently recomputed exact JC+R value ({}) lies below the certified upper bound Z_hi"): "r2_jcr_one_sided"},
      extras=[R(JS, "JC+R enclosure value recompute: the lane re-run under the certificate's split", "the scaled enclosure differs from the re-run", needs=("flint",)),
              R(RR, "{} enclosure register BOUND to the re-run", "the re-run certifies a positive lower endpoint", needs=("flint",))])
plant("jcr.contain", [R(JCC, "independently recomputed exact JC+R value ({}) contained in [Z_lo, Z_hi]")], "r2_jcr_N8r2",
      _scale(F(1, 10 ** 30)), fragment="", source="V32 (c'') scaled",
      extras=[R(JS, "JC+R enclosure value recompute: the lane re-run under the certificate's split", "the scaled enclosure differs from the re-run", needs=("flint",))])


# ====================================================================
# VALUE rows no plant reaches on any host this package is validated on:
# named here with the capability they need; gate V37 holds the shipped
# matrix's list to this one and lists them as NOT PLANTED by name
# ====================================================================
# ---- the GM lane's record row (reached by every GM-labelled certificate on
# every host; the package ships no GM calibration table, so the honest
# twin's three calibration rows fail by name: declared)
GMR = "_verify_r3_gm_record"
_GM_TWIN_FAILS = {
    R(R3, "calibration table is the lane's SHIPPED table"): "the GM lane ships no calibration table (no pin in the pin table)",
    R(R3, "calibration id + anchor-grading summary match the shipped table"): "no shipped table bound (the calibration-table row names why)",
    R(R3, "calibration tolerances block byte-equal to the shipped table's"): "no shipped table bound (the calibration-table row names why)",
}
_GM_RECORD_ROW = R(GMR, "GM lane record (engine.gm_csmc) bound to the certificate by the lane's own rules")
plant("gm.record_point", [_GM_RECORD_ROW], "r3_gm_pinned",
      lambda c, ds: c.__setitem__("point", c["point"] + 0.5), verify={"dataset": True, "recompute": False},
      fragment="point != replicate_mean", source="V17 (d) point += 0.5 (the gm_csmc record untouched)", twin_fails=_GM_TWIN_FAILS,
      note="the point bound EXACTLY to the numpy mean of the recorded replicates (the lane's own arithmetic)")
plant("gm.record_point_1e-9", [_GM_RECORD_ROW], "r3_gm_pinned",
      lambda c, ds: c.__setitem__("point", c["point"] + 9e-10), verify={"dataset": True, "recompute": False},
      fragment="point != replicate_mean", source="new: a shift inside the retired 1e-9 band", twin_fails=_GM_TWIN_FAILS)
plant("gm.record_sd", [_GM_RECORD_ROW], "r3_gm_pinned",
      lambda c, ds: c["engine"]["gm_csmc"].__setitem__("seed_replicate_sd", float(c["engine"]["gm_csmc"]["seed_replicate_sd"]) * (1 + 9e-10)),
      verify={"dataset": True, "recompute": False}, fragment="seed_replicate_sd != replicate_sd",
      source="new: the SD relabelled inside the retired relative 1e-9 band", twin_fails=_GM_TWIN_FAILS)
plant("gm.record_seeds", [_GM_RECORD_ROW], "r3_gm_pinned",
      lambda c, ds: c["engine"]["gm_csmc"].__setitem__("replicate_seeds", [float(x) for x in c["engine"]["gm_csmc"]["replicate_seeds"]]),
      verify={"dataset": True, "recompute": False}, fragment="is not a decimal integer",
      source="new: the seeds as floats (int() once truncated them) -- refused by the guarded integer parser by name", twin_fails=_GM_TWIN_FAILS)
plant("gm.record_budget", [_GM_RECORD_ROW], "r3_gm_pinned",
      lambda c, ds: c["engine"]["gm_csmc"].__setitem__("budget_particles", 256), verify={"dataset": True, "recompute": False},
      fragment="budget_particles != budget", source="V17 (d) gm_csmc.budget_particles := 256 (budget kept)", twin_fails=_GM_TWIN_FAILS)

plant("gm.record_point_live", [_GM_RECORD_ROW], "r3_gm_staged",
      lambda c, ds: c.__setitem__("point", c["point"] + 0.5), verify={"dataset": True, "recompute": False},
      fragment="point != replicate_mean", source="V17 (d) on the LIVE staged construction (needs numba: the front door's GM route)", twin_fails=_GM_TWIN_FAILS,
      note="the same plant on the certificate built live through the front door, where numba is present")
plant("gm.mode_not_csmc", [R(R3, "point bit-reproduction from budget+seed")], "r3_gm_pinned",
      _set(("estimator_mode",), "v2"), verify={"dataset": True}, fragment="must be 'csmc'",
      source="new: the GM certificate's estimator mode relabelled 'v2' -- the mode arm of the point row is reached on EVERY install "
             "now that the GM point's refusal (and this check before it) no longer waits for numba or a calibration record",
      extras=[R(R3, "budget at or above the estimator mode's floor (router.R3_BUDGET_MIN[estimator_mode]", "the v2 mode's budget floor differs")],
      twin_fails=_GM_TWIN_FAILS,
      twin_absent={R(R3, "point bit-reproduction from budget+seed"): "the honest GM certificate's point row is the named REFUSAL skip (never pass); the mode arm fails on the mutated path only"})

# ---- the stage-2 pinned-point PARSER (a structure row): a shape on a
# one-category point and a missing shape on a discrete-Gamma point, both on
# pinned fixtures (no capability class: they run on every install)
plant("r2.pp_alpha_at_ncat1", [R(R2, "stage-2 pinned_point block parses through the ONE guarded parser (verify._cert_fraction:")], "r2_v3_jc",
      _set(("pinned_point", "alpha"), "999"), verify={"dataset": False}, fragment="with ncat = 1",
      source="V29 (c'') alpha := '999' at ncat 1 (the lanes emit alpha null there)")
plant("r2.pp_alpha_null_ncat4", [R(R2, "stage-2 pinned_point block parses through the ONE guarded parser (verify._cert_fraction:")], "r2_v3_gtrg4",
      _set(("pinned_point", "alpha"), None), verify={"dataset": False}, fragment="absent or null with ncat",
      source="V29 (c'') alpha := null at ncat 4 (a discrete-Gamma point names its shape)")

# ---- the compound's block describes its legs' ONE row set (a
# recoded compound's block = the recoded rows'), dropped_columns in the row
# set, the leg's recoding keyed on its LABEL; the R3 top-level key set closed
# and n_evals bound to the re-run; the broader claim families; the
# non-degenerate recoding control (the recoding REMOVED fails the recount rows)
def _drop(d, key):
    """Delete ``key`` from the mapping (a mutate step returning None)."""
    d.pop(key, None)


DB_ROW = "dataset block (kind, N_used, dropped_columns) is the provided dataset's"
GRADING_ROW = "{}no certificate claim contradicts the verifier's grading fact"
ESS_ROW = "no certificate claim contradicts the verifier's effective-draw fact"
plant("r0sr4.recoding_removed", [R(R0, "{}: every generator fixes the pattern-class multiset"),
                                 R(R0, "{}: invariant classes == the recomputed row invariants' partition"),
                                 R(R0, "{}: brute-force stabilizer over S_{}"),
                                 R("_bind_dataset_block", DB_ROW)], "r0_sr4",
      lambda c, ds: _drop(c["dataset"], "recoding"), fragment="",
      extras=[R(R0, "pinned brute-force engine (S_4 / S_5) re-run: agrees with the certificate", "the pinned engine re-run on the raw rows disagrees with the recoded block")],
      source="new (corollary (d)): the recoding sub-block REMOVED from the R0 certificate of SR4-recoded amino-acid rows "
             "(plants.AA_ROWS, which the recoding CHANGES): the verifier then recounts on the rows AS SUPPLIED and the recorded raw "
             "block's generators, invariant partition and brute-force stabilizer no longer hold -- the recomputation rows FAIL, not "
             "only the recoded-sha row (on the degenerate 2-column rows once used they passed)")
plant("tsumsr4.compound_recoding_dropped", [R("_bind_dataset_block", DB_ROW)], "tsum_r1_sr4",
      lambda c, ds: _drop(c["dataset"], "recoding"), verify={"dataset": True}, fragment="supplied",
      source="a JC-SR4 COMPOUND whose own dataset block has its 'recoding' sub-block removed is read in the SUPPLIED-ROWS form "
             "(bound.compound_block_form: no sub-block on the compound while its legs carry one -- the form an earlier release wrote): "
             "its column count still matches the legs' (26 + 0), so the one-row-set row holds, but bound to the supplied rows' "
             "nucleotide-letter reading WITH the dataset the block's 26 recoded columns are not that reading's -- the dataset-block row "
             "FAILS by name")
plant("tsumsr4.compound_block_raw_reading", [R("verify_certificate", "dataset_sha256 matches the provided dataset")], "tsum_r1_sr4",
      lambda c, ds: c.__setitem__("dataset", {"kind": "sequences", "N_used": 3, "dropped_columns": 3}), verify={"dataset": True}, fragment="recomputed",
      source="the compound block replaced by the DNA-alphabet reading of the amino-acid rows ({sequences, N_used 3, dropped_columns 3}, no "
             "recoding, no alphabet): in the supplied-rows form that block IS the supplied rows' nucleotide-letter reading and its column "
             "count is the legs', so the block rows hold -- but its FIELD SET (no 'alphabet') names the bare hash form while the "
             "certificate's dataset_sha256 is the protein reading's alphabet-tagged form: held to the form the block names, the hash row "
             "FAILS (SPEC, THE DATASET HASH -- the field set decides, never a label)")
plant("tsumsr4.leg_recoding_stripped", [R(ORS, ORS_ROW)], "tsum_r1_sr4",
      lambda c, ds: _drop(c["sub_certificates"]["12|34"]["dataset"], "recoding"), fragment="disagree",
      extras=[R("_leg_report", "{} verifies ({} checks, {} skipped)", "the stripped leg's own shape row fails inside its report")],
      source="new: ONE leg's recoding sub-block stripped -- the leg's recoding is keyed on its MODEL LABEL (JC-SR4 -> SR4), so "
             "the one-row-set row itself names the label / block disagreement (a stripped-recoding splice), whatever the block says")
plant("cmp.one_rowset_dropped_columns", [R(ORS, ORS_ROW)], "cmp_r1",
      lambda c, ds: c["sub_certificates"]["A"]["dataset"].__setitem__("dropped_columns", c["sub_certificates"]["A"]["dataset"]["dropped_columns"] + 3),
      verify={"dataset": False}, fragment="dropped_columns",
      source="new: dropped_columns joins the one-row-set tuple -- a leg saying 3 more dropped columns than its sibling and "
             "the compound fails by name WITHOUT the dataset (once covered only by the NOT BOUND disclosure)")
plant("r3.n_evals_x1000", [R(R3, "n_evals == the re-run's own evaluation count")], "r3_jc",
      lambda c, ds: (c.__setitem__("n_evals", c["n_evals"] * 1000),
                     c["engine"]["estimator_certificate"].__setitem__("n_evals", c["n_evals"])),
      fragment="rerun",
      source="new: the evaluation count multiplied by 1000 on the certificate AND its embedded estimator record (the two "
             "agree with each other): held to the RE-RUN's own count, it fails by name -- a reported count bound to a quantity the "
             "verifier determines")
plant("r3.extra_top_level_key", [R("_bind_top_level_keys", "the certificate's TOP-LEVEL key set is CLOSED for its kind / register")], "r3_jc",
      lambda c, ds: c.__setitem__("N", 6000), verify={"dataset": False}, fragment="extra",
      source="new (the row moved to the dispatch in 14c): a top-level key the R3 producers never write ('N') rides no verified "
             "certificate -- the closed key set (verify.CERT_TOP_LEVEL_KEYS) fails it by name")
for _pid, _phrase in (("bare", "this point is graded"), ("caps", "GRADED"), ("period", "Graded."),
                      ("errbound_is", "the error bound is 0.03 nats"), ("errbound_hyphen", "error-bound 0.03 nats"),
                      ("certified_calibrated", "R3 certified calibrated: float-class"),
                      ("calibration_graded", "This point is calibration graded (JC anchors)")):
    plant(f"r3.grading_claim_{_pid}", [R("_r3_grading_rows", GRADING_ROW)], "r3_jc",
          (lambda ph: (lambda c, ds: c.__setitem__("notes", list(c["notes"]) + [ph])))(_phrase),
          verify={"dataset": False}, fragment="first_graded_budget",
          source=f"new: the graded-claim phrasing {_phrase!r} on an UNGRADED point -- the claim family is matched on the "
                 "normalised text (case, hyphens, spacing folded; the lanes' table clauses excised): ANY of 'graded' / 'error bound' / "
                 "'calibrated' is a grading claim and fails by name")
for _pid, _phrase in (("hyphen_caps", "LOW-ESS table"), ("effective_draws_few", "effective draws are few")):
    plant(f"afl.ess_claim_{_pid}", [R("_adequacy_ess_disclosure", ESS_ROW)], "adeq_r3",
          (lambda ph: (lambda c, ds: c.__setitem__("notes", list(c["notes"]) + [ph])))(_phrase),
          verify={"dataset": True}, fragment="low effective sample size",
          source=f"new: the low-ESS claim phrasing {_phrase!r} on a table whose re-run ESS is at or above the floor -- the "
                 "ESS vocabulary with a lowness word is the claim family; fails by name")

# ---- the closed top-level key set of EVERY kind, the R3 lane
# options, the R1 displayed blocks bound, the claim family's negated forms
CLOSED_ROW = "the certificate's TOP-LEVEL key set is CLOSED for its kind / register"
LANEOPT_ROW = "R3 by-route options held to the LANE the verifier resolved"
for _fx in ("r1_jc", "r2_s1", "r3_jc", "r0_n4", "cmp_r1", "tsum_r1", "grade_r1", "pail_r1", "pail_row_r1", "adeq_r1_jc", "pp_jc"):
    plant(f"keys.extra_top_level.{_fx}", [R("_bind_top_level_keys", CLOSED_ROW)], _fx,
          lambda c, ds: c.__setitem__("extra_claim", "an unread field riding the certificate"),
          verify={"dataset": False}, fragment="extra", **({"needs": ("flint",)} if _fx == "r2_s1" else {}),
          source=f"new: an extra top-level key on the {_fx} certificate -- the closed key set of its kind / register "
                 "(verify.CERT_TOP_LEVEL_KEYS) fails it by name, with or without the dataset")
plant("r3.lane_option_ml_fit", [R("_bind_r3_lane_options", LANEOPT_ROW)], "r3_jc",
      lambda c, ds: c.__setitem__("ml_fit", {"lnL_max": 123.4}), verify={"dataset": False}, fragment="free-kappa",
      source="new: a fabricated ml_fit block on a JC69 R3 certificate -- a free-kappa plug-in option foreign to the jc lane, "
             "fails by name")
plant("r3.lane_option_r2_available_junk", [R("_bind_r3_lane_options", LANEOPT_ROW)], "r3_jc",
      lambda c, ds: c.__setitem__("r2_available", "planted junk"), verify={"dataset": False}, fragment="router",
      source="new: r2_available replaced by a string -- held EQUAL to the router's own availability block, fails by name")
plant("r3.lane_option_r2_available_k2p", [R("_bind_r3_lane_options", LANEOPT_ROW)], "r3_k2p_prior",
      lambda c, ds: c.__setitem__("r2_available", True), verify={"dataset": False}, fragment="router",
      source="new: r2_available planted on a K2P R3 certificate (no R2 route for K2P: the key is absent on the honest "
             "certificate) -- present exactly when the router names a route, fails by name")
plant("r1.denominator_bound_forged", [R(R1, "the displayed denominator_bound block {bound, divides} == the verifier's own recomputed bound")], "r1_jc",
      lambda c, ds: c.__setitem__("denominator_bound", {"bound": "1", "divides": False, "lemma": "forged"}), fragment="recomputed",
      source="new: the R1 certificate's displayed denominator_bound replaced by a forged block -- held to the verifier's "
             "own recomputed bound (text and verdict), fails by name")
plant("r1.engine_stats_forged", [R("_bind_r1_engine_stats", "engine.stats (the lane's displayed summary) held key by key")], "r1_jc",
      lambda c, ds: (c["engine"]["stats"].__setitem__("m", 999), c["engine"]["stats"].__setitem__("N_B", -5)), fragment="differing",
      source="new: engine.stats.m := 999 and N_B := -5 on an R1 certificate -- held key by key to the exact "
             "recomputation's own result, fails by name")
plant("r1.r0_precheck_forged", [R("_bind_r0_precheck", "the displayed r0_precheck block")], "r1_jc",
      lambda c, ds: (c["r0_precheck"]["raw"].__setitem__("order", 1), c["r0_precheck"].__setitem__("forced_ties_involving_topology", [["12|34", "13|24"]])),
      source="new: a forged R0 pre-check summary (raw stabilizer order 1, a forced tie 12|34 ~ 13|24) on an R1 certificate -- "
             "recounted on the rows the lane saw, fails by name")
plant("r2v3.displayed_texts_stage", [R(R2, "stage-2 displayed texts BOUND")], "r2_v3_jc",
      lambda c, ds: c["engine"].__setitem__("stage", "stage-2 v1 box path (adaptive dyadic subdivision, matrix exponentials) at the pinned HKY point"),
      verify={"dataset": False}, fragment="displayed",
      source="new (the displayed-label law): a v3 zoo certificate's engine.stage rewritten to the v1 route's text -- the "
             "stage / method pair is recomputed from the resolved route (evidence.r2_stage2_texts) and the label fails by name")
plant("r2v3.displayed_texts_method", [R(R2, "stage-2 displayed texts BOUND")], "r2_v3_ml",
      lambda c, ds: c.__setitem__("method", str(c["method"]).replace("NCAT = 1 (no rate heterogeneity)", "discrete Gamma with certified Yang mean-rate bins")),
      verify={"dataset": False}, fragment="displayed",
      source="new (the displayed-label law): the method text's NCAT clause swapped for the Gamma clause on an HKY (ncat 1) point -- "
             "fails by name")
plant("r2v1.displayed_texts_stage", [R(R2, "stage-2 displayed texts BOUND")], "r2_v1_gtr",
      lambda c, ds: c["engine"].__setitem__("stage", "stage-2 GTR+Gamma4 v3 box path (second-order centered forms, log-u charts, corner-monotone positivity) at the engine's pinned point"),
      verify={"dataset": False}, fragment="displayed",
      source="new (the displayed-label law): the v1 GTR+Gamma certificate's engine.stage rewritten to the v3 route's text (the "
             "'stage-2 ' prefix the lane resolution reads kept) -- fails by name on the recomputed pair")
plant("free.displayed_texts", [R(FR, "free-kappa displayed texts BOUND")], "r2_free",
      lambda c, ds: c.__setitem__("method", "free-kappa stage-2: anything"), verify={"dataset": False}, fragment="displayed",
      source="new (the displayed-label law): the free-kappa certificate's method text rewritten -- bound to the route's own, fails by name")
plant("adeq3.engine_texts_mode", [R(AFL, "adequacy engine block's displayed texts BOUND")], "adeq_r3",
      lambda c, ds: c["engine"].__setitem__("mode", "exact"), verify={"dataset": False}, fragment="displayed",
      source="new (the displayed-label law): the labeled R3 adequacy certificate's engine.mode := 'exact' -- bound to the route's "
             "own text (verify.R3_ADEQUACY_ENGINE_MODE), fails by name")
plant("adeq3.engine_texts_extra_key", [R(AFL, "adequacy engine block's displayed texts BOUND")], "adeq_r3",
      lambda c, ds: c["engine"].__setitem__("stage", "stage-9"), verify={"dataset": False}, fragment="displayed",
      source="new (the displayed-label law): an extra key ('stage') planted on the adequacy engine block -- the block is exactly "
             "{pin, path, sha256, lane, mode}, fails by name")
plant("r3.anchor_register", [R(R3, "calibration id + anchor-grading summary match the shipped table")], "r3_jc",
      lambda c, ds: c["calibration"].__setitem__("anchor_register", "R3"), verify={"dataset": False}, fragment="anchor_register",
      source="new (the displayed-label law): calibration.anchor_register := 'R3' -- held to the pin-held table's own field, fails by name")
plant("r3.est_register_label", [R(R3, "embedded estimator record bound to the certificate")], "r3_jc",
      lambda c, ds: c["engine"]["estimator_certificate"].__setitem__("register", "R1-exact"), verify={"dataset": False}, fragment="register label",
      source="new (the displayed-label law): the embedded estimator record's register label := 'R1-exact' -- held to the pinned "
             "estimator package's own REGISTER, fails by name")
plant("r1.r0_precheck_deleted_strict", [R("verify_certificate", "the displayed r0_precheck block")], "r1_jc",
      lambda c, ds: _drop(c, "r0_precheck"), verify={"dataset": True, "strict": True}, fragment="STRICT",
      source="new (the r0_precheck presence law): r0_precheck DELETED from an R1 certificate -- under strict=True the "
             "verifier refuses its absence by name (without strict the same deletion leaves a NAMED skip, never a silently "
             "absent row)")
plant("r1.r0_precheck_not_mapping", [R("_bind_r0_precheck", "the displayed r0_precheck block")], "r1_jc",
      lambda c, ds: c.__setitem__("r0_precheck", "available"), fragment="mapping",
      source="new: r0_precheck := the bare string 'available' -- a displayed block that is not a mapping fails by name")
plant("r1.r0_precheck_recount_unparsable_label", [R(R1, "model and prior labels admissible for the sha-resolved engine identity"),
                                                   R("_bind_r0_precheck", "the displayed r0_precheck block")], "r1_jc",
      lambda c, ds: c.__setitem__("model", "JC+FOO"),
      source="new: the label 'JC+FOO' names no model: the label row fails by name AND the R0 pre-check recount, keyed on "
             "the label the verifier could not resolve, reports that it could not run -- a fail by name, never a silent pass of the "
             "displayed block")
plant("r1.engine_stats_removed", [R("_bind_r1_engine_stats", "engine.stats (the lane's displayed summary) held key by key")], "r1_jc",
      lambda c, ds: _drop(c["engine"], "stats"), fragment="absent",
      extras=[R(R1, "denominator-bound recheck", "the Lemma-1 recheck reads N from the same displayed stats block: absent, it fails by name too")],
      source="new: engine.stats deleted from an R1 certificate -- the displayed summary is REQUIRED and bound, its absence "
             "fails by name")
plant("r3.required_key_removed", [R(R3, "R3 certificate: every key the shipped R3 producers write is present")], "r3_jc",
      lambda c, ds: _drop(c, "notes"), verify={"dataset": False}, fragment="missing",
      source="new: 'notes' deleted from an R3 certificate -- every key the shipped R3 producers write is required "
             "(verify.R3_CERT_KEYS_REQUIRED), the missing key fails by name",
      extras=[R("_r3_grading_rows", "{}the R3 label (the certificate's first note) is the ONE label", "the label IS the first note: deleted with 'notes' it is absent too")])
plant("r3.r0_precheck_forged", [R("_bind_r0_precheck", "the displayed r0_precheck block")], "r3_jc",
      lambda c, ds: c["r0_precheck"]["folded"].__setitem__("order", 24),
      source="new: the folded register's order forged on an R3 certificate's r0_precheck -- recounted, fails by name")
for _pid, _phrase in (("uncertainty", "uncertainty 0.03 nats"), ("errbounded_at", "error-bounded at 0.03"),
                      ("plusminus", "logZ +/- 0.03 nats"), ("accuracy", "accuracy: 0.01 nats")):
    plant(f"r3.grading_claim_{_pid}", [R("_r3_grading_rows", GRADING_ROW)], "r3_jc",
          (lambda ph: (lambda c, ds: c.__setitem__("notes", list(c["notes"]) + [ph])))(_phrase),
          verify={"dataset": False}, fragment="first_graded_budget",
          source=f"new (the claim family's one-field half): the phrasing {_phrase!r} on an UNGRADED point -- a number attached to the "
                 "quantity's error in any shape (uncertainty / error-bounded / +/- / accuracy) is a grading claim and fails by name")
plant("cmp.notes_ungraded_claim_on_graded", [R("_error_bound_disclosure", "{}no certificate claim contradicts the verifier's error-bound fact")], "cmp_r1",
      lambda c, ds: c.__setitem__("notes", list(c["notes"]) + ["ungraded: leg(s) ['B'] ran below the first graded budget of their calibration table 10000; the log Bayes factor carries no error bound"]),
      verify={"dataset": False}, fragment="no leg of this compound is ungraded",
      source="new (the contradiction detector's one-field half): the lane-shaped 'ungraded: leg(s) ...' claim placed in the compound's "
             "NOTES list (error_note left None) on a comparison NONE of whose legs is ungraded -- the detector reads the notes list too "
             "and the contradiction fails by name")
plant("r3.grading_claim_negated_cooccurrence", [R("_r3_grading_rows", GRADING_ROW)], "r3_jc",
      lambda c, ds: c.__setitem__("notes", list(c["notes"]) + ["graded to 0.003 (not ungraded)"]),
      verify={"dataset": False}, fragment="first_graded_budget",
      source="new: a grading claim CO-OCCURRING with a negated form ('graded to 0.003 (not ungraded)') on an UNGRADED point -- "
             "the negated forms are excised first and the surviving vocabulary decides: a grading claim, fails by name")
plant("r3.grading_claim_no_longer_ungraded", [R("_r3_grading_rows", GRADING_ROW)], "r3_jc",
      lambda c, ds: c.__setitem__("notes", [n for n in c["notes"] if "ungraded" not in str(n).lower()] + ["no longer ungraded: graded against the R1 anchors, error bound 0.003 nats"]),
      verify={"dataset": False}, fragment="first_graded_budget",
      source="new: the honest ungraded notes stripped and 'no longer ungraded: graded ..., error bound 0.003 nats' planted -- "
             "a grading claim despite the negated word inside it, fails by name",
      extras=[R("_r3_grading_rows", "{}the R3 label (the certificate's first note) is the ONE label", "the honest UNGRADED label carries the word and is stripped with the notes: the first note is then not the label")])

# ---- the fail-capable EMIT SITES (arms) of covered VALUE rows that no plant
# of the registry reaches from a certificate, each DECLARED with its reason
# (gate V37 (d): an unhit arm of a row whose plants all ran on the install is
# either declared here, with the count of such arms, or the row FAILS by name;
# a declaration whose row has no unhit arm left is stale and fails too).  An
# arm reachable only on an install class (numba, CUDA, a GM calibration
# record) is excused on the installs that lack the class by the plants NOT
# RUN there, never by this table.
UNHIT_VALUE_SITES = {
    ("_verify_r2_stage2_v1", "{} recompute: the pinned v1 engine REPRODUCED at the certificate's pinned point and dataset"):
        (1, "the arm 'the engine did not reach the certificate's leaf count': it needs a round-driven heap that EMPTIES before "
            "a leaf count that lies ON the engine's lattice and under the leaf ceiling -- no edit of a certificate produces that "
            "(an off-lattice count and a count above the ceiling are refused by name on their own rows, planted; the next "
            "round's count reproduces a different state and fails on the value, planted)"),
    ("_bind_dataset_block", "dataset block (kind, N_used, dropped_columns) is the provided dataset's"):
        (2, "the arm 'the SR4 recoding of the provided rows failed': it needs sequence rows the SR4 recoder raises on while the "
            "certificate reached this row -- the front door refuses such rows (dataset.Dataset validates the alphabet) before "
            "any certificate exists, so no (certificate, dataset) pair a caller can hand the verifier reaches it; and the arm "
            "'the supplied rows' nucleotide-letter reading failed' (a compound in the supplied-rows form): Dataset.from_rows on "
            "rows an existing Dataset already holds cannot raise, so no pair reaches it either"),
}

UNREACHABLE_VALUE_ROWS = {
    ("_verify_r3", "graded against the lane's ONE current calibration table (the newest pin, "):
        "degenerate at this head BY OBJECT: the row fails only when a certificate names an OLDER shipped table of its lane whose "
        "tolerances block differs from the current table's; the tolerances block of EVERY shipped table of a lane is the one "
        "the verifier derives from the pin-held seed-sweep record for the lane and estimator mode "
        "(lanes.r3.calibration_info_for_pin: never the table's own anchor summary), so an older id resolves to the same block "
        "and no edit of a certificate reaches the fail arm (an id naming no shipped table fails the id row instead, planted as "
        "r3.cal_id; a displayed tolerances block that differs from the derived one fails the byte-equality row, planted as "
        "r3.cal_tol); the row is exercised PASS on every R3 certificate",
    ("_verify_r1", "full exact recomputation byte-identical (the GPU farm)"):
        "needs torch + CUDA (the spectral farm's GPU entry): the row is emitted only when recompute=True re-runs the farm on a "
        "CUDA host beyond the exact JC evaluator's ceiling; no validating host of this package carries CUDA, so the row has no plant "
        "and is named as not planted (the farm's CPU reference engine covers the same value through the exact JC evaluator's row)",
}
