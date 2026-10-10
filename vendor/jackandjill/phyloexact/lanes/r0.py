"""R0 lane: decidability (tie/stabilizer) certificates + amino-acid recoding.

Two engines:
  lanes/r0_general.py   the general-n stabilizer (n >= 4): stabilizer chain
                        by invariant refinement + partition backtracking,
                        topology orbits, forced-tie witnesses.  Serves every
                        certificate.
  pins/phylo_bio/decidability.py   (READ-ONLY, path-pinned) the quartet /
                        quintet brute-force engine: raw + folded stabilizer
                        by full enumeration of S_4 / S_5.  Kept as the
                        independent cross-check the general engine must
                        agree with at n = 4, 5 (every certificate at those
                        sizes carries the agreement; a disagreement raises).
Wraps (READ-ONLY, path-pinned):
  pins/phylo_bio/recode.py         SR4 / Dayhoff6 / SR6 / KGB6 / PB_dayhoff4
"""
from . import r0_general as G
from ._pins import load_pinned, engine_id


def _dec():
    return load_pinned("r0_decidability")


def _rec():
    return load_pinned("r0_recode")


def certificate(ds, label=""):
    """The PINNED quartet/quintet engine's two-register (raw + folded)
    certificate (n = 4, 5 only; element lists by full enumeration)."""
    d = _dec()
    n = ds.n_taxa
    if n not in (4, 5):
        raise ValueError(f"the pinned decidability engine enumerates S_4 / "
                         f"S_5 only (n_taxa={n}); use certificate_general")
    if ds.kind == "sequences":
        return d.certificate(rows=ds.rows_list(), label=label)
    if ds.kind == "counts_raw":
        return d.certificate(counts_raw=dict(ds.counts),
                             counts_folded=ds.fold_counts(), n=n, label=label)
    return d.certificate(counts_raw=None, counts_folded=dict(ds.counts),
                         n=n, label=label)


def dataset_patterns(ds):
    """(patterns, counts, registers): the site-pattern multiset of the
    dataset as int tuples, and the registers its data can honestly
    support (folded counts carry no raw / ts-tv information)."""
    if ds.kind == "sequences":
        pats, cnts = G.patterns_from_rows(ds.rows_list())
        regs = G.REGISTERS
    elif ds.kind == "counts_raw":
        pats, cnts = G.patterns_from_raw_counts(ds.counts)
        regs = G.REGISTERS
    else:
        pats, cnts = G.patterns_from_fold_counts(ds.counts)
        regs = ("folded",)
    return pats, cnts, regs


def certificate_general(ds, topology=None):
    """The general-n R0 certificate body (lanes/r0_general.certificate)."""
    pats, cnts, regs = dataset_patterns(ds)
    if not pats:
        raise ValueError("no usable sites (every column dropped)")
    return G.certificate(pats, cnts, ds.n_taxa, ds.taxa, registers=regs,
                         topology=topology)


def parse_topology(ds, key):
    return G.parse_topology(key, ds.n_taxa, ds.taxa)


def topology_key(ds, T):
    return G.topology_key(T, ds.n_taxa, ds.taxa)


def tie_witness(ds, register, A, B):
    """A permutation in the register's stabilizer carrying topology A to B
    (split sets), or None.  SearchBudgetExceeded by name past the budget."""
    pats, cnts, regs = dataset_patterns(ds)
    if register not in regs:
        raise ValueError(f"register {register!r} is not available for a "
                         f"{ds.kind} dataset")
    return G.tie_witness(pats, cnts, ds.n_taxa, register, A, B)


def lane_id():
    """The engine block of an R0 certificate: ONE sha-bound identity -- the
    general-n stabilizer lane is package code, so its identity is its own
    module's pin (r0_general_lane in lanes/_pins.py, like the GM lane) --
    with the pinned S_4 / S_5 decidability engine's identity beside it as
    the cross-check engine (n = 4, 5; bound to its pin by the verifier)."""
    return dict(engine_id("r0_general_lane"),
                lane="phyloexact/lanes/r0_general.py",
                algorithm=("stabilizer chain by invariant refinement + "
                           "partition backtracking; S_n never enumerated"),
                pinned_cross_check=dict(engine_id("r0_decidability"),
                                        lane="phylo_bio/decidability.py",
                                        scope="n = 4, 5 (full S_n enumeration)"))


# ---------------- recoding ----------------

def schemes():
    return dict(_rec().SCHEMES)


def provenance():
    return dict(_rec().RECODING_PROVENANCE)


def table(scheme):
    return _rec().table(scheme)


def recode_rows(rows, scheme="SR4"):
    """rows: dict name -> amino-acid sequence.  4-state schemes emit ACGT so
    the whole JC/Neyman-4 stack applies verbatim; missing letters -> '-'."""
    return _rec().recode_rows(rows, scheme=scheme)
