"""Front door: px.evidence / px.decidability / px.compare.

Flow (SPEC "Router rules"):
  0. Model parsing; JC-SR4 recodes amino-acid rows to the 4-state alphabet
     on entry (the recoded data feeds the unchanged JC/Neyman machinery).
  1. R0 pre-pass ALWAYS runs (it is free): the stabilizer verdict is embedded
     in every certificate; ``compare`` returns the R0 certificate with the
     tie verdict and does NO arithmetic when the requested comparison is
     forced-tied (see AMBIGUITIES.md on the reading of rule 1 for
     single-topology ``evidence`` calls).
  2. ``route`` (pure) picks the register or the RegisterUnavailable; evidence
     RAISES the latter.  No silent fallbacks anywhere.
  3. The engine runs; the certificate is assembled per the SPEC schema.
"""
import math
import numbers
import os
import re
import time
from dataclasses import dataclass, field
from fractions import Fraction

from . import certs
from .certs import real_of as _fv
from .capability import CAPABILITIES
from .dataset import Dataset, TOPO_PERM
from .bound import ordered_names as _ordered_names          # subset= / taxa=: an ORDERED sequence; a set refused by name
from .registers import RegisterUnavailable
from .router import R0_N_TAXA_MAX
from .router import (_ENCLOSURE_TARGETS, _EXACT_TARGETS, RouteDecision, parse_model, R2_MINUTES_DEFAULT,
                     route)

_JC_PRIOR = ("per-edge uniform x_e ~ U(0,1) (JC x-parameterization; "
             "equals Exp(4/3) branch-length prior)")
_JCR_PRIOR = ("per-edge uniform x_e ~ U(0,1) (JC x-parameterization) x "
              "mixture weights (w_1..w_r) ~ Dirichlet(1,..,1) (uniform on "
              "the simplex; proper, volume 1)")
_K2P_PRIOR = {
    "mech": ("(D-mech) per-edge UNNORMALIZED Lebesgue on "
             "{0<x<1, 0<y<sqrt(x)} (physical region; volume 2/3 per edge)"),
    "rect": ("(D-rect) per-edge UNNORMALIZED Lebesgue on (0,1)^2 "
             "(unphysical certification rectangle; Z may be negative)"),
}
_K3ST_PRIOR = {
    "phys": ("(D-phys) per-edge UNNORMALIZED Lebesgue on the physical image "
             "{0<p,q,r<1: p>qr, q>pr, r>pq} of the rate-time orthant in the "
             "K3ST spectral variables (volume 1/4 per edge; rate-times iid "
             "Exp(4))"),
    "rect": ("(D-rect) per-edge UNNORMALIZED Lebesgue on (0,1)^3 in the "
             "K3ST spectral variables (unphysical certification rectangle; "
             "Z may be negative)"),
}
_GTR_PRIOR = "branch lengths t_e ~ iid Exponential(4/3) via u=exp(-4t/3)"
# the exact model / prior strings the R3 lanes emit for the plug-in models
# (the verifier binds a certificate's label to its estimator lane by these)
_R3_GTR_MODEL = "GTR+Gamma4 (float plug-in at the pinned R2 GTR point)"
_R3_ZOO_MODEL = {
    "HKY85": ("HKY85 (model-zoo R3 plug-in; free kappa/freqs under the "
              "declared priors)"),
    "GTR+Gamma4-Yang": ("GTR+Gamma4-Yang (model-zoo R3 plug-in; free "
                        "rates/freqs/alpha under the declared priors; "
                        "Yang-1994 mean-category ncat=4)"),
}
_R3_K2P_MODEL = ("K2P (mech domain; first-class R3 estimator rung, "
                 "D4-orbit 36-class folded kernel)")
_R3_PLUGIN_PRIOR = ("uniform on the plug-in's unit cube [0,1]^d (the plug-in's "
                    "own parameterization; the estimator integrates it as given)")


@dataclass
class EvidenceReport:
    value: object                # Fraction (R1) | float logZ view (R2/R3)
    register: str
    certificate: dict
    meta: dict = field(default_factory=dict)

    @property
    def logZ(self):
        """The float ln Z: at R1 the double NEAREST the exact logarithm of
        .value (phyloexact.logview.ln_nearest: correctly rounded, and always
        inside .interval's directed pair); at R2 the interval's float view
        (.value); at R3 the point.  nan when an exact value is not positive."""
        if isinstance(self.value, Fraction):
            if self.value <= 0:
                return float("nan")
            from .logview import ln_nearest
            return ln_nearest(self.value.numerator, self.value.denominator)
        return self.value

    @property
    def interval(self):
        """R2: (ln Z_lo, ln Z_hi) as floats that ENCLOSE the certified
        interval -- DIRECTED views of the certificate's EXACT endpoints
        enclosure.Z_lo / Z_hi (phyloexact.logview: lo rounded toward -inf,
        hi toward +inf, each within two ulps of the true logarithm), so
        lo <= ln Z_lo <= ln Z <= ln Z_hi <= hi holds for the floats;
        (-inf, hi) when one-sided.  R1: (ln_down(Z), ln_up(Z)), a pair at
        most two ulps wide that encloses the exact ln Z.  R3: None (an
        estimate carries no bound)."""
        from .logview import ln_interval, ln_down, ln_up
        enc = self.certificate.get("enclosure")
        if isinstance(enc, dict) and "Z_lo" in enc and "Z_hi" in enc:
            try:
                return ln_interval(str(enc["Z_lo"]), str(enc["Z_hi"]))
            except (ValueError, ZeroDivisionError):
                pass
        if enc is not None:
            # an enclosure block without parseable exact endpoints: the
            # recorded float views, widened one ulp (never tighter than recorded)
            lo, hi = _fv(enc.get("logZ_lo_float")), _fv(enc.get("logZ_hi_float"))
            lo = math.nextafter(lo, -math.inf) if isinstance(lo, float) and math.isfinite(lo) else lo
            hi = math.nextafter(hi, math.inf) if isinstance(hi, float) and math.isfinite(hi) else hi
            return (lo, hi)
        if isinstance(self.value, Fraction):
            if self.value <= 0:
                return (float("nan"), float("nan"))
            return (ln_down(self.value.numerator, self.value.denominator), ln_up(self.value.numerator, self.value.denominator))
        return None

    @property
    def width(self):
        """R2: the certified width ln Z_hi - ln Z_lo in nats, computed from
        the EXACT endpoints (the two float views agree to the last digit
        on a tight enclosure, so their difference would read 0.0 for a
        width of 1e-35 nats); inf when one-sided.  R1: 0.0; R3: None."""
        enc = self.certificate.get("enclosure")
        if isinstance(enc, dict) and "Z_lo" in enc and "Z_hi" in enc:
            if self.one_sided:
                return math.inf
            try:
                lo, hi = Fraction(str(enc["Z_lo"])), Fraction(str(enc["Z_hi"]))
            except (ValueError, ZeroDivisionError):
                lo = hi = None
            if lo is not None and lo > 0 and hi >= lo:
                # ln(hi/lo) = log1p((hi-lo)/lo), exact ratio then one rounding
                r = (hi - lo) / lo
                from .logview import ln_nearest
                return math.log1p(r.numerator / r.denominator) if r < 1 else \
                    ln_nearest(hi.numerator, hi.denominator) - ln_nearest(lo.numerator, lo.denominator)   # the ONE nearest-double view of each exact endpoint
            if lo is not None and lo <= 0:
                return math.inf
        iv = self.interval
        if iv is None:
            return None
        return iv[1] - iv[0]

    @property
    def one_sided(self):
        return bool(self.certificate.get("one_sided", False))

    @property
    def error_nats(self):
        """The absolute error figure on ln Z this report carries, in nats:
        R1 0.0 (exact: .value is the rational; .interval encloses ln Z within
        two ulps); R2 the width hi - lo of the DIRECTED float interval
        (.interval), so |x - ln Z| <= error_nats for every x in it, .logZ
        included (inf when one-sided); R3 the ESTIMATE's error figure --
        max(the class tolerance the pin-held seed-sweep record measured at
        this point's lane, estimator mode and budget rung, 3 x the run's
        replicate spread) when the point is GRADED (lanes.r3.grading_state):
        indicative accuracy measured on the calibration class, NOT a bound;
        None when UNGRADED (a dropped rung, a lane / mode the record does not
        sweep, a request outside its regime, a caller prior, replicates that
        disagree).  A topology sum: summary.error_nats."""
        if isinstance(self.value, Fraction):
            return 0.0
        if isinstance(self.certificate.get("summary"), dict) and "error_nats" in self.certificate["summary"]:
            return self.certificate["summary"].get("error_nats")
        if self.certificate.get("enclosure") is not None:
            iv = self.interval
            if iv is None or not all(isinstance(x, float) for x in iv):
                return None
            return (iv[1] - iv[0]) if math.isfinite(iv[0]) else math.inf
        if self.register == "R3":
            return _r3_leg_error(self.certificate)
        return None

    @property
    def logZ_view(self):
        """A float inside .interval for the exact registers (the midpoint of
        the directed pair; ln Z_hi when one-sided), the point for R3."""
        iv = self.interval
        if iv is None:
            return self.logZ
        lo, hi = iv
        return 0.5 * (lo + hi) if math.isfinite(lo) else hi

    def __repr__(self):
        v = self.value
        vs = (f"{str(v)[:40]}..." if isinstance(v, Fraction)
              and len(str(v)) > 40 else repr(v))
        err = self.error_nats if self.register == "R3" else None
        tail = (f", error_nats={err:g}" if isinstance(err, float) else ", UNGRADED (error_nats=None)") if self.register == "R3" and not isinstance(self.certificate.get("summary"), dict) else ""
        return (f"EvidenceReport(register='{self.register}', value={vs}{tail}, "
                f"wall={self.certificate.get('wall_seconds')}s)")


# ---------------- R0 ----------------

# which tie registers a model family may invoke (R0 class fence).  The raw
# register covers every leaf-exchangeable model (H0-H3); the ts/tv-folded
# register (D4 per site) the K2P class and JC69 inside it; the folded
# register (S_4 per site) the base-symmetric models.  GM is OUTSIDE the
# leaf-exchangeable class (rooting-dependent prior pushforward; explicit
# counterexample on record) -- no tie register applies to GM.
def _applicable_registers(ms):
    if ms.family == "GM":
        return []
    out = ["raw"]
    if ms.family in ("JC", "JCR", "K2P"):
        out.append("folded_k2p")
    if ms.family in ("JC", "JCR"):
        out.append("folded")
    return out


_REGISTER_LABEL = {
    "raw": "raw (any leaf-exchangeable model)",
    "folded_k2p": "folded_k2p (ts/tv-preserving base symmetry: K2P class, "
                  "JC69 included)",
    "folded": "folded (base-symmetric models: JC/Neyman)",
}


# ---------------- the topology front door ----------------

QUARTET_LANES_TEXT = ("every R1 / R2 evidence lane this package ships, and every R3 lane but the JC69 estimator's, is a "
                      "quartet lane (four taxa, five branch variables); the JC69 R3 estimator lane (engine 'r3-jc') alone "
                      "serves any taxon count on an unrooted binary topology")
# the evidence engines that serve a topology over MORE than four taxa: the R0
# lane (the tie statement, any n up to router.R0_N_TAXA_MAX) and the JC69 R3
# estimator lane (Felsenstein pruning on the unrooted tree the canonical key
# names; the quintet key at n = 5, the canonical Newick beyond)
GENERAL_N_ENGINES = ("decidability", "r3-jc")


MIN_TAXA = 4        # every register (R0 tie statement, R1 exact, R2 enclosure, R3 estimate) states something about an
                    # unrooted tree on at least FOUR leaves: three taxa have ONE unrooted tree and nothing to evaluate or tie


def refuse_below_four_taxa(ds, door="this request"):
    """The ONE below-quartet refusal every door raises BEFORE any parse or
    compute (px.evidence with any topology spelling, its default topology and
    topology='all'; px.compare; px.pail_evidence / pail_row; px.check_adequacy;
    px.grade_model through its evidence leg; px.decidability): a dataset with
    fewer than MIN_TAXA = 4 taxa has no unrooted topology any register can
    evaluate, enclose, estimate or tie -- RegisterUnavailable by name, never a
    parser's message about leaf names."""
    n = getattr(ds, "n_taxa", None)
    if isinstance(n, int) and n < MIN_TAXA:
        raise RegisterUnavailable(
            f"{door}: n_taxa={n} -- every register (R0 tie statement, R1 exact, R2 enclosure, R3 estimate, and the "
            f"JC69 R3 lane that serves any LARGER taxon count) states something about an unrooted tree on at least "
            f"{MIN_TAXA} leaves; {n} taxa have {'one unrooted tree and no split to evaluate' if n == 3 else 'no tree at all'}; "
            f"refused by name before any compute",
            f"a dataset with at least {MIN_TAXA} taxa (a quartet: every register; more taxa: model='JC69' at register 'R3', "
            f"subset=[4 taxa names] for a quartet of them, px.quintet.adjudicate for five)")
    return ds


def canonical_topology(ds, topology, what="topology"):
    """The ONE front door every topology argument passes (px.evidence,
    px.compare, px.compare_models, px.decidability): the label the caller
    typed is parsed against the dataset's taxa and returned as the
    CANONICAL key the certificates carry and the verifier reads -- the
    quartet split key '12|34' | '13|24' | '14|23' at n = 4, the quintet key
    'ab|cd|m' at n = 5, the canonical Newick beyond (lanes.r0_general.
    topology_key, the same function the R0 lane and the verifier use).

    Accepted spellings: the keys themselves, and a Newick string over the
    dataset's taxa names -- rooted or unrooted, any leaf order: a rooted
    binary quartet '((a,b),(c,d));' and '((a,b),c,d);' and '(a,(b,(c,d)));'
    are the same unrooted split ab|cd and give the SAME key, hence the
    same certificate and the same number as '12|34'.  Refused BY NAME
    (ValueError naming the defect), never a traceback and never a silent
    reading: a Newick carrying branch lengths (':<length>' fields -- the
    topology argument names a SHAPE; an evidence integrates the branch
    lengths under the prior and reads none, so a tree with lengths names a
    point this call does not evaluate), a leaf that is not a taxon of the
    dataset (named), a leaf named twice, a taxon omitted, an unbalanced or
    trailing string, a tree that is not a fully resolved binary tree on
    the taxa, a quartet key on a dataset that is not four taxa (pass
    subset=[4 names]), any other label."""
    from .lanes import r0 as l0
    from .lanes import r0_general as G
    if not isinstance(topology, str):
        raise TypeError(f"{what} must be a string (a split key or a Newick over the taxa names); "
                        f"got {type(topology).__name__}")
    refuse_below_four_taxa(ds, "a topology on this dataset")       # n < 4: no topology exists to name (before any parse)
    s = topology.strip()
    if s in TOPO_PERM:
        if ds.n_taxa != 4:
            raise ValueError(
                f"quartet topology key {s!r} on a {ds.n_taxa}-taxon dataset: pass subset=[4 taxa names] "
                f"to analyze a quartet, or a Newick topology (or, at n = 5, a quintet key 'ab|cd|m') over "
                f"the full taxon set")
        return s
    if "(" in s:
        toks = G._tokenize(s)
        if ":" in toks:
            raise ValueError(
                f"{what}={_short(topology)!r}: a Newick with branch lengths (':<length>' fields) is refused by "
                f"name -- the topology argument names the unrooted SHAPE only; the evidence integrates the "
                f"branch lengths under the model's prior and reads none from the argument, so a tree with "
                f"lengths names a point this call does not evaluate.  Pass the shape without lengths, e.g. "
                f"'((a,b),(c,d));', or the split key ('12|34' | '13|24' | '14|23' in taxa order)")
    try:
        T = l0.parse_topology(ds, s)
    except (ValueError, IndexError, KeyError, StopIteration) as exc:
        raise ValueError(f"{what}={_short(topology)!r} refused by name: {exc}") from None
    return l0.topology_key(ds, T)


def _short(s, n=60):
    s = str(s)
    return s if len(s) <= n else s[:n] + "..."


def _quartet_lane_refusal(ds, key, eng, register):
    """The named refusal of an evidence request on a taxon set no evidence
    lane serves: every R1 / R2 / R3 lane is a quartet lane, so a canonical
    key that is not a quartet split (five or more taxa) is refused BY NAME
    with the routes that do exist (R0 for the tie statement; the quintet
    rung for five taxa; subset= for a quartet of the taxa) -- never a
    certificate the verifier's lane-derived arity check would refuse."""
    five = (" five taxa: px.quintet.adjudicate ranks the 15 rooted quintet shapes in its own exact "
            "register;" if ds.n_taxa == 5 else "")
    return RegisterUnavailable(
        f"{QUARTET_LANES_TEXT}; a {ds.n_taxa}-taxon topology {_short(key)!r} has no evidence lane at "
        f"register {register} under this model (the request routes to engine {eng!r}) -- refused by name.  "
        f"Served instead: the JC69 R3 estimate on this topology (model 'JC69', register='R3' or 'auto'); the R0 "
        f"tie statement (register='R0' / px.decidability / px.compare's forced-tie verdict);{five} a quartet of "
        f"these taxa: subset=[4 taxa names] with a quartet key",
        "model='JC69' at register='R3' (the one lane serving any taxon count), subset=[4 taxa names], register='R0', "
        "or px.quintet for five taxa")


def _r0_precheck(ds, topology, ms):
    """Free R0 pre-pass; summarized into every certificate.

    R0 class fence: forced ties are proven for leaf-exchangeable models
    (identical per-branch transition family, iid branch priors; JC/Neyman,
    K2P/K3ST, GTR, CAT and their mixtures). They do NOT extend to
    general-Markov evidences computed under a non-equivariant rooting
    convention or branch prior: explicit GM counterexample on
    record. 'Any model / no prior' sentences are scoped to
    the proven class."""
    from .lanes import r0 as l0
    from .lanes.r0_general import SearchBudgetExceeded
    if ds.n_taxa < 4:
        return {"available": False,
                "why": f"no unrooted topology to tie at n_taxa={ds.n_taxa} "
                       f"(R0 needs at least 4 taxa)"}
    t0 = time.time()
    topo_note = None
    try:
        try:
            cert = l0.certificate_general(ds, topology=topology)
        except ValueError as e:
            # the topology is not parseable for R0 (an engine-specific key);
            # the group is still computed -- the pre-pass never blocks
            # evidence (the fallback runs under the same budget handler)
            topo_note = f"requested topology not parsed for R0: {e}"
            cert = l0.certificate_general(ds)
    except SearchBudgetExceeded as e:
        return {"available": False, "why": str(e)}
    out = {"available": True, "wall_seconds": round(time.time() - t0, 3)}
    for regname in ("raw", "folded_k2p", "folded"):
        reg = cert["registers"].get(regname)
        out[regname] = None if reg is None else {
            "order": reg["order"], "n_generators": len(reg["generators"]),
            "forced_ties": (None if reg.get("forced_ties") is None else
                            [list(p) for p in reg["forced_ties"]]),
            "n_orbits": reg.get("n_orbits")}
    applicable = _applicable_registers(ms)
    out["applicable_registers"] = ([_REGISTER_LABEL[r] for r in applicable
                                    if cert["registers"].get(r) is not None]
                                   or ["NONE (R0 class fence: GM is "
                                       "rooting-dependent, outside the H0-H3 "
                                       "leaf-exchangeable class; "
                                       "counterexample on record -- "
                                       "stabilizer reported for information "
                                       "only)"])
    if topo_note:
        out["topology_note"] = topo_note
    elif topology is not None:
        ties = set()
        orbit_note = None
        for r in applicable:
            reg = cert["registers"].get(r)
            req = (reg or {}).get("requested")
            if not req:
                continue
            if req.get("orbit") is None:
                orbit_note = req.get("refused")
                continue
            for k in req["orbit"]:
                if k != req["topology"]:
                    ties.add(tuple(sorted((req["topology"], k))))
        out["forced_ties_involving_topology"] = sorted(ties)
        if orbit_note:
            out["forced_ties_note"] = orbit_note
    return out


_R0_BUDGET_UNLOCK = ("a smaller taxon set, or raise phyloexact.lanes."
                     "r0_general.NODE_BUDGET (read at call time by every "
                     "search)")


def decidability(ds, label="", topology=None, model=None):
    """R0 certificate directly: served for 4 <= n_taxa <= router.R0_N_TAXA_MAX
    (32) on NUCLEOTIDE rows (a protein alignment is refused by name: recode
    it with px.recode_sr4 / model='JC-SR4'); refused by name outside.  SPEC
    schema.  ``topology`` (a quartet / quintet key or a Newick string over
    the dataset's taxa) adds the orbit of that topology under each
    register's stabilizer -- the topologies provably tied with it -- which
    is the only per-topology statement issued beyond n = 7, where the full
    topology set is refused by name.  The R0 statement is about NUCLEOTIDE
    site patterns ('any leaf-exchangeable model' on the four bases): a
    protein-alphabet dataset is refused BY NAME (alphabet law) unless
    ``model='JC-SR4'`` names the recoding -- the stabilizers are then those
    of the SR4-recoded rows, whose sha the certificate records
    (dataset.recoding), never of the amino acids' accidental A/C/G/T
    columns."""
    from .lanes import r0 as l0
    from .lanes import r0_general as G
    if label is None:
        label = ""
    if not isinstance(label, str):
        raise ValueError(f"decidability(label=...): the label is a caller-supplied NAME for the window / run (a string carried "
                         f"informationally in the certificate); got {type(label).__name__}")
    _lab = label.strip()
    if _lab and (re.fullmatch(r"\d+(\|\d+)+", _lab) or (_lab.startswith("(") and (_lab.endswith(";") or _lab.endswith(")")))):
        # the second positional parameter is the LABEL; a split key or a Newick
        # there is a topology passed in the label's place -- refused by name
        # (it would otherwise ride the certificate as a name and add no orbit)
        raise ValueError(f"decidability(ds, {label!r}): the second parameter is label= (a window / run NAME); a topology is "
                         f"passed as topology= -- px.decidability(ds, topology={label!r})")
    ms = parse_model(model) if model is not None else None
    if ms is not None and getattr(ms, "recode", None) is None:
        raise ValueError(f"decidability(model={model!r}): the R0 statement is model-free on nucleotide rows; the only model "
                         "argument it takes is a RECODED model ('JC-SR4'), which makes the statement about the recoded rows")
    ds_in = ds
    ds, recode_note = _recode_on_entry(ds, ms, door="px.decidability (the R0 statement on nucleotide site patterns)")
    if ds.N == 0:
        raise ValueError(_no_usable_sites_text(ds_in, ds, ms) if ms is not None else
                         f"no usable sites: all {ds.dropped} column(s) were dropped (non-ACGT symbols)")
    refuse_below_four_taxa(ds, "px.decidability (R0)")
    if ds.n_taxa > R0_N_TAXA_MAX:
        # the R0 lane's ONE taxon ceiling (router.R0_N_TAXA_MAX): the
        # verifier recomputes the stabilizer chains only inside it, so the
        # front door refuses above it by name (never a certificate the
        # verifier would refuse)
        raise RegisterUnavailable(
            f"R0 refused: n_taxa={ds.n_taxa} above the R0 lane's taxon ceiling "
            f"router.R0_N_TAXA_MAX = {R0_N_TAXA_MAX} (the stabilizer chains are recomputed "
            f"by the verifier only inside it)", "a dataset with at most "
            f"{R0_N_TAXA_MAX} taxa (a subset of the taxa)")
    if topology is not None:
        # the ONE topology front door (canonical_topology): the certificate
        # carries the canonical key whatever spelling the caller typed
        topology = canonical_topology(ds, topology)
    t0 = time.time()
    try:
        general = l0.certificate_general(ds, topology=topology)
    except G.SearchBudgetExceeded as e:
        # the search's own exhaustion, by name: never a partial group
        raise RegisterUnavailable(
            f"R0 refused: {e}", _R0_BUDGET_UNLOCK) from None
    cross = None
    if ds.n_taxa in (4, 5):
        pinned = l0.certificate(ds, label=label)
        cross = _cross_check_pinned(general, pinned)
        if not cross["agrees"]:
            raise RuntimeError(
                "R0 engines disagree at n=%d: the general-n stabilizer and "
                "the pinned brute-force engine differ (%s); no certificate "
                "is issued" % (ds.n_taxa, cross["differences"]))
    cert = certs.base_certificate(
        register="R0", model=G.R0_MODEL_LABEL, prior=G.R0_PRIOR_LABEL,
        ds=ds, topology=topology, wall_seconds=time.time() - t0)
    cert.update(certs.r0_block(general, engine=l0.lane_id(),
                               cross_check=cross))
    if recode_note is not None:
        # the statement is about the SR4-RECODED rows: the ORIGINAL dataset
        # bound by sha and the recoding disclosed exactly as every other
        # front door of a recoded model discloses it (the verifier recodes
        # the supplied rows itself and binds both); the model label names the
        # recoding so the verifier's label resolver recodes before it recounts
        _disclose_recoding(cert, ds_in, ds, ms, recode_note)
    if label:
        cert["label"] = label
    return certs.json_safe(cert)          # the ONE certificate exit form (RFC 8259 reals, bundle-relative paths)


def _cross_check_pinned(general, pinned):
    """Agreement of the general-n engine with the pinned S_4 / S_5
    brute-force engine: orders, element lists and forced pairs of the raw
    and folded registers."""
    diffs = []
    for reg in ("raw", "folded"):
        g, p = general["registers"].get(reg), pinned.get(reg)
        if (g is None) != (p is None):
            diffs.append(f"{reg}: present in one engine only")
            continue
        if g is None:
            continue
        if g["order"] != p["order"]:
            diffs.append(f"{reg}: order {g['order']} vs {p['order']}")
        if [tuple(x) for x in g["nontrivial"]] != \
                [tuple(x) for x in p["nontrivial"]]:
            diffs.append(f"{reg}: element lists differ")
        if [tuple(x) for x in g["forced_ties"]] != \
                [tuple(x) for x in p["forced_ties"]]:
            diffs.append(f"{reg}: forced pairs differ")
    return {"engine": "pins/phylo_bio/decidability.py (full S_n "
                      "enumeration, n = 4, 5)",
            "registers_compared": ["raw", "folded"],
            "agrees": not diffs, "differences": diffs}


# ---------------- evidence ----------------

def _recode_on_entry(ds, ms, door="px.evidence"):
    """(ds_run, recode_note) through the ONE alphabet law (dataset.
    alphabet_gate): a RECODED model (JC-SR4) receives the SR4-recoded rows
    of a protein dataset -- the recoding runs FIRST, before any site count,
    R0 statement or route -- every other model receives the nucleotide rows
    unchanged; a protein dataset under a nucleotide model, or a nucleotide
    dataset under JC-SR4, is refused BY NAME (AlphabetError, a ValueError)."""
    from .dataset import alphabet_gate
    return alphabet_gate(ds, ms, door=door)


def _no_usable_sites_text(ds, ds_run, ms):
    """The named refusal of an alignment with no usable column, true of the
    rows the lane saw: the recoded rows for a recoded model (columns with a
    gap or a letter outside the scheme's twenty amino acids drop AFTER the
    recoding), the ACGT rows otherwise."""
    if ds_run is not ds:
        return (f"no usable sites after the {ms.recode} recoding: all {ds_run.dropped} column(s) of the recoded "
                f"rows were dropped (a gap, an ambiguity code or a letter outside the scheme's twenty amino "
                f"acids in some row)")
    return f"no usable sites: all {ds.dropped} column(s) were dropped (non-ACGT symbols)"


def _disclose_recoding(cert, ds, ds_run, ms, recode_note):
    """An R0 certificate issued on RECODED rows: the verdict is the recoded
    rows'; the certificate names the rows AS SUPPLIED (dataset_sha256, like
    every route) and discloses the recoding beside (the verifier recodes
    the supplied rows itself and recomputes every generator and witness on
    them; recoded_sha256 is bound).  No-op when nothing was recoded."""
    # this producer writes every block -- a single certificate's and a
    # compound's alike -- in the RECODED-ROWS form of the bound-field table
    # (bound.compound_block_form: a 'recoding' sub-block whenever the model
    # is recoded); the verifier reads a block's form off its field set
    from .bound import compound_block_form as _compound_block_form   # noqa: F841  (the rule this writer instantiates)
    if ds_run is ds:
        return cert
    cert["dataset_sha256"] = ds.sha256
    cert["dataset"] = dict(cert.get("dataset") or {})
    cert["dataset"].update({
        "N_used": ds_run.N, "dropped_columns": ds_run.dropped,
        # the READING of the rows as supplied (the amino-acid rows: 'protein'),
        # never the recoded rows' -- dataset_sha256 and alphabet describe the
        # same object, as on every other route of a recoded model
        "alphabet": ds.alphabet,
        "recoding": {"scheme": ms.recode, "recoded_sha256": ds_run.sha256,
                     "note": "N_used and dropped_columns describe the recoded rows the "
                             "lane saw; dataset_sha256 hashes the rows as supplied"}})
    cert["notes"] = list(cert.get("notes") or []) + [recode_note]
    return cert


def evidence(ds, topology="12|34", model="JC69", register="auto",
             target=None, *, prior=None, budget=100000, seed=0,
             minutes=R2_MINUTES_DEFAULT, procs=None, prec=128, mode=None, subset=None,
             topology_prior=None, box_path="v3", verbose=False, n_kappa=None,
             pinned_point=None):
    """Evidence for one (dataset, topology) under one model.

    prior : (experimental; see README.md 'Experimental features') an R3 option for the JC and K2P estimator lanes (a
    certified_evidence BetaPrior; estimator mode 'v2'): the evidence is
    then computed under that product-Beta prior on the estimator's
    unit-cube coordinates, the certificate's ``prior`` string describes
    it with its exact parameters (``prior_parameters`` beside it) and the
    verifier rebuilds the same prior for its reproduction run.  On any
    other route ``prior=`` is refused by name.

    pinned_point : an R2 option for the zoo models (HKY85 / GTR+G4-Yang at
    register 'R2'): the caller pins the substitution parameters at an
    exact rational point instead of the lane's rationalized ML fit --
    ``{"kappa": "1", "pi": ["1/4", "1/4", "1/4", "1/4"]}`` for HKY85,
    ``{"s": [6 rationals], "pi": [4 rationals], "alpha": "1/2"}`` for
    GTR+G4-Yang (ints, Fractions and 'a/b' strings; exact).  The
    certificate's ``pinned_point`` block carries ``pinned_by: 'caller'``
    (the fitted case says ``'ml_fit'``) and the model description names
    the point.  With ``topology="all"`` one caller-pinned point serves
    every leg (one model, so the topology sum exists); the fitted case
    stays refused there.  On any other route ``pinned_point=`` is refused
    by name.

    box_path : the stage-2 R2 box path ('v3' default: the sha-pinned
    enclosure_v3.py -- second-order centered forms, log-u charts, the
    exact-Fraction partition identity at assembly, fork start method
    required; 'v1': the plain matrix-exponential subdivision of
    enclosure.py, start-method neutral, no partition gate).  It applies to
    the stage-2 paths only (model 'GTR+G' and the zoo's HKY85 /
    GTR+G4-Yang at register 'R2'); any other value, or 'v1' on a request
    the router does not serve at stage 2, is a ValueError by name.  The
    certificate records the path taken in ``box_path``.
    verbose : False (default) captures the pinned R2 engines' stdout
    chatter into a log under the package scratch dir (kept with
    PHYLOEXACT_KEEP_R2_LOGS=1, else removed after assembly) so the call
    prints nothing; True leaves stdout alone.
    n_kappa : the free-kappa R2 lane's interior kappa-box count (a
    positive int; default lanes.free_r2.N_KAPPA_DEFAULT).  It applies to
    the free-kappa R2 route only ('HKY85-free-kappa' / '-mlpi' at register
    'R2'); on any other route, or malformed (bool, non-integer, < 1), it
    is refused by name rather than silently ignored.

    topology="all" sums the evidence over EVERY topology of the taxon set
    (the three unrooted quartet topologies) under ``topology_prior``
    (uniform by default; a {topology: weight} mapping otherwise -- ints,
    Fractions and 'a/b' strings are exact, a float is read as the decimal
    typed, so 0.3 is 3/10) and returns a TopologySumReport.  Its .value is
    the exact Fraction Z_total = sum_T prior(T) Z_T when every leg delivers
    R1, and otherwise the float ln Z_total; .interval is the certified
    (ln Z_lo, ln Z_hi) when every leg is R1 or R2 (R1 legs enter as exact
    points; a one-sided leg contributes no lower endpoint); .posterior
    holds exact Fractions (R1), certified (P_lo, P_hi) bounds (R2) or
    floats (R3 / mixed with an R3 leg, where .error_nats is the propagated
    bound); .winner is the posterior mode.  A compound certificate
    (kind='topology-sum') embeds every leg.  This is the quantity a
    stepping-stone run marginalizes over topologies to obtain; here it is
    exact where the topology set is finite.  Five-taxon data: the quintet
    rung (px.quintet) carries the 15 rooted shapes as its own register;
    larger taxon sets are refused by name (the topology set is not
    enumerable by any shipped engine; the refusal states the routes).

    subset : explicit taxa subset (names, in order) to analyze.  Required
    when a quartet topology KEY is used on a dataset with n_taxa != 4 --
    taxa are NEVER silently dropped; the
    certificate lists exactly the taxa used.

    Returns EvidenceReport with .value (exact Fraction when R1; float logZ
    view otherwise), .register (the register actually delivered), and
    .certificate (machine-checkable dict, SPEC schema).  Raises
    RegisterUnavailable -- never silently downgrades.
    """
    if not isinstance(ds, Dataset):
        raise TypeError("ds must be a phyloexact.Dataset")
    if box_path not in ("v3", "v1"):
        raise ValueError(f"box_path must be 'v3' (the pinned enclosure_v3.py "
                         f"path) or 'v1' (the enclosure.py matrix-exponential "
                         f"path); got {box_path!r}")
    from .router import check_target
    target = check_target(target)          # the precision hint validated BY NAME (a misspelled hint is never ignored)
    seed = _checked_seed(seed)             # ONE integer reader (hill.ceiling.as_index): numpy integers give the python int; a bool / float / string is refused by name
    if topology == "all":
        return _evidence_all_topologies(
            ds, model=model, register=register, target=target, prior=prior,
            budget=budget, seed=seed, minutes=minutes, procs=procs,
            prec=prec, mode=mode, subset=subset,
            topology_prior=topology_prior, box_path=box_path,
            verbose=verbose, pinned_point=pinned_point, n_kappa=n_kappa)
    if topology_prior is not None:
        raise ValueError("topology_prior applies to topology='all' only; a "
                         "single-topology evidence carries no topology prior "
                         "(refused rather than silently ignored)")
    ms = parse_model(model)
    t_all = time.time()

    # explicit subset selection (never silent)
    if subset is not None:
        if ds.kind != "sequences":
            raise ValueError("subset= needs a sequences dataset "
                             "(count datasets are already quartets)")
        ds = Dataset.from_rows(ds.rows, taxa=_ordered_names(subset, "subset"), alphabet=ds.alphabet)
    # the ONE topology front door: every spelling (split key, rooted or
    # unrooted Newick over the taxa names, quintet key) becomes the
    # canonical key the certificate carries and the verifier reads; a
    # defect is refused by name (canonical_topology)
    topology = canonical_topology(ds, topology)

    # SR4 recoding on entry (JC-via-SR4-recoding, SPEC rule 2) -- BEFORE any
    # site-count gate, R0 precheck or route: a recoded model's every
    # statement is about the recoded rows (an amino-acid alignment has no
    # ACGT columns to count before the recoding)
    ds_run, recode_note = _recode_on_entry(ds, ms)
    if ds_run.N == 0:
        raise ValueError(_no_usable_sites_text(ds, ds_run, ms) + "; refusing to certify an empty-product Z = 1")

    stats = ds_run.stats(topology)
    r0pre = _r0_precheck(ds_run, topology, ms)
    # the free-kappa lane's argument preflights (lanes.free_r2, module
    # docstring: refusal order) run BEFORE the router's capability refusal,
    # so a caller learns about a malformed n_kappa (ValueError naming
    # n_kappa) or, in the 'ml' pi mode, a base absent from the usable
    # columns (RegisterUnavailable naming the base and the unlock) with or
    # without python-flint; the flint refusal for a well-formed request
    # comes next, from the router.  The n_kappa value's FORM is checked on
    # every route here; its applicability (the free-kappa R2 route only)
    # is checked against the routed engine below.
    if n_kappa is not None:
        from .lanes.free_r2 import check_n_kappa
        check_n_kappa(n_kappa)
    if getattr(ms, "free", None) == ("kappa",) and getattr(ms, "pi_mode", None) == "ml" \
            and topology in TOPO_PERM and ds_run.n_taxa == 4 and stats.raw_available:
        from .lanes.free_r2 import check_ml_pi_bases
        check_ml_pi_bases(ds_run, topology)
    decision = route(ms, stats, register, CAPABILITIES, target=target)
    if isinstance(decision, RegisterUnavailable):
        raise decision

    perm = TOPO_PERM.get(topology)
    notes = list(decision.notes)
    if recode_note:
        notes.append(recode_note)

    eng = decision.engine
    if box_path != "v3" and eng not in ("gtr-r2", "zoo-r2"):
        raise ValueError(
            f"box_path={box_path!r} applies to the stage-2 R2 paths only "
            f"(model 'GTR+G', HKY85 or GTR+G4-Yang at register 'R2'); this "
            f"request routes to engine {eng!r} (register "
            f"{decision.register}), which has no box path -- refused "
            f"rather than silently ignored")
    if perm is None and eng not in GENERAL_N_ENGINES:
        # the canonical key is not a quartet split (five or more taxa): only
        # the R0 lane and the JC69 R3 estimator lane serve it (every R1 / R2
        # lane and every other R3 lane is a quartet lane) -- refused BY NAME
        # before any option is read, with the routes that exist
        raise _quartet_lane_refusal(ds, topology, eng, decision.register)
    if mode is not None and eng not in ("r3-jc", "r3-k2p", "r3-gm-csmc") and isinstance(mode, _LegMode):
        # a COMPOUND request's mode= (topology='all', px.compare_models,
        # px.compare, the PAIL doors): it applies to the legs that land on an
        # estimator lane with modes and is NOT applied on this leg, whose lane
        # has none -- said by name in this leg's notes, never silently, and
        # never a refusal of the whole compound for one leg's lane
        notes.append(f"mode={str(mode)!r} (the compound request's estimator mode) applies to the JC69 / JC-SR4 / K2P "
                     f"estimator legs; this leg routes to engine {eng!r} (register {decision.register}), which has no "
                     f"estimator mode -- not applied on this leg")
        mode = None
    if mode is not None and eng not in ("r3-jc", "r3-k2p", "r3-gm-csmc"):     # the GM lane names its own mode law
        # an estimator mode the served lane does not have is refused BY NAME,
        # never ignored: mode= selects the JC69 / JC-SR4 / K2P estimator's mode
        # (v1 / v2 / survey) -- an exact or enclosure lane, and the R3 plug-in
        # lanes (HKY85, GTR+G, GTR+G4-Yang, a user plug-in), have none
        raise ValueError(
            f"mode={mode!r} applies to the R3 estimator lanes of JC69 / JC-SR4 and K2P only (their estimator modes "
            f"'v1' / 'v2' / 'survey'); this request routes to engine {eng!r} (register {decision.register}), which "
            f"has no estimator mode -- refused rather than silently ignored (drop mode=, or request register='R3' on a "
            f"model whose estimator has modes)")
    mode = None if mode is None else str(mode)          # a plain string from here on (the leg marker dropped)
    if prior is not None and eng not in ("r3-jc", "r3-k2p"):
        # a prior the lane cannot integrate is refused, never silently
        # dropped: only the JC / K2P estimator lanes take a BetaPrior
        raise ValueError(
            f"prior= applies to the R3 estimator lanes of JC69 / JC-SR4 and "
            f"K2P only (estimator mode 'v2'); this request routes to engine "
            f"{eng!r} (register {decision.register}), which integrates its "
            f"declared prior and takes no other -- refused rather than "
            f"silently ignored")
    if prior is not None:
        # a product-Beta prior with a shape below 1 is endpoint-singular and
        # the estimator's graded modes do not resolve it: refused BY NAME before
        # any compute (lanes.r3.check_beta_prior_shapes)
        from .lanes.r3 import check_beta_prior_shapes
        check_beta_prior_shapes(prior)
    if prior is not None and mode == "survey":
        # the survey engine (certified_evidence mode 'survey': the lockstep quartet
        # engine) integrates the banked uniform prior only and returns before a
        # prior is read: a Beta prior would be DROPPED and the certificate labelled
        # with it (a hostile shallow clone's shape) -- refused by name, never silently
        raise ValueError(
            "prior= with mode='survey' is refused by name: the survey engine integrates the banked "
            "uniform prior only (certified_evidence.estimator mode 'survey' returns before a prior is "
            "read, so a Beta prior would be dropped and the certificate labelled with it); use "
            "mode='v2' for Beta-family priors")
    if n_kappa is not None:
        if eng != "hky-free-kappa":
            raise ValueError(
                f"n_kappa= applies to the free-kappa R2 route only ('HKY85-free-kappa' / "
                f"'HKY85-free-kappa-mlpi' at register 'R2'); this request routes to engine "
                f"{eng!r} (register {decision.register}), which has no kappa partition -- "
                f"refused rather than silently ignored")
        from .lanes.free_r2 import check_n_kappa
        n_kappa = check_n_kappa(n_kappa)          # the form was checked above; the int
    if pinned_point is not None and eng != "zoo-r2":
        raise ValueError(
            f"pinned_point= applies to the zoo models' R2 route (HKY85 / "
            f"GTR+G4-Yang at register 'R2') only; this request routes to "
            f"engine {eng!r} (register {decision.register}), which pins "
            f"nothing for the caller -- refused rather than silently ignored")
    if eng == "zoo-r2" and pinned_point is None and perm is not None and ds_run.n_taxa == 4:
        # the zoo R2 route WITHOUT a caller point is pinned at the rationalized
        # ML point: every base must occur in the usable columns (an absent
        # base's ML frequency is 0, not a positive simplex point) -- the same
        # dataset preflight as the free-kappa model's 'ml' pi mode, by name,
        # before the fit
        from .lanes.zoo_r2 import check_ml_point_bases
        check_ml_point_bases(ds_run, topology, ms)

    # the shared ceilings, refused BY NAME before any compute on the routes
    # that read them (router.R2_PREC_BITS_MAX on every R2 route,
    # router.R3_BUDGET_MAX on every R3 route): a request the front door
    # accepts is one the verifier can re-run
    if eng in ("r2-jc", "jcr-r2", "gtr-r2", "zoo-r2", "hky-free-kappa"):
        from .router import check_r2_prec
        prec = check_r2_prec(prec)
    if eng in ("r3-jc", "r3-k2p", "r3-gtr", "r3-hky", "r3-hky-free-kappa",
               "r3-gtrg4", "r3-plugin", "r3-gm-csmc"):
        from .router import check_r3_budget, R3_DEFAULT_MODE
        # the ceiling AND the estimator mode's floor (router.R3_BUDGET_MIN),
        # read on the mode the route will run (the caller's, else the engine's
        # default) -- refused by name before any compute
        budget = check_r3_budget(budget, (mode or R3_DEFAULT_MODE.get(eng)) if eng != "r3-gm-csmc" else None)
    if eng == "decidability":          # forced register='R0'
        cert = _disclose_recoding(decidability(ds_run, topology=topology), ds, ds_run, ms, recode_note)
        return EvidenceReport(value=None, register="R0", certificate=cert)
    if eng in ("k2p-gate", "k2p-gate-projection"):
        rep = _run_r1_gate(ds_run, perm, stats, ms, eng, notes)
    elif eng == "k2p-pair":
        rep = _run_r1_pair(ds_run, perm, stats, ms, notes)
    elif eng == "jcr-micro":
        rep = _run_r1_jcr(ds_run, perm, stats, ms, notes)
    elif eng == "k3st-micro":
        rep = _run_r1_k3st(ds_run, perm, stats, ms, notes)
    elif eng == "gpu-spectral":
        rep = _run_r1_gpu(ds_run, perm, stats, ms, notes)
    elif eng == "r2-jc":
        rep = _run_r2_jc(ds_run, topology, stats, ms, prec, procs, notes)
    elif eng == "jcr-r2":
        rep = _run_r2_jcr(ds_run, topology, stats, ms, prec, procs, notes)
    elif eng == "gtr-r2":
        rep = _run_r2_gtr(ds_run, topology, stats, ms, minutes, procs, prec,
                          notes, box_path=box_path, verbose=verbose)
    elif eng == "zoo-r2":
        rep = _run_r2_zoo(ds_run, topology, ms, minutes, procs, prec, seed,
                          notes, box_path=box_path, verbose=verbose,
                          pinned_point=pinned_point)
    elif eng == "hky-free-kappa":
        rep = _run_r2_free(ds_run, topology, ms, minutes, procs, prec, seed,
                           notes, n_kappa=n_kappa)
    elif eng == "r3-gm-csmc":
        rep = _run_r3_gm(ds_run, topology, ms, budget, seed, mode, notes)
    elif eng in ("r3-jc", "r3-k2p", "r3-gtr", "r3-hky", "r3-hky-free-kappa",
                 "r3-gtrg4", "r3-plugin"):
        rep = _run_r3(ds_run, topology, ms, eng, budget, seed, mode, prior,
                      notes)
    else:                                                # pragma: no cover
        raise RuntimeError(f"unroutable engine {eng!r}")

    block, value, reg, model_desc, prior_desc = rep
    cert = certs.base_certificate(
        register=reg, model=model_desc, prior=prior_desc, ds=ds,
        topology=topology, wall_seconds=time.time() - t_all,
        r0_precheck=r0pre)
    if ds_run is not ds:
        # the dataset block discloses the usable-site count the engines
        # actually saw: for a recoded request that is the RECODED rows'
        # count (the raw amino-acid rows have no ACGT column count of their
        # own); the certificate's dataset_sha256 stays the hash of the data
        # the caller supplied, and the recoded identity is recorded beside
        cert["dataset"].update({
            "N_used": ds_run.N, "dropped_columns": ds_run.dropped,
            "recoding": {"scheme": ms.recode, "recoded_sha256": ds_run.sha256,
                         "note": "N_used and dropped_columns describe the recoded rows the "
                                 "engine saw; dataset_sha256 hashes the rows as supplied"}})
    cert.update(block)
    # every infinite float view in its ONE certificate spelling (certs.json_real:
    # the JSON strings 'inf' / '-inf'), so the certificate is RFC 8259 JSON
    # under any serializer
    cert = certs.json_safe(cert)
    meta = {}
    if isinstance(cert.get("r2_available"), dict):
        meta["r2_available"] = cert["r2_available"]          # never silent about an R2 route
    return EvidenceReport(value=value, register=reg, certificate=cert, meta=meta)


def mixed_rowset_refusal(who, recodings):
    """The ONE refusal text of a compound whose legs would bind DIFFERENT row
    sets (SPEC 'Compounds bind one row set'): ``recodings`` maps each leg's
    name to its recoding scheme (None = the rows as supplied)."""
    desc = "; ".join(f"{k}: {('recoded ' + str(v) + ' rows') if v else 'the rows as supplied'}" for k, v in recodings.items())
    return (f"{who} refuses by name: its legs would bind DIFFERENT row sets ({desc}) -- a recoded model's evidence is "
            "the likelihood of the recoded rows, an unrecoded model's that of the rows as supplied, and a ratio (or a "
            "saturated ceiling gap) between likelihoods of two different datasets is not a Bayes factor (nor a bound). "
            "To work on the recoded rows, recode first -- px.recode_sr4(ds) returns the SR4-recoded rows as a nucleotide dataset "
            "(exactly the rows model='JC-SR4' computes its evidence on) -- and compare / grade 4-state models on that one dataset.")


# ---------------- topology sum (topology='all') ----------------

QUARTET_TOPOS = ("12|34", "13|24", "14|23")   # every unrooted quartet topology


@dataclass
class TopologySumReport:
    """px.evidence(topology='all').

    value     : R1 -> exact Fraction Z_total; R2 -> the float ln Z_total
                midpoint view (the certified interval is .interval);
                R3 / mixed -> the float ln Z_total.
    ln_Z_total: float view (R2: midpoint of the interval; -inf lower ->
                the certified upper bound).
    register  : the CLAIM register (the weakest any leg delivered; a
                one-sided leg makes an R2 sum 'R2-one-sided').
    posterior : R1 -> {T: exact Fraction P(T|data)};
                R3/mixed -> {T: float};
                R2 -> {T: (P_lo, P_hi)} float views of the certified bounds,
                rounded OUTWARD (so they enclose the exact posterior; the
                exact rationals are summary.per_topology[T].posterior_bounds),
                sharp form P_lo = a_lo/(a_lo + sum_{S!=T} a_hi^S) etc.
    winner    : the posterior mode argmax_T prior(T) Z_T (R1/R3); at R2
                the topology whose certified lower posterior bound exceeds
                every rival's upper bound, else None.
    interval  : R2 -> (ln Z_lo, ln Z_hi), the libm views of the certified
                endpoints moved one ulp OUTWARD (an enclosing float pair;
                lower -inf when one-sided); R1 -> (ln Z, ln Z); R3 -> None.
    error_nats: R3/mixed -> the propagated estimator error bound (max of
                the legs' calibrated absolute-deviation tolerances at the
                run budget; ln-sum-exp is 1-Lipschitz in the sup norm of
                the leg logs); R1 -> 0.0; R2 -> None (the interval is the
                bound).
    certificate: compound, kind='topology-sum', every leg embedded.
    """
    value: object
    ln_Z_total: float
    register: str
    posterior: dict
    certificate: dict
    per_topology: dict
    winner: object = None
    interval: object = None
    error_nats: object = None

    @property
    def logZ(self):
        return self.ln_Z_total

    def __repr__(self):
        def fmt(p):
            if p is None:
                return None
            if isinstance(p, tuple):
                return tuple(round(float(x), 6) for x in p)
            return round(float(p), 6)
        return (f"TopologySumReport(register='{self.register}', "
                f"ln_Z_total={self.ln_Z_total}, winner={self.winner!r}, "
                f"posterior={ {t: fmt(p) for t, p in self.posterior.items()} })")


def _as_exact_weight(t, x):
    """One prior weight as an exact Fraction: Python/numpy integers via
    int(), Fractions as they are, floats (and numpy floats) as the DECIMAL
    typed, 'a/b' strings exact; anything else is refused by name.  A NaN
    or infinite float is refused by a ValueError naming topology_prior
    (never Fraction's own parse message); a numpy float is read through
    ``Fraction(str(x))`` on the numpy scalar ITSELF (str(np.float32(0.3))
    == '0.3'), never through ``.item()`` (whose float64 widening would
    read 0.3f as 0.30000001192092896)."""
    if isinstance(x, bool):
        raise ValueError(f"topology_prior[{t!r}] must be a number, not a bool")
    if isinstance(x, Fraction):
        return x
    if isinstance(x, numbers.Integral):
        return Fraction(int(x))
    if isinstance(x, numbers.Real):          # float, numpy float16/32/64/longdouble
        if not math.isfinite(float(x)):
            raise ValueError(f"topology_prior[{t!r}] must be a finite number; "
                             f"got {x!r}")
        return Fraction(str(x))               # the decimal typed, on the scalar itself
    if isinstance(x, str):
        try:
            return Fraction(x)
        except (ValueError, ZeroDivisionError) as e:
            raise ValueError(f"topology_prior[{t!r}] must be an 'a/b' or decimal "
                             f"string; got {x!r} ({e})")
    raise ValueError(f"topology_prior[{t!r}] must be an int, a Fraction, a decimal "
                     f"float or an 'a/b' string; got {type(x).__name__}")


def _first_mode(post, topos):
    """The posterior mode; ties go to the FIRST topology in the order."""
    return max(topos, key=lambda t: (post[t], -topos.index(t)))



def refuse_foreign_register_options(register, *, target=None, seed=0, budget=100000, minutes=None, procs=None, prec=128):
    """The USER-FACING door's law (px.evidence): at an EXPLICIT exact or
    enclosure register an option that belongs to another register is refused
    BY NAME, never silently dropped -- seed= / budget= are the R3
    estimator's, prec= / minutes= / procs= the R2 enclosure engine's.  Under
    register='auto' they are hints for whichever register the router
    delivers.  (A compound's legs forward the compound's options to every
    leg by design and are not this door.)"""
    reg = str(register) if register is not None else "auto"
    if target is not None and reg != "auto":
        # a forced register WITH a precision hint: the register/target law speaks
        # first (a contradictory pair is refused by name naming both arguments:
        # router.route); the option law below applies once the pair agrees
        from .router import check_target, _EXACT_TARGETS, _ENCLOSURE_TARGETS
        t_ = check_target(target)
        if t_ is not None and not ((t_ in _EXACT_TARGETS and reg in ("R1", "R0")) or (t_ in _ENCLOSURE_TARGETS and reg == "R2")):
            return          # route() raises the contradictory-pair refusal by name
    if reg in ("R0", "R1", "R2"):
        r3_only = [n for n, v, d in (("seed", seed, 0), ("budget", budget, 100000)) if v is not None and v != d]
        if r3_only:
            raise ValueError(f"{', '.join(n + '=' for n in r3_only)} appl{'ies' if len(r3_only) == 1 else 'y'} to the R3 estimator lanes "
                             f"(sampling budget and seed); register={reg!r} takes neither -- refused rather than silently ignored "
                             "(drop the option, or request register='R3')")
    if reg in ("R0", "R1"):
        r2_only = [n for n, v, d in (("minutes", minutes, R2_MINUTES_DEFAULT), ("procs", procs, None), ("prec", prec, 128)) if v is not None and v != d]
        if r2_only:
            raise ValueError(f"{', '.join(n + '=' for n in r2_only)} appl{'ies' if len(r2_only) == 1 else 'y'} to the R2 enclosure engine "
                             f"(wall budget, worker processes, working precision); register={reg!r} takes none of them -- refused "
                             "rather than silently ignored (drop the option, or request register='R2')")

def _leg_error_nats(cert):
    """A leg's own error figure in nats, the one its report prints
    (EvidenceReport.error_nats): R1 -> 0; R2 -> the WIDTH hi - lo of its
    certified log interval's float views (every float in the interval, the
    view a compound reads included, is within it of ln Z; unbounded when
    one-sided); R3 -> the ESTIMATE's figure (max(class tolerance, 3 x
    replicate spread)), None when UNGRADED."""
    reg = cert.get("register")
    if reg == "R1":
        return 0.0
    if reg in ("R2", "R2-one-sided"):
        enc = cert["enclosure"]; lo, hi = _fv(enc["logZ_lo_float"]), _fv(enc["logZ_hi_float"])
        return (hi - lo) if lo > float("-inf") else float("inf")
    return _r3_leg_error(cert)


def _normalized_topology_prior(topos, topology_prior, ds=None):
    """{T: weight} -> ({T: exact Fraction} summing to 1, kind).  The keys
    pass the ONE topology front door (canonical_topology against ``ds``): a
    split key or a Newick over the dataset's taxa names the same topology,
    exactly as topology= reads it.  Floats are read as the DECIMAL the
    caller typed (Fraction(str(w))), never as their binary expansion; ints,
    Fractions and 'a/b' strings are exact.  The kind is 'uniform' iff every
    NORMALIZED weight is exactly 1/len(topos) -- the default prior, and
    explicit equal weights (1:1:1, 2:2:2, Fraction(1, 3) x 3, '1/3' x 3)
    alike, since the verifier binds the 'uniform' label to the weights, not
    to how they were typed -- and 'user' otherwise."""
    if topology_prior is None:
        return {t: Fraction(1, len(topos)) for t in topos}, "uniform"
    if not hasattr(topology_prior, "items"):
        raise TypeError("topology_prior must be a mapping {topology: weight} (split keys or Newick strings over the taxa names)")
    canon = {}
    for k, v in topology_prior.items():
        key = canonical_topology(ds, k, what="topology_prior key") if ds is not None else k
        if key in canon:
            raise ValueError(f"topology_prior names the topology {key!r} twice ({k!r} and another spelling of the same split)")
        canon[key] = v
    topology_prior = canon
    if set(topology_prior) != set(topos):
        raise ValueError(
            f"topology_prior must give a weight for exactly the topologies "
            f"{list(topos)} (split keys, or Newick strings over the taxa names); got {sorted(map(str, topology_prior))}")
    w = {t: _as_exact_weight(t, topology_prior[t]) for t in topos}
    if any(v < 0 for v in w.values()) or sum(w.values()) == 0:
        raise ValueError("topology_prior weights must be non-negative with a positive sum")
    tot = sum(w.values(), Fraction(0))
    pri = {t: v / tot for t, v in w.items()}
    if all(v == Fraction(1, len(topos)) for v in pri.values()):
        return pri, "uniform"
    return pri, "user"


def _r3_leg_error(cert):
    """The R3 leg's ERROR FIGURE at its budget, in nats, through the ONE
    reader (lanes.r3.grading_state on the leg's tolerances block, regime
    verdict and replicate spread): max(the class tolerance of the largest
    swept rung at or below the run budget, 3 x the leg's replicate spread)
    when that rung is graded, the request lies inside the record's regime and
    the replicates agree within the class tolerance -- indicative accuracy
    measured on the calibration class, not a bound; None otherwise (a lane /
    mode the record does not sweep, a budget below the first swept rung, a
    dropped rung, a request outside the regime -- a caller prior included --
    replicates that disagree)."""
    from .lanes.r3 import grading_state, spread_of
    cal = cert.get("calibration") or {}
    rg = cal.get("regime") if isinstance(cal.get("regime"), dict) else {}
    st = grading_state(cal.get("tolerances"), cert.get("budget"), rg.get("inside", True), rg.get("reasons") or (),
                       spread_of(cert.get("replicates")))
    return st["tolerance"] if st["graded"] else None


def _leg_log(cert):
    """The float ln Z view of a leg from ITS OWN certificate fields."""
    reg = cert.get("register")
    if reg == "R1":
        v = cert["value"]; z = Fraction(int(v["num"]), int(v["den"]))
        return _lnfrac(z)
    if reg in ("R2", "R2-one-sided"):
        enc = cert["enclosure"]; lo, hi = _fv(enc["logZ_lo_float"]), _fv(enc["logZ_hi_float"])
        return 0.5 * (lo + hi) if lo > float("-inf") else hi
    return float(cert["point"])


def _outward(q, direction):
    """The float view of the exact rational ``q`` rounded OUTWARD: the nearest
    double moved one ulp toward -inf (direction < 0) or +inf (> 0) unless it
    is exactly q -- so a (lo, hi) pair of such views encloses the exact value
    (a nearest-rounded view can land on the wrong side by half an ulp)."""
    f = float(q)
    try:
        exact = Fraction(f) == q
    except (OverflowError, ValueError):
        exact = False
    if exact:
        return f
    if direction < 0:
        return math.nextafter(f, -math.inf) if Fraction(f) > q else f
    return math.nextafter(f, math.inf) if Fraction(f) < q else f


def _posterior_bounds_sharp(pri, lo, hi, topos):
    """Certified posterior bounds from per-topology [lo, hi] evidence
    enclosures: P(T) is increasing in Z_T and decreasing in every Z_S,
    S != T, so P_lo(T) = a_lo(T) / (a_lo(T) + sum_{S!=T} a_hi(S)) and
    P_hi(T) = a_hi(T) / (a_hi(T) + sum_{S!=T} a_lo(S)), a = prior * Z."""
    out = {}
    for t in topos:
        num_lo = pri[t] * lo[t]; den_lo = num_lo + sum((pri[s] * hi[s] for s in topos if s != t), Fraction(0))
        num_hi = pri[t] * hi[t]; den_hi = num_hi + sum((pri[s] * lo[s] for s in topos if s != t), Fraction(0))
        p_lo = (num_lo / den_lo) if den_lo > 0 else Fraction(0)
        p_hi = (num_hi / den_hi) if den_hi > 0 else Fraction(1)
        out[t] = (p_lo, min(p_hi, Fraction(1)))
    return out



# ---- 'HKY85-free-kappa-mlpi' fits pi at the rationalized ML point OF THE
# REQUESTED TOPOLOGY: on several topologies that is several models (each leg
# its own pi), so no posterior over topologies, no PAIL marginal / row and no
# log Bayes factor across topologies exists under that label -- refused BY NAME
# at every multi-leg door before any leg computes (the single-topology door
# serves it; the verifier would refuse such a compound on 'parameter prior
# identical across legs')
MLPI_MULTI_LEG_UNLOCK = ("'HKY85-free-kappa' (pi = 1/4 on every leg: one model), or 'HKY85' / the free-kappa model with ONE "
                         "caller-pinned point for every leg (pinned_point=), or 'HKY85-free-kappa-mlpi' on ONE topology at a time "
                         "(three pinned-pi results read side by side, not summed)")


def mlpi_multi_leg_refusal(door, ms):
    return (f"{door} with model {getattr(ms, 'name', ms)!r}: pi is fitted at the rationalized ML point of EACH topology, so the "
            f"legs would be different models (each its own pinned pi) -- no posterior over topologies, PAIL marginal, PAIL row or "
            f"log Bayes factor across topologies exists across them; refused by name before any leg computes")


class _LegMode(str):
    """mode= as a COMPOUND door hands it to each leg (topology='all',
    px.compare_models, px.compare, the PAIL doors): the estimator mode
    applies to the legs whose lane has modes (the JC69 / JC-SR4 / K2P
    estimators) and is not applied -- with a note saying so -- on a leg whose
    lane has none; the single-leg door's own law (refused by name on a lane
    without modes) is unchanged for a direct request."""


def _leg_mode(mode):
    return None if mode is None else (mode if isinstance(mode, _LegMode) else _LegMode(mode))


def _leg_mode_kw(kw):
    """kw with mode= wrapped for a compound's legs (absent / None untouched)."""
    if kw.get("mode") is None:
        return kw
    return dict(kw, mode=_leg_mode(kw["mode"]))


def _checked_seed(seed):
    """seed= read by the ONE integer reader (hill.ceiling.as_index): any
    true integer (numpy integers included) becomes the python int -- the
    same stream, the same certificate field; a bool, a float or a string is
    refused by name (never numpy's own SeedSequence message, never True read
    as seed 1)."""
    from .hill.ceiling import as_index
    try:
        seed = as_index(seed)
    except TypeError:
        raise ValueError(f"seed must be a non-negative integer; got {seed!r}") from None
    if seed < 0:
        raise ValueError(f"seed must be a non-negative integer; got {seed!r}")
    return seed


def _evidence_all_topologies(ds, model, register, target, prior, budget, seed,
                             minutes, procs, prec, mode, subset, topology_prior,
                             box_path="v3", verbose=False, pinned_point=None,
                             n_kappa=None):
    ms = parse_model(model)
    t_all = time.time()
    # the same argument preflight the single-topology route runs FIRST
    # (lanes.free_r2 docstring: refusal order): a malformed n_kappa is a
    # ValueError naming n_kappa before any leg, any router probe or the
    # capability refusal; its applicability (the free-kappa R2 route only)
    # is refused by name per leg below, never silently ignored
    if n_kappa is not None:
        from .lanes.free_r2 import check_n_kappa
        check_n_kappa(n_kappa)
    if register == "R0":
        raise ValueError("register='R0' carries no evidence values; the "
                         "topology sum needs evidence legs (use "
                         "px.decidability for the R0 certificate)")
    if subset is not None:
        if ds.kind != "sequences":
            raise ValueError("subset= needs a sequences dataset "
                             "(count datasets are already quartets)")
        ds = Dataset.from_rows(ds.rows, taxa=_ordered_names(subset, "subset"), alphabet=ds.alphabet)
    if ds.n_taxa == 5:
        raise RegisterUnavailable(
            "topology='all' on five taxa: the 15 rooted quintet shapes are the "
            "quintet rung's own register (px.quintet.engine(), exact-integer "
            "enclosures at window scale; px.quintet.adjudicate for the A3 "
            "certified-ML verdict)",
            "call the quintet rung directly; the topology sum over its 15 "
            "shapes is the quintet register's marginal")
    refuse_below_four_taxa(ds, "topology='all'")
    if ds.n_taxa != 4:
        raise RegisterUnavailable(
            f"topology='all' needs a 4-taxon window (n_taxa={ds.n_taxa}): the "
            f"topology set of a larger taxon set is not enumerable by any "
            f"shipped engine",
            "two routes: (1) pass subset=[4 taxa names] and sum the quartet "
            "(or use px.quintet for five taxa); (2) beyond quintets, a "
            "fixed-topology comparison (px.evidence per topology / px.compare) "
            "or Chib's identity with an externally estimated posterior "
            "topology probability -- neither route is certified over the "
            "full topology set")
    topos = QUARTET_TOPOS
    pri, pri_kind = _normalized_topology_prior(topos, topology_prior, ds)
    if getattr(ms, "pi_mode", None) == "ml":
        # the free-kappa model with pi at the rationalized ML point fits pi PER
        # TOPOLOGY (on the R3 plug-in lane and the R2 lane alike): three legs
        # would be three different models -- the same law as the zoo's ML point
        # above, refused BY NAME before any leg computes (the verifier refuses
        # such a sum on 'parameter prior identical across legs')
        raise RegisterUnavailable(mlpi_multi_leg_refusal("topology='all'", ms), MLPI_MULTI_LEG_UNLOCK)
    if ms.family in ("HKY", "GTRG4") and pinned_point is None:
        # a zoo model's R2 leg is pinned at the ML point of ITS topology, so
        # three legs would be three different models: no topology sum
        # exists across them.  Probe the pure router on the first leg's
        # stats: a refusal there (python-flint absent, folded counts, ...)
        # comes first, by name; a zoo-r2 decision is refused here by name.
        # ONE caller-pinned point (pinned_point=) is one model for every
        # leg, and the sum exists.
        probe = route(ms, ds.stats(topos[0]), register, CAPABILITIES,
                      target=target)
        if isinstance(probe, RegisterUnavailable):
            raise probe
        if probe.engine == "zoo-r2":
            raise RegisterUnavailable(
                f"topology='all' with {ms.name} at register 'R2': a zoo "
                f"model's R2 leg is pinned at that topology's own ML point, "
                f"so the three legs would be three different models; no "
                f"posterior over topologies exists across them",
                "register='R3' (the zoo's free-parameter estimator), the "
                "same model at R2 per topology read as three pinned-point "
                "results, or ONE point pinned by the caller for every leg "
                "(pinned_point=)")
    reps = {t: evidence(ds, t, model=ms, register=register, target=target,
                        prior=prior, budget=budget, seed=seed, minutes=minutes,
                        procs=procs, prec=prec, mode=_leg_mode(mode), box_path=box_path,
                        verbose=verbose, pinned_point=pinned_point, n_kappa=n_kappa)
            for t in topos}
    regs = {t: reps[t].register for t in topos}
    claim = weakest_register(*regs.values())
    exact = all(regs[t] == "R1" for t in topos)
    interval_route = (not exact) and all(regs[t] in ("R1", "R2", "R2-one-sided") for t in topos)
    per_topo, interval, post, error_nats, winner = {}, None, {}, None, None
    error_note = None
    if exact:
        z = {t: reps[t].value for t in topos}
        bad = [t for t in topos if pri[t] > 0 and z[t] <= 0]
        if bad:
            raise RegisterUnavailable(
                f"the evidence of topology {bad[0]} is not positive (Z = {z[bad[0]]}): "
                f"under this model and domain Z is not a probability normalizer (the "
                f"K2P D-rect certification rectangle is the shipped case where Z may be "
                f"negative), so no posterior over topologies exists here",
                "a model and domain whose evidence is positive on this window "
                "(JC69, K2P mech), or register='R3'")
        z_total = sum((pri[t] * z[t] for t in topos), Fraction(0))
        if z_total <= 0:
            raise RegisterUnavailable(
                f"the prior-weighted evidence sum is not positive "
                f"(Z_total = {z_total}): no posterior over topologies exists "
                f"here",
                "a model and window on which every leg's evidence is positive, "
                "or register='R3'")
        ln_total = _lnfrac(z_total); value = z_total; error_nats = 0.0
        from .logview import ln_down as _lnd, ln_up as _lnu
        interval = (_lnd(z_total.numerator, z_total.denominator), _lnu(z_total.numerator, z_total.denominator))
        post = {t: pri[t] * z[t] / z_total for t in topos}
        winner = _first_mode(post, topos)
        for t in topos:
            per_topo[t] = {"register": regs[t], "value": _fracstr(z[t]), "logZ": _lnfrac(z[t]),
                           "prior": _qstr(pri[t]), "posterior": _qstr(post[t])}
        summary_val = {"Z_total": _qstr(z_total), "ln_Z_total": ln_total,
                       "posterior_sum_identity": _qstr(sum(post.values(), Fraction(0)))}
        arithmetic = ARITHMETIC_EXACT
    elif interval_route:
        lo, hi = {}, {}
        one_sided = False
        for t in topos:
            if regs[t] == "R1":
                # an exact leg enters as a degenerate interval [Z, Z]
                z = Fraction(reps[t].value); lo[t] = hi[t] = z
                if pri[t] > 0 and z <= 0:
                    raise RegisterUnavailable(
                        f"the evidence of topology {t} is not positive (Z = {z}); no "
                        f"posterior over topologies exists here",
                        "a model and domain whose evidence is positive on this window")
                continue
            # a one-sided leg (flagged, labelled, or with a non-positive lower
            # endpoint) contributes NO certified lower endpoint: lo = 0
            enc = reps[t].certificate["enclosure"]
            lo[t] = Fraction(enc["Z_lo"]); hi[t] = Fraction(enc["Z_hi"])
            if lo[t] <= 0 or reps[t].certificate.get("one_sided") or regs[t] == "R2-one-sided":
                one_sided = True; lo[t] = Fraction(0)
        lo_t = sum((pri[t] * lo[t] for t in topos), Fraction(0)); hi_t = sum((pri[t] * hi[t] for t in topos), Fraction(0))
        # DIRECTED float views of the exact total's endpoints (phyloexact.logview):
        # ln_lo <= ln Z_total_lo and ln Z_total_hi <= ln_hi, so the float interval
        # encloses what the exact one encloses; error_nats is its width
        from .logview import ln_interval as _lni
        ln_lo, ln_hi = _lni(lo_t, hi_t)
        interval = (ln_lo, ln_hi)
        ln_total = (0.5 * (ln_lo + ln_hi) if ln_lo > float("-inf") else ln_hi)
        value = ln_total
        error_nats = (ln_hi - ln_lo) if ln_lo > float("-inf") else math.inf
        pb = _posterior_bounds_sharp(pri, lo, hi, topos)
        # the REPORT's float views of the certified posterior bounds are rounded
        # OUTWARD (one ulp beyond the nearest double of each exact endpoint),
        # so (P_lo, P_hi) as floats still ENCLOSE the exact posterior; the
        # exact rationals ride the certificate (per_topology.posterior_bounds)
        post = {t: (_outward(pb[t][0], -1), _outward(pb[t][1], +1)) for t in topos}
        for t in topos:
            per_topo[t] = {"register": regs[t], "logZ": _leg_log(reps[t].certificate), "prior": _qstr(pri[t]),
                           "Z_lo": _qstr(lo[t]), "Z_hi": _qstr(hi[t]),
                           "posterior_bounds": {"lo": _qstr(pb[t][0]), "hi": _qstr(pb[t][1])}}
        dominant = [t for t in topos if all(pb[t][0] > pb[s][1] for s in topos if s != t)]
        winner = dominant[0] if dominant else None
        summary_val = {"Z_total_lo": _qstr(lo_t), "Z_total_hi": _qstr(hi_t),
                       "ln_Z_total_lo": ln_lo, "ln_Z_total_hi": ln_hi, "one_sided": one_sided,
                       "ln_Z_total": ln_total,
                       "float_view_rounding": "directed: ln_Z_total_lo <= ln(Z_total_lo) and ln(Z_total_hi) <= ln_Z_total_hi"}
        if one_sided:
            claim = "R2-one-sided"
        arithmetic = ARITHMETIC_INTERVAL
    else:
        lz = {t: _leg_log(reps[t].certificate) for t in topos}
        # the float route's ONE arithmetic (float_route_sum; the verifier
        # repeats it on the legs' bound values): no posterior above 1, the
        # sum 1 within T ulps
        ln_total, post = float_route_sum(lz, pri, topos)
        value = ln_total
        winner = _first_mode(post, topos)
        errs = {t: _leg_error_nats(reps[t].certificate) for t in topos}
        ungraded = [t for t in topos if errs[t] is None]
        if ungraded:
            error_nats = None
            from .lanes.r3 import leg_grading_reason as _lgr
            error_note = ("ungraded: the R3 leg(s) %s carry no error bound (%s); no error bound is claimed"
                          % (", ".join(ungraded), "; ".join(f"{t}: {_lgr(reps[t].certificate)}" for t in ungraded)))
        else:
            error_nats = max(errs.values())
        for t in topos:
            per_topo[t] = {"register": regs[t], "point": lz[t], "logZ": lz[t],
                           "prior": _qstr(pri[t]), "posterior": post[t],
                           "error_nats": errs[t]}
        summary_val = {"ln_Z_total": ln_total, "posterior_sum_float": sum(post.values()),
                       "error_nats": error_nats, "error_note": error_note,
                       "error_method": ("max over the legs of each leg's own bound -- R1: 0; R2: the "
                                        "width of its certified interval in nats (unbounded when "
                                        "one-sided); R3: the calibrated absolute-deviation tolerance "
                                        "(calibration.tolerances.run_abs_dev) at the largest graded "
                                        "budget <= the run budget, ungraded below the table; "
                                        "ln-sum-exp is 1-Lipschitz in the sup norm of the leg logs, so "
                                        "the sum inherits the largest leg error")}
        arithmetic = ARITHMETIC_FLOAT
    leg0 = reps[topos[0]].certificate
    summary = {
        "topologies": list(topos),
        "topology_prior": {t: _qstr(pri[t]) for t in topos},
        # the label is bound to the WEIGHTS ('uniform' iff every normalized
        # weight is exactly 1/3, however they were typed); the verifier
        # re-derives it from the weights, so explicit equal weights are
        # 'uniform' too, with the way they arrived noted after the label
        "topology_prior_desc": ((TOPOLOGY_PRIOR_DESC_UNIFORM
                                 + (TOPOLOGY_PRIOR_DESC_EXPLICIT_SUFFIX if topology_prior is not None else ""))
                                if pri_kind == "uniform" else TOPOLOGY_PRIOR_DESC_WEIGHTS),
        "per_topology": per_topo,
        "claim_register": claim,
        "mixed_registers": len(set(regs.values())) > 1,
        "arithmetic": arithmetic,
        "winner": winner,
        "winner_rule": ("posterior mode argmax_T prior(T) Z_T (ties -> the first topology in the "
                        "order 12|34, 13|24, 14|23)"
                        if not interval_route else
                        "the topology whose certified lower posterior bound exceeds every rival's "
                        "certified upper bound; None when no topology dominates"),
        **summary_val,
    }
    cert = certs.base_certificate(
        register=claim, model=leg0["model"],
        prior={"parameters": leg0["prior"], "topology": summary["topology_prior_desc"],
               "topology_weights": summary["topology_prior"]},
        ds=ds, topology="all(12|34,13|24,14|23)", wall_seconds=time.time() - t_all)
    cert.update(certs.topology_sum_block(summary, {t: reps[t].certificate for t in topos}))
    certs.inherit_recoded_dataset_block(cert, [reps[t].certificate for t in topos])
    cert = certs.json_safe(cert)
    return TopologySumReport(value=value, ln_Z_total=ln_total, register=claim,
                             posterior=post, certificate=cert, per_topology=reps,
                             winner=winner, interval=interval, error_nats=error_nats)


def _u36(ds, perm):
    from .lanes import r1 as l1
    if ds.raw_available:
        return l1.u36_from_raw_counts(ds.raw_pattern_counts(perm)), None
    note = ("dataset is folded 15-class counts; raw lift x->A y->G z->C "
            "w->T used (any lift with the right fold gives the same JC "
            "value -- base-symmetric models only)")
    return l1.u36_from_raw_counts(ds.synth_raw_from_fold(perm)), note


def _run_r1_gate(ds, perm, stats, ms, eng, notes):
    from .lanes import r1 as l1
    u36, lift_note = _u36(ds, perm)
    if lift_note:
        notes.append(lift_note)
    res = l1.jc_evidence(u36)
    Z = res["Z"]
    desc, ok = l1.bound_check(Z, stats.N, "gate")
    if eng == "k2p-gate-projection":
        model_desc = (f"{ms.name} GATE-PROJECTION (b-marginal / "
                      f"JC-projection; ts/tv-blind; equals JC69 of the "
                      f"folded counts, Thm 4.3)")
    else:
        model_desc = ms.name
    engine = l1.lane_id("gate (M_gate route, Thm 4.3'; JC69 evaluator)")
    engine["entry"] = "jc_evidence"      # the lane function that evaluated Z
    engine["stats"] = {k: res[k] for k in ("N", "N_B", "m", "base_support",
                                           "mixed_support")}
    block = certs.r1_block(Z, desc, ok, engine, notes)
    return block, Z, "R1", model_desc, _JC_PRIOR


def _run_r1_pair(ds, perm, stats, ms, notes):
    from .lanes import r1 as l1
    u36, lift_note = _u36(ds, perm)
    if lift_note:   # router guarantees raw; belt-and-braces
        raise RegisterUnavailable("K2P pair mode needs raw counts",
                                  "provide sequences or raw pattern counts")
    res = l1.k2p_evidence(u36, ms.domain)
    Z = res["Z"]
    desc, ok = l1.bound_check(Z, stats.N, "pair", domain=ms.domain)
    engine = l1.lane_id(f"pair (staged 6-D collapsed contraction), "
                        f"domain {ms.domain}")
    engine["entry"] = "k2p_evidence"     # the lane function that evaluated Z
    engine["domain"] = ms.domain
    engine["stats"] = {k: res[k] for k in ("N", "N_B", "m", "base_support",
                                           "mixed_support")}
    block = certs.r1_block(Z, desc, ok, engine, notes)
    return block, Z, "R1", f"K2P ({ms.domain} domain)", _K2P_PRIOR[ms.domain]


def _run_r1_jcr(ds, perm, stats, ms, notes):
    from .lanes import jcr as ljcr
    r = ms.rates
    res = ljcr.jcr_evidence(ds.fold_counts(perm), r)
    Z = res["Z"]
    desc, ok = ljcr.bound_check(Z, stats.N, r)
    engine = ljcr.lane_id(f"jcr-micro (integer-rate mixture, r={r}, "
                          f"ladder 1..{r})")
    engine["entry"] = "jcr_evidence"     # the lane function that evaluated Z
    engine["stats"] = {"N": res["N"], "R": res["R"],
                       "support": res["support"]}
    block = certs.r1_block(Z, desc, ok, engine, notes)
    model_desc = (f"JC+R (r={r} integer rate classes, ladder 1..{r}, "
                  f"Dirichlet(1,..,1) weights)")
    return block, Z, "R1", model_desc, _JCR_PRIOR


def _run_r1_k3st(ds, perm, stats, ms, notes):
    from .lanes import k3st as lk3
    if not ds.raw_available:   # router guarantees raw; belt-and-braces
        raise RegisterUnavailable("K3ST needs raw pattern counts",
                                  "provide sequences or raw pattern counts")
    u64 = lk3.u64_from_raw_counts(ds.raw_pattern_counts(perm))
    res = lk3.k3st_evidence(u64, ms.domain)
    Z = res["Z"]
    desc, ok = lk3.bound_check(Z, stats.N, ms.domain)
    engine = lk3.lane_id(lk3.mode_string(ms.domain))
    engine["stats"] = {"N": res["N"], "domain": res["domain"],
                       "support": res["support"]}
    block = certs.r1_block(Z, desc, ok, engine, notes)
    return block, Z, "R1", lk3.model_label(ms.domain), _K3ST_PRIOR[ms.domain]


def _run_r1_gpu(ds, perm, stats, ms, notes, engine="gpu"):
    """The spectral farm kit's R1 certificate.  ``engine='gpu'`` is the
    production path (CUDA required; the router sends large-m JC here);
    ``engine='cpu'`` runs the kit's CPU byte-identity reference engine
    (core_spec.Z_spec, the reference V8 gates gpu_spec against) through
    the SAME marshaling + CRT + self-gate pipeline -- the battery's honest
    farm-shaped certificate (V36) and never a route the router serves."""
    from .lanes import gpu as lgpu
    fc = ds.fold_counts(perm)
    if engine == "gpu":
        Z, gates = lgpu.evidence_jc_large_m(fc)
    else:
        Z, gates = lgpu._evidence_jc_kit(fc, engine="cpu")
    # the displayed denominator_bound block is the SAME shipped Lemma-1
    # check every JC gate certificate displays (lanes.r1.bound_check: its
    # text and its verdict) -- the verifier recomputes exactly this block;
    # the farm's own Lemma-1 self-gate flag stays inside engine.farm_gates
    from .lanes import r1 as _l1k
    desc, _divides = _l1k.bound_check(Z, int(gates["N"]), "gate")
    eng = lgpu.lane_id(engine)
    eng["entry"] = "evidence_jc_large_m" if engine == "gpu" else "_evidence_jc_kit"
    eng["farm_gates"] = gates
    eng["stats"] = {"N": gates["N"], "m": gates["m"]}
    block = certs.r1_block(Z, desc, _divides, eng, notes)
    return block, Z, "R1", lgpu.model_label(ms.name, engine), _JC_PRIOR


def _run_r2_jc(ds, topology, stats, ms, prec, procs, notes):
    from .lanes import r2 as l2
    classes = l2.classes_from_dataset(ds, topology)
    res = l2.jc_enclosure(classes, prec=prec, procs=procs)
    views = l2.enclosure_views(res["mid"], res["rad"])
    engine = l2.lane_id("stage-1 tensor-GL (certified)")
    engine["entry"] = "jc_enclosure"
    # the label follows the MEASURED enclosure (SPEC rule 3) here too: the
    # quadrature is exact, but at a low arb precision the certified lower
    # endpoint can cross zero, and then only the upper bound is certified
    one_sided = not (_fv(views["logZ_lo_float"]) > float("-inf"))
    if one_sided:
        notes = list(notes) + [
            f"register label follows the MEASURED enclosure (SPEC rule 3): the "
            f"certified lower endpoint is not positive at prec={prec} bits -> "
            f"'R2-one-sided', a certified upper bound; a higher prec closes it"]
    block = certs.r2_block(
        views, l2.rigor_doc(),
        node_count={"gl_nodes_per_axis": res["gl_nodes"],
                    "total_grid_points": res["gl_nodes"] ** 5},
        prec_bits=res["prec_bits"], engine=engine, one_sided=one_sided,
        method=("tensor Gauss-Legendre, exact for per-axis degree <= 2n-1; "
                "arb balls throughout; exact fmpq interval assembly"),
        notes=notes)
    if not one_sided:
        value = 0.5 * (_fv(views["logZ_lo_float"]) + _fv(views["logZ_hi_float"]))
    else:
        value = _fv(views["logZ_hi_float"])     # certified upper bound only
    return block, value, ("R2-one-sided" if one_sided else "R2"), ms.name, _JC_PRIOR


def _run_r2_jcr(ds, topology, stats, ms, prec, procs, notes):
    """JC+R certified enclosure (lanes.jcr_r2): tensor-GL over the branch
    cube times the exact Dirichlet weight integral; the label follows the
    measured lower endpoint (R2 iff Z_lo > 0)."""
    from .lanes import r2 as l2
    from .lanes import jcr_r2 as lj2
    from .lanes._pins import pin_path, pin_sha256, PinIntegrityError
    # the live-loader law BEFORE any compute: the lane module of this name in
    # sys.modules must have been executed by the pin layer's loader from the
    # pinned file (hold_live_module through pin_path) -- a lane the standard
    # loader executed (a stale .pyc, a pre-finder import) refuses by name
    # and no certificate is issued
    pin_path("jcr_r2_lane")
    r = ms.rates
    classes = l2.classes_from_dataset(ds, topology)
    res = lj2.jcr_enclosure(classes, r, prec=prec, procs=procs)
    views = l2.enclosure_views(res["mid"], res["rad"])
    one_sided = not (_fv(views["logZ_lo_float"]) > float("-inf"))
    engine = lj2.lane_id(f"jcr-r2 (integer-rate mixture, r={r}, ladder "
                         f"1..{r}; tensor-GL x exact weight integral)")
    # the engine identity through the pin layer: the sha the pin layer
    # verified for the LIVE module (the bytes it compiled; pin_sha256 holds
    # the live object again), never the lane's own re-read of its file alone
    # -- the two must agree, and the certificate carries the pin layer's
    live_sha = pin_sha256("jcr_r2_lane")
    if engine.get("sha256") != live_sha:
        raise PinIntegrityError(
            f"pin layer: the JC+R lane's self-reported sha {str(engine.get('sha256'))[:16]}... != the pin layer's "
            f"verified sha of the live module {live_sha[:16]}...; refusing to issue a certificate whose engine "
            "identity is not the object that ran")
    engine["sha256"] = live_sha
    engine["path"] = pin_path("jcr_r2_lane")
    engine["stats"] = {"N": res["n_sites"], "R": r, "gl_nodes": res["gl_nodes"],
                       "outer_stick_nodes": list(res["outer_stick_nodes"]),
                       "grid_points": res["grid_points"],
                       "classes": res["classes"], "wall_s": round(res["wall_s"], 3),
                       # the split-dependent class list the lane integrated, as a
                       # digest: binds the certificate's topology to the data
                       # (certs.jcr_classes_digest; the verifier recomputes it)
                       "class_sha256": certs.jcr_classes_digest(classes)}
    notes = list(notes) + [
        ("two-sided: the certified lower endpoint is positive"
         if not one_sided else
         "one-sided: the certified lower endpoint is not positive; a "
         "certified upper bound")]
    block = certs.r2_block(
        views, lj2.rigor_doc(),
        node_count={"gl_nodes_per_axis": res["gl_nodes"],
                    "outer_stick_nodes": list(res["outer_stick_nodes"]),
                    "total_grid_points": res["grid_points"]},
        prec_bits=res["prec_bits"], engine=engine, one_sided=one_sided,
        method=(f"tensor Gauss-Legendre over the 5 branch variables "
                f"(n = ceil(({r}N+1)/2) = {res['gl_nodes']} nodes per axis, "
                f"exact for per-axis degree <= 2n-1 >= {r}N) x the "
                f"Dirichlet(1,..,1) weight integral in stick-breaking "
                f"coordinates (outer sticks by certified GL, the last stick "
                f"integrated exactly in arb_poly); arb balls throughout; "
                f"exact fmpq interval assembly"),
        notes=notes)
    value = (0.5 * (_fv(views["logZ_lo_float"]) + _fv(views["logZ_hi_float"]))
             if not one_sided else _fv(views["logZ_hi_float"]))
    model_desc = (f"JC+R (r={r} integer rate classes, ladder 1..{r}, "
                  f"Dirichlet(1,..,1) weights)")
    return block, value, ("R2-one-sided" if one_sided else "R2"), model_desc, _JCR_PRIOR


# the stage-2 routes' DISPLAYED engine.stage and method texts: pure functions of (route, box path, family,
# ncat) -- the ONE table both the producers below and the verifier read (verify binds a stage-2 certificate's
# engine.stage / method to exactly these; no run-dependent free text rides them: a v3 refusal's note goes to
# `notes`, which are informational by design)
R2_STAGE2_METHOD = {
    "v3": ("v3 box path: second-order centered forms integrated exactly per axis (erf/erfi, arb), log-u charts on "
           "deep columns, corner-monotone positivity; exact-Fraction partition identity at assembly"),
    "v1": ("v1 box path: adaptive dyadic box subdivision; per box log-space mean-value form intersected with plain "
           "interval evaluation; certified arb matrix exponentials"),
    "zoo-v3": ("v3 box path at the pinned point: second-order centered forms (erf/erfi), log-u charts, corner-monotone "
               "positivity; exact-Fraction partition identity"),
    "zoo-v1": ("v1 box path at the pinned point: adaptive dyadic box subdivision; per box log-space mean-value form "
               "intersected with plain interval evaluation; certified arb matrix exponentials"),
    "free": ("free-kappa stage-2: the pinned v3 per-box forms (second-order centered forms, log-u charts, corner-monotone "
             "positivity, exact-Fraction u-partition identity per kappa-box) driven with kappa-interval HKY85 closed-form "
             "transition balls; exact kappa tiling; prior masses as arb balls bounded outward; mass-weighted total in "
             "exact rationals; NCAT = 1"),
}


def r2_stage2_texts(route, box_path, family=None, ncat=None):
    """(engine.stage, method) of a stage-2 R2 certificate: ``route`` 'gtr'
    (the pinned engine's own GTR+Gamma point) | 'zoo' (a zoo pinned
    point of ``family`` 'HKY' / 'GTRG4' with ``ncat``) | 'free' (the
    free-kappa lane); ``box_path`` 'v3' | 'v1'.  The verifier recomputes
    the pair from the resolved lane, the entry point, the parsed pinned
    point and the box path, and binds the certificate's texts to it."""
    if route == "gtr":
        stage = ("stage-2 GTR+Gamma4 v3 box path (second-order centered forms, log-u charts, corner-monotone positivity) "
                 "at the engine's pinned point" if box_path == "v3" else
                 "stage-2 GTR+Gamma4 v1 box path (adaptive dyadic subdivision, matrix exponentials) at the engine's pinned point")
        return stage, R2_STAGE2_METHOD[box_path]
    if route == "zoo":
        stage = (f"stage-2 v3 box path at the pinned {family} point" if box_path == "v3" else
                 f"stage-2 v1 box path (adaptive dyadic subdivision, matrix exponentials) at the pinned {family} point")
        method = R2_STAGE2_METHOD["zoo-" + box_path] + ("; NCAT = 1 (no rate heterogeneity)" if int(ncat) == 1 else
                                                          "; discrete Gamma with certified Yang mean-rate bins")
        return stage, method
    if route == "free":
        from .lanes import free_r2 as _lf
        return _lf.lane_id()["stage"], R2_STAGE2_METHOD["free"]      # the pinned lane's own engine block text
    raise ValueError(f"no stage-2 route {route!r}")


def r2_stage2_texts_v1_fallback_0_2_0(route, family=None, ncat=None, direct=False):
    """(engine.stage, method) as certificate format 0.2.0 wrote them on a stage-2
    v1 certificate: the same table texts as r2_stage2_texts(route, 'v1',
    ...) with a '(v3 refused: <note>)' clause inside -- in method after the
    v1 description on a zoo pinned point, in engine.stage on the engine's
    own point.  When its v3 box path was refused by name and the v1 engine
    ran, <note> is the lane's ONE refusal text (lanes.r2v3.V3_REFUSED_NOTE);
    when the caller ASKED for box_path='v1' the release wrote the clause
    with an EMPTY note (``direct=True``: '(v3 refused: )').  This release
    writes the refusal in notes instead; the verifier binds a v1
    certificate's displayed texts to the current spelling or to either of
    the release's, byte for byte."""
    from .lanes.r2v3 import V3_REFUSED_NOTE
    stage, method = r2_stage2_texts(route, "v1", family=family, ncat=ncat)
    tail = " (v3 refused: " + ("" if direct else V3_REFUSED_NOTE) + ")"
    if route == "zoo":
        base = R2_STAGE2_METHOD["zoo-v1"]
        return stage, base + tail + method[len(base):]
    if route == "gtr":
        return stage + tail, method
    raise ValueError(f"no v1 fallback spelling for route {route!r}")


def _run_r2_gtr(ds, topology, stats, ms, minutes, procs, prec, notes,
                box_path="v3", verbose=False):
    from .lanes import r2 as l2
    if box_path == "v3":
        from .lanes import r2v3
        enc = l2._enc()
        res = r2v3.stage2_v3(ds, topology, pi_pairs=list(enc.GTR_PI),
                             s_pairs=list(enc.GTR_S), alpha_pair=tuple(enc.ALPHA),
                             ncat=enc.NCAT, minutes=minutes, procs=procs, prec=prec,
                             verbose=verbose)
        if res.get("box_path") == "v1":
            # the v3 path fell back by name (degenerate spectrum) to the v1
            # engine: the certificate names the engine that RAN (the table's
            # v1 text); the refusal's own note is an informational note
            box_path = "v1"
            engine = l2.lane_id(r2_stage2_texts("gtr", "v1")[0])
            engine["entry"] = "stage2_v3"
            notes = list(notes) + ["the v3 box path refused by name and the v1 engine ran: " + str(res.get("note", ""))]
            rigor = l2.rigor_doc()
        else:
            engine = r2v3.lane_id(r2_stage2_texts("gtr", "v3")[0])
            engine["entry"] = "stage2_v3"
            engine["v3_model_path"] = res.get("engine_model_path")   # 'jc' | 'gtr'
            rigor = r2v3.rigor_doc()
    else:
        from .router import r2_v1_rounds_max
        res = l2.gtr_enclosure(ds, topology, minutes=minutes, procs=procs,
                               prec=prec, verbose=verbose, rounds_max=r2_v1_rounds_max())
        engine = l2.lane_id(r2_stage2_texts("gtr", "v1")[0])
        engine["entry"] = "gtr_enclosure"
        rigor = l2.rigor_doc()
        box_path = "v1"
    views = l2.enclosure_views(res["mid"], res["rad"])
    one_sided = not (_fv(views["logZ_lo_float"]) > float("-inf"))
    notes = list(notes) + [
        ("register label follows the MEASURED enclosure (SPEC rule 3): "
         "the certified lower endpoint is positive within the "
         "budget -> two-sided 'R2'" if not one_sided else
         "register label follows the MEASURED enclosure (SPEC rule 3): "
         "the certified lower endpoint did not reach positive "
         "within the budget (minutes=%s) -> 'R2-one-sided', a certified "
         "upper bound; a larger budget or the v3 forms may close it" % minutes)]
    block = certs.r2_block(
        views, rigor,
        node_count={"leaves": res["leaves"]},
        prec_bits=res["prec"], engine=engine, one_sided=one_sided,
        method=r2_stage2_texts("gtr", box_path)[1],
        notes=notes)
    block["budget_minutes"] = float(minutes)
    block["box_path"] = box_path
    block["partition_gate"] = (res.get("partition_gate") if res.get("partition_gate") is not None
                               else {"passed": None, "note": "v1 box path: partition identity not gated"})
    if box_path == "v1":
        # the v1 box path's certificate carries the engine's own pinned point
        # as exact rationals (pinned_by 'engine'): the witness the verifier
        # binds to the pinned module's constants, beside the engine strings
        block["pinned_point"] = l2.engine_pinned_point()
    if not one_sided:
        value = 0.5 * (_fv(views["logZ_lo_float"]) + _fv(views["logZ_hi_float"]))
    else:
        value = _fv(views["logZ_hi_float"])     # certified upper bound only
    return block, value, ("R2-one-sided" if one_sided else "R2"), l2.gtr_model_desc(), _GTR_PRIOR


def _run_r2_zoo(ds, topology, ms, minutes, procs, prec, seed, notes,
                box_path="v3", verbose=False, pinned_point=None):
    """Pinned-point R2 enclosure for the zoo (HKY85 / GTR+Gamma4-Yang):
    ML fit -> rationalized point -> certified subdivision over the five
    branch lengths (lanes.zoo_r2), or the caller's own exact rational
    point (``pinned_point=``; no fit).  On the v3 path the admission
    guards (python-flint, the fork start method, the pin shas) run here
    BEFORE the scipy ML fit."""
    from .lanes import zoo_r2 as lz2
    from .lanes import r2 as l2
    if box_path == "v3":
        from .lanes import r2v3
        r2v3.preflight_v3()
    caller_pt = (lz2.caller_point(ms.family, pinned_point)
                 if pinned_point is not None else None)
    from .router import r2_v1_rounds_max
    res = lz2.zoo_enclosure(ds, topology, ms.family, minutes=minutes,
                            procs=procs, prec=prec, seed=seed, box_path=box_path,
                            verbose=verbose, point=caller_pt,
                            rounds_max=(r2_v1_rounds_max() if box_path == "v1" else None))
    views = l2.enclosure_views(res["mid"], res["rad"])
    one_sided = not (_fv(views["logZ_lo_float"]) > float("-inf"))
    pt = res["pinned_point"]
    notes = list(notes) + [
        ("pinned-point register: the substitution parameters are held at the "
         "rationalized ML point recorded in this certificate (pinned_point); the "
         "enclosure certifies Z at that exact point, not the free-parameter "
         "integral (the zoo's R3 register integrates the free parameters)")
        if caller_pt is None else
        ("pinned-point register: the substitution parameters are held at the "
         "exact rational point the CALLER pinned (pinned_point, pinned_by "
         "'caller'; no ML fit ran); the enclosure certifies Z at that exact "
         "point, not the free-parameter integral"),
        ("two-sided: the certified lower endpoint is positive within the budget"
         if not one_sided else
         "one-sided: the certified lower endpoint did not reach positive within "
         "the budget (minutes=%s); a certified upper bound" % minutes)]
    from .lanes import r2v3
    v3_ran = bool(res.get("v3"))
    zoo_lane = "phyloexact.lanes.zoo_r2 (pinned-point zoo enclosures)"
    _stage_z, _method_z = r2_stage2_texts("zoo", "v3" if v3_ran else "v1", family=ms.family, ncat=pt["ncat"])
    engine = (dict(r2v3.lane_id(_stage_z), zoo_lane=zoo_lane) if v3_ran else dict(l2.lane_id(_stage_z), zoo_lane=zoo_lane))
    engine["entry"] = "zoo_enclosure"
    if not v3_ran:
        notes = list(notes) + ["the v3 box path refused by name and the v1 engine ran: " + str(res.get("note", ""))]
    if v3_ran:
        engine["v3_model_path"] = res.get("engine_model_path")   # 'jc' (the JC point) | 'gtr'
    block = certs.r2_block(
        views, (r2v3.rigor_doc() if v3_ran else l2.rigor_doc()), node_count={"leaves": res["leaves"]},
        prec_bits=res["prec"], engine=engine,
        one_sided=one_sided,
        method=_method_z,
        notes=notes)
    block["box_path"] = "v3" if v3_ran else "v1"
    block["partition_gate"] = (res.get("partition_gate") if res.get("partition_gate") is not None
                               else {"passed": None, "note": "v1 box path: partition identity not gated"})
    block["pinned_point"] = {k: pt[k] for k in ("pi", "s", "kappa", "alpha", "ncat")}
    block["pinned_point"]["pinned_by"] = "caller" if caller_pt is not None else "ml_fit"
    if caller_pt is None:
        block["ml_fit"] = {k: res["fit"][k] for k in ("lnL", "restarts", "seed", "t", "pi") if k in res["fit"]}
    block["budget_minutes"] = float(minutes)
    value = (0.5 * (_fv(views["logZ_lo_float"]) + _fv(views["logZ_hi_float"])) if not one_sided
             else _fv(views["logZ_hi_float"]))
    prior = {"branch_lengths": "t_e = -(3/4) ln u_e, u_e ~ U(0,1) iid on the 5 edges (the R2 engine's cube)",
             "substitution_parameters": "pinned (see pinned_point)"}
    return block, value, ("R2-one-sided" if one_sided else "R2"), lz2.model_desc(ms.family, block["pinned_point"]), prior


def _run_r2_free(ds, topology, ms, minutes, procs, prec, seed, notes, n_kappa=None):
    """Free-kappa R2 enclosure for HKY85 (lanes.free_r2): the certified
    integral over kappa (declared LogNormal prior, exact kappa tiling) and
    the five branch lengths, pi pinned by the model name (1/4 each or the
    rationalized ML point).  Label by the measured lower endpoint of the
    assembled total."""
    from .lanes import free_r2 as lf
    from .lanes import r2 as l2
    # the pin layer BEFORE any compute on this route too: the 'ml' pi mode
    # runs a scipy ML fit to pin pi, and an edited lane must refuse at the
    # pin layer (PinIntegrityError by name) before that fit is spent -- the
    # same preflight the lane entry runs
    lf.preflight_pins()
    pi, pi_desc, fit = lf.pinned_pi(ds, topology, ms.pi_mode, seed=seed)
    kw = {} if n_kappa is None else {"n_kappa": lf.check_n_kappa(n_kappa)}
    res = lf.free_kappa_enclosure(ds, topology, pi, minutes=minutes, procs=procs, prec=prec, **kw)
    views = l2.enclosure_views(res["mid"], res["rad"])
    one_sided = not (_fv(views["logZ_lo_float"]) > float("-inf"))
    notes = list(notes) + [
        "free-kappa register: kappa is INTEGRATED under its declared prior over the exact "
        "kappa tiling recorded in theta_partition (every box carries its exact mass bounds and "
        "its uniform-in-kappa enclosure of Z(kappa)); pi is part of the model named here",
        ("two-sided: the certified lower endpoint of the assembled total is positive within the budget"
         if not one_sided else
         "one-sided: the certified lower endpoint did not reach positive within the budget "
         "(minutes=%s); a certified upper bound" % minutes)]
    engine = lf.lane_id()
    block = certs.r2_block(
        views, lf.rigor_doc(), node_count={"leaves": res["leaves"], "kappa_boxes": res["n_kappa_boxes"]},
        prec_bits=res["prec"], engine=engine, one_sided=one_sided,
        method=r2_stage2_texts("free", "v3")[1],
        notes=notes)
    block["box_path"] = "v3"
    block["partition_gate"] = res["partition_gate"]
    block["free_parameters"] = ["kappa"]
    block["pinned_point"] = {"pi": res["pi"], "pi_mode": ms.pi_mode, "s": None, "kappa": None,
                             "alpha": None, "ncat": 1}
    if fit is not None:
        block["ml_fit"] = {k: fit[k] for k in ("lnL", "restarts", "seed", "t", "pi") if k in fit}
    block["theta_partition"] = {
        "parameter": "kappa", "prior": res["kappa_prior"], "mass_prec_bits": res["mass_prec_bits"],
        "tiling": {"passed": bool(res["theta_tiling"]), "domain": "[0, inf)"},
        "mass_sum_contains_one": bool(res["mass_sum_contains_one"]),
        "boxes": res["kappa_boxes"], "total_from_boxes": res["total_from_boxes"]}
    block["budget_minutes"] = float(minutes)
    value = (0.5 * (_fv(views["logZ_lo_float"]) + _fv(views["logZ_hi_float"])) if not one_sided
             else _fv(views["logZ_hi_float"]))
    # the model / prior strings are the lane's own (the verifier recomputes
    # both from the certificate's pinned_point block: pi and its mode)
    prior = lf.prior_desc(pi_desc)
    assert prior["kappa"] == res["kappa_prior"]
    return block, value, ("R2-one-sided" if one_sided else "R2"), lf.model_desc(pi_desc), prior


def _r2_cost_note(ms):
    """The cost class of the advertised R2 route, appended to the availability
    NOTE (informational): the JC stage-1 lane's node grid has ceil((N+1)/2)^5
    points, so its wall grows with the fifth power of the site count -- no wall
    figure is quoted (none is receipted per N); the zoo / GTR routes' budget is
    the caller's (minutes=), their receipt of record named in the block."""
    if getattr(ms, "family", None) == "JC":
        return ("; its Gauss-Legendre grid has ceil((N+1)/2)^5 nodes, so the wall grows with the fifth power of the site "
                "count (no wall figure is quoted: none is receipted per N)")
    return ""


def _r2_availability(ms, N=None, n_taxa=4):
    """The R2 route available to a model that auto stopped at R3, with the
    shipped receipt of record (pins/r2_measure) for that model's pinned
    point: never silent about a capability the package has.  For JC the
    stage-1 enclosure exists only inside its own site envelope (the same
    envelope as the exact register), so beyond it there is nothing to
    name.  Every enclosure lane is a QUARTET lane: on any other taxon count
    there is no R2 route to advertise (None)."""
    if n_taxa != 4:
        return None
    try:
        import json as _json
        from .lanes._pins import read_pin_bytes
        rec = _json.loads(read_pin_bytes("r2_measure_5min")[1])   # exactly the bytes the pin layer verified
    except Exception:
        rec = None
    fam = getattr(ms, "family", None); name = getattr(ms, "name", "")
    leg = {"JC": "jclimit", "GTR": "gtrg", "HKY": "hky", "GTRG4": "gtrg4yang"}.get(fam)
    if fam == "JC":
        from .router import R2_JC_N_MAX
        if N is not None and int(N) > R2_JC_N_MAX:
            return None
        return {"route": "register='R2' (the stage-1 JC enclosure: certified, two-sided; needs python-flint)",
                "receipt": None}
    if leg is None or rec is None or leg not in rec.get("legs", {}):
        return None
    L = rec["legs"][leg]
    return {"route": f"register='R2' (the pinned-point enclosure of {name} on the v3 box path; "
                     f"needs python-flint; the budget is yours: minutes=, procs=)",
            "receipt": {"file": "pins/r2_measure/R2_MEASURE_5min_x32.json", "leg": leg,
                        "register": L.get("register"), "budget": rec.get("producer", {}).get("budget"),
                        "interval": L.get("interval"), "leaves": L.get("leaves")}}


def _run_r3(ds, topology, ms, eng, budget, seed, mode, prior, notes):
    from .lanes import r3 as l3
    cal_key = None               # None = the shipped default (JC) table
    from .router import R3_DEFAULT_MODE
    if eng == "r3-jc":
        mode = mode or R3_DEFAULT_MODE[eng]      # the banked repro path (conservative default)
        res = l3.evidence_jc(ds, topology, budget=budget, seed=seed,
                             mode=mode, prior=prior)
        model_desc = ms.name
    elif eng == "r3-k2p":
        mode = mode or R3_DEFAULT_MODE[eng]      # the graded path (calibration 'k2p-v1')
        res = l3.evidence_k2p(ds, topology, budget=budget, seed=seed,
                              mode=mode, prior=prior)
        cal_key = l3.k2p_calibration_key()
        model_desc = _R3_K2P_MODEL
        notes = list(notes) + [
            "evidence convention: the logZ targets the banked "
            "Lebesgue-measure Z (dx dy on D_mech per edge, mass 2/3) — "
            "the SAME number the exact R1 pair lane certifies; the "
            "normalized-prior evidence is Z*(3/2)^nedge"]
    elif eng == "r3-gtr":
        mode = mode or "v2"
        res = l3.evidence_gtr(ds, topology, budget=budget, seed=seed,
                              mode=mode)
        model_desc = _R3_GTR_MODEL
        notes = list(notes) + [
            "plug-in caveat: the shipped calibration was graded on JC "
            "anchors; re-grade against R2 enclosure anchors before leaning "
            "on plug-in error bars"]
    elif eng in ("r3-hky", "r3-gtrg4", "r3-hky-free-kappa"):
        from .lanes import zoo as lzoo
        from .router import PlugIn
        mode = mode or "v2"
        free_kappa_pt = None
        if eng == "r3-hky-free-kappa":
            from .lanes import free_r2 as lf
            # the pin layer BEFORE any compute on the R3 plug-in route too:
            # the 'ml' pi mode runs a scipy ML fit to pin pi, and an edited
            # lane refuses at the pin layer (PinIntegrityError by name)
            # before that fit is spent -- the same preflight the R2 route
            # and the lane entry run (lanes.free_r2.preflight_pins: 'on
            # every route')
            lf.preflight_pins()
            pi, pi_desc, _fit = lf.pinned_pi(ds, topology, ms.pi_mode, seed=seed)
            fn, d, name = (l3.free_kappa_cube_loglik(ds, topology, pi), lf.R3_CUBE_D, ms.name)
            zoo_prior = lf.r3_prior_desc(pi_desc)
            model_desc = lf.r3_model_desc(ms.name, pi_desc)
            # the pinned pi (and its mode) is part of the model named here: the
            # verifier rebuilds the label from this block and reproduces the
            # point through the same plug-in at the recorded pi
            free_kappa_pt = {"pi": [str(x) for x in pi], "pi_mode": ms.pi_mode,
                             "fit": _fit}
        elif eng == "r3-hky":
            fn, d, name = (lzoo.hky_cube_loglik(ds, topology), lzoo.HKY_D,
                           "HKY85")
            zoo_prior = lzoo.HKY_PRIOR
            model_desc = _R3_ZOO_MODEL["HKY85"]
        else:
            fn, d, name = (lzoo.gtrg4_cube_loglik(ds, topology),
                           lzoo.GTRG4_D, "GTR+Gamma4-Yang")
            zoo_prior = lzoo.GTRG4_PRIOR
            model_desc = _R3_ZOO_MODEL["GTR+Gamma4-Yang"]
        res = l3.evidence_plugin(PlugIn(fn, d, name=name, _shipped_lane=True), budget=budget,
                                 seed=seed, mode=mode)
        notes = list(notes) + [
            f"model-zoo prior transform (declared): {zoo_prior}",
            "V10-gated loglik (JC reduction gates + discretization "
            "identities); plug-in caveat: the shipped calibration was "
            "graded on JC anchors; re-grade against R2 enclosure anchors "
            "before leaning on plug-in error bars"]
        engine = l3.lane_id()
        engine["entry"] = "evidence_plugin"
        engine["zoo"] = lzoo.lane_id()
        engine["estimator_certificate"] = res.certificate()
        # the zoo / free-kappa plug-in lanes are NOT swept by the calibration
        # record: the block names the estimator's table (identity) and carries
        # no tolerance rung and the not-swept regime -- the point is UNGRADED by
        # name (lanes.r3.sweep_tolerances / lane_regime under the engine's lane)
        _sweep_lane = {"r3-hky": "zoo", "r3-gtrg4": "zoo", "r3-hky-free-kappa": "free_kappa"}[eng]
        cal_block = l3.calibration_info(mode=res.mode, lane=_sweep_lane)
        _st = ds.stats(topology) if ds.n_taxa == 4 else None
        cal_block["regime"] = l3.regime_block(l3.calibration_pin(None), ds.n_taxa, ds.N, (_st.m if _st else None), None,
                                              lane=_sweep_lane)
        block = certs.r3_block(res.logZ, cal_block, budget, seed,
                               res.n_evals, res.mode, engine, notes, replicates=l3.replicates_block(res))
        if free_kappa_pt is not None:
            block["free_parameters"] = ["kappa"]
            block["pinned_point"] = {"pi": free_kappa_pt["pi"], "pi_mode": free_kappa_pt["pi_mode"]}
            fit = free_kappa_pt["fit"]
            if fit is not None:
                block["ml_fit"] = {k: fit[k] for k in ("lnL", "restarts", "seed", "t", "pi") if k in fit}
        avail = _r2_availability(ms, getattr(ds, "N", None), ds.n_taxa)
        if avail is not None:
            block["r2_available"] = avail
            block["notes"] = list(block.get("notes", [])) + [
                "R2 available for this model: " + avail["route"] + _r2_cost_note(ms)
                + (f"; shipped receipt {avail['receipt']['file']} leg {avail['receipt']['leg']}: "
                   f"{avail['receipt']['register']} at that receipt's budget" if avail.get("receipt") else "")]
        return block, float(res.logZ), "R3", model_desc, zoo_prior
    else:
        mode = mode or "v2"
        res = l3.evidence_plugin(ms.plugin, budget=budget, seed=seed,
                                 mode=mode)
        model_desc = ms.name
        notes = list(notes) + [
            "plug-in caveat: the shipped calibration was graded on JC "
            "anchors; re-grade against R2 enclosure anchors before leaning "
            "on plug-in error bars",
            "user plug-in: no shipped lane reproduces this point; the verifier "
            "can only refuse a relabelled JC run at the recorded budget + seed "
            "+ mode (a stated limit, SPEC rule 3)"]
    engine = l3.lane_id()
    engine["entry"] = {"r3-jc": "evidence_jc", "r3-k2p": "evidence_k2p",
                       "r3-gtr": "evidence_gtr"}.get(eng, "evidence_plugin")
    engine["estimator_certificate"] = res.certificate()
    # The certificate declares the SAME prior the R1 / R2 legs declare for
    # this model (the estimator integrates against x_e ~ U(0,1) iid for JC,
    # the D-domain Lebesgue measure for K2P -- pins/phylo_r3_package/README;
    # the u-cube Exp(4/3) branch prior for the GTR+Gamma4 plug-in; the
    # plug-in's own unit cube otherwise); the estimator's own prior tag is
    # kept as a note.  A caller-supplied BetaPrior (JC / K2P lanes, mode
    # 'v2') REPLACES the banked prior: the declared string then describes
    # that prior with its exact parameters (prior_parameters beside it),
    # never the lane's default.  A compound certificate (topology sum,
    # model comparison) checks prior identity across its legs by this string.
    # the Beta prior's dimension is the estimator's own for THIS tree (the
    # bound-field table's cube_dimension: 2n-3 edges for JC69 on n taxa, two
    # coordinates per quartet edge for K2P) -- the verifier rebuilds the
    # prior at the same length from the same function
    from .bound import cube_dimension as _cube_dimension
    prior_params = None
    if eng == "r3-jc":
        declared, prior_params = l3.beta_prior_desc(_JC_PRIOR, prior, _cube_dimension("jc", ds.n_taxa))
    elif eng == "r3-k2p":
        declared, prior_params = l3.beta_prior_desc(_K2P_PRIOR[ms.domain], prior,
                                                    _cube_dimension("k2p", ds.n_taxa))
    elif eng == "r3-gtr":
        declared = _GTR_PRIOR
    else:
        declared = _R3_PLUGIN_PRIOR
    if declared != res.prior:
        notes = list(notes) + [f"estimator prior tag: {res.prior}"]
    avail = _r2_availability(ms, getattr(ds, "N", None), ds.n_taxa)
    if avail is not None:
        notes = list(notes) + [
            "R2 available for this model: " + avail["route"] + _r2_cost_note(ms)
            + (f"; shipped receipt {avail['receipt']['file']} leg {avail['receipt']['leg']}: "
               f"{avail['receipt']['register']} at that receipt's budget" if avail.get("receipt") else "")]
    # the sweep lane of this engine: 'jc' / 'k2p' are swept (their tolerance is
    # the record's measured one at this mode and budget rung); the GTR lane and a
    # user plug-in are not (no tolerance, the not-swept regime: UNGRADED by name)
    _sweep_lane = l3.SWEEP_LANE_OF_ENGINE.get(eng, {"r3-gtr": "gtr"}.get(eng, "user"))
    cal_block = l3.calibration_info(key=cal_key, mode=res.mode, lane=_sweep_lane)
    # the calibration REGIME: this request's (taxon count, N, m, prior) against
    # the record's swept cases -- outside it the point is UNGRADED by name
    _st = ds.stats(topology) if ds.n_taxa == 4 else None
    cal_block["regime"] = l3.regime_block(l3.calibration_pin(cal_key), ds.n_taxa, ds.N, (_st.m if _st else None), prior_params,
                                          lane=_sweep_lane)
    block = certs.r3_block(res.logZ, cal_block,
                           budget, seed, res.n_evals, res.mode, engine,
                           notes, replicates=l3.replicates_block(res))
    if prior_params is not None:
        block["prior_parameters"] = prior_params
    if avail is not None:
        block["r2_available"] = avail
    return block, float(res.logZ), "R3", model_desc, declared


def _run_r3_gm(ds, topology, ms, budget, seed, mode, notes):
    """GM (general Markov) via the collapsed-SMC lane (engine r3-gm-csmc).

    ``budget`` = SMC particle count P (the lane's own budget axis;
    calibrated at 256/1024/4096).  ``mode`` must be 'csmc' (default) --
    the estimate_v2/v1 IS chain is HARD-REMOVED for GM (measured 3-6.4
    nats low with alive-looking diagnostics; lanes/gm.py landmine) and
    requesting it raises by name.  The certificate records the
    seed-replicate SD at the configured budget (float-class, LABELED).
    """
    from .lanes import gm as lgm
    mode = mode or "csmc"
    if mode in ("v1", "v2"):
        raise RuntimeError(lgm.OLD_CHAIN_ERROR)
    if not lgm.RELEASE_OFFERS_GM_R3:
        # the GM R3 route is NOT OFFERED in this release: its certificate would
        # carry a point no verifier can check (no cross-build reproduction
        # bound is derivable for a resampling particle estimator and no
        # calibration pin ships -- verify.GM_POINT_REFUSAL); refused BY NAME
        # rather than emit an uncheckable estimate (register law)
        raise lgm.release_unavailable()
    if lgm.calibration_path() is None:
        # every R3 estimate carries a calibration record; without one
        # the lane refuses BY NAME rather than emit an ungraded
        # estimate (register law: no silent downgrade)
        raise lgm.calibration_unavailable()
    if mode != "csmc":
        raise ValueError(f"GM estimator mode must be 'csmc' (got {mode!r}); "
                         f"the old IS chain modes 'v1'/'v2' are hard-removed "
                         f"for GM")
    perm = TOPO_PERM[topology]
    res = lgm.gm_evidence(ds.raw_pattern_counts(perm), budget=int(budget),
                          seed=int(seed))
    engine = lgm.lane_id()
    engine["gm_csmc"] = {k: res[k] for k in
                         ("seed_replicate_sd", "replicate_logZ",
                          "replicate_seeds", "n_rep", "budget_particles",
                          "logZ_pooled_lme", "config", "n_temps")}
    notes = list(notes) + [
        f"seed-replicate SD at budget P={int(budget)}: "
        f"{res['seed_replicate_sd']:.4f} nats over {res['n_rep']} "
        f"replicates (float-class, LABELED: internal-coherence error bar, "
        f"NOT a certified enclosure; the SMC estimator is unbiased for Z, "
        f"not logZ -- pooled log-mean-exp view "
        f"{res['logZ_pooled_lme']:.6f})",
        "n_evals counts SITE-UPDATES (P*N*sweeps summed over the adaptive "
        "ladder, all replicates) -- the collapsed-Gibbs cost atom, not "
        "likelihood evaluations",
        "landmine (hard-removed path): estimate_v2/v1 IS chain measured "
        "3-6.4 nats LOW on exact GM referee cases; mode='v1'/'v2' raises "
        "for GM"]
    model_desc = ("GM (general Markov, Barry-Hartigan 1987; root DECLARED "
                  "at R1 = cherry join of the topology's first pair; "
                  "collapsed-SMC R3 lane)")
    block = certs.r3_block(res["logZ_mean"], lgm.calibration_info(),
                           int(budget), int(seed),
                           res["site_updates_total"], "csmc", engine, notes)
    return block, float(res["logZ_mean"]), "R3", model_desc, lgm.GM_PRIOR


# ---------------- compare_models (between-model Bayes factors) ----------

# register-strength map for the weakest-register law (V11 pattern): the ONE
# table and helper live in registers.py (REGISTER_RANK / weakest_register);
# the saturated / adequacy lane registers rank with their base rungs there.
from .registers import REGISTER_RANK as _REG_ORDER, weakest_register   # noqa: E402  the ONE table / helper

# total prior volume (all 5 quartet edges) of each model's PINNED prior --
# the proper-prior Bayes factor divides each evidence by this volume.  ONE
# table, keyed by the pinned prior STRING the certificates carry, read by
# every producer (compare_models, PAIL, the prior predictive) and by the
# verifier (never a second copy of the rule): the pinned priors that are
# NOT already proper are the K2P (D-mech) prior (per-edge UNNORMALIZED
# Lebesgue on {0<x<1, 0<y<sqrt(x)}, volume 2/3 per edge => (2/3)^5 total)
# and the K3ST (D-phys) prior (per-edge UNNORMALIZED Lebesgue on the
# physical image, volume 1/4 per edge => (1/4)^5 total); JC (U(0,1) per
# edge), K2P (D-rect) and K3ST (D-rect) (Lebesgue on the unit square /
# cube), the K2P gate projection (= the JC measure, Thm 4.3) and the
# R2/R3 priors are proper (volume 1).
# the DERIVED table (the bound-field table's one rule, bound.lane_prior_volume,
# evaluated for the two unnormalized pinned priors: a reader's reference and
# the battery's cross-check, never a second rule)
from .bound import lane_prior_volume as _lane_prior_volume   # noqa: E402
PRIOR_VOLUME_OF_PRIOR = {
    _K2P_PRIOR["mech"]: _lane_prior_volume("R1", "K2P", "mech", None),
    _K3ST_PRIOR["phys"]: _lane_prior_volume("R1", "K3ST", "phys", None),
}


def prior_volume_of_prior(prior):
    """Total prior mass bound to a certificate's pinned prior: a STRING is
    read through the shared table above (1 for every proper pinned
    prior); a STRUCTURED prior (a mapping -- the stage-2 zoo and the
    free-kappa R2 lanes' branch-length cube with the substitution
    parameters pinned or integrated under a proper law) is never a table
    key: every such prior is proper, volume 1, resolved by its TYPE (the
    leg's own verification binds the mapping to its lane); any other type
    is refused by name, never a table lookup on an unhashable object."""
    if isinstance(prior, str):
        # the pinned string names its lane's family / domain: the volume by
        # the bound-field table's ONE rule (bound.lane_prior_volume)
        if prior == _K2P_PRIOR["mech"]:
            return _lane_prior_volume("R1", "K2P", "mech", None)
        if prior == _K3ST_PRIOR["phys"]:
            return _lane_prior_volume("R1", "K3ST", "phys", None)
        return _lane_prior_volume("R1", "other")
    if isinstance(prior, dict):
        return _lane_prior_volume("R2", None)
    raise TypeError(f"a pinned prior is a string or a structured mapping, not a {type(prior).__name__}")


def _pinned_prior_string(ms):
    """The pinned prior string the R1 lanes emit for an exact-family
    model (the string the volume table is keyed by); None for the other
    families (proper priors, volume 1)."""
    if ms.family == "K2P":
        return _JC_PRIOR if ms.projection == "gate" else _K2P_PRIOR[ms.domain]
    if ms.family == "K3ST":
        return _K3ST_PRIOR[ms.domain]
    if ms.family == "JC":
        return _JC_PRIOR
    return None


def _prior_volume(ms, register="R1"):
    """Total prior mass of a leg on model ``ms`` -- the bound-field table's
    ONE rule (bound.lane_prior_volume by family / domain / projection /
    register), the rule the verifier's _leg_prior_volume applies to every
    compound leg; equal to the shared table's entry for the pinned prior
    string this lane emits."""
    from .bound import lane_prior_volume
    return lane_prior_volume(register, ms.family, getattr(ms, "domain", None), getattr(ms, "projection", None))


# the ONE statement of the compound's headline law (the verifier binds
# comparison.log_bf_A_over_B to it on EVERY compound): each leg's log
# evidence view minus the ln of its total prior volume, A minus B
PRIOR_NOTE = ("the Bayes factor divides each evidence by its total prior "
              "volume: on every compound log_bf_A_over_B = (view(A) - ln "
              "vol(A)) - (view(B) - ln vol(B)) with each leg's view by the "
              "producer's rule (R1 the ln of the exact value, R3 the point, "
              "R2 the midpoint of the certified log endpoints or ln Z_hi "
              "when one-sided) and vol the leg's total prior volume; the "
              "pinned K2P (D-mech) prior is UNNORMALIZED Lebesgue (volume "
              "(2/3)^5 over the 5 edges) and the K3ST (D-phys) prior "
              "(volume (1/4)^5), all other pinned priors are proper (volume "
              "1) -- the raw pinned-prior evidence ratio is reported "
              "alongside where both legs are exact")


# the ONE statement of the grade's normalisation law (the verifier binds
# meter.prior_normalisation and every gap's model-side input to it)
GRADE_NORMALISATION_LAW = (
    "every gap's model-side evidence is the PROPER-PRIOR evidence: the model leg's evidence divided by its pinned "
    "prior's total mass, resolved by the leg's lane through the ONE volume rule bound.lane_prior_volume (the "
    "pinned K2P D-mech prior is unnormalized Lebesgue of mass (2/3)^5 over the five edges, the K3ST D-phys prior "
    "(1/4)^5; every other pinned prior is proper, mass 1) -- inputs.<model>.logZ = logZ_leg - ln mass, the exact "
    "ratio Z_sat * mass / Z_leg -- the normalisation compare_models and PAIL apply, so two models' headlines on one "
    "dataset differ by exactly their proper-prior log Bayes factor per site")


def float_route_sum(lz, pri, topos):
    """The topology-sum FLOAT route's ONE arithmetic, shared by the producer
    and the verifier (SPEC 'The float law', F2): m = max_T lz_T; w_T =
    pri_T * exp(lz_T - m); S = sum_T w_T in topology order; ln Z_total = m +
    ln S; P(T) = w_T / S.  Each posterior is the quotient of a term by a
    float sum that contains it, so 0 <= P(T) <= 1 holds IN float arithmetic
    (pri_T * exp(lz_T - ln_total) once gave 1.0000000000000544), and sum_T
    P(T) is 1 within T ulps.  Returns (ln_total, {T: P(T)})."""
    m = max(lz[t] for t in topos)
    w = {t: float(pri[t]) * math.exp(lz[t] - m) for t in topos}
    S = 0.0
    for t in topos:
        S += w[t]
    ln_total = m + math.log(S)
    return ln_total, {t: w[t] / S for t in topos}


def _proper_log_bf(viewA, volA, viewB, volB):
    """The headline log Bayes factor of a compound whose legs are not
    both exact: (view(A) - ln vol(A)) - (view(B) - ln vol(B)) in the SAME
    float arithmetic the verifier repeats (ln of a Fraction volume by
    _lnfrac; a proper prior's ln 1 is 0.0 exactly, so a compound of proper
    priors keeps view(A) - view(B) bit for bit).  nan propagates."""
    return (viewA - _lnfrac(volA)) - (viewB - _lnfrac(volB))


def _lnfrac(q):
    """ln of an exact rational as the NEAREST double (logview.ln_nearest,
    the contract of EvidenceReport.logZ at R1); nan for q <= 0."""
    q = Fraction(q)
    if q <= 0:
        return float("nan")
    from .logview import ln_nearest
    return ln_nearest(q.numerator, q.denominator)


def _fracstr(q):
    return {"num": str(q.numerator), "den": str(q.denominator)}


def _qstr(q):
    """Exact rational as the plain "num/den" string (Fraction(s) parses it back)."""
    q = Fraction(q)
    return f"{q.numerator}/{q.denominator}"


@dataclass
class ModelComparisonReport:
    bf: object           # Fraction (proper-prior BF A:B, both R1) | None
    log_bf: float        # float view of log BF (nan when undefined)
    register: str        # CLAIM register (the weakest of the two delivered)
    certificate: dict    # compound certificate (kind='model-comparison')
    A: EvidenceReport
    B: EvidenceReport
    error_nats: object = None   # the log BF's error figure: the legs' figures summed (comparison.error_nats); None when a leg is UNGRADED

    def __repr__(self):
        b = (f"{str(self.bf)[:40]}..." if isinstance(self.bf, Fraction)
             and len(str(self.bf)) > 40 else repr(self.bf))
        err = (f", error_nats={self.error_nats:g}" if isinstance(self.error_nats, float) else
               (", UNGRADED (error_nats=None)" if self.register == "R3" else ""))
        est = " (an ESTIMATE: an R3 leg)" if self.register == "R3" else ""
        return (f"ModelComparisonReport(register='{self.register}'{est}, "
                f"bf={b}, log_bf={self.log_bf}{err})")


def _model_feasible(ms, stats, candidates, target):
    """Probe the pure router at each candidate register.  Returns
    ({req: RouteDecision}, {req: RegisterUnavailable})."""
    dec, refu = {}, {}
    for req in candidates:
        got = route(ms, stats, req, CAPABILITIES, target=target)
        (dec if isinstance(got, RouteDecision) else refu)[req] = got
    return dec, refu


# the topology-sum summary's label strings (the verifier binds each one
# EXACTLY to the enumerated form the weights / the leg registers select --
# never by a prefix a planted suffix could ride)
TOPOLOGY_PRIOR_DESC_UNIFORM = "uniform 1/3 over the three unrooted quartet topologies"
TOPOLOGY_PRIOR_DESC_EXPLICIT_SUFFIX = " (explicit equal weights)"
TOPOLOGY_PRIOR_DESC_WEIGHTS = "user-supplied weights, normalized as exact Fractions (floats read as the decimal typed)"
ARITHMETIC_EXACT = "exact Fraction sum (R1)"
ARITHMETIC_INTERVAL = "interval sum of the sub-enclosures (R2; R1 legs enter as exact points)"
ARITHMETIC_FLOAT = "float log-sum-exp of the leg estimates (R3 / mixed registers)"


def compare_models(ds, topology, models=("JC69", "K2P"), register="auto",
                   target=None, *, allow_mixed_registers=False, subset=None,
                   **kw):
    """Between-model Bayes factor on ONE (dataset, topology).

    Computes each model's evidence at the best register BOTH models can
    deliver ('auto': R1 first, then R3 -- R2 enters only for enclosure-grade
    ``target``, SPEC rule 3; forced ``register`` applies to both models).
    Returns a ModelComparisonReport whose ``bf`` is the EXACT proper-prior
    Bayes factor evidence(models[0]) : evidence(models[1]) as a Fraction
    when both evidences are R1 (plus the float view ``log_bf``); the
    certificate embeds BOTH sub-certificates, the exact ratio, and the
    prior-volume normalization (the pinned K2P (D-mech) prior is
    unnormalized Lebesgue, total volume (2/3)^5 -- the raw evidence ratio
    is reported alongside the volume-normalized Bayes factor).

    When no shared register exists the comparison is REFUSED by name
    (RegisterUnavailable listing each model's feasible registers): a
    float-class number never silently stands next to an exact one.
    ``allow_mixed_registers=True`` overrides, computing each model at its
    own best register and DOWNGRADING the claim register (the compound
    certificate's ``register``) to the weaker of the two; the downgrade is
    recorded in the certificate notes.

    ``box_path`` (the stage-2 R2 box path, 'v3' default or 'v1') reaches
    the legs that ROUTE to a stage-2 path (engine 'gtr-r2' / 'zoo-r2':
    GTR+G, HKY85, GTR+G4-Yang at R2) and no other leg: a stage-1 leg has
    no box path and takes none (the single-leg front door refuses the
    keyword on such a route by name; a compound's stage-1 leg beside a
    stage-2 leg is the case that keyword exists for).  Every other keyword
    goes to both legs unchanged.  The v1 box path is start-method neutral;
    the v3 path refuses by name under a start method other than 'fork'.
    """
    if not isinstance(ds, Dataset):
        raise TypeError("ds must be a phyloexact.Dataset")
    models = list(models)
    if len(models) != 2:
        raise ValueError(f"compare_models takes exactly 2 models, "
                         f"got {len(models)}")
    if register == "R0":
        raise ValueError("register='R0' carries no evidence values; a "
                         "model comparison needs R1/R2/R3 (use "
                         "px.decidability for the R0 certificate)")
    msA, msB = parse_model(models[0]), parse_model(models[1])
    _same_model = (msA == msB or (msA.name == msB.name and getattr(msA, "recode", None) == getattr(msB, "recode", None)
                                  and getattr(msA, "rates", None) == getattr(msB, "rates", None)
                                  and getattr(msA, "pinned", None) == getattr(msB, "pinned", None)))
    if _same_model and str(models[0]) != str(models[1]):
        # ONE model under TWO SPELLINGS ('JC69' / 'jc', 'k2p' / 'K2P'): identity
        # by the PARSED model, never by the caller's strings -- refused by name,
        # so a spelling slip never poses as a comparison of two models.  The same
        # string given twice is the explicit self-comparison control (log BF 0
        # within error_nats by construction; GUIDE) and is served as asked
        raise ValueError(f"compare_models: models {models!r} name the same model twice ({msA.name}) under two spellings; a "
                         "model compared with itself has log BF 0 by construction -- pass two different models (or the same "
                         "string twice for the explicit self-comparison control)")
    t_all = time.time()
    # ONE row set across the compound's legs (SPEC 'Compounds bind one row
    # set'): a recoded model's evidence is the likelihood of the RECODED
    # rows (SR4(D)), an unrecoded model's that of D itself -- the ratio of
    # likelihoods of two different datasets is not a Bayes factor, so a
    # comparison whose models recode differently is refused BY NAME (the
    # verifier refuses such a compound the same way).  To compare on the
    # recoded rows, recode first and compare 4-state models on that dataset.
    if (msA.recode or None) != (msB.recode or None):
        raise ValueError(mixed_rowset_refusal("compare_models", {models[0]: msA.recode, models[1]: msB.recode}))

    if subset is not None:
        if ds.kind != "sequences":
            raise ValueError("subset= needs a sequences dataset "
                             "(count datasets are already quartets)")
        ds = Dataset.from_rows(ds.rows, taxa=_ordered_names(subset, "subset"), alphabet=ds.alphabet)
    topology = canonical_topology(ds, topology)      # the ONE topology front door (as evidence())

    # per-model stats (JC-SR4 routes on the recoded rows, as in evidence())
    def _stats_for(ms):
        d = ds
        if ms.recode == "SR4":
            from .lanes import r0 as l0
            d = Dataset.from_rows(l0.recode_rows(ds.rows, "SR4"),
                                  taxa=ds.taxa)
        return d.stats(topology)

    statsA, statsB = _stats_for(msA), _stats_for(msB)
    from .router import check_target
    target = check_target(target)
    encl = (register == "R2") or (target in _ENCLOSURE_TARGETS)
    # target='enclosure' (or register='R2') asks for the certified enclosure
    # BY NAME: R2 is the first candidate, as the single-leg front door reads
    # the same hint; otherwise exact first, graded estimate last
    # target='enclosure' is read here as at every other front door: the
    # certified enclosure is the ONLY shared register it admits -- a model with
    # no enclosure lane (K2P, K3ST), or a host without python-flint, refuses
    # the hint BY NAME below (never an answer at R1 / R3 under the hint)
    candidates = ("R2",) if encl else ("R1", "R3")
    # target='exact' under 'auto' asks for the EXACT register by name: R1 is
    # the ONLY shared register it admits (a model with no exact lane, or a
    # request outside its lane's envelope, refuses the hint by name below --
    # never an estimate delivered under the hint)
    want_exact = register == "auto" and target in _EXACT_TARGETS
    if want_exact:
        candidates = ("R1",)

    notes = []
    if register != "auto":
        reqA = reqB = register
        for name, ms, st in (("A", msA, statsA), ("B", msB, statsB)):
            got = route(ms, st, register, CAPABILITIES, target=target)
            if isinstance(got, RegisterUnavailable):
                raise RegisterUnavailable(
                    f"model {ms.name} (side {name}): {got.reason}",
                    got.unlock)
        shared_req = register
    else:
        decA, refuA = _model_feasible(msA, statsA, candidates, target)
        decB, refuB = _model_feasible(msB, statsB, candidates, target)
        for ms, dec, refu in ((msA, decA, refuA), (msB, decB, refuB)):
            if not dec:      # NO register at all: not a mixing question
                first = refu[candidates[0]]
                if encl:
                    raise RegisterUnavailable(
                        f"target={target!r}: model {ms.name} has no certified enclosure on this dataset / host, so the "
                        f"hint cannot be honoured for the pair -- {first.reason}", first.unlock)
                if want_exact:
                    raise RegisterUnavailable(
                        f"target={target!r} refused by name: model {ms.name} has no exact (R1) register on this dataset, "
                        f"so the hint cannot be honoured for the pair -- {first.reason}.  The hint is honoured or refused, "
                        f"never answered with another register", "drop target= (the comparison then runs at the best "
                        "register both models deliver, its certificate naming each leg's route) -- " + str(first.unlock))
                raise RegisterUnavailable(
                    f"model {ms.name} has no feasible register on this "
                    f"dataset: {first.reason}", first.unlock)
        shared_req = next((r for r in candidates
                           if r in decA and r in decB), None)
        if shared_req is not None:
            reqA = reqB = shared_req
            for ms, dec in ((msA, decA), (msB, decB)):
                best_own = next(r for r in candidates if r in dec)
                if _REG_ORDER[dec[best_own].register] < \
                        _REG_ORDER[dec[shared_req].register]:
                    notes.append(
                        f"{ms.name} computed at the shared register "
                        f"({dec[shared_req].register}) although it can "
                        f"deliver {dec[best_own].register} alone")
        else:
            regsA = "/".join(decA[r].register for r in candidates
                             if r in decA)
            regsB = "/".join(decB[r].register for r in candidates
                             if r in decB)
            if not allow_mixed_registers:
                raise RegisterUnavailable(
                    f"register mix refused by name: {msA.name} can deliver "
                    f"{{{regsA}}} but {msB.name} only {{{regsB}}} on this "
                    f"dataset -- no shared register exists, and a "
                    f"float-class evidence never stands against an exact "
                    f"one silently",
                    "allow_mixed_registers=True (downgrades the claim "
                    "register of the compound certificate to the weaker "
                    "register, float-class comparison), or choose models "
                    "sharing a register")
            reqA = next(r for r in candidates if r in decA)
            reqB = next(r for r in candidates if r in decB)
            notes.append(
                f"MIXED REGISTERS by explicit allow_mixed_registers=True: "
                f"{msA.name} at its best ({decA[reqA].register}), "
                f"{msB.name} at its best ({decB[reqB].register}); the "
                f"claim register of this comparison is DOWNGRADED to the "
                f"weaker of the two")

    box_path = kw.pop("box_path", "v3")

    def _leg_kw(ms, st, req):
        """The stage-2 box path reaches a leg that routes to a stage-2 R2
        path and no other (a stage-1 leg has no box path; the single-leg
        front door refuses the keyword there by name).  The default 'v3'
        is never passed: the leg's own default stands."""
        if box_path == "v3":
            return kw
        got = route(ms, st, req, CAPABILITIES, target=target)
        if getattr(got, "engine", None) in ("gtr-r2", "zoo-r2"):
            return dict(kw, box_path=box_path)
        return kw

    repA = evidence(ds, topology, model=msA, register=reqA, target=target,
                    **_leg_mode_kw(_leg_kw(msA, statsA, reqA)))
    repB = evidence(ds, topology, model=msB, register=reqB, target=target,
                    **_leg_mode_kw(_leg_kw(msB, statsB, reqB)))
    regA, regB = repA.register, repB.register
    claim = weakest_register(regA, regB)
    mixed = regA != regB

    volA, volB = _prior_volume(msA), _prior_volume(msB)
    ratio = bf = bf_interval = None
    log_bf = float("nan")
    if isinstance(repA.value, Fraction) and isinstance(repB.value, Fraction):
        ratio = repA.value / repB.value          # pinned-prior ratio, exact
        bf = (repA.value / volA) / (repB.value / volB)  # proper-prior BF
        if bf > 0:
            log_bf = _lnfrac(bf)                  # the nearest double of the exact logarithm
        else:
            notes.append("BF <= 0 (negative-evidence corner of an "
                         "unphysical domain): no log view")
    elif (regA == regB == "R2"
          and not repA.certificate.get("one_sided")
          and not repB.certificate.get("one_sided")):
        from .verify import _frac
        encA, encB = (repA.certificate["enclosure"],
                      repB.certificate["enclosure"])
        loA, hiA = _frac(encA["Z_lo"]), _frac(encA["Z_hi"])
        loB, hiB = _frac(encB["Z_lo"]), _frac(encB["Z_hi"])
        log_bf = _proper_log_bf(repA.logZ, volA, repB.logZ, volB)
        if loB > 0:
            bf_lo_q, bf_hi_q = (loA / hiB) * (volB / volA), (hiA / loB) * (volB / volA)
            bf_interval = {"lo": _fracstr(bf_lo_q), "hi": _fracstr(bf_hi_q)}
            # the headline INSIDE the certified interval it is labelled by: the
            # nearest doubles of the interval's exact log endpoints, their
            # midpoint (one value when they coincide) -- never the float
            # difference of the legs' midpoint views, which carries the
            # rounding of two logs of magnitude |ln Z| and can sit outside a
            # far narrower certified interval; the verifier's bound row holds
            # either spelling to the legs under the same envelope
            if bf_lo_q > 0:
                _la, _lh = _lnfrac(bf_lo_q), _lnfrac(bf_hi_q)
                log_bf = _la if _la == _lh else 0.5 * (_la + _lh)
        else:
            notes.append("enclosure ratio unbounded (B lower endpoint "
                         "<= 0): float view only")
    else:
        log_bf = _proper_log_bf(repA.logZ, volA, repB.logZ, volB)

    # a ONE-SIDED R2 leg has no point view: its view is ln Z_hi, an upper
    # bound on its log evidence, so the headline is a BOUND on ln BF, said by
    # name (log_bf_kind + a note) -- never a bare number under a field the
    # reader takes for a point: A one-sided -> an UPPER bound on ln BF(A:B);
    # B one-sided -> a LOWER bound; both -> no bound either way
    osA, osB = regA == "R2-one-sided", regB == "R2-one-sided"
    log_bf_kind = certs.log_bf_kind(regA, regB)
    if osA or osB:
        notes.append("one-sided leg(s) %s: log_bf_A_over_B is %s, not a point (comparison.log_bf_kind) -- raise "
                     "minutes= on the one-sided leg for a two-sided enclosure and a bracketed Bayes factor" % (
                         ", ".join(t for t, o in (("A", osA), ("B", osB)) if o),
                         {"upper bound": "an UPPER BOUND on ln BF(A:B)", "lower bound": "a LOWER BOUND on ln BF(A:B)"}.get(
                             log_bf_kind.split(":")[0], "a bound in NEITHER direction")))
    # an UNGRADED R3 leg (below its calibration table's first graded budget)
    # is said at the compound level too: the log BF carries no error bound
    ungraded_legs = [tag for tag, rp in (("A", repA), ("B", repB))
                     if any(str(n).startswith("ungraded:") for n in (rp.certificate.get("notes") or []))]
    error_note = None
    if ungraded_legs:
        from .lanes.r3 import leg_grading_reason as _lgr
        _legs_ab = {"A": repA.certificate, "B": repB.certificate}
        error_note = ("ungraded: leg(s) %s carry no error bound (%s); the log Bayes factor carries no error bound (an "
                      "ungraded float cannot support a strict claim: verify_certificate(strict=True) refuses this comparison)"
                      % (", ".join(ungraded_legs), "; ".join(f"{t}: {_lgr(_legs_ab[t])}" for t in ungraded_legs if t in _legs_ab)))
        notes.append(error_note)
    # the log Bayes factor's ERROR FIGURE (the same field a topology sum and a
    # PAIL row carry): the two legs' own figures summed -- R1 0, R2 the
    # width of the certified interval in nats (unbounded when one-sided),
    # R3 the ESTIMATE's figure max(class tolerance, 3 x replicate spread) --
    # None when a leg is UNGRADED (error_note says so); |ln BF - true| <= the
    # sum for the exact registers, indicative for an estimate leg
    _errs_ab = [_leg_error_nats(repA.certificate), _leg_error_nats(repB.certificate)]
    bf_error = None if any(e is None for e in _errs_ab) else float(_errs_ab[0] + _errs_ab[1])
    comparison = {
        "A": {"model": repA.certificate["model"], "register": regA,
              "prior_volume_total": _fracstr(volA)},
        "B": {"model": repB.certificate["model"], "register": regB,
              "prior_volume_total": _fracstr(volB)},
        "order": f"BF = evidence[A={msA.name}] : evidence[B={msB.name}]",
        "evidence_ratio_A_over_B": None if ratio is None else
        _fracstr(ratio),
        "bayes_factor_A_over_B": None if bf is None else _fracstr(bf),
        "bf_interval_A_over_B": bf_interval,
        "log_bf_A_over_B": None if math.isnan(log_bf) else log_bf,
        "log_bf_kind": log_bf_kind,
        "mixed_registers": mixed,
        "claim_register": claim,
        "shared_register_request": (None if register == "auto"
                                    and shared_req is None else
                                    shared_req),
        "prior_note": PRIOR_NOTE,
        "error_nats": bf_error,
        "error_method": ("the two legs' error figures summed -- R1: 0; R2: the width of its enclosure interval in nats "
                         "(unbounded when one-sided); R3: the ESTIMATE's figure max(class tolerance, 3 x replicate spread), "
                         "indicative accuracy measured on the calibration class, not a bound; None when a leg is UNGRADED "
                         "(error_note)"),
        "error_note": error_note,
    }
    cert = certs.base_certificate(
        register=claim,
        model=f"{msA.name} vs {msB.name} (model comparison)",
        prior={"A": repA.certificate["prior"], "B": repB.certificate["prior"]},
        ds=ds, topology=topology, wall_seconds=time.time() - t_all)
    cert.update(certs.compare_block(comparison, repA.certificate,
                                    repB.certificate, notes))
    certs.inherit_recoded_dataset_block(cert, [repA.certificate, repB.certificate])
    cert = certs.json_safe(cert)
    return ModelComparisonReport(bf=bf, log_bf=log_bf, register=claim,
                                 certificate=cert, A=repA, B=repB, error_nats=bf_error)


# ---------------- grade_model (J3 misspecification meter) ----------------

def grade_model(ds, rep, convention="ambient", alpha=1):
    """The J3 misspecification meter: gap the model's evidence against the
    saturated references (lanes.saturated).

    ds  : the phyloexact.Dataset the evidence was computed on (raw pattern
          counts required; folded-only datasets are REFUSED — the ambient
          convention needs the full raw-pattern simplex and the register
          law forbids a silent fallback).
    rep : the model's EvidenceReport (from px.evidence).  R0 reports carry
          no evidence value and are rejected.
    convention : the PRIMARY declared Bayesian convention ('ambient'
          default, 'observed' sensitivity); BOTH are always quoted.
    alpha : symmetric Dirichlet concentration (integer >= 1).

    Returns a compound certificate dict (kind='model-grade'):
      * HEADLINE = the sup-ceiling gap in nats/site (theorem-grade:
        Z_M <= prod (n_k/N)^{n_k} for EVERY i.i.d.-site model and prior);
      * both Bayesian Dirichlet(alpha) convention gaps quoted as declared
        references, NOT bounds (ambient can sit BELOW the model; the sign
        is part of the result);
      * every gap carries the WEAKER of (model register, saturated
        register) — the same weaker-of-two law V11 tamper-gates — and the
        exact ratio Z_sat/Z_model (num/den) when both sides are exact;
      * sub-certificates: the model's evidence certificate + all three
        saturated-reference certificates.
    """
    from .lanes import saturated as lsat
    t_all = time.time()
    if not isinstance(ds, Dataset):
        raise TypeError("ds must be a phyloexact.Dataset")
    if not isinstance(rep, EvidenceReport):
        raise TypeError("rep must be a phyloexact EvidenceReport "
                        "(from px.evidence)")
    if rep.register == "R0" or rep.value is None:
        raise ValueError("rep carries no evidence value (R0 certificates "
                         "are decidability statements); grade an "
                         "R1/R2/R3 evidence report")
    cert_sha = rep.certificate.get("dataset_sha256")
    if cert_sha is None:
        # a rep without a dataset hash defeats the mismatch guard --
        # refuse rather than grade unverifiably (register law: no silent
        # fallback).  Every px.evidence certificate carries the hash.
        raise ValueError(
            "rep certificate carries no dataset_sha256; refusing to grade "
            "(the rep/dataset match cannot be verified)")
    if cert_sha != ds.sha256:
        raise ValueError(
            "rep was issued for a different dataset (certificate "
            f"dataset_sha256 {cert_sha[:12]}... != ds {ds.sha256[:12]}...)")
    _rec = (rep.certificate.get("dataset") or {}).get("recoding") if isinstance(rep.certificate.get("dataset"), dict) else None
    _lab_recode = None
    try:
        _lab = rep.certificate.get("model")
        if isinstance(_lab, str) and _lab:
            _lab_recode = getattr(parse_model(_lab.split(" ")[0]), "recode", None) or None
    except (ValueError, TypeError, KeyError):
        _lab_recode = None
    if _lab_recode is not None or _rec is not None:
        # decided on the report's MODEL LABEL first (a JC-SR4 report whose
        # recoding sub-block was stripped is still a recoded model's evidence),
        # the block's own claim beside it
        _rec = _rec if isinstance(_rec, dict) else {"scheme": _lab_recode}
        # ONE row set across the grade's legs: the saturated references are
        # likelihood ceilings of the rows AS SUPPLIED, a recoded model's
        # evidence is about the RECODED rows -- the theorem Z_M <= prod
        # (n_k/N)^{n_k} holds on one row set only, so a recoded model leg
        # beside raw saturated legs is refused BY NAME (the verifier refuses
        # such a compound the same way)
        raise ValueError(mixed_rowset_refusal("grade_model", {str(rep.certificate.get("model")): (_rec or {}).get("scheme"), "saturated references": None}))
    # the ONE alphabet law (dataset.alphabet_gate): the saturated references are
    # ceilings over NUCLEOTIDE site patterns -- a protein dataset is refused by
    # name here as at every door (no report can name it: every nucleotide model
    # refused it, and a recoded model's report was refused above)
    _recode_on_entry(ds, None, door="px.grade_model (the saturated references over nucleotide site patterns)")
    if not ds.raw_available:
        raise RegisterUnavailable(
            "grade_model needs raw pattern counts: the ambient saturated "
            "convention lives on the full 4^n_taxa raw-pattern simplex "
            "and raw patterns are unavailable for folded 15-class counts "
            "(register law: no silent fallback)",
            "provide sequences or raw pattern counts (Dataset.from_fasta/"
            "from_rows/from_counts with 'ACGT' keys)")
    if convention not in lsat.CONVENTIONS:
        raise ValueError(f"convention must be one of {lsat.CONVENTIONS}")
    if rep.register in ("R2", "R2-one-sided"):
        # the graded-leg precision floor (router.R2_PREC_BITS_MIN, shared
        # with the verifier): an honest enclosure below it is wider and moves
        # the point HEADLINE inside its own width; refused by name here
        from .router import R2_PREC_BITS_MIN
        pb = rep.certificate.get("prec_bits")
        if isinstance(pb, bool) or not isinstance(pb, int) or pb < R2_PREC_BITS_MIN:
            raise ValueError(
                f"a graded R2 leg's arb precision prec_bits={pb!r} is below the graded-leg precision floor "
                f"R2_PREC_BITS_MIN = {R2_PREC_BITS_MIN} (an honest enclosure at a lower precision is wider and its "
                "point headline moves inside the leg's own width; the floor is the ONE constant the grade front door "
                f"and the verifier share): re-emit the leg with prec >= {R2_PREC_BITS_MIN} to grade it")

    topo = rep.certificate.get("topology")
    if ds.n_taxa == 4 and topo in TOPO_PERM:
        counts = ds.raw_pattern_counts(TOPO_PERM[topo])
    elif ds.kind == "sequences":
        # non-quartet (e.g. quintet, saturated v1.1): column pattern counts
        # in taxa order — Z_sat and the sup ceiling depend only on the
        # count multiset, so leaf order is immaterial here
        counts = {}
        for col in zip(*ds.rows_list()):
            if set(col) <= set("ACGT"):
                pat = "".join(col)
                counts[pat] = counts.get(pat, 0) + 1
    else:                                                # pragma: no cover
        raise ValueError(f"cannot derive raw pattern counts for kind="
                         f"{ds.kind!r} with topology {topo!r}")

    # the ONE certificate digit ceiling (certs.CERT_RATIONAL_DIGITS_MAX), the
    # producer's side: the saturated references are exact rationals of about
    # N log10 N digits; the verifier's guarded parser refuses a longer integer
    # by name, so a grade whose legs exceed the ceiling would be a certificate
    # nobody can verify -- refused BY NAME here, before (the sup denominator's
    # digit count predicted from the counts) and after the legs are built
    _grade_digit_ceiling(counts, None)
    sup = lsat.sup_saturated_ceiling(counts, dataset_sha=ds.sha256)
    amb = lsat.exact_saturated_evidence(counts, alpha=alpha,
                                        convention="ambient",
                                        dataset_sha=ds.sha256)
    obs = lsat.exact_saturated_evidence(counts, alpha=alpha,
                                        convention="observed",
                                        dataset_sha=ds.sha256)
    _grade_digit_ceiling(counts, (sup[1], amb[1], obs[1]))

    model_name = str(rep.certificate.get("model", "model"))
    # the model's evidence enters every gap as its PROPER-PRIOR evidence: the
    # leg's evidence divided by its pinned prior's total mass -- resolved by
    # the leg's LANE through the one shared table the verifier reads
    # (verify._leg_prior_volume over bound.lane_prior_volume: the K2P
    # D-mech Lebesgue prior (2/3)^5, the K3ST D-phys one (1/4)^5, every other
    # lane 1), the same normalisation compare_models and PAIL apply; an exact
    # leg stays exact (Z / vol is a Fraction), a float leg's view is logZ -
    # ln vol in the package's one log arithmetic (_lnfrac; ln 1 = 0.0, so a
    # proper-prior leg's numbers are unchanged bit for bit)
    from .verify import _leg_prior_volume
    try:
        vol = _leg_prior_volume(rep.certificate)
    except ValueError as exc:
        raise ValueError(f"grade_model: the report's lane does not resolve for its prior volume ({exc}); "
                         "grade a report px.evidence emitted") from None
    if isinstance(rep.value, Fraction):
        model_in = (rep.value / vol, rep.certificate)
    else:
        model_in = rep.logZ - _lnfrac(vol)
    gaps = {name: lsat.misspec_gap(model_in, ref, N=ds.N,
                                   model_register=rep.register,
                                   model_name=model_name)
            for name, ref in (("sup", sup), ("ambient", amb),
                              ("observed", obs))}
    claim = gaps["sup"]["register"]

    meter = {
        "headline": ("sup-ceiling gap (theorem-grade: Z_M <= "
                     "prod (n_k/N)^{n_k} for every i.i.d.-site model and "
                     "every prior; convention-independent)"),
        "prior_normalisation": {
            "model_prior_volume": _fracstr(vol),
            "ln_model_prior_volume": _lnfrac(vol),
            "law": GRADE_NORMALISATION_LAW,
        },
        "gap_sup_nats_per_site_HEADLINE": gaps["sup"]["gap_nats_per_site"],
        "gap_bayes_ambient_nats_per_site":
            gaps["ambient"]["gap_nats_per_site"],
        "gap_bayes_observed_nats_per_site":
            gaps["observed"]["gap_nats_per_site"],
        "declared_convention": convention,
        "alpha": int(alpha),
        "bayes_reference_note": (
            "the Dirichlet-saturated EVIDENCE is a declared reference, "
            "NOT a proven bound (ambient can sit BELOW the model — the "
            "sign is part of the result); 'observed' conditions K on the "
            "data (not a coherent prior), quoted for sensitivity"),
        "register_law": ("gap register = weaker(model, saturated); exact "
                         "ratio Z_sat/Z_model present iff both inputs "
                         "exact"),
        "gaps": gaps,
    }
    cert = certs.base_certificate(
        register=claim,
        model=f"{model_name} vs saturated ceiling (misspecification meter)",
        prior={"model": rep.certificate.get("prior"),
               "saturated": amb[1]["prior"]},
        ds=ds, topology=topo, wall_seconds=time.time() - t_all)
    cert.update(certs.grade_block(
        meter,
        {"model": rep.certificate, "saturated_sup": sup[1],
         "saturated_ambient": amb[1], "saturated_observed": obs[1]},
        notes=[f"declared PRIMARY Bayesian convention: {convention!r} "
               f"(both conventions quoted; HEADLINE is the sup gap)"]))
    return certs.json_safe(cert)


def _grade_digit_ceiling(counts, sat_certs):
    """The producer's side of the ONE certificate digit ceiling
    (certs.CERT_RATIONAL_DIGITS_MAX, the constant verify_certificate's guarded
    parser reads).  Before the legs are built (sat_certs None) the sup
    ceiling's reduced denominator digit count is PREDICTED from the counts'
    prime exponents (no big integer formed); after, the legs' actual integer
    lengths are read.  Above the ceiling the grade is refused BY NAME with the
    digit count, the ceiling, the alignment length that fits
    (certs.digit_ceiling_sites) and the routes that serve the quantity at this
    scale -- never a certificate the verifier would refuse to parse."""
    from . import bigint as _big
    MAXD = certs.CERT_RATIONAL_DIGITS_MAX
    ns = [int(n) for n in counts.values() if int(n)]
    N = sum(ns)
    if sat_certs is None:
        acc = {}
        for n in ns:
            for p, k in _big.factorize(n).items() if n > 1 else ():
                acc[p] = acc.get(p, 0) + n * k
        for p, k in _big.factorize(N).items() if N > 1 else ():
            acc[p] = acc.get(p, 0) - N * k
        # decimal digits of the reduced denominator, from its prime exponents
        # (floor(sum e log10 p) + 1, a float sum accurate to far better than one
        # digit in the exponent range an alignment reaches); one digit of slack
        worst = int(sum(-k * math.log10(p) for p, k in acc.items() if k < 0)) + 1
        what = ("the sup ceiling's reduced denominator, its length predicted (to within a digit) from the counts' prime "
                "exponents before any big integer is formed,")
    else:
        worst, what = 0, "a saturated reference of this grade"
        for c in sat_certs:
            v = c.get("value") if isinstance(c, dict) else None
            if isinstance(v, dict):
                for k in ("num", "den"):
                    if isinstance(v.get(k), str) and len(v[k].lstrip("-")) > worst:
                        worst, what = len(v[k].lstrip("-")), f"the {c.get('register', 'saturated')} reference's exact {k}"
    if worst <= MAXD:
        return
    raise RegisterUnavailable(
        f"model grade at N = {N} sites refused by name: {what} has {worst} decimal digits, above the certificate "
        f"digit ceiling certs.CERT_RATIONAL_DIGITS_MAX = {MAXD} that px.verify_certificate's guarded parser reads (the "
        f"ONE ceiling the producer and the verifier share) -- an exact grade certificate this long could not be "
        f"verified, so none is emitted.  The saturated references carry about N log10 N digits: alignments up to "
        f"N = {certs.digit_ceiling_sites()} sites fit",
        "at this scale the exact sup ceiling is served by the large-scale rung, px.hill.sup_ceiling_from_counts("
        "ds.raw_pattern_counts()) (any alignment length; its checker is the recomputation), and the sup gap in float is "
        "that certificate's logZ minus the report's log_evidence; or grade a sub-alignment within the ceiling")

def _adequacy_quartet_only_text(data):
    """px.check_adequacy's quartet-only refusal, naming THIS door's unlock (taxa=)."""
    return (f"px.check_adequacy is quartet-only: the dataset has n_taxa={data.n_taxa} ({_short(str(list(data.taxa)))}); the "
            f"adequacy routes (R1 exact, R2 enclosure, R3 labeled) condition on the 4-taxon site-pattern classes on every "
            f"register -- pass taxa=[four of the dataset's taxa names] (the rows are re-read for exactly those four, and a "
            f"Newick topology over them or a split key then names the quartet's topology)")


def check_adequacy(data, topology="12|34", model="JC69", register="auto",
                   budget=None, seed=None, taxa=None, progress=None,
                   workers=None, cache_dir=None, prec=128, procs=None):
    """Exact/certified posterior-predictive model checking on the model's
    pattern sufficient statistics (thin wrapper over lanes.adequacy,
    gates V14 and V30).  register='R1' delivers exact Fractions,
    'R2' certified exact-rational interval bounds (JC69 quartets; prec=
    and procs= drive its sixteen stage-1 enclosures, cache_dir= checkpoints
    each leg; budget=, seed= and workers= are refused by name there), 'R3'
    labeled floats -- the estimate route (experimental; see README.md 'Experimental features') -- (budget default 20000, seed default 0; a budget below
    router.R3_BUDGET_MIN['adequacy'] refused by name before any draw --
    the importance pass's MC standard errors need the draws).  See
    lanes/adequacy.py for the mathematics, register law, and options."""
    from .lanes import adequacy as lad
    # the ONE topology front door (as px.evidence): a sequences dataset takes
    # the split key OR a Newick over its taxa names (canonicalised to the key
    # the certificate carries); a counts mapping / counts dataset has no taxa
    # names to resolve a Newick against and takes the three split keys only,
    # refused by name otherwise -- never a raw KeyError from the lane
    # the ONE integer reader at this door too: seed= (labeled route) and prec=
    # (certified route) read like px.evidence reads them -- numpy integers give
    # the python int, a bool / float / string is refused by name (True was once
    # served as seed 1 and 3.0 raised numpy's own message)
    if seed is not None:
        seed = _checked_seed(seed)
    if budget is not None:
        from .router import check_r3_budget as _crb
        budget = _crb(budget) if register != "R2" else budget
    from .router import check_r2_prec as _crp
    prec = _crp(prec)
    if isinstance(data, (str, bytes, os.PathLike)):
        # the PATH door IS the Dataset door: the file is read through the ONE
        # reader (Dataset.from_fasta: its refusals, its alphabet detection) and
        # every law below applies to it -- never the lane's own path reader
        data = Dataset.from_fasta(data, taxa=taxa)
        taxa = None
    elif not isinstance(data, Dataset) and hasattr(data, "items"):
        # a MAPPING is read by the package's ONE mapping reader
        # (dataset.dataset_from_mapping, the verifier's dataset= reader too): a
        # COUNTS table when the count validator admits every value, else a
        # {taxon: sequence} ROWS mapping (taxa= selects / names) -- never 'the
        # count for taxon a is the string ACGT...' about a rows mapping; every
        # law below then applies to the Dataset it is
        from .dataset import dataset_from_mapping as _dfm
        data = _dfm(dict(data), taxa=taxa, door="px.check_adequacy(data=...)")
        taxa = None
    if isinstance(data, Dataset) and data.kind == "sequences":
        if taxa is not None:
            data = Dataset.from_rows(data.rows, taxa=_ordered_names(taxa, "taxa"), alphabet=data.alphabet)
            taxa = None
        refuse_below_four_taxa(data, "px.check_adequacy")          # n < 4: the ONE below-quartet refusal, before the quartet-only text
        if data.n_taxa != 4:
            # quartet-only, said BEFORE the topology front door reads the key:
            # that door's refusal of a quartet key on n taxa names px.evidence's
            # unlock (subset=), which is not this door's keyword (taxa=)
            raise ValueError(_adequacy_quartet_only_text(data))
        topology = canonical_topology(data, topology)
        # the ONE alphabet law (dataset.alphabet_gate): a protein alignment is
        # never read as nucleotide site patterns; JC-SR4 adequacy is not
        # served (refused by name below), so the gate runs with the model given
        if getattr(parse_model(model), "recode", None) is None:
            _recode_on_entry(data, parse_model(model), door="px.check_adequacy")
    elif not (isinstance(topology, str) and topology.strip() in TOPO_PERM):
        raise ValueError(
            f"topology={_short(str(topology))!r}: pattern COUNTS carry no taxa names, so a Newick cannot be "
            f"resolved against them -- pass one of the split keys {sorted(TOPO_PERM)} (or a sequences "
            f"Dataset, whose taxa names a Newick may spell)")
    else:
        topology = topology.strip()
    if isinstance(data, Dataset) and data.n_taxa != 4:
        # every adequacy route (R1 exact, R2 enclosure, R3 labeled) conditions
        # on the QUARTET site-pattern classes: a dataset of another taxon count
        # is refused BY NAME here -- before any lane keys its topology (a
        # quintet key once reached the labeled lane's quartet table as a raw
        # KeyError) -- with the unlock: name the four taxa
        raise ValueError(_adequacy_quartet_only_text(data))
    _msq = parse_model(model)
    if getattr(_msq, "recode", None) is not None and str(register) == "R2":
        # the certified adequacy register serves JC69 quartets on NUCLEOTIDE
        # rows only: a recoded label is refused BY NAME with the recoder named
        # (the same unlock the other registers give) -- before the empty-column
        # refusal below could describe a protein alignment as 'no usable sites'
        raise RegisterUnavailable(
            f"px.check_adequacy at register='R2' is not served for the recoded model label {_msq.name!r}: the certified "
            f"adequacy register runs the JC69 quartet enclosure on 4-state NUCLEOTIDE site patterns",
            f"recode the protein rows with px.recode_sr4(ds) (the SR4 classes AGNPST|CHWY|DEKQR|FILMV -> ACGT, exactly the "
            f"rows model={_msq.name!r} computes its evidence on) and check model='JC69' on the returned dataset at "
            f"register='R2' (or 'R1' / 'R3') -- the table is then about the RECODED rows")
    if getattr(parse_model(model), "recode", None) is not None and str(register) != "R2":
        # no adequacy route serves a recoded LABEL (the exact routes' class
        # systems and the labeled route's kernels are 4-state nucleotide); the
        # public recoder makes the recoded rows a nucleotide dataset the JC69
        # check runs on -- named here, never 'recode the rows yourself' (the
        # certified R2 route keeps its own RegisterUnavailable: JC69 quartets only)
        _msr = parse_model(model)
        raise ValueError(
            f"px.check_adequacy refuses the recoded model label {_msr.name!r} by name: the adequacy routes run on 4-state "
            f"NUCLEOTIDE site patterns.  Recode the protein rows with px.recode_sr4(ds) (the SR4 classes AGNPST|CHWY|"
            f"DEKQR|FILMV -> ACGT, exactly the rows model={_msr.name!r} computes its evidence on) and check "
            f"model='JC69' on the returned dataset -- the table is then about the RECODED rows (their sha256 is that "
            f"dataset's)")
    if parse_model(model).family == "JCR":
        _msj = parse_model(model)
        raise RegisterUnavailable(
            f"adequacy is not served for {_msj.name!r} on register {str(register)!r}: JC+R is an exact (R1) "
            f"family with the same 15 fold-class sufficient statistic as JC69, but its predictive chain "
            f"(Z_JC+R(n + e_k) / Z_JC+R(n) per class under the rate-mixture prior) is not wired into the adequacy "
            f"layer in this release -- on no register (R1 exact, R2 enclosure, R3 labeled)",
            "model='JC69' adequacy on the same data (same class system), or compare JC+R against JC69 by "
            "evidence (px.compare_models)")
    if budget is not None and str(register).upper() in ("R3", "AUTO"):
        # the adequacy route's own floor (router.R3_BUDGET_MIN['adequacy']),
        # refused BY NAME at the front door before the lane draws anything
        # (the R1 / R2 routes refuse budget= by name themselves)
        from .router import check_r3_budget
        if str(register).upper() == "R3":
            budget = check_r3_budget(budget, "adequacy")
    if register not in ("auto", "R1", "R2", "R3"):
        raise ValueError("register must be 'auto', 'R1', 'R2', or 'R3'")
    if isinstance(data, Dataset) and data.N == 0:
        # no usable site on ANY route: the exact routes' class counts and the
        # labeled route's site-pattern table are both empty -- said by name,
        # never an IndexError / ZeroDivisionError from inside a lane
        raise ValueError(
            f"no usable sites: the dataset has no fully resolved column ({data!r}); the adequacy check "
            f"conditions on the observed site-pattern counts and there are none -- on no register "
            f"(R1 exact, R2 enclosure, R3 labeled)")
    ms_a = parse_model(model)
    r3_notes = _adequacy_resolves_r3(data, topology, ms_a, register) if isinstance(data, Dataset) else None
    if r3_notes is not None:
        # the labeled float route runs in the CANONICAL frame (lanes.r3.
        # adequacy_r3_canonical: the one function the verifier's seeded re-run
        # calls too), so its table, ESS and D do not depend on the record
        # order; the certificate is expressed in the caller's frame and
        # assembled exactly as the lane assembles it
        import time as _time
        from .lanes.r3 import adequacy_r3_canonical
        t0 = _time.time()
        block = adequacy_r3_canonical(data, topology, ms_a, 20000 if budget is None else budget,
                                      0 if seed is None else seed, list(r3_notes))
        res = certs.base_certificate(register=block["register"], model=ms_a.name, prior=lad._declared_prior(ms_a),
                                     ds=data, topology=topology, wall_seconds=_time.time() - t0)
        res.update(certs.adequacy_block(block, lad.REGISTER_LAW, lad.MODULE_VERSION))
        res["wall_seconds"] = round(_time.time() - t0, 3)
    else:
        if ms_a.family == "K2P" and str(register) == "R3" and lad.exact_route_refusal(ms_a) is None:
            # no labeled adequacy route ships for K2P (the float route's cube
            # priors cover HKY85 / GTR+Gamma4 / JC69): said by name with the
            # adequacy unlock, never the evidence lane's 'register=R3' unlock
            raise RegisterUnavailable(*_k2p_adequacy_refusal(ms_a, "register='R3' requested"))
        try:
            res = lad.check_adequacy(data, topology=topology, model=model,
                                     register=register, budget=budget, seed=seed,
                                     taxa=taxa, progress=progress,
                                     workers=workers, cache_dir=cache_dir,
                                     prec=prec, procs=procs)
        except RegisterUnavailable as exc:
            if ms_a.family == "K2P" and lad.exact_route_refusal(ms_a) is None:
                # the exact K2P route is walled (beyond the pair envelope) and no
                # labeled route exists: the reason kept, the UNLOCK the adequacy
                # layer's own (never 'register=R3', which this layer refuses)
                raise RegisterUnavailable(*_k2p_adequacy_refusal(ms_a, exc.reason)) from None
            raise
    if isinstance(res, dict) and res.get("register") == "R3-adequacy" \
            and isinstance(res.get("discrepancy"), dict):
        # the labeled route's discrepancy is over RAW SITE-PATTERN classes, a
        # different statistic from the exact routes' fold-class D: it carries
        # its own names (certs.SITE_PATTERN_DISCREPANCY_FIELDS), never the
        # fold-class field names with a 3x different value under them
        res["discrepancy"] = certs.site_pattern_discrepancy(res["discrepancy"])
    return certs.json_safe(res)           # the ONE certificate exit form (RFC 8259 reals, bundle-relative paths)


def _k2p_adequacy_refusal(ms, reason):
    """(reason, unlock) of the K2P adequacy refusal: the exact 36-class route
    inside the pair envelope is the ONLY K2P adequacy route (no labeled R3
    route ships for the family), so the unlock names that envelope and the
    HKY85 labeled check -- never register='R3'."""
    from .router import K2P_PAIR_N_MAX, K2P_PAIR_M_MAX, K2P_PAIR_NB_MAX
    return (f"K2P adequacy ({ms.name!r}): {reason}; no labeled (R3) adequacy route ships for K2P -- the float "
            "route's declared cube priors cover HKY85, GTR+Gamma4-Yang and JC69 only -- so the exact 36-class "
            "D4-orbit route (R1) inside the K2P pair envelope is the only K2P adequacy route",
            f"a K2P quartet inside the pair envelope (N <= {K2P_PAIR_N_MAX}, m <= {K2P_PAIR_M_MAX}, N_B <= "
            f"{K2P_PAIR_NB_MAX}) with register='R1' or 'auto'; beyond it, model='HKY85' on the R3 route (K2P is HKY85 "
            "with equal base frequencies: the labeled check of the same substitution class) or model='JC69'")


def _adequacy_resolves_r3(ds, topology, ms, register):
    """The notes list for the labeled (R3) adequacy route when the request
    resolves to it, else None -- the SAME decision lanes.adequacy.
    check_adequacy takes (register='R3'; or register='auto' with no exact
    route for the family and a labeled estimator shipped), taken at the front
    door so the labeled pass can run in the canonical frame.  Every refusal
    stays the lane's (K3ST, recoded labels, families with neither route): for
    those this returns None and the lane raises by name."""
    from .lanes import adequacy as lad
    if ms.family == "K3ST" or lad.exact_route_refusal(ms) is not None or ms.family not in lad._R3_DIMS:
        return None            # no labeled route for the family: the lane's / the front door's named refusal
    if register == "R3":
        return []
    if register != "auto":
        return None
    decision = route(ms, ds.stats(topology), "R1", lad.CAPABILITIES)
    if not isinstance(decision, RegisterUnavailable):
        decision = lad._exact_adequacy_refusal(ms) or decision
    if isinstance(decision, RegisterUnavailable) and ms.family in lad._R3_DIMS:
        return ["register='auto': R1 unavailable for %s here (%s); LABELED float R3 route used"
                % (ms.name, decision.reason)]
    return None


def prior_predictive(model="JC69", topology="12|34"):
    """EXACT prior-predictive class probabilities at zero conditioning sites (experimental; see README.md 'Experimental features'):
    pi_k = w_k * Z({rep_k: 1}).  Thin wrapper over
    lanes.adequacy.prior_predictive (gate V14)."""
    from .lanes import adequacy as lad
    ms_pp = parse_model(model)
    if ms_pp.family == "JCR":
        # JC+R HAS an exact R1 evidence register; what it lacks is the wiring
        # of its 15 fold classes into the predictive chain -- said so by name,
        # never 'not an R1 family'
        raise RegisterUnavailable(
            f"the exact prior predictive is not served for {ms_pp.name!r}: JC+R is an exact (R1) family, but "
            f"its fold-class predictive chain (w_k * Z_JC+R({{rep_k: 1}}) per class under the rate-mixture "
            f"prior) is not wired into the adequacy layer in this release",
            "model='JC69' (the same 15 fold classes, wired), or the JC+R evidence itself via px.evidence")
    if not (isinstance(topology, str) and topology.strip() in TOPO_PERM):
        raise ValueError(
            f"topology={_short(str(topology))!r}: the prior predictive conditions on NO dataset, so there are "
            f"no taxa names a Newick could spell -- pass one of the split keys {sorted(TOPO_PERM)} (all three "
            f"give the same class probabilities under an exchangeable prior; the key only fixes the class labels' "
            f"frame)")
    probs, cert = lad.prior_predictive(model=model, topology=topology.strip())
    return probs, certs.json_safe(cert)   # the ONE certificate exit form


# ---------------- compare (rule 1, literal) ----------------

def compare(ds, topoA, topoB, model="JC69", register="auto", **kw):
    """Compare two topologies of the dataset's taxon set (4 <= n_taxa <=
    router.R0_N_TAXA_MAX: quartet keys, quintet keys or Newick strings over
    the taxa names -- every spelling goes through the ONE topology front
    door, canonical_topology, so '((a,b),(c,d));' and '12|34' are the same
    argument).  SPEC rule 1: if the comparison is forced-tied by the R0
    stabilizer (in a register applicable to the model), return the R0
    certificate with the tie verdict and the witness permutation -- no
    arithmetic.  Otherwise, on four taxa, compute both evidences and the
    log Bayes factor (the evidence engines decide what they can serve; a
    refusal there is by name); on five or more taxa an untied pair computes
    on the JC69 R3 estimator lane (the one evidence lane serving any taxon
    count) and is refused BY NAME under any other model (five taxa:
    px.quintet ranks the 15 rooted shapes).  A RECODED model (JC-SR4)
    decides the tie on the RECODED rows -- the rows the evidences are
    about -- and the R0 certificate discloses the recoding (dataset.
    recoding; the verifier recodes the supplied rows itself)."""
    from .lanes import r0 as l0
    from .lanes import r0_general as G
    from .lanes.r0_general import SearchBudgetExceeded
    ms = parse_model(model)
    subset = kw.pop("subset", None)
    if subset is not None:
        # the quartet window is selected FIRST, so both topology arguments
        # are read on the four taxa named (as evidence(subset=) reads them)
        if ds.kind != "sequences":
            raise ValueError("subset= needs a sequences dataset (count datasets are already quartets)")
        ds = Dataset.from_rows(ds.rows, taxa=_ordered_names(subset, "subset"), alphabet=ds.alphabet)
    refuse_below_four_taxa(ds, "px.compare")
    if ds.n_taxa > R0_N_TAXA_MAX:
        raise RegisterUnavailable(
            f"compare refused: n_taxa={ds.n_taxa} above the R0 lane's taxon ceiling "
            f"router.R0_N_TAXA_MAX = {R0_N_TAXA_MAX} (the R0 precheck's stabilizer chains "
            f"are recomputed by the verifier only inside it)",
            f"a dataset with at most {R0_N_TAXA_MAX} taxa (a subset of the taxa)")
    keyA = canonical_topology(ds, topoA, "topoA")
    keyB = canonical_topology(ds, topoB, "topoB")
    # a recoded model: the tie is decided on the RECODED rows (the rows both
    # evidences are about), never on the amino-acid rows' accidental ACGT
    # columns
    ds_run, recode_note = _recode_on_entry(ds, ms)
    if ds_run.N == 0:
        raise ValueError(_no_usable_sites_text(ds, ds_run, ms))
    A = l0.parse_topology(ds_run, keyA)
    B = l0.parse_topology(ds_run, keyB)
    if A == B:
        raise ValueError(f"the two topologies are the same tree "
                         f"({keyA}); nothing to compare")
    r0cert = _disclose_recoding(decidability(ds_run, topology=keyA), ds, ds_run, ms, recode_note)
    # R0 class fence: GM is outside the leaf-exchangeable raw-tie class
    # (rooting-dependent prior; counterexample on record) -- NEVER
    # short-circuit a GM comparison on a stabilizer tie.
    applicable = [r for r in _applicable_registers(ms)
                  if r0cert["stabilizer"].get(r) is not None]
    undecided = []
    for regname in applicable:
        reg = r0cert["stabilizer"][regname]
        try:
            w = l0.tie_witness(ds_run, regname, A, B)
        except SearchBudgetExceeded as e:
            undecided.append(f"{regname}: {e}")
            continue
        if w is not None:
            # the witness is PART of the certificate (the 'forced_tie'
            # block; px.verify_certificate recounts it), mirrored at the
            # top of the verdict for the caller's convenience
            tie = G.forced_tie_block(regname, w, keyA, keyB, model)
            r0cert["forced_tie"] = tie
            return {
                "verdict": "forced-tie",
                "register": "R0",
                "log_bf": 0,
                "tie_register": regname,
                "witness": list(w),
                "witness_statement": tie["witness_statement"],
                "statement": reg["register_statement"],
                "topologies": [keyA, keyB],
                "certificate": r0cert,
            }
    if undecided:
        raise RegisterUnavailable(
            "R0 tie search undecided within the node budget on "
            + "; ".join(undecided), _R0_BUDGET_UNLOCK)
    if register == "R0":
        # a forced R0 on an untied pair: R0 carries no evidence values, so
        # there is nothing to subtract -- refuse by name
        raise RegisterUnavailable(
            f"register='R0' forced on a pair the stabilizer does not tie: "
            f"no witness in {applicable or ['no applicable register']} "
            f"carries {keyA} to {keyB} under {model} (the tie registers "
            f"searched are the ones the model admits), and R0 carries no "
            f"evidence values to compare",
            "register='auto' (or 'R1' / 'R2' / 'R3') for the two evidences "
            "and their log Bayes factor")
    if getattr(parse_model(model), "pi_mode", None) == "ml" and keyA != keyB:
        raise RegisterUnavailable(mlpi_multi_leg_refusal("px.compare across two topologies", parse_model(model)), MLPI_MULTI_LEG_UNLOCK)
    repA = evidence(ds, keyA, model=model, register=register, **_leg_mode_kw(kw))
    repB = evidence(ds, keyB, model=model, register=register, **_leg_mode_kw(kw))
    # the claim register of the log Bayes factor is the WEAKEST of the two
    # legs' registers, whatever the argument order (registers.weakest_register,
    # the ONE helper every multi-leg quantity reads); a float leg makes the
    # log BF an ESTIMATE whose error figure is the legs' propagated one (the
    # sum of their error figures; None -- said by name -- when a leg is UNGRADED)
    claim = weakest_register(repA.register, repB.register)
    if isinstance(repA.value, Fraction) and isinstance(repB.value, Fraction):
        bf = repA.value / repB.value        # exact
        log_bf = _lnfrac(bf)                # the nearest double of ln bf_exact; nan when bf <= 0
    else:
        bf = None
        log_bf = repA.logZ - repB.logZ
    errs = [_leg_error_nats(r.certificate) for r in (repA, repB)]
    err = 0.0 if claim in ("R1",) else (None if any(e is None for e in errs) else float(sum(errs)))
    if _REG_ORDER[claim] >= _REG_ORDER["R3"]:
        label = (f"log Bayes factor read off an R3 ESTIMATE leg: an ESTIMATE (register {claim}); "
                 + (f"error_nats = {err:g} (the legs' error figures summed: indicative accuracy measured on the "
                    "calibration class, not a bound)" if err is not None else
                    "UNGRADED: a leg carries no error figure (" + "; ".join(
                        f"{k}: {__import__('phyloexact.lanes.r3', fromlist=['x']).leg_grading_reason(r.certificate)}"
                        for k, r in (("A", repA), ("B", repB)) if r.register == "R3") + ") -- no error figure is claimed"))
    elif claim == "R1":
        label = "log Bayes factor of two exact (R1) evidences: exact (bf_exact carries the rational)"
    else:
        label = f"log Bayes factor read off enclosure legs (register {claim}); error_nats = {err:g} (interval widths summed)" if err is not None else f"register {claim}"
    return {"verdict": "computed", "register": claim,
            "log_bf": log_bf, "bf_exact": bf, "error_nats": err, "label": label,
            "leg_registers": {"A": repA.register, "B": repB.register},
            "A": repA, "B": repB, "r0_certificate": r0cert}
