"""PAIL — tree-free model selection (experimental; see README.md 'Experimental features'): topology-marginalized evidence and
between-model comparison rows (the fourth Jack-and-Jill instrument; a
name, not an acronym — the pail of water in the rhyme).

WHAT IT COMPUTES
----------------
Standard model selectors (MODELTEST, Posada & Crandall 1998; ModelFinder,
Kalyaanamoorthy et al. 2017; PartitionFinder 2, Lanfear et al. 2017) fit candidate
models on a guide tree, so the model choice inherits the tree and the
tree inherits the model.  PAIL breaks the circle: each window is scored
by evidence MARGINALIZED over the three unrooted quartet topologies
under a uniform prior — no tree is ever chosen —

    Zbar_M = (1/3) * sum_{T in {12|34, 13|24, 14|23}} Z_M(T),

exact rationals wherever the register allows (JC/K2P R1), calibrated
R3 estimates elsewhere (GM via the collapsed-SMC lane), and models are
compared window by window on the PROPER-PRIOR (prior-volume-normalized)
marginalized evidences

    Delta_{A-B} = ln(Zbar_A / vol_A) - ln(Zbar_B / vol_B).

Two pinned priors are not already proper: K2P (D-mech) (per-edge
unnormalized Lebesgue, total volume (2/3)^5) and K3ST (D-phys) (total
volume (1/4)^5); every other pinned prior (JC, JC+R, K2P D-rect, K3ST
D-rect, GM, the zoo cubes) is proper (volume 1).  The rule is the ONE
bound.lane_prior_volume (the bound-field table) — same convention as px.compare_models.

PROTOCOL OF RECORD
------------------
The protocol is gate-anchored: V18 checks the exact identity of every
JC/K2P leg against independently computed per-topology evidences, the
register discipline of mixed rows, and the aggregate arithmetic.
Protocol elements (all gate-anchored):
  * the topology set and its uniform 1/3 prior;
  * the log-sum-exp assembly  ln Zbar = m + ln((1/3) sum exp(lnZ - m))
    for float-register (R3) legs; exact Fraction Zbar = (sum_T Z_T)/3
    for R1 legs, with the ln view log(num) - log(den) (the
    ``lnfrac`` view);
  * the forced-tie criterion (all three per-topology evidences equal:
    exact equality at R1, ln-spread < 1e-12 at R3 — the
    ``jc_forced_tie_all3`` criterion);
  * the topology winner max(TOPOS, key=...) with its first-of-equals
    tie-break;
  * the seed-SD diagnostics for R3 legs that report a seed-replicate SD
    (GM only: a leg whose engine identity is the GM lane's module pin):
    sd_max, top margin, and the resolution criterion
    margin > 2*sqrt(2)*sd_max (``gm_margin_resolved``);
  * the across-window aggregate: mean/SD (ddof=1) of each Delta plus
    topology-agreement counts over strict (non-forced-tie) windows
    (``pail_aggregate``).

REGISTER DISCIPLINE (the package's register law, applied to rows)
-----------------------------------------------------------------
Each model leg carries the register its three per-topology evidences
delivered (uniform by construction; the weaker one if they ever mix).
A row across models with UNEQUAL registers — e.g. a three-model row
with JC/K2P exact and GM R3 — is REFUSED BY NAME unless
``allow_mixed_registers=True``, in which case every Delta is labeled
with the weaker register of its pair and the row's claim register is
the weakest across models: each Delta carries a MIXED-REGISTER
downgrade.  A float-class evidence never
silently stands next to an exact one.  register='R0' is refused (R0
carries no evidence values).  RegisterUnavailable from any leg
propagates untouched — no silent fallbacks anywhere.
"""
import math
import time
from dataclasses import dataclass, field
from fractions import Fraction

from . import certs
from .dataset import Dataset, TOPO_PERM
from .evidence import _REG_ORDER, _leg_error_nats, _prior_volume, evidence
from .registers import weakest_register
from .registers import RegisterUnavailable
from .router import parse_model
from .bound import ordered_names as _ordered_names

# the PAIL marginal's topology-prior label (ONE string the verifier binds
# EXACTLY -- never by a prefix a planted suffix could ride)
TOPOLOGY_PRIOR_LABEL = "uniform 1/3 over the three unrooted quartet topologies (no tree is ever chosen)"

TOPOS = ("12|34", "13|24", "14|23")     # the protocol's topology set
_TIE_EPS = 1e-12                        # the protocol's float tie criterion

_PROTOCOL = ("PAIL protocol of record (pinned; gate V18 checks the "
             "exact identities and the register discipline)")


def _lnfrac(q):
    """The protocol's ``lnfrac`` view of a reduced Fraction: the double
    NEAREST its exact natural logarithm (logview.ln_nearest -- the view
    EvidenceReport.logZ, the exact topology sum's logZ and px.compare's
    log_bf print for an exact rational), so PAIL's ln_Zbar of an exact Zbar
    is that same correctly rounded view; nan for q <= 0.  The verifier holds
    the view under law F3's envelope, so an earlier producer's libm
    difference (a few ulps away) verifies alike."""
    if q <= 0:
        return float("nan")
    from .logview import ln_nearest
    q = Fraction(q)
    return ln_nearest(q.numerator, q.denominator)


def _fracstr(q):
    return {"num": str(q.numerator), "den": str(q.denominator)}


@dataclass
class PailReport:
    """One model's tree-free (topology-marginalized) evidence."""
    value: object        # Fraction Zbar (pinned-prior) when R1 | float ln
    ln_Zbar: float       # ln Zbar, pinned-prior (unnormalized) view
    ln_Zbar_normalized: float   # ln(Zbar / prior volume) — the row view
    register: str
    winner: str          # argmax topology (first-of-equals tie-break)
    forced_tie_all3: bool
    certificate: dict
    per_topology: dict = field(default_factory=dict)  # topo -> EvidenceReport
    meta: dict = field(default_factory=dict)
    error_nats: object = None   # propagated leg error (R1: 0.0; R3: the
                                # largest leg tolerance from the shipped
                                # calibration table; None when ungraded)

    def __repr__(self):
        return (f"PailReport(register='{self.register}', "
                f"ln_Zbar={self.ln_Zbar}, winner='{self.winner}', "
                f"forced_tie_all3={self.forced_tie_all3})")


@dataclass
class PailRowReport:
    """One window's between-model PAIL row (2+ models)."""
    register: str        # claim register: weakest across the models
    deltas: dict         # 'A_minus_B' -> {ln, register, mixed, exact}
    per_model: dict      # label -> PailReport
    certificate: dict
    row: dict = field(default_factory=dict)   # flat row (protocol fields)

    def __repr__(self):
        d = {k: round(v["ln"], 3) for k, v in self.deltas.items()}
        return (f"PailRowReport(register='{self.register}', deltas={d})")


def _label(ms, all_specs):
    """Row label for a model: the family name ('JC'/'K2P'/'GM') unless
    two requested models share a family, then the full display name
    disambiguates."""
    fams = [m.family for m in all_specs]
    return ms.family if fams.count(ms.family) == 1 else ms.name


def pail_evidence(ds, model="JC69", register="auto", *, subset=None,
                  **kw):
    """PAIL marginal evidence door (experimental; see README.md 'Experimental features'): tree-free marginalized evidence for ONE model on ONE quartet
    window: Zbar = (1/3) sum over the three quartet topologies, uniform
    topology prior (the protocol of record; see module doc).

    Returns a PailReport.  ``value`` is the exact Fraction Zbar
    (pinned-prior, unnormalized) when all three legs deliver R1, else
    the float ln Zbar view; ``ln_Zbar_normalized`` divides by the
    model's total prior volume (the proper-prior view the row Deltas
    use).  ``register`` is the weaker register any leg delivered.
    Keyword arguments (budget, seed, minutes, prec, mode, ...) are
    forwarded to px.evidence for every leg; for GM ``budget`` is the SMC
    particle count P (calibrated 256/1024/4096).  Raises
    RegisterUnavailable (from any leg, untouched) and refuses
    register='R0' by name — R0 carries no evidence values.
    """
    if not isinstance(ds, Dataset):
        raise TypeError("ds must be a phyloexact.Dataset")
    if register == "R0":
        raise ValueError("register='R0' carries no evidence values; "
                         "PAIL marginalizes evidence over topologies "
                         "(use px.decidability for the R0 certificate)")
    ms = parse_model(model)
    if getattr(ms, "pi_mode", None) == "ml":
        # pi fitted per topology: three legs, three models -- no marginal (evidence.mlpi_multi_leg_refusal)
        from .evidence import mlpi_multi_leg_refusal, MLPI_MULTI_LEG_UNLOCK
        raise RegisterUnavailable(mlpi_multi_leg_refusal("px.pail_evidence", ms), MLPI_MULTI_LEG_UNLOCK)
    t_all = time.time()

    if subset is not None:
        if ds.kind != "sequences":
            raise ValueError("subset= needs a sequences dataset "
                             "(count datasets are already quartets)")
        ds = Dataset.from_rows(ds.rows, taxa=_ordered_names(subset, "subset"), alphabet=ds.alphabet)
    from .evidence import refuse_below_four_taxa
    refuse_below_four_taxa(ds, "px.pail_evidence")                # n < 4: the ONE below-quartet refusal
    if ds.n_taxa != 4:
        raise ValueError(
            f"PAIL marginalizes over the three quartet topologies and "
            f"needs a 4-taxon window (n_taxa={ds.n_taxa}): pass "
            f"subset=[4 taxa names]")

    # the ONE alphabet law at this door too (dataset.alphabet_gate; the legs'
    # own doors apply it again): a protein dataset under a nucleotide model is
    # refused by name before any leg runs; a recoded model's legs recode
    from .dataset import alphabet_gate
    alphabet_gate(ds, ms, door="px.pail_evidence")
    from .evidence import _leg_mode_kw
    reps = {t: evidence(ds, t, model=ms, register=register, **_leg_mode_kw(kw))
            for t in TOPOS}
    regs = {t: reps[t].register for t in TOPOS}
    claim = weakest_register(*regs.values())
    vol = _prior_volume(ms, claim)          # the bound-field table's ONE volume rule, by the legs' lane (the verifier's _leg_prior_volume)

    exact = all(isinstance(reps[t].value, Fraction) for t in TOPOS)
    per_topo = {}
    if exact:
        z = {t: reps[t].value for t in TOPOS}
        bad = [t for t in TOPOS if z[t] <= 0]
        if bad:
            # the same named refusal px.evidence(topology='all') gives (never a
            # NaN view reaching the certificate exit): a non-positive exact leg
            # is not an evidence a PAIL marginal / row can average or compare
            raise RegisterUnavailable(
                f"px.pail_evidence: the evidence of topology {bad[0]} under {ms.name!r} is not positive (Z = {z[bad[0]]}): "
                f"under this model and domain Z is not a probability normalizer (the K2P D-rect certification rectangle is "
                f"the shipped case where Z may be negative), so no tree-free marginal ln Zbar exists here",
                "a model and domain whose evidence is positive on this window (JC69, K2P mech, K3ST), or register='R3'")
        zbar = sum(z.values(), Fraction(0)) / 3
        zbar_norm = zbar / vol
        value = zbar
        ln_zbar = _lnfrac(zbar)
        ln_zbar_norm = _lnfrac(zbar_norm)
        winner = max(TOPOS, key=lambda t: z[t])          # first-of-equals
        tied = (z["12|34"] == z["13|24"] == z["14|23"])  # exact tie test
        for t in TOPOS:
            per_topo[t] = {"register": regs[t], "value": _fracstr(z[t]),
                           "logZ": reps[t].logZ}
    else:
        lz = {t: reps[t].logZ for t in TOPOS}
        m = max(lz.values())
        # the protocol's ln Zbar assembly
        ln_zbar = m + math.log(sum(math.exp(v - m)
                                   for v in lz.values()) / 3.0)
        ln_zbar_norm = (ln_zbar if vol == 1
                        else ln_zbar - _lnfrac(vol))
        value = ln_zbar
        winner = max(TOPOS, key=lambda t: lz[t])         # first-of-equals
        tied = max(lz.values()) - min(lz.values()) < _TIE_EPS
        for t in TOPOS:
            per_topo[t] = {"register": regs[t], "point": lz[t],
                           "logZ": lz[t]}

    # seed-replicate SD diagnostics: ONLY from legs whose engine identity
    # is the GM lane's own module pin (gm_lane), the one lane that reports
    # one; the verifier admits the SD from no other engine identity
    sd = {}
    for t in TOPOS:
        eng = reps[t].certificate.get("engine") or {}
        gc = eng.get("gm_csmc")
        if gc is not None and eng.get("pin") == "gm_lane":
            sd[t] = gc["seed_replicate_sd"]
    lzv = ({t: _lnfrac(z[t]) for t in TOPOS} if exact
           else lz)
    margins = sorted((lzv[t] for t in TOPOS), reverse=True)
    top_margin = margins[0] - margins[1]
    sd_max = max(sd.values()) if sd else None
    margin_resolved = (None if sd_max is None
                       else top_margin > 2 * math.sqrt(2) * sd_max)

    # propagated error: ln Zbar = ln-mean-exp of the leg logs is 1-Lipschitz
    # in the sup norm of the leg logs, so it inherits the largest leg bound
    # (R1: 0; R2: the interval width; R3: the calibrated absolute-deviation
    # tolerance at the largest graded budget <= the run budget, read from
    # the calibration table; None = ungraded, declared in error_note)
    errs = {t: _leg_error_nats(reps[t].certificate) for t in TOPOS}
    ungraded = [t for t in TOPOS if errs[t] is None]
    if ungraded:
        error_nats = None
        from .lanes.r3 import leg_grading_reason as _lgr
        error_note = ("ungraded: the R3 leg(s) %s carry no error bound (%s); no error bound is claimed"
                      % (", ".join(ungraded), "; ".join(f"{t}: {_lgr(reps[t].certificate)}" for t in ungraded)))
    else:
        error_nats = max(errs.values())
        error_note = None

    marginal = {
        "topologies": list(TOPOS),
        "topology_prior": TOPOLOGY_PRIOR_LABEL,
        "per_topology": per_topo,
        "Zbar": _fracstr(zbar) if exact else None,
        "ln_Zbar": ln_zbar,
        "prior_volume_total": _fracstr(vol),
        "Zbar_normalized": _fracstr(zbar_norm) if exact else None,
        "ln_Zbar_normalized": ln_zbar_norm,
        "winner": winner,
        "forced_tie_all3": tied,
        "tie_criterion": ("exact equality of the three R1 fractions"
                          if exact else
                          f"ln-spread < {_TIE_EPS} (the protocol's "
                          f"float criterion)"),
        "top_margin": top_margin,
        "seed_replicate_sd": sd or None,
        "seed_sd_max": sd_max,
        "margin_resolved": margin_resolved,
        "margin_criterion": ("top_margin > 2*sqrt(2)*seed_sd_max "
                             "(the protocol's gm_margin_resolved)"
                             if sd else None),
        "per_topology_error_nats": errs,
        "error_nats": error_nats,
        "error_note": error_note,
        "error_method": ("max over the legs of each leg's own bound -- R1: "
                         "0; R2: the width of its enclosure interval "
                         "in nats (unbounded when one-sided); R3: the "
                         "calibrated absolute-deviation tolerance "
                         "(calibration.tolerances.run_abs_dev) at the "
                         "largest graded budget <= the run budget, "
                         "ungraded below the table; ln-mean-exp is "
                         "1-Lipschitz in the sup norm of the leg logs"),
        "protocol": _PROTOCOL,
    }
    cert = certs.base_certificate(
        register=claim,
        model=reps["12|34"].certificate["model"],
        prior={"parameters": reps["12|34"].certificate["prior"],
               "topology": "uniform 1/3 over {12|34, 13|24, 14|23}"},
        ds=ds, topology="Zbar(12|34,13|24,14|23; uniform 1/3)",
        wall_seconds=time.time() - t_all)
    cert.update(certs.pail_marginal_block(
        marginal, {t: reps[t].certificate for t in TOPOS}))
    certs.inherit_recoded_dataset_block(cert, [reps[t].certificate for t in TOPOS])
    cert = certs.json_safe(cert)           # infinite views in their ONE certificate spelling ('inf' / '-inf')
    return PailReport(value=value, ln_Zbar=ln_zbar,
                      ln_Zbar_normalized=ln_zbar_norm, register=claim,
                      winner=winner, forced_tie_all3=tied,
                      certificate=cert, per_topology=reps,
                      meta={"prior_volume_total": vol},
                      error_nats=error_nats)


def pail_row(ds, models=("JC69", "K2P"), register="auto", *,
             allow_mixed_registers=False, subset=None, **kw):
    """PAIL model-comparison row door (experimental; see README.md 'Experimental features'): one window's tree-free model-comparison row, each model's
    marginalized evidence (pail_evidence) plus every pairwise Delta on
    the proper-prior ln Zbar values,

        Delta_{A-B} = ln(Zbar_A/vol_A) - ln(Zbar_B/vol_B),

    for all pairs in ``models`` order (the protocol's
    delta_JC_minus_GM / delta_K2P_minus_GM rows, generalized to every
    pair).  With register='auto' each model runs at its own best
    register — the protocol of record; a forced register applies to
    every model.

    Register law: registers mixing across models is REFUSED BY NAME
    unless ``allow_mixed_registers=True``; when allowed, each Delta
    carries the WEAKER register of its pair (MIXED-REGISTER downgrade,
    recorded in the certificate) and the row's claim register is the
    weakest across the models.  Deltas of two R1 legs also carry the
    exact Fraction ratio (num/den).  Returns a PailRowReport; ``row``
    is the flat per-window dict (ln_Zbar_<label>, delta_<A>_minus_<B>,
    winner_<label>, forced_tie_all3_<label>, seed-SD diagnostics) ready
    for pail_aggregate.
    """
    models = list(models)
    if len(models) < 2:
        raise ValueError(f"pail_row needs >= 2 models, got {len(models)}")
    specs = [parse_model(m) for m in models]
    labels = [_label(ms, specs) for ms in specs]
    if len(set(labels)) != len(labels):
        raise ValueError(f"duplicate models in {models}")
    for _ms_m in specs:
        if getattr(_ms_m, "pi_mode", None) == "ml":
            from .evidence import mlpi_multi_leg_refusal, MLPI_MULTI_LEG_UNLOCK
            raise RegisterUnavailable(mlpi_multi_leg_refusal("px.pail_row", _ms_m), MLPI_MULTI_LEG_UNLOCK)
    if len({(getattr(ms, "recode", None) or None) for ms in specs}) != 1:
        # ONE row set across the row's models (SPEC 'Compounds bind one row
        # set'): a delta between a recoded model's ln Zbar (the recoded rows)
        # and an unrecoded model's (the rows as supplied) compares two
        # datasets -- refused BY NAME, as compare_models and the verifier do
        from .evidence import mixed_rowset_refusal
        raise ValueError(mixed_rowset_refusal("pail_row", {m: getattr(ms, "recode", None) for m, ms in zip(models, specs)}))
    # the ONE alphabet law (dataset.alphabet_gate) at the row's door, per
    # model (one row set, so one verdict), before any probe or leg reads a
    # site pattern
    from .dataset import alphabet_gate
    for _ms_g in specs:
        alphabet_gate(ds, _ms_g, door="px.pail_row")
    t_all = time.time()

    if subset is not None:
        if ds.kind != "sequences":
            raise ValueError("subset= needs a sequences dataset "
                             "(count datasets are already quartets)")
        ds = Dataset.from_rows(ds.rows, taxa=_ordered_names(subset, "subset"), alphabet=ds.alphabet)
    from .evidence import refuse_below_four_taxa
    refuse_below_four_taxa(ds, "px.pail_row")                     # n < 4: the ONE below-quartet refusal, before any probe or leg

    def _mix_refusal(regmap):
        return RegisterUnavailable(
            "PAIL row register mix refused by name: "
            + ", ".join(f"{lab} delivers {regmap[lab]}"
                        for lab in labels if lab in regmap)
            + " — a float-class evidence never stands next to an exact "
              "one silently",
            "allow_mixed_registers=True (every Delta is labeled with the "
            "weaker register of its pair — the protocol's "
            "MIXED-REGISTER downgrade), or force a register both models "
            "deliver (e.g. register='R3')")

    # early register probe (register='auto' only): refuse a mixed row
    # BEFORE any leg computes — the pure router names each model's best
    # feasible register, exactly compare_models' probe.  The delivered
    # registers are re-checked after computation (belt-and-braces; the
    # probe uses the 12|34 stats).
    if register == "auto" and not allow_mixed_registers \
            and ds.n_taxa == 4:
        from .evidence import _model_feasible
        best = {}
        for lab, ms in zip(labels, specs):
            d0 = ds
            if ms.recode == "SR4":
                from .lanes import r0 as l0
                if ds.kind != "sequences":
                    # the same guard px.evidence applies on entry (a
                    # counts dataset has no rows to recode): refused by
                    # name here, before any leg computes
                    raise ValueError(
                        f"{ms.name} needs amino-acid sequence rows "
                        f"(dataset kind {ds.kind!r} carries pattern counts, "
                        f"nothing to SR4-recode); pass sequence rows or "
                        f"drop {ms.name} from the row")
                d0 = Dataset.from_rows(l0.recode_rows(ds.rows, "SR4"),
                                       taxa=ds.taxa)
            # target='exact' under 'auto' admits the EXACT register only: a
            # model with no exact lane on this window refuses the hint BY
            # NAME here, before any leg computes (never an estimate under it)
            from .router import _EXACT_TARGETS, check_target
            _want_exact = check_target(kw.get("target")) in _EXACT_TARGETS
            _cands = ("R1",) if _want_exact else ("R1", "R3")
            dec, refu = _model_feasible(ms, d0.stats("12|34"),
                                        _cands, None)
            if not dec:
                first = next(iter(refu.values()))
                if _want_exact:
                    raise RegisterUnavailable(
                        f"target='exact' refused by name: model {ms.name} has no exact (R1) register on this "
                        f"window, so the hint cannot be honoured for the row -- {first.reason}.  The hint is "
                        f"honoured or refused, never answered with another register",
                        "drop target= (the row then runs at the register 'auto' delivers per model) -- " + str(first.unlock))
                raise RegisterUnavailable(
                    f"model {ms.name} has no feasible register on this "
                    f"window: {first.reason}", first.unlock)
            best[lab] = dec[next(r for r in _cands
                                 if r in dec)].register
        if len(set(best.values())) > 1:
            raise _mix_refusal(best)

    per = {}
    for lab, m in zip(labels, models):
        per[lab] = pail_evidence(ds, model=m, register=register, **kw)
    regs = {lab: per[lab].register for lab in labels}
    mixed = len(set(regs.values())) > 1
    if mixed and not allow_mixed_registers:
        raise _mix_refusal(regs)
    claim = weakest_register(*regs.values())

    deltas = {}
    for i in range(len(labels)):
        for j in range(i + 1, len(labels)):
            a, b = labels[i], labels[j]
            ra, rb = per[a], per[b]
            key = f"{a}_minus_{b}"
            pair_reg = weakest_register(regs[a], regs[b])
            ln = ra.ln_Zbar_normalized - rb.ln_Zbar_normalized
            ex = None
            if (isinstance(ra.value, Fraction)
                    and isinstance(rb.value, Fraction)):
                ex = ((ra.value / ra.meta["prior_volume_total"])
                      / (rb.value / rb.meta["prior_volume_total"]))
            ea, eb = ra.error_nats, rb.error_nats
            deltas[key] = {"ln": ln, "register": pair_reg,
                           "mixed": regs[a] != regs[b],
                           "exact": None if ex is None else _fracstr(ex),
                           # |Delta - Delta_true| <= err_A + err_B (a
                           # difference of two bounded quantities)
                           "error_nats": (None if ea is None or eb is None
                                          else ea + eb)}

    # the flat row names its model ORDER explicitly (a JSON list keeps it under
    # any key-sorting round trip): pail_aggregate reads the first / reference
    # model from it, never from the mapping's key order
    row = {"model_order": list(labels)}
    for lab in labels:
        r = per[lab]
        row[f"ln_Zbar_{lab}"] = r.ln_Zbar_normalized
        row[f"register_{lab}"] = r.register
        row[f"winner_{lab}"] = r.winner
        row[f"forced_tie_all3_{lab}"] = r.forced_tie_all3
        mg = r.certificate["marginal"]
        if mg["seed_sd_max"] is not None:
            row[f"top_margin_{lab}"] = mg["top_margin"]
            row[f"seed_sd_max_{lab}"] = mg["seed_sd_max"]
            row[f"margin_resolved_{lab}"] = mg["margin_resolved"]
    for key, dd in deltas.items():
        row[f"delta_{key}"] = dd["ln"]

    notes = [_PROTOCOL]
    if mixed:
        notes.append(
            "MIXED REGISTERS by explicit allow_mixed_registers=True: "
            + ", ".join(f"{lab} at {regs[lab]}" for lab in labels)
            + " — each Delta carries a MIXED-REGISTER downgrade to the "
              "weaker register of its pair; the row's claim register is "
              "the weakest across the models")
    summary = {
        # per model: the headline fields plus the FULL marginal block of
        # its pail_evidence certificate (the same block that certificate
        # carries under "marginal"), so the row is self-contained: its
        # sub-certificates are the per-model, per-topology EVIDENCE
        # certificates (never the pail-marginal compounds -- a compound
        # never embeds another compound)
        "models": {lab: {"model": per[lab].certificate["model"],
                         "register": regs[lab],
                         "prior": per[lab].certificate["prior"],
                         "ln_Zbar_normalized":
                             per[lab].ln_Zbar_normalized,
                         "winner": per[lab].winner,
                         "forced_tie_all3": per[lab].forced_tie_all3,
                         "prior_volume_total": _fracstr(
                             per[lab].meta["prior_volume_total"]),
                         "error_nats": per[lab].error_nats,
                         "marginal": per[lab].certificate["marginal"]}
                   for lab in labels},
        "deltas": deltas,
        "mixed_registers": mixed,
        "claim_register": claim,
        "prior_note": ("Deltas compare PROPER-PRIOR (prior-volume-"
                       "normalized) marginalized evidences; the pinned "
                       "K2P (D-mech) prior is unnormalized Lebesgue "
                       "(total volume (2/3)^5), all other pinned priors "
                       "are proper — same convention as "
                       "px.compare_models"),
        "protocol": _PROTOCOL,
    }
    cert = certs.base_certificate(
        register=claim,
        model=" vs ".join(per[lab].certificate["model"]
                          for lab in labels) + " (PAIL row)",
        prior={lab: per[lab].certificate["prior"] for lab in labels},
        ds=ds,
        topology="Zbar(12|34,13|24,14|23; uniform 1/3)",
        wall_seconds=time.time() - t_all)
    cert.update(certs.pail_row_block(
        summary, {lab: per[lab].certificate["sub_certificates"]
                  for lab in labels}, notes))
    certs.inherit_recoded_dataset_block(cert, [c for lab in labels for c in per[lab].certificate["sub_certificates"].values()])
    cert = certs.json_safe(cert)           # infinite views in their ONE certificate spelling ('inf' / '-inf')
    return PailRowReport(register=claim, deltas=deltas, per_model=per,
                         certificate=cert, row=row)


def pail_aggregate(rows, labels=None):
    """PAIL across-window aggregate door (experimental; see README.md 'Experimental features'): the protocol's stats + topology-agreement
    logic, verbatim): mean and SD (ddof=1) of every delta_* field over
    the rows, plus topology-agreement counts of the LAST label's winner
    against every other label over STRICT windows — windows where the
    FIRST label's three marginal evidences are not all forced-tied (the
    driver's jc_forced_tie_all3 strictness; forced-tie windows carry no
    topology signal for the exact reference model).

    ``rows``: list of flat row dicts (PailRowReport.row).  ``labels``:
    the model labels in row order -- by default the row's own
    ``model_order`` list (written by pail_row; a list keeps its order under
    any key-sorting JSON round trip, so the FIRST / REFERENCE roles never
    depend on a mapping's key order); rows that carry no ``model_order``
    (an earlier producer's) must be given ``labels=`` explicitly -- refused
    by name otherwise, never inferred from key order; rows whose
    ``model_order`` lists disagree are refused by name.
    """
    rows = [r.row if isinstance(r, PailRowReport) else r for r in rows]
    if not rows:
        raise ValueError("pail_aggregate needs >= 1 row")
    if labels is None:
        orders = [r.get("model_order") for r in rows]
        if not all(isinstance(o, list) and o for o in orders):
            raise ValueError("pail_aggregate: the rows carry no 'model_order' list (rows written by an earlier producer): "
                             "pass labels=[first, ..., reference] explicitly -- the first / reference model roles are never "
                             "inferred from a mapping's key order (a key-sorting JSON round trip would swap them)")
        if any(list(o) != list(orders[0]) for o in orders):
            raise ValueError(f"pail_aggregate: the rows' model_order lists disagree ({orders[0]} vs "
                             f"{next(o for o in orders if list(o) != list(orders[0]))}): aggregate rows of one model set")
        labels = list(orders[0])
    labels = [str(x) for x in labels]
    if len(labels) < 2:
        raise ValueError(f"need >= 2 model labels, got {labels}")
    lacking = [lab for lab in labels if any(f"ln_Zbar_{lab}" not in r for r in rows)]
    if lacking:
        raise ValueError(f"pail_aggregate: label(s) {lacking} have no ln_Zbar_<label> field in every row")
    first, ref = labels[0], labels[-1]

    def stats(vals):                       # the protocol's stats()
        n = len(vals)
        mean = sum(vals) / n
        sd = math.sqrt(sum((x - mean) ** 2 for x in vals) / (n - 1))
        return mean, sd

    out = {"n": len(rows), "labels": list(labels)}
    dk = [k for k in rows[0] if k.startswith("delta_")]
    for k in dk:
        vals = [r[k] for r in rows]
        if len(vals) >= 2:
            mean, sd = stats(vals)
        else:
            mean, sd = vals[0], None
        out[f"mean_{k}"] = mean
        out[f"sd_{k}"] = sd
    strict = [r for r in rows if not r[f"forced_tie_all3_{first}"]]
    agree = {lab: sum(r[f"winner_{ref}"] == r[f"winner_{lab}"]
                      for r in strict)
             for lab in labels if lab != ref}
    out["topology_agreement"] = {
        f"windows_with_strict_{first}_winner": len(strict),
        **{f"{ref}_agrees_with_{lab}": n for lab, n in agree.items()},
        "note": (f"windows where all 3 {first} marginal evidences are "
                 f"forced-tied carry no {first} topology signal; the "
                 f"{ref} winner there is seed-noise unless "
                 f"margin_resolved (protocol note)")}
    return out
