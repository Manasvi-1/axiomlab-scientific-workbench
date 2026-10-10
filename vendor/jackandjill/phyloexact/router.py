"""The register router — a PURE function of (model, dataset_stats,
register_request, capabilities [, target]).

No engine is imported, no hardware is touched: V6 tests the routing table
exhaustively by feeding synthetic capability masks.  ``route`` RETURNS either
a RouteDecision or a RegisterUnavailable instance (never raises);
``phyloexact.evidence`` raises the latter.  Vocabulary: a
RegisterUnavailable IS the query's scope certificate — inside the declared
envelope a query gets a value with its register label; outside, the scope
certificate names exactly which boundary applies (theorem / envelope /
measured wall) and what would serve the request instead (``unlock``).
The class name RegisterUnavailable is stable API.

SPEC rules implemented (SPEC.md "Router rules"):
 1. R0 is computed by the evidence/compare front end for every request (it is
    free); the router decides the COMPUTE register only.  A forced R0 routes
    to the general-n stabilizer for 4 <= n_taxa <= R0_N_TAXA_MAX (32); the
    front doors refuse a larger taxon set by name.
 2. R1 for model in {JC69, JC-via-SR4, K2P}: JC quartets N <= 150 (CPU exact,
    K2P-engine gate mode); large-m JC (m in [100,250], N > 150) routes to the
    GPU backend IF torch+cuda present, else RegisterUnavailable -- even under
    register='auto' (NEVER silently downgrade past an explicit rule-2 raise).
    K2P quartets: N <= 40 full pair-mode AND pinned staged cost within the
    banked 8e8-madd budget (mech domain default; rect explicit opt-in);
    gate-projections (JC-projection of K2P) at the JC cutoff.
 3. R2 for smooth-but-not-group-based models (GTR+Gamma pinned point; the
    zoo's HKY85 / GTR+Gamma4-Yang at their rationalized ML points) at
    enclosure-grade target; the label follows the measured enclosure
    ('R2' when the certified lower endpoint is positive within budget,
    'R2-one-sided' otherwise).  Forced R2 on JC
    uses the stage-1 tensor-GL machinery (two-sided; polynomial integrand);
    forced R2 (or target='enclosure') on JC+R uses the JC+R enclosure lane
    (lanes.jcr_r2: tensor-GL over the branch cube x the exact Dirichlet
    weight integral, any r inside the grid envelope; label by measurement).
 4. R3 otherwise (plug-in loglik, any scale) -- the only survey register.
 5. Forced registers: infeasible force => RegisterUnavailable with the
    measured reason (m, N, hardware).  No silent fallbacks anywhere.

Feasibility constants (pinned):
  JC_CPU_N_MAX      = 150   SPEC rule 2 (JC quartets, CPU exact route)
  GPU_M_RANGE       = (100, 250)  SPEC rule 2 (large-m JC GPU envelope)
  K2P_PAIR_N_MAX    = 40    SPEC rule 2 (K2P full pair-mode)
  K2P_PAIR_M_MAX    = 11    ENGINE.md measured envelope ("m=11 pushes ... to
  K2P_PAIR_NB_MAX   = 24    the hour scale; m >~ 13 and/or N_B >~ 25 are
                            out"); N<=40 alone does NOT guarantee
                            tractability -- see AMBIGUITIES.md.  NOTE:
                            m<=11 and N_B<=24 jointly imply N<=35, so the
                            SPEC's N<=40 never binds (effective N<=35).
  JC_AUTO_ENVELOPE  = table the CPU exact JC69 lane's register='auto'
                            envelope in (N, m): per grid N the largest m
                            measured within JC_AUTO_SECONDS_BUDGET per
                            call (receipt pins/frontier_measure/
                            JC_CPU_MEASURE.json; gate V36 re-derives it);
                            outside it 'auto' delivers the R3 estimate
                            with the measured wall named, register='R1'
                            or target='exact' the exact lane.
  R2_JC_N_MAX       = 150   wall-sanity cutoff for forced R2 on JC
                            (tensor-GL grid is ceil((N+1)/2)^5 points);
                            see AMBIGUITIES.md.
  JCR_R_MAX         = 2     JC+R exact micro envelope (integer-rate JC
  JCR_N_MAX         = {..}  mixtures): measured seconds-scale fence per
                            rate-class count; locus scale is closed by the
                            measured no-go (MODELS.md).
  K3ST_N_MAX        = 5     K3ST exact micro envelope (both rational
                            domains): the fence read off the shipped
                            receipt pins/frontier_measure/
                            K3ST_MEASURE_n6.json, one site inside the
                            receipt's own fence (the largest N at which
                            every measured composition completed within
                            the receipt's per-call budget); gate V36
                            checks the constant against the receipt.
  JCR_R2_GRID_MAX   = 76^5  JC+R enclosure lane: the certified grid
                            ceil((rN+1)/2)^5 x (outer weight-stick nodes)
                            must stay within the stage-1 grid ceiling
                            (N <= 75 at r=2); see AMBIGUITIES.md A4.
"""
from dataclasses import dataclass, field

from .dataset import DatasetStats  # noqa: F401  (re-export for callers)
from .registers import RegisterUnavailable

JC_CPU_N_MAX = 150
GPU_M_RANGE = (100, 250)
# ONE site ceiling of the spectral farm route, shared by the front door and
# the verifier: the farm covers its Lemma-1 denominator D = 256^N *
# lcm(1..N+1)^5 by CRT over two disjoint sets of 31-bit primes p = c*M+1
# (M = m+1) plus a holdout, and the supply of such primes below 2^31 is
# smallest at the top of the m-envelope (M = 251); this is the largest N
# whose cover (two sets of (bits(D)+8)//30 + 2 primes each, the default
# holdout of lanes.gpu.evidence_jc_large_m) fits that smallest supply --
# derived exactly by scripts/gpu_site_ceiling.py (a segmented sieve to
# 2^31 and the exact bit length of D), never measured.  The route refuses
# N above it by name, so no shipped route emits a farm certificate there,
# and the verifier builds the Lemma-1 bound at a certificate's own site
# count only up to it (verify._r1_bound_envelope).
GPU_N_MAX = 414411
K2P_PAIR_N_MAX = 40
K2P_PAIR_M_MAX = 11
K2P_PAIR_NB_MAX = 24
R0_N_TAXA_MAX = 32      # the R0 lane's ONE taxon ceiling, shared by the front door
                        # (px.decidability / px.compare refuse above it by name) and
                        # the verifier (verify.R0_N_TAXA_MAX: the stabilizer chains --
                        # Schreier-Sims from the certificate's own generators, at most
                        # n(n-1)/2 of them per register -- are recomputed only inside it)
R2_JC_N_MAX = 150
# JC+R exact micro envelope, measured on the validation host (calls complete
# in seconds inside it; the fence sits at the last all-composition
# seconds-scale row of the measured (N, r) cost grid).  There is NO
# locus-scale exact JC+R register: the mixture core is measured
# dense-cap-tracking (~n^8.2 at four rate classes; ~1e19 multiply-adds at
# tRNA scale), so beyond the envelope the refusal names the measured wall.
JCR_R_MAX = 2
JCR_N_MAX = {1: 14, 2: 8}
# K3ST exact micro envelope (Kimura three-substitution-type, both rational
# domains): measured by scripts/k3st_measure.py over one-class, two-class,
# random all-distinct-class compositions and the gate corner per N on both
# domains; the shipped receipt (pins/frontier_measure/K3ST_MEASURE_n6.json,
# sha-pinned) carries every support and wall and its own fence_N_max, which
# gate V36 checks covers this constant.  The packed-key support of the site
# convolution grows by about an order of magnitude per added site at the
# all-distinct corner (the receipt's max_support column); the constant sits
# one site inside the receipt's own fence (the largest N whose every
# composition completed within the receipt's per-call budget).  The engine
# is exact at any N; beyond the envelope the refusal names N and the limit.
K3ST_N_MAX = 5
# the per-call budget (seconds) the K3ST fence receipt was measured against:
# a VERIFIER-SIDE constant.  V36 recounts the receipt's fence against this
# constant (never against the receipt's own producer.seconds_budget, which
# a record could overstate) and binds the recorded budget to it by name.
K3ST_FENCE_SECONDS_BUDGET = 30.0
# The CPU exact JC69 lane's register='auto' ENVELOPE in the (N, m) plane,
# MEASURED by scripts/jc_cpu_measure.py on saturated synthetic quartets (a
# divergent representative of each cell; the pinned tRNA-Gln quartet's own
# row beside its cell shows a natural alignment costing about as much) and
# shipped as the sha-pinned receipt
# pins/frontier_measure/JC_CPU_MEASURE.json: per grid N, the largest m whose
# every cell up to it completed within JC_AUTO_SECONDS_BUDGET per call on the
# reference host class (a budget above the pinned tRNA-Gln quartet's own
# exact wall there, so that quartet -- N = 68, m = 25 -- stays exact under
# 'auto').  A request (N, m) with N <= JC_CPU_N_MAX is INSIDE when m <=
# m_max(N') for the smallest grid N' >= N (the lane's cost grows with N at
# fixed m: the constant columns enter its cone); outside it 'auto' delivers
# the R3 ESTIMATE with the measured wall named, and register='R1' or
# target='exact' runs the exact lane anyway.  Gate V36 re-derives the table
# from the receipt's rows against THIS budget constant (never the receipt's
# own) and holds the two equal; gate V6 holds the routes.
JC_AUTO_SECONDS_BUDGET = 480.0
JC_AUTO_ENVELOPE = ((32, 25), (48, 25), (68, 25), (100, 20), (150, 10))
# JC+R R2 enclosure lane (lanes.jcr_r2): certified tensor-GL over the
# branch cube (n = ceil((rN+1)/2) nodes per axis) times the exact weight
# integral (outer sticks by GL, the last stick in arb_poly).  The grid
# holds n^5 * prod(outer-stick nodes) certified points; the cutoff is the
# stage-1 grid ceiling (forced R2 on JC at N=150: 76^5 points, AMBIGUITIES
# A4) -- the same wall-sanity rule.  Measured walls per (N, r): MODELS.md.
JCR_R2_GRID_MAX = 76 ** 5
# the largest rate-class count whose smallest grid (N = 1: ceil((r+1)/2)^5)
# fits JCR_R2_GRID_MAX -- DERIVED from the grid ceiling, so the two can never
# disagree; jcr_r2_feasible refuses above it BEFORE any grid witness is built
# (the outer-stick node list has r - 2 entries: a rate-class count a
# certificate sets once drove that list past the host's memory)
JCR_R2_R_MAX = max(r for r in range(1, 1000) if ((r + 2) // 2) ** 5 <= JCR_R2_GRID_MAX)
# ONE precision ceiling per R2 request, shared by the FRONT DOOR and the
# VERIFIER (SPEC 'Two verification modes'): px.evidence / px.check_adequacy
# refuse prec above it BY NAME on every R2 route (the stage-1 JC and JC+R
# tensor-GL lanes, the stage-2 box paths, the free-kappa lane, the sixteen
# stage-1 enclosures of the R2 adequacy route), and the verifier re-runs a
# certificate's enclosure at its recorded prec_bits only at or below it
# (refusing BY NAME above: verify.JCR_R2_RECOMPUTE_PREC_MAX and the
# adequacy-R2 re-run read this constant) -- so every certificate the front
# door can emit has its value recomputed, and no certificate integer above
# the ceiling sets the verifier's cost.
R2_PREC_BITS_MAX = 2048
# the precision FLOOR of a GRADED R2 leg (the model leg of a model-grade
# compound, evidence.grade_model): an honest enclosure at a lower precision
# is wider, and the grade's point HEADLINE (the midpoint rule) moves inside
# the leg's own width -- a producer could shop the headline through the
# precision knob with every row honest.  The ONE constant the grade front
# door and the verifier share (verify._verify_grade's floor row); a plain
# evidence request keeps the ceiling alone (a low-precision one-sided leg is
# an honest enclosure, just not a gradable one).
R2_PREC_BITS_MIN = 32
# ONE budget ceiling per R3 request, shared the same way: the front door
# refuses budget above it BY NAME on every R3 estimator route and the
# labeled R3 adequacy route; verify_certificate(recompute=True) reproduces
# a point / an importance-sampling pass at its recorded budget only at or
# below it (refusing BY NAME above: verify.RECOMPUTE_BUDGET_FORCE_MAX).
R3_BUDGET_MAX = 10 ** 7
# ONE default budget per stage-2 R2 enclosure request (minutes):
# px.evidence's own default.  A clock budget is never a verifier strength:
# the verifier reproduces a v1 box-path enclosure by the pinned engine's
# ROUND COUNT (below), never by a budget field the certificate carries.
R2_MINUTES_DEFAULT = 5.0
# ONE leaf ceiling of the stage-2 v1 box path (the pinned enclosure.py's
# adaptive subdivision), shared the same way: the front door's v1 lane
# stops refining at it (inside the clock budget, whichever comes first),
# and verify_certificate(recompute=True) reproduces a v1 certificate's
# recorded round count -- the engine's deterministic state after that many
# rounds, node_count.leaves == init_cells^5 + rounds * batch, both read
# from the pinned engine -- only up to it (verify.R2_V1_RERUN_LEAVES_MAX;
# a leaf count above it names a certificate no shipped route emits and is
# refused BY NAME in every mode).  A certificate's leaf witness selects the
# point of reproduction and nothing else: the re-run's tolerance is derived
# from the re-run's own radius at that round, so no leaf count loosens the
# value check, and no certificate field sets the verifier's cost above
# this ceiling.
R2_V1_LEAVES_MAX = 2 ** 20


def r2_v1_rounds_max():
    """The round count the v1 lane refines to at most (the leaf ceiling in
    the pinned engine's own round structure, lanes.r2.v1_round_witness):
    the largest k with init_cells^5 + k * batch <= R2_V1_LEAVES_MAX."""
    from .lanes.r2 import v1_round_witness
    init_leaves, batch = v1_round_witness()
    return max(0, (R2_V1_LEAVES_MAX - init_leaves) // batch)


def check_r2_prec(prec):
    """The arb working precision an R2 request may ask for: a positive
    integer (bool refused) at most R2_PREC_BITS_MAX -- refused BY NAME
    otherwise, before any compute.  Returns the int."""
    try:
        from .hill.ceiling import as_index          # the ONE integer reader: numpy integers give the python int; bool / float / str refused
        prec = as_index(prec)
    except TypeError:
        raise ValueError(f"prec must be a positive integer (arb bits); got {prec!r}") from None
    if prec < 1:
        raise ValueError(f"prec must be a positive integer (arb bits); got {prec!r}")
    if prec > R2_PREC_BITS_MAX:
        raise ValueError(
            f"prec={prec} above the R2 precision ceiling R2_PREC_BITS_MAX = {R2_PREC_BITS_MAX} "
            f"(the one ceiling the front door and the verifier share: a certificate above it "
            f"could never have its enclosure re-run by verify_certificate); refused by name")
    return prec


# the estimator modes' budget FLOORS, from the pinned estimator's own pilot
# sizing (certified_evidence): mode 'survey' spends a FIXED 1000-point pilot
# (n_pilot = max(1000, budget // 5)) and integrates with the remaining
# budget - n_pilot draws, so a budget of 1000 or less has no importance-
# sampling stage at all; modes 'v2' (pilot = 20% of the budget) and 'v1'
# (pilot = budget // 5) keep one pilot sample per ten evaluations and fit the
# proposal to the kept samples.  The floors are MEASURED, with margin: below
# them the pilot keeps too few samples to fit a proposal and the point is
# systematically LOW (v1 / v2 at a budget of 100-300 read 2-16 nats below the
# exact value on JC69 quartets with a seed spread that looks converged; the
# survey engine's importance stage has a handful of points just above its
# 1000-point pilot and spreads by nats); at the floors the point is unbiased
# to within about a tenth of a nat on JC69 quartets (richer families keep a
# wider spread until the calibration table's graded budgets -- the
# certificate says 'ungraded' there by name).  The adequacy route's raw
# importance pass has its own floor (an MC standard error is never reported
# from a handful of draws).  Refused BY NAME before any compute, never
# through the host's numpy error text or a wrong number.
R3_BUDGET_MIN = {"survey": 1100, "v2": 1500, "v1": 1500, "adequacy": 500}
# the adequacy route's EFFECTIVE-draw law: the raw importance pass keeps an
# effective sample size (Kish ESS) the certificate carries; below this many
# effective draws the table's MC standard errors are not converged and the
# lane FLAGS it by name in the certificate ('low effective sample size'),
# the verifier holding the flag to the number (measured: a JC69 quartet keeps
# 6-35 effective draws at 500-2000 raw draws; an HKY85 quartet 1-4)
R3_ADEQUACY_ESS_MIN = 5.0
# the default estimator mode of each R3 engine (the ONE table the front door
# and _run_r3 read): the JC / K2P lanes default to the banked 'v1' path, the
# plug-in lanes to 'v2', the GM lane to its collapsed-SMC mode
R3_DEFAULT_MODE = {"r3-jc": "v1", "r3-k2p": "v1", "r3-gtr": "v2", "r3-hky": "v2", "r3-gtrg4": "v2",
                   "r3-hky-free-kappa": "v2", "r3-plugin": "v2", "r3-gm-csmc": "csmc"}
_R3_FLOOR_WHY = {
    "survey": "the survey engine spends a fixed 1000-point pilot; fewer than 100 importance points after it spread the point by nats (measured)",
    "v2": "the pilot is a fifth of the budget and keeps one sample per ten evaluations; below the floor the fitted proposal is degenerate and the point reads nats LOW (measured: 2-16 nats at 100-300)",
    "v1": "the pilot is a fifth of the budget and keeps one sample per ten evaluations; below the floor the fitted proposal is degenerate and the point reads nats LOW (measured: 2-16 nats at 100-300)",
    "adequacy": "the predictive table's MC standard errors come from the importance pass's own draws; below the floor too few effective draws remain for a standard error to mean anything (one draw once reported mc_se 0)",
}


class R3BudgetBelowFloor(ValueError):
    """An R3 budget below the estimator mode's floor (R3_BUDGET_MIN):
    refused by name before any compute."""


def check_r3_budget(budget, mode=None):
    """The estimator budget an R3 request may ask for: a positive integer
    (bool refused) at most R3_BUDGET_MAX and, for a named estimator mode,
    at least that mode's floor R3_BUDGET_MIN[mode] -- refused BY NAME
    otherwise, before any compute.  Returns the int."""
    import operator as _op
    try:
        if isinstance(budget, bool):
            raise TypeError
        budget = _op.index(budget)            # any true integer (numpy / numbers.Integral included); never a float or a bool
    except TypeError:
        raise ValueError(f"budget must be a positive integer; got {budget!r}") from None
    if budget < 1:
        raise ValueError(f"budget must be a positive integer; got {budget!r}")
    if budget > R3_BUDGET_MAX:
        raise ValueError(
            f"budget={budget} above the R3 budget ceiling R3_BUDGET_MAX = {R3_BUDGET_MAX} (the one "
            f"ceiling the front door and the verifier share: verify_certificate(recompute=True) "
            f"reproduces a point only at or below it); refused by name")
    if mode in R3_BUDGET_MIN and budget < R3_BUDGET_MIN[mode]:
        raise R3BudgetBelowFloor(
            f"budget={budget} lies below the floor of estimator mode {mode!r}, R3_BUDGET_MIN[{mode!r}] = "
            f"{R3_BUDGET_MIN[mode]} ({_R3_FLOOR_WHY[mode]}); refused by name before any compute; unlock: raise "
            f"the budget to at least the floor -- and to one the lane's shipped calibration table grades for a "
            f"claimed error bound")
    return budget

_ENCLOSURE_TARGETS = ("enclosure", "rigorous", "certified")
_EXACT_TARGETS = ("exact",)          # register='auto' with target='exact': run the CPU exact JC69 lane outside its measured auto envelope
TARGETS = _ENCLOSURE_TARGETS + _EXACT_TARGETS


def check_target(target):
    """The precision hint a front door accepts: None, or one of TARGETS
    (case-insensitive) -- anything else refused BY NAME, never ignored (a
    misspelled hint once routed as if none were given).  Returns the
    lower-cased hint or None."""
    if target is None:
        return None
    if isinstance(target, str) and target.lower() in TARGETS:
        return target.lower()
    raise ValueError(f"target={target!r} refused by name: the precision hint must be one of {list(TARGETS)} "
                     f"({list(_ENCLOSURE_TARGETS)} ask for the enclosure register by name; 'exact' asks register='auto' "
                     "to run the CPU exact JC69 lane outside its measured auto envelope) or None")

# Free-parameter R2 walls, BY COUNT: the free-kappa lane (lanes.free_r2)
# closes one full 5-cube enclosure run per kappa-box; a free partition over
# more substitution parameters multiplies the box count at the lane's
# default per-axis resolution (N_KAPPA_DEFAULT interior boxes + 2 tails).
# No timing figure enters a refusal: a wall stated here is a count.
FREE_KAPPA_BOXES_DEFAULT = 18           # = lanes.free_r2.N_KAPPA_DEFAULT + 2 tails (gate V34 asserts it)
FREE_R2_WALL = {
    "HKY": ("the free-kappa lane integrates kappa alone: pi free adds a 3-simplex "
            "whose closed-form coefficients (A, B, C) become interval-valued and "
            "whose partition multiplies the kappa partition -- one full 5-cube "
            "enclosure run per theta-box (MODELS.md, 'Free-parameter R2'), so a "
            "(kappa, pi) partition at the lane's default per-axis resolution needs "
            f"{FREE_KAPPA_BOXES_DEFAULT}^4 = {FREE_KAPPA_BOXES_DEFAULT ** 4:,} "
            "theta-boxes: a cost wall by count, not a missing proof"),
    "GTRG4": ("no interval transition-matrix layer exists for GTR over an "
              "exchangeability box (the spectrum is irrational and not monotone "
              "in the six exchangeabilities; the certified spectral path of the "
              "pinned engine holds at a rational point only), and the 13-dimensional "
              "theta partition (6 exchangeabilities, 3 frequencies, alpha, at the "
              f"free-kappa lane's default per-axis resolution: {FREE_KAPPA_BOXES_DEFAULT}^13 "
              "boxes, each a full 5-cube enclosure run) is a cost wall by count on top of it"),
}



def off_quartet_unlock(n_taxa):
    """The routes that DO serve a non-quartet dataset, named in every
    'quartet-only' refusal's unlock: the JC69 estimator lane at register 'R3'
    (the one evidence lane serving any taxon count), a quartet of the taxa
    (subset=), and for five taxa the quintet rung's exact ML ranking."""
    return ("model='JC69' at register 'R3' (the one evidence lane serving any taxon count), a quartet of the taxa "
            "(subset=[four names])" + (", or px.quintet.adjudicate for the five-taxon exact ML ranking" if n_taxa == 5 else ""))


def _lane_word(req):
    """'exact lane' for an exact / auto request, 'lanes (exact and estimator)' when the R3 rung was asked for by name."""
    return "lanes (the exact lane and the R3 estimator rung alike) are" if req == "R3" else "exact lane is"


@dataclass(frozen=True)
class ModelSpec:
    family: str            # 'JC'|'JCR'|'K2P'|'K3ST'|'GTR'|'HKY'|'GTRG4'|'PLUGIN'
    name: str              # display name ('JC69', 'JC-SR4', 'K2P', ...)
    domain: str = None     # K2P: 'mech' (default) | 'rect' (explicit opt-in)
    #                        K3ST: 'phys' (default) | 'rect' (explicit opt-in)
    projection: str = None  # K2P: 'full' | 'gate'
    recode: str = None     # 'SR4' for JC-via-SR4-recoding
    plugin: object = None  # PlugIn instance for family 'PLUGIN'
    rates: int = None      # JCR: number of integer rate classes (ladder 1..r)
    free: tuple = ()       # zoo: substitution parameters integrated at R2
                           # ('kappa',) -- HKY85-free-kappa[-mlpi]; the
                           # 'all' marker names the full free-parameter
                           # request (refused with its cost wall by count)
    pi_mode: str = None    # HKY85-free-kappa: 'quarter' | 'ml'


class PlugIn:
    """User-owned log-likelihood on the unit cube (experimental; see README.md 'Experimental features'): fn((n,d))->(n,) floats.
    Routes to R3 (the only register allowed for arbitrary models)."""

    def __init__(self, loglik_fn, d, name="plugin", _shipped_lane=False):
        # the name goes on the certificate's model line ('plugin:<name>') and
        # the verifier resolves it to the USER lane by the SAME rule applied
        # here first (bound.plugin_name_refusal): a shipped lane's label, a
        # first word that is one, an empty or padded name is refused BY NAME
        # before any computation -- every accepted name verifies.  The
        # package's OWN R3 plug-in lanes (GTR+Gamma4, the zoo, free-kappa)
        # wrap their pinned log-likelihoods in this class under their shipped
        # labels (_shipped_lane=True: an internal keyword, their certificates
        # carry the lane's label, not 'plugin:<name>')
        if not _shipped_lane:
            from .bound import plugin_name_refusal
            why = plugin_name_refusal(name)
            if why is not None:
                raise ValueError(f"px.PlugIn(name={name!r}) refused by name: {why}")
        self.loglik_fn, self.d, self.name = loglik_fn, int(d), str(name)


def parse_model(model):
    if isinstance(model, ModelSpec):
        return model
    if isinstance(model, PlugIn):
        return ModelSpec("PLUGIN", f"plugin:{model.name}", plugin=model)
    s = str(model).strip()
    u = s.upper().replace(" ", "")
    if u in ("JC", "JC69", "JC-69"):
        return ModelSpec("JC", "JC69")
    if u in ("JC-SR4", "JC69-SR4", "JCSR4", "SR4-JC"):
        return ModelSpec("JC", "JC-SR4", recode="SR4")
    if u.startswith("JC+R"):
        rest = u[4:]
        if rest == "":
            r = 2          # default mixture size ('JC+R' == 'JC+R2')
        elif rest.isdigit() and int(rest) >= 1:
            r = int(rest)
        else:
            raise ValueError(
                f"unknown JC+R qualifier {rest!r} in {s!r}; use 'JC+R' "
                f"(two rate classes) or 'JC+R<r>' with a positive integer "
                f"rate-class count (integer ladder 1..r)")
        return ModelSpec("JCR", f"JC+R{r}", rates=r)
    if u.startswith("K3ST"):
        rest = u[4:].strip("-").split("-") if len(u) > 4 else []
        domain = "phys"
        for tok in rest:
            if tok in ("PHYS", "RECT"):
                domain = tok.lower()
            elif tok:
                raise ValueError(f"unknown K3ST qualifier {tok!r} in {s!r}; "
                                 f"use 'K3ST' (= 'K3ST-phys') or "
                                 f"'K3ST-rect'")
        # ONE canonical name per model identity (never the caller's spelling:
        # 'k3st' and 'K3ST' are one model at every door keyed on the name)
        return ModelSpec("K3ST", "K3ST" if domain == "phys" else "K3ST-rect", domain=domain)
    if u.startswith("K2P"):
        rest = u[3:].strip("-").split("-") if len(u) > 3 else []
        domain, projection = "mech", "full"
        for tok in rest:
            if tok in ("MECH", "RECT"):
                domain = tok.lower()
            elif tok == "GATE":
                projection = "gate"
            elif tok in ("FULL", "PAIR"):
                projection = "full"
            elif tok:
                raise ValueError(f"unknown K2P qualifier {tok!r} in {s!r}")
        # ONE canonical name per (domain, projection): 'K2P' (mech, full pair
        # mode), 'K2P-rect', 'K2P-gate', 'K2P-rect-gate' -- 'k2p', 'K2p-MECH',
        # 'K2P-full' all name the first
        canon = "K2P" + ("-rect" if domain == "rect" else "") + ("-gate" if projection == "gate" else "")
        return ModelSpec("K2P", canon, domain=domain, projection=projection)
    if u in ("GTR", "GTR+G", "GTR+GAMMA", "GTRG", "GTR+G4", "GTR+GAMMA4"):     # 'GTR+Gamma4' is the spec's own canonical name
        return ModelSpec("GTR", "GTR+Gamma4")
    if u in ("HKY", "HKY85", "HKY-85"):
        return ModelSpec("HKY", "HKY85")
    if u in ("HKY85-FREE-KAPPA", "HKY-FREE-KAPPA", "HKY85-FREE-KAPPA-QUARTER"):
        return ModelSpec("HKY", "HKY85-free-kappa", free=("kappa",), pi_mode="quarter")
    if u in ("HKY85-FREE-KAPPA-MLPI", "HKY-FREE-KAPPA-MLPI"):
        return ModelSpec("HKY", "HKY85-free-kappa-mlpi", free=("kappa",), pi_mode="ml")
    if u in ("HKY85-FREE", "HKY-FREE"):
        return ModelSpec("HKY", "HKY85-free", free=("kappa", "pi"))
    if u in ("GTR+G4-YANG", "GTR+GAMMA4-YANG", "GTRG4-YANG", "GTRG4YANG"):
        return ModelSpec("GTRG4", "GTR+Gamma4-Yang")
    if u in ("GTR+G4-YANG-FREE", "GTR+GAMMA4-YANG-FREE", "GTRG4-YANG-FREE", "GTRG4-FREE"):
        return ModelSpec("GTRG4", "GTR+Gamma4-Yang-free", free=("s", "pi", "alpha"))
    if u in ("GM", "GENERAL-MARKOV", "GENERALMARKOV", "BARRY-HARTIGAN"):
        return ModelSpec("GM", "GM")
    raise ValueError(
        f"unknown model {model!r}; use 'JC69', 'JC-SR4', 'JC+R[<r>]' "
        f"(integer-rate mixture, exact micro scale), 'K2P[-mech|-rect]"
        f"[-gate]', 'K3ST[-phys|-rect]' (three-substitution-type, exact "
        f"micro scale), 'GTR+G' (pinned-point lanes), 'HKY85', 'GTR+G4-Yang' "
        f"(model-zoo R3, free parameters), 'HKY85-free-kappa[-mlpi]' "
        f"(free-kappa R2 enclosure), 'GM' (general Markov, "
        f"collapsed-SMC R3), or a phyloexact.PlugIn")


# ---- ROUTE NOTES: the ONE vocabulary table the producer (this router) and the
# verifier share.  A route note names the ROUTE a request took -- which lane
# was delivered and why -- never the GRADE of the number delivered (the R3
# label, the certificate's first note, states that).  The
# verifier reads these very templates (verify imports ROUTE_NOTES and
# route_note_patterns) to recognise a route note as a statement about the
# route, so no wording here can be read as a grading claim.  Fields in braces
# are the request's numbers; nothing else varies.
R3_ROUTE_NOTE = ("R3 ESTIMATE route (float Monte Carlo): accuracy measured against exact anchors on a calibration class "
                 "(indicative, not a bound); the certificate carries its calibration record reference and its replicate "
                 "spread, and its first note is the label that states the grade")
K2P_R3_ROUTE_NOTE = ("first-class K2P rung: D4-orbit 36-class folded kernel, mech-domain cube transform; calibration key "
                     "'k2p-v2' (21 swept cases, N <= 35; re-measure beyond it)")
ROUTE_NOTES = {
    "auto_jc_gpu_pocket": ("register='auto': the exact R1 route for this data class (N={N} > the CPU cutoff {cut}, m={m} inside "
                           "the GPU envelope [{lo},{hi}]) needs a CUDA card this host does not have; the R3 ESTIMATE route is "
                           "delivered in its place (register='R1' is refused at that wall, the card named)"),
    "auto_jc_m_wall": ("register='auto': the CPU exact JC69 lane at N={N}, m={m} lies outside the measured auto envelope "
                       "(m <= {mmax} for N <= {nrow}; {wall} on the reference host class, receipt "
                       "pins/frontier_measure/JC_CPU_MEASURE.json); the R3 ESTIMATE route is delivered in its place -- pass "
                       "register='R1' or target='exact' to run the exact lane anyway"),
    "auto_jc_r2": ("auto: the exact register is outside its envelope; the stage-1 JC enclosure (register R2, two-sided) is "
                   "delivered in its place"),
    "auto_k2p_wall": ("auto: the exact K2P pair-mode lane is outside its envelope ({why}); the R3 ESTIMATE route (the K2P rung) "
                      "is delivered in its place"),
    "auto_jc_n_wall": ("register='auto': N={N} exceeds the CPU exact JC69 lane's cutoff N <= {cut} and m={m} lies outside the GPU "
                       "envelope's pocket [{lo},{hi}] (no exact register serves this data class); the R3 ESTIMATE route is "
                       "delivered in its place (register='R1' is refused by name at these walls)"),
    "auto_jc_n_wall_quintet": ("register='auto': the exact JC69 lanes are quartet lanes (n_taxa={n}); the R3 ESTIMATE route is "
                               "delivered (register='R1' is refused by name off quartets)"),
    "auto_target_enclosure": ("auto with target='enclosure': the stage-1 enclosure (register R2) was requested by name and is "
                              "delivered even where an exact register exists"),
    "auto_target_exact": ("auto with target='exact': the CPU exact JC69 lane was requested by name outside the measured auto "
                          "envelope (N={N}, m={m}; {wall} on the reference host class) and is delivered"),
}


def route_note(key, **fields):
    """The route note ``key`` with its fields filled (ROUTE_NOTES)."""
    return ROUTE_NOTES[key].format(**fields)


def route_note_patterns():
    """Regular expressions (on verify._norm_claim-normalised text) matching
    every route note this router emits, the brace fields wild -- the
    verifier excises them whole before reading a note's claim family."""
    import re
    pats = []
    for key, tmpl in list(ROUTE_NOTES.items()) + [("r3", R3_ROUTE_NOTE), ("k2p", K2P_R3_ROUTE_NOTE)]:
        norm = " ".join(tmpl.lower().replace("-", " ").replace("_", " ").split()).replace("'", " ")
        norm = " ".join(norm.split())
        esc = re.escape(norm)
        for f in ("n", "m", "cut", "lo", "hi", "mmax", "nrow"):
            esc = esc.replace(re.escape("{" + f + "}"), r"[0-9]+")
        esc = esc.replace(re.escape("{why}"), r".{1,160}?").replace(re.escape("{wall}"), r".{1,120}?")
        pats.append(esc)
    return pats


@dataclass(frozen=True)
class RouteDecision:
    register: str          # 'R0' | 'R1' | 'R2' | 'R2-one-sided' | 'R3'
    engine: str            # dispatch key for the evidence front end
    model: ModelSpec
    notes: tuple = field(default_factory=tuple)


def _pinned_staged_cost(n_b, m):
    """The pinned staged cost form (ENGINE.md / PROOF Thm 3.4 upper bound;
    cone sizes, so a gross over-estimate for sparse real supports -- used
    for REPORTING in scope-certificate reasons, not as the cutoff)."""
    def T(n):
        return (n + 1) * (n + 2) // 2
    return (T(n_b) ** 3 * T(m) ** 2 + T(n_b) ** 2 * T(m) ** 4
            + T(n_b) * T(m) ** 5 + T(m) ** 5)


def k2p_pair_feasible(N, m):
    """The K2P full pair-mode feasibility envelope, shared by the router and
    the execution-time preflight (so they can never disagree).
    Returns (ok, why)."""
    if m is None:
        return False, "m (mixed-site count) unknown"
    nb = N - m
    if N > K2P_PAIR_N_MAX:
        return False, f"N={N} > SPEC cutoff {K2P_PAIR_N_MAX}"
    if m > K2P_PAIR_M_MAX:
        return False, (f"m={m} > measured envelope {K2P_PAIR_M_MAX} "
                       f"(ENGINE.md: m >~ 13 is out; 12 is hour-scale grey)")
    if nb > K2P_PAIR_NB_MAX:
        return False, (f"N_B={nb} > measured envelope {K2P_PAIR_NB_MAX} "
                       f"(ENGINE.md: N_B >~ 25 is out)")
    return True, (f"N={N} <= {K2P_PAIR_N_MAX}, m={m} <= {K2P_PAIR_M_MAX}, "
                  f"N_B={nb} <= {K2P_PAIR_NB_MAX}")


def jcr_feasible(N, n_rates):
    """The JC+R exact-micro feasibility envelope, shared by the router and
    the execution-time preflight (so they can never disagree).  Measured on
    the validation host: inside the envelope a call completes in seconds;
    the boundary is named with its measured reason.  Returns (ok, why)."""
    r = int(n_rates)
    if r < 1:
        return False, f"r={r} is not a positive rate-class count (no exact register exists)"
    if r > JCR_R_MAX:
        return False, (f"r={r if r < 10 ** 60 else '(about %d digits)' % (int(r.bit_length() * 0.30103) + 1)} > measured envelope r <= {JCR_R_MAX} "
                       f"(the mixture-core cost is measured "
                       f"dense-cap-tracking, steepening with the rate-class "
                       f"count — ~n^8.2 at r=4; no exact register exists "
                       f"beyond r={JCR_R_MAX})")
    cap = JCR_N_MAX[r]
    if N > cap:
        return False, (f"N={N} > measured envelope N <= {cap} for r={r} "
                       f"rate classes (seconds-scale fence of the measured "
                       f"cost grid; the stretched lattice reaches "
                       f"(r*N+1)^5 per-edge points with no collapse)")
    return True, f"N={N} <= {cap}, r={r} <= {JCR_R_MAX}"


def jc_auto_envelope(N, m):
    """(inside, m_max, n_row): the CPU exact JC69 lane's measured
    register='auto' envelope at a request's (N, m) -- the row of the
    smallest grid N' >= N of JC_AUTO_ENVELOPE and whether m <= its m_max.
    N above the grid (never routed here: JC_CPU_N_MAX is the last row) and
    an unknown m (a folded-count dataset states none) read as inside: the
    exact lane's own behaviour, unchanged."""
    if m is None:
        return True, None, None
    for n_row, m_max in JC_AUTO_ENVELOPE:
        if int(N) <= n_row:
            return int(m) <= m_max, m_max, n_row
    return True, None, None


def jc_auto_wall_note(N, m):
    """The measured wall the auto note quotes for a request outside the
    envelope: the receipt's saturated cell at the request's grid row N' and
    the smallest measured m'' >= m (read through the pin layer: exactly the
    bytes the pin table verified), or the row's last measured cell when the
    ladder stopped below m."""
    import json as _json
    from .lanes._pins import read_pin_bytes as _rpb
    try:
        rec = _json.loads(_rpb("jc_cpu_measure")[1])
    except Exception as exc:                      # the pin layer's refusal is named, the route still delivered
        return f"the measured wall could not be read ({type(exc).__name__})"
    _ins, _mm, n_row = jc_auto_envelope(N, m)
    rows = [r for r in (rec.get("rows") or []) if str(r.get("case", "")).startswith("sat_") and r.get("N") == n_row]
    rows.sort(key=lambda r: r.get("m", 0))
    at_or_above = [r for r in rows if int(r.get("m", -1)) >= int(m)]
    r = at_or_above[0] if at_or_above else (rows[-1] if rows else None)
    if r is None:
        return f"no measured cell at N = {n_row}"
    where = f"the saturated (N={r['N']}, m={r['m']}) cell"
    if r.get("wall_s") is None:
        return (f"{where} did not complete within {r.get('cap_s')} s" +
                ("" if at_or_above else f" and the request's m={m} lies beyond it"))
    return (f"{where} measured {r['wall_s']} s" + ("" if at_or_above else f", the ladder's last cell below the request's m={m}: "
                                                  "the request costs more"))


def k3st_feasible(N):
    """The K3ST exact-micro feasibility envelope, shared by the router and
    the execution-time preflight (so they can never disagree).  The fence
    is read off the shipped measurement receipt (pins/frontier_measure/
    K3ST_MEASURE_n6.json), one site inside the receipt's own fence (inside
    which every measured composition completed within the receipt's
    per-call budget); the boundary is named with its reason and the
    receipt.  Returns (ok, why)."""
    N = int(N)
    if N > K3ST_N_MAX:
        # the receipt's own fence, read through the pin layer at refusal
        # time (a tampered receipt is a PinIntegrityError by name; the
        # number is never typed here): the envelope is one site inside it
        import json as _json
        from .lanes._pins import read_pin_bytes as _rpb
        rk = _json.loads(_rpb("k3st_measure")[1])        # exactly the bytes the pin layer verified
        fence = rk.get("fence_N_max")
        return False, (f"N={N} > measured envelope N <= {K3ST_N_MAX} "
                       f"(one site inside the shipped cost receipt's own "
                       f"fence_N_max = {fence}, pins/frontier_measure/"
                       f"K3ST_MEASURE_n6.json read through the pin layer: "
                       f"the packed-key site-convolution support grows by "
                       f"about an order of magnitude per added site at the "
                       f"all-distinct-class corner; supports and walls per "
                       f"composition are in the receipt)")
    return True, f"N={N} <= {K3ST_N_MAX}"
def jcr_r2_feasible(N, n_rates):
    """The JC+R enclosure-lane feasibility envelope, shared by the router
    and the lane preflight (so they can never disagree): the certified
    tensor grid n^5 * prod_j n_j (lanes.jcr_r2.grid_points) must not
    exceed JCR_R2_GRID_MAX.  Returns (ok, why)."""
    from .lanes.jcr_r2 import grid_points, grid_shape
    N, r = int(N), int(n_rates)
    if r < 1:
        return False, f"r={r} is not a positive rate-class count"
    if r > JCR_R2_R_MAX:
        # refused by name BEFORE grid_shape / grid_points build the r - 2
        # outer-stick entries; the integer itself is not printed (its digit
        # count is)
        return False, (f"r (about {int(r.bit_length() * 0.30103) + 1} digits) > JCR_R2_R_MAX = {JCR_R2_R_MAX}, "
                       f"the largest rate-class count whose smallest grid ceil((r+1)/2)^5 fits the cutoff "
                       f"JCR_R2_GRID_MAX = 76^5 (no grid witness is built above it)")
    if N < 1:
        return False, f"N={N} is not a positive site count"
    # the site count bounded BY NAME before any grid arithmetic: the smallest
    # grid at N sites is ceil((r*N+1)/2)^5 >= (N/2)^5, so an N above
    # 2 * JCR_R2_GRID_MAX ** (1/5) exceeds the cutoff at every r -- refused here
    # on the integer (its digit count printed, never the integer; a 200k-digit
    # N once reached the float formatting below and raised OverflowError)
    n_cap = 2 * int(round(JCR_R2_GRID_MAX ** 0.2)) + 2
    if N > n_cap:
        return False, (f"N (about {int(N.bit_length() * 0.30103) + 1} digits) > {n_cap}, the largest site count whose "
                       f"smallest grid ceil((N+1)/2)^5 could fit the cutoff JCR_R2_GRID_MAX = 76^5 (no grid witness is "
                       f"built above it)")
    g = grid_points(N, r)
    n, outer = grid_shape(N, r)
    desc = (f"grid ceil(({r}*{N}+1)/2)^5 = {n}^5"
            + (f" x {' x '.join(str(m) for m in outer)} (outer weight "
               f"sticks)" if outer else "")
            + f" = {g:.2e} certified points")
    if g > JCR_R2_GRID_MAX:
        return False, (f"N={N} at r={r}: {desc} > cutoff {JCR_R2_GRID_MAX:.2e} "
                       f"(= 76^5, the stage-1 grid ceiling)")
    if r == 1 and N > R2_JC_N_MAX:
        # r = 1 IS the JC69 stage-1 integral: the same N cutoff applies
        return False, (f"N={N} at r=1 (plain JC69): > the stage-1 cutoff "
                       f"N <= {R2_JC_N_MAX} (forced R2 on JC)")
    return True, f"N={N}, r={r}: {desc} <= cutoff {JCR_R2_GRID_MAX:.2e}"


def route(model, dataset_stats, register_request, capabilities, *,
          target=None):
    """Pure routing.  Returns RouteDecision | RegisterUnavailable.

    target='exact' under register='auto' asks for an EXACT register BY NAME:
    the decision is the exact lane (register R1) or a RegisterUnavailable
    naming why no exact register serves the request (the model has none;
    the request lies outside the exact lane's envelope, its wall quoted by
    the decision's own route note; the taxon count) -- never an estimate or
    an enclosure delivered in its place (_route decides; this door holds
    the hint to the outcome on EVERY route, not only the JC69 CPU lane)."""
    req = register_request or "auto"
    target = check_target(target)
    if target is not None and req != "auto":
        # a precision hint names what register 'auto' should reach for; with a
        # FORCED register the pair is either redundant (register='R1' or 'R0'
        # with 'exact', register='R2' with an enclosure word: accepted, the
        # forced register decides) or CONTRADICTORY -- refused by name, never
        # one of the two silently winning
        agrees = (target in _EXACT_TARGETS and req in ("R1", "R0")) or (target in _ENCLOSURE_TARGETS and req == "R2")
        if not agrees:
            raise ValueError(
                f"register={req!r} with target={target!r} refused by name: the pair is contradictory (target="
                f"{target!r} asks for {'an exact register (R1)' if target in _EXACT_TARGETS else 'the enclosure register (R2)'}, "
                f"register={req!r} forces another) -- pass register='auto' with the hint, or the register alone")
    decision = _route(model, dataset_stats, register_request, capabilities, target=target)
    if (req == "auto" and target in _EXACT_TARGETS and isinstance(decision, RouteDecision)
            and decision.register != "R1"):
        ms = decision.model if getattr(decision, "model", None) is not None else parse_model(model)
        st = dataset_stats
        why = "; ".join(str(n) for n in (decision.notes or ()) if str(n).startswith(("register='auto'", "auto:", "R3 ESTIMATE route", "R2 ")))
        return RegisterUnavailable(
            f"target='exact' refused by name: under register='auto' this request ({getattr(ms, 'name', model)}, "
            f"n_taxa={st.n_taxa}, N={st.N}, m={st.m}) is served by register {decision.register} (engine "
            f"{decision.engine!r}), not by an exact register -- "
            + (why if why else "no exact (R1) lane serves this model / taxon count / size")
            + ".  The hint is honoured or refused, never answered with another register",
            "drop target= to accept the register 'auto' delivers (its certificate names the route), or request the exact "
            "register by name where one exists (register='R1': JC69 / JC-SR4 quartets at any m inside N <= 150, K2P inside "
            "its pair-mode envelope, K3ST inside its fence, JC+R inside its micro envelope)")
    return decision


def _route(model, dataset_stats, register_request, capabilities, *,
           target=None):
    """The routing table proper (route() wraps it with the target='exact' law)."""
    ms = parse_model(model)
    st = dataset_stats
    caps = capabilities
    req = register_request or "auto"
    forced = req != "auto"
    target = check_target(target)
    encl = (req == "R2") or (req == "auto" and target in _ENCLOSURE_TARGETS)
    want_exact = req == "auto" and target in _EXACT_TARGETS

    if req not in ("auto", "R0", "R1", "R2", "R3"):
        return RegisterUnavailable(
            f"unknown register request {req!r}",
            "one of 'auto', 'R0', 'R1', 'R2', 'R3'")

    # ---------------- R0 (forced) ----------------
    if req == "R0":
        if st.n_taxa >= 4:
            return RouteDecision("R0", "decidability", ms, notes=(
                f"general-n stabilizer (n_taxa={st.n_taxa}): stabilizer "
                f"chain by invariant refinement + partition backtracking; "
                f"topology orbits explicit for n <= 7, the requested "
                f"topology's orbit beyond",))
        return RegisterUnavailable(
            f"R0 needs at least 4 taxa (n_taxa={st.n_taxa}): a tree on "
            f"fewer taxa has no unrooted topology to tie",
            "a dataset with four or more taxa")

    # ---------------- family JC (incl. JC-via-SR4) ----------------
    if ms.family == "JC":
        # target='enclosure' under register='auto' asks for the certified
        # enclosure BY NAME -- the same reading the JC+R family gives it: the
        # stage-1 R2 lane is delivered (or refused by name) even inside the
        # exact R1 envelope, never silently answered with a different register
        if encl and req == "auto":
            d = _r2_jc(ms, st, caps)
            if isinstance(d, RouteDecision):
                return RouteDecision(d.register, d.engine, ms, notes=tuple(d.notes) + (route_note("auto_target_enclosure"),))
            return d
        if req in ("auto", "R1"):
            if st.n_taxa == 4 and st.N <= JC_CPU_N_MAX:
                inside, m_max, n_row = jc_auto_envelope(st.N, st.m)
                if forced or inside or want_exact:
                    notes = (f"CPU exact route (K2P-engine gate mode), N={st.N} <= {JC_CPU_N_MAX}"
                             + (f"; inside the measured auto envelope (m={st.m} <= {m_max} for N <= {n_row}, receipt "
                                "pins/frontier_measure/JC_CPU_MEASURE.json)" if (inside and m_max is not None) else ""),)
                    if want_exact and not inside:
                        notes += (route_note("auto_target_exact", N=st.N, m=st.m, wall=jc_auto_wall_note(st.N, st.m)),)
                    return RouteDecision("R1", "k2p-gate", ms, notes=notes)
                # register='auto' OUTSIDE the measured auto envelope (N <= the CPU
                # cutoff but m beyond the row's m_max): the exact lane's wall there
                # is beyond the budget the envelope was measured against, so the R3
                # ESTIMATE is delivered, LABELLED R3, with the measured wall named --
                # register='R1' or target='exact' runs the exact lane anyway
                d3 = _r3(ms, st, caps)
                if isinstance(d3, RouteDecision):
                    return RouteDecision(d3.register, d3.engine, ms, notes=tuple(d3.notes) + (
                        route_note("auto_jc_m_wall", N=st.N, m=st.m, mmax=m_max, nrow=n_row,
                                   wall=jc_auto_wall_note(st.N, st.m)),))
                return d3
            if (st.n_taxa == 4 and st.m is not None
                    and GPU_M_RANGE[0] <= st.m <= GPU_M_RANGE[1]):
                if st.N > GPU_N_MAX:
                    return RegisterUnavailable(
                        f"R1 large-m JC farm walled at N={st.N} > GPU_N_MAX = "
                        f"{GPU_N_MAX} (the farm's site ceiling: its 31-bit "
                        f"prime supply at the top of the m-envelope no longer "
                        f"covers the Lemma-1 denominator; the same ceiling the "
                        f"verifier builds the Lemma-1 bound up to)",
                        f"truncate to N <= {GPU_N_MAX}, or register='R3'")
                if caps.get("torch") and caps.get("cuda"):
                    return RouteDecision("R1", "gpu-spectral", ms, notes=(
                        f"large-m JC GPU envelope: N={st.N}, m={st.m} in "
                        f"[{GPU_M_RANGE[0]},{GPU_M_RANGE[1]}]",))
                _gpu_wall = RegisterUnavailable(
                    f"R1 large-m JC requires the GPU backend: N={st.N} "
                    f"exceeds the CPU exact cutoff ({JC_CPU_N_MAX}) and "
                    f"m={st.m} is in the GPU envelope "
                    f"[{GPU_M_RANGE[0]},{GPU_M_RANGE[1]}]; probe: "
                    f"torch={bool(caps.get('torch'))}, "
                    f"cuda={bool(caps.get('cuda'))}",
                    "a granted CUDA card with torch (the phylo_gpu spectral "
                    "farm backend), or register='R3' (the estimate) / register='R2' (the "
                    "stage-1 enclosure, python-flint)")
                if forced:
                    return _gpu_wall           # a FORCED register='R1' is refused at the wall, the card named
                # register='auto' WITHOUT a card inside the GPU pocket: the same
                # documented fallback every other JC / K2P data class outside
                # the CPU exact envelope takes -- the R3 ESTIMATE, LABELLED
                # R3, with the exact route's wall said on the certificate
                # by name (N here exceeds the stage-1 enclosure's ceiling too) --
                # never a refusal telling an 'auto' caller to find a GPU while a
                # quartet one mixed column either side of the envelope delivers
                d3 = _r3(ms, st, caps)
                if isinstance(d3, RouteDecision):
                    return RouteDecision(d3.register, d3.engine, ms, notes=tuple(d3.notes) + (
                        route_note("auto_jc_gpu_pocket", N=st.N, cut=JC_CPU_N_MAX, m=st.m, lo=GPU_M_RANGE[0], hi=GPU_M_RANGE[1]),))
                return d3
            if forced:
                if st.n_taxa != 4:
                    return RegisterUnavailable(
                        f"R1 exact JC engines are quartet-scoped in this release "
                        f"(n_taxa={st.n_taxa})",
                        "a quartet dataset, or register='R3' (any scale)")
                return RegisterUnavailable(
                    f"R1 JC infeasible: N={st.N} > CPU cutoff "
                    f"{JC_CPU_N_MAX} and m={st.m} outside the GPU envelope "
                    f"[{GPU_M_RANGE[0]},{GPU_M_RANGE[1]}]",
                    f"truncate to N <= {JC_CPU_N_MAX}, or a dataset with m "
                    f"in the GPU envelope plus a CUDA card, or "
                    f"register='R3'")
            # auto, outside every R1 envelope: the stage-1 JC enclosure is a
            # two-sided enclosure register inside its own site envelope (its
            # wall follows the fifth-power node-grid law) -- never withheld
            # when python-flint is present; rule 4 (R3) only without it
            if st.n_taxa == 4 and caps.get("flint"):
                d = _r2_jc(ms, st, caps)
                if isinstance(d, RouteDecision):
                    return RouteDecision(d.register, d.engine, ms, notes=tuple(d.notes) + (route_note("auto_jc_r2"),))
            # the R3 estimate WITH the route note naming the wall, like every
            # sibling fallback (the m-envelope, the GPU pocket)
            d3 = _r3(ms, st, caps)
            if isinstance(d3, RouteDecision):
                _nw = (route_note("auto_jc_n_wall", N=st.N, cut=JC_CPU_N_MAX, m=st.m, lo=GPU_M_RANGE[0], hi=GPU_M_RANGE[1])
                       if st.n_taxa == 4 else route_note("auto_jc_n_wall_quintet", n=st.n_taxa))
                return RouteDecision(d3.register, d3.engine, ms, notes=tuple(d3.notes) + (_nw,))
            return d3
        if req == "R2":
            return _r2_jc(ms, st, caps)
        if req == "R3":
            return _r3(ms, st, caps)

    # ---------------- family JCR (JC + integer-rate mixture) ----------
    if ms.family == "JCR":
        r = ms.rates
        if st.n_taxa != 4:
            return RegisterUnavailable(
                f"the JC+R lanes (exact and enclosure) are quartet-only (n_taxa={st.n_taxa})",
                "a quartet dataset; " + off_quartet_unlock(st.n_taxa))
        # JC relabeling symmetry survives the mixture: folded 15-class
        # counts are sufficient, so no raw-count requirement here.
        if encl:
            return _r2_jcr(ms, st, caps)
        if req == "R3":
            return RegisterUnavailable(
                "R3 has no built-in JC+R likelihood",
                "supply model=phyloexact.PlugIn(loglik_fn, d) for an R3 "
                "estimate, or register='R2' (certified enclosure)")
        # auto / R1
        ok, why = jcr_feasible(st.N, r)
        if ok:
            return RouteDecision("R1", "jcr-micro", ms, notes=(
                f"exact micro engine (integer-rate mixture, ladder 1..{r}, "
                f"Dirichlet(1,..,1) weights); {why}",))
        ok2, why2 = jcr_r2_feasible(st.N, r)
        return RegisterUnavailable(
            f"JC+R exact micro engine walled: {why}",
            ("register='R2' (the certified JC+R enclosure lane; " + why2 + ")"
             if ok2 else
             "truncate to the measured envelope, lower the rate-class "
             "count") + ", or supply a plug-in loglik for R3")

    # ---------------- family K2P ----------------
    if ms.family == "K2P":
        if st.n_taxa != 4:
            return RegisterUnavailable(
                f"the K2P {_lane_word(req)} quartet-only (n_taxa={st.n_taxa})",
                "a quartet dataset; " + off_quartet_unlock(st.n_taxa))
        if not st.raw_available:
            if ms.projection == "gate":
                return RegisterUnavailable(
                    "the K2P gate projection equals JC69 on the folded counts (ts/tv-blind, Thm 4.3), but the K2P lanes "
                    "-- the gate lane included -- are entered through the raw (36-class) pattern table this dataset does "
                    "not carry; on fold counts request model='JC69', which is the same number",
                    "model='JC69' on these fold counts (the identical evidence), or provide sequences / raw ACGT pattern counts")
            return RegisterUnavailable(
                "K2P needs raw (36-class) pattern counts; folded 15-class "
                "counts lose the ts/tv distinction",
                "provide sequences or raw ACGT pattern counts")
        if encl:      # register='R2', or auto with target='enclosure'
            return RegisterUnavailable(
                "no K2P enclosure lane exists in this release (R2 covers JC69 "
                "stage-1 and, at their pinned points, GTR+Gamma4 and the "
                "zoo models HKY85 / GTR+Gamma4-Yang (label by measurement))",
                "register='R1' within the K2P envelope (drop target='enclosure'), "
                "register='auto' (exact where feasible, the R3 estimate beyond), "
                "or model JC/GTR")
        if req == "R3":
            # first-class K2P estimator rung (MODELS.md capability table):
            # D4-orbit 36-class folded kernel, mech-domain cube transform,
            # calibration key 'k2p-v2' (V16-gated).  Mech domain only.
            if ms.projection == "gate":
                return RegisterUnavailable(
                    "the K2P gate projection is the JC-projection (equals "
                    "JC69 of the folded counts, Thm 4.3); it has no "
                    "estimator of its own",
                    "model='JC69' at register='R3', or the R1 "
                    "gate-projection lane within its envelope")
            if ms.domain == "rect":
                return RegisterUnavailable(
                    "the K2P R3 estimator rung is mech-domain only (the "
                    "cube transform and the 'k2p-v2' calibration are "
                    "D-mech; the rect certification rectangle has no "
                    "graded estimator)",
                    "model='K2P' (mech) at register='R3', or the R1 rect "
                    "lane within its envelope")
            return _r3(ms, st, caps)
        # auto / R1
        if ms.projection == "gate":
            if st.N <= JC_CPU_N_MAX:
                return RouteDecision("R1", "k2p-gate-projection", ms, notes=(
                    "gate projection = JC-projection of K2P (b-marginal); "
                    "ts/tv-blind by construction",))
            return RegisterUnavailable(
                f"K2P gate-projection walled at N={st.N} (validated CPU "
                f"cutoff {JC_CPU_N_MAX}; see AMBIGUITIES.md on the SPEC's "
                f"'any-N')",
                f"truncate to N <= {JC_CPU_N_MAX}")
        ok, why = k2p_pair_feasible(st.N, st.m)
        if ok:
            notes = (f"full pair-mode, domain={ms.domain} "
                     f"(mech default; rect is explicit opt-in); {why}",)
            if ms.domain == "rect":
                notes += ("(D-rect) is the unphysical certification "
                          "rectangle: Z can be legitimately NEGATIVE there "
                          "(documented negative-evidence corner)",)
            return RouteDecision("R1", "k2p-pair", ms, notes=notes)
        if req == "auto" and ms.domain != "rect":
            # auto beyond the exact envelope: the first-class K2P estimator
            # rung (register R3, calibration key 'k2p-v2') is DELIVERED,
            # labelled R3 -- the documented fallback every front door takes;
            # only a forced register='R1' is refused at the wall.  (The rect
            # domain has no graded estimator: it stays a named refusal.)
            d = _r3(ms, st, caps)
            if isinstance(d, RouteDecision):
                return RouteDecision(d.register, d.engine, ms, notes=tuple(d.notes) + (route_note("auto_k2p_wall", why=why),))
        m = st.m if st.m is not None else st.N
        cost = _pinned_staged_cost(st.N - m, m)
        return RegisterUnavailable(
            f"K2P full pair-mode walled: {why} (pinned staged cost form "
            f"C(N_B={st.N - m}, m={m}) = {cost:.2e} madds)",
            "truncate to a shorter/mixed-poorer locus, request the "
            "gate projection (model='K2P-gate', JC-projection), or "
            "register='R3' (the first-class K2P estimator rung, "
            "calibration key 'k2p-v2')")

    # ---------------- family K3ST (three-substitution-type) -----------
    if ms.family == "K3ST":
        if encl:
            _asked = (f"target={target!r} names" if target is not None else "register='R2' names")
            return RegisterUnavailable(
                f"no K3ST enclosure lane exists in this release ({_asked} the certified stage-1 "
                "enclosure, which ships for JC69, JC+R and the zoo plug-ins only)",
                ("drop target=" if target is not None else "request register='R1' (or 'auto')") + " for the exact K3ST register "
                "(R1, inside its N envelope); no float rung ships for K3ST, so the exact lane is the only K3ST route")
        if st.n_taxa != 4:
            return RegisterUnavailable(
                f"the K3ST exact lane is quartet-only (n_taxa={st.n_taxa})",
                "a quartet dataset; " + off_quartet_unlock(st.n_taxa))
        if not st.raw_available:
            return RegisterUnavailable(
                "K3ST needs raw pattern counts (64 translation classes); "
                "folded 15-class counts lose the three substitution types "
                "and the K2P 36-class fold merges two of them",
                "provide sequences or raw ACGT pattern counts")
        if req == "R2":
            return RegisterUnavailable(
                "no K3ST enclosure lane exists (R2 covers JC stage-1 and "
                "the pinned-point v3 box path)",
                "register='R1' within the K3ST micro envelope, or model "
                "JC/GTR")
        if req == "R3":
            return RegisterUnavailable(
                "R3 has no built-in K3ST estimator (no calibration record "
                "grades one)",
                "supply model=phyloexact.PlugIn(loglik_fn, d) for an R3 "
                "estimate, or register='R1' within the micro envelope")
        ok, why = k3st_feasible(st.N)
        if ok:
            notes = (f"exact micro engine (count-basis convolution against "
                     f"the {ms.domain}-domain moment table), domain="
                     f"{ms.domain} (phys default; rect is explicit opt-in); "
                     f"{why}",)
            if ms.domain == "rect":
                notes += ("(D-rect) is the unphysical certification "
                          "rectangle: Z can be legitimately NEGATIVE there",)
            return RouteDecision("R1", "k3st-micro", ms, notes=notes)
        return RegisterUnavailable(
            f"K3ST exact micro engine walled: {why}",
            "truncate to the measured envelope, or supply a plug-in loglik "
            "for R3")

    # ---------------- family GTR ----------------
    if ms.family == "GTR":
        if st.n_taxa != 4:
            return RegisterUnavailable(
                f"the GTR lanes (R2 enclosure, R3 plug-in) are quartet-only "
                f"in this release (n_taxa={st.n_taxa})",
                "a quartet dataset; " + off_quartet_unlock(st.n_taxa))
        if not st.raw_available:
            return RegisterUnavailable(
                "GTR breaks base symmetry: folded 15-class counts are not a "
                "sufficient statistic",
                "provide sequences or raw ACGT pattern counts")
        if encl:
            if req == "R1":
                pass  # falls through to the R1 scope certificate below
            elif not caps.get("flint"):
                return RegisterUnavailable(
                    "R2 enclosures need python-flint (arb ball arithmetic); "
                    "probe: flint=False",
                    "pip install python-flint")
            else:
                return RouteDecision(
                    "R2", "gtr-r2", ms, notes=(
                        "GTR+Gamma pinned-point enclosure: the delivered "
                        "label ('R2' two-sided or 'R2-one-sided') follows "
                        "the measured lower endpoint (SPEC rule 3)",))
        if req == "R1":
            return RegisterUnavailable(
                "GTR+Gamma is not group-based: no exact (R1) register "
                "exists for it",
                "register='R2' (label by measurement) or register='R3'")
        return _r3(ms, st, caps)

    # ---------------- model zoo: HKY85 / GTR+Gamma4-Yang ----------------
    # Register declarations per MODELS.md contract point 2 (mirrored in
    # lanes.zoo.ZOO_REGISTERS): R1 scope-certified (proven-class
    # obstruction),
    # R2 live at the pinned point (lanes.zoo_r2: ML fit -> rationalized
    # point -> certified subdivision; label by measurement),
    # R3 live (plug-in loglik over the documented prior transforms).
    if ms.family in ("HKY", "GTRG4"):
        if st.n_taxa != 4:
            return RegisterUnavailable(
                f"the {ms.name} zoo lanes are quartet-only in this release "
                f"(n_taxa={st.n_taxa})",
                "a quartet dataset; " + off_quartet_unlock(st.n_taxa))
        if not st.raw_available:
            return RegisterUnavailable(
                f"{ms.name} breaks base symmetry: folded 15-class counts "
                f"are not a sufficient statistic",
                "provide sequences or raw ACGT pattern counts")
        if req == "R1":
            return RegisterUnavailable(
                f"no R1 register exists for {ms.name}: not group-based "
                f"(proven-class obstruction: irrational eigenstructure; "
                f"MODELS.md roster) -- no rationality lemma, no R1 claim",
                "register='R3' (live zoo plug-in)")
        if ms.free and ms.free != ("kappa",):
            # the full free-parameter enclosures: refused with the cost wall by count
            return RegisterUnavailable(
                f"no free-parameter R2 enclosure ships for {ms.name} "
                f"(free: {', '.join(ms.free)}): {FREE_R2_WALL[ms.family]}",
                ("model='HKY85-free-kappa' (kappa integrated, pi = 1/4) or "
                 "'HKY85-free-kappa-mlpi' (pi at the rationalized ML point) at "
                 "register='R2'; the pinned-point R2 of 'HKY85' / 'GTR+G4-Yang'; "
                 "or register='R3' on 'HKY85' / 'GTR+G4-Yang' (every parameter "
                 "integrated, float-class)"))
        if ms.free == ("kappa",):
            if req == "R3":
                return RouteDecision("R3", "r3-hky-free-kappa", ms, notes=(
                    "R3 plug-in of the SAME model the free-kappa R2 lane encloses "
                    "(kappa free under its declared prior, pi pinned by the model "
                    "name): a float-class cross-check of the enclosure, never a "
                    "bound",))
            if not encl:
                # auto: the free-kappa model exists FOR its enclosure; the
                # register is asked for by name (no silent R3 delivery)
                return RegisterUnavailable(
                    f"{ms.name} is the free-kappa ENCLOSURE model: request "
                    f"register='R2' (or target='enclosure'); register='auto' does "
                    f"not spend the R2 budget unasked",
                    "register='R2' (certified enclosure over kappa and the five "
                    "branch lengths) or register='R3' (float-class plug-in of "
                    "the same model)")
            if not caps.get("flint"):
                return RegisterUnavailable(
                    "R2 enclosures need python-flint (arb ball arithmetic); "
                    "probe: flint=False",
                    "pip install python-flint")
            return RouteDecision(
                "R2", "hky-free-kappa", ms, notes=(
                    f"free-kappa R2 for HKY85: kappa integrated under its declared "
                    f"LogNormal prior over an exact kappa tiling, the five branch "
                    f"lengths under Exp(4/3), pi pinned "
                    f"({'1/4 each' if ms.pi_mode == 'quarter' else 'the rationalized ML point'}); "
                    f"the label ('R2' two-sided or 'R2-one-sided') follows the "
                    f"measured lower endpoint of the assembled total",))
        if encl:
            if not caps.get("flint"):
                return RegisterUnavailable(
                    "R2 enclosures need python-flint (arb ball arithmetic); "
                    "probe: flint=False",
                    "pip install python-flint")
            return RouteDecision(
                "R2", "zoo-r2", ms, notes=(
                    f"pinned-point R2 for {ms.name}: the substitution "
                    f"parameters are held at ONE exact rational point recorded "
                    f"in the certificate (pinned_point; pinned_by names its "
                    f"origin: the rationalized ML fit, or the caller); the "
                    f"enclosure is over the five branch lengths; the label ('R2' "
                    f"two-sided or 'R2-one-sided') follows the measured lower endpoint",))
        return _r3(ms, st, caps)

    # ---------------- GM (general Markov, Barry-Hartigan 1987) ----------
    # Register declarations per MODELS.md contract point 2 (full text in
    # lanes/gm.py): R1 scope-certified by the 16^K latent wall, R2
    # scope-certified (no enclosure path built), R3 live (collapsed
    # annealed SMC, engine r3-gm-csmc -- the estimate_v2 IS chain is
    # HARD-REMOVED for GM: measured 3-6.4 nats low, lanes/gm.py landmine).
    if ms.family == "GM":
        if st.n_taxa != 4:
            return RegisterUnavailable(
                f"the GM lane is quartet-only in this release (n_taxa={st.n_taxa})",
                "a quartet dataset; " + off_quartet_unlock(st.n_taxa))
        if not st.raw_available:
            return RegisterUnavailable(
                "GM has NO base symmetry: neither the JC 15-fold nor the "
                "K2P D4 36-fold is a sufficient statistic (folded counts "
                "cannot feed it)",
                "provide sequences or raw ACGT pattern counts")
        # the unlock the two refusals below name: while the GM R3 route is
        # withheld in this release (lanes.gm.RELEASE_OFFERS_GM_R3) no register
        # of this package serves GM, so neither refusal points at register='R3'
        # (an unlock that would only meet the release refusal)
        from .lanes import gm as _lgm_u
        _gm_r3_unlock_r1 = ("register='R3' (collapsed-SMC lane, requires a GM calibration record)"
                            if _lgm_u.RELEASE_OFFERS_GM_R3 else
                            "none in this release (the GM R3 route is withheld; only a micro-scale exact referee "
                            "evaluation outside the package)")
        _gm_r3_unlock_r2 = ("register='R3' (float-class with seed-replicate SD), or the exact R1 referee at micro "
                            "scale (K <= 3) outside the package"
                            if _lgm_u.RELEASE_OFFERS_GM_R3 else
                            "none in this release (the GM R3 route is withheld; only the exact R1 referee at micro "
                            "scale (K <= 3) outside the package)")
        if req == "R1":
            return RegisterUnavailable(
                "no R1 GM lane ships: exact rationality is PROVEN (the "
                "GM rationality lemma) but the exact sum costs "
                "Lambda(u) = prod_s C(u_s+15,15) >= 16^K for K distinct "
                "patterns (the 16^K wall): 16^K ~ 1.1e12 "
                "at K=10 and production loci have K >= 38.  Only "
                "micro-scale exact referee evaluation is feasible, and "
                "no such lane ships",
                _gm_r3_unlock_r1)
        if encl:
            return RegisterUnavailable(
                "no R2 GM enclosure ships, and the reason is a cost wall by "
                "count (MODELS.md, GM entry, 'R2 count'): on a box that still "
                "spans the unit interval along ANY of the 63 stick axes the "
                "likelihood depends on, the interval enclosure of a site-pattern "
                "probability reading that stick carries a [0, 1] factor whose "
                "width floor only narrowing THAT axis lowers, so the certified "
                "bound cannot tighten until every such axis has been narrowed, "
                "and a partition of the unit 63-cube into boxes narrower than "
                "one half along every axis has at least 2^63 boxes (each has "
                "volume at most 2^-63).  Tensor quadrature is out by the same "
                "count (n^63 nodes).",
                _gm_r3_unlock_r2)
        # the release refusal FIRST, whatever the host carries: the GM R3
        # route is withheld in this release (lanes.gm.RELEASE_OFFERS_GM_R3), so
        # px.route and every host print the one refusal and no 'pip install
        # numba' unlock is offered for a route that would refuse anyway
        from .lanes import gm as _lgm_r
        if not _lgm_r.RELEASE_OFFERS_GM_R3:
            return _lgm_r.release_unavailable()
        if not caps.get("numba"):
            return RegisterUnavailable(
                "the GM collapsed-SMC kernel is numba-compiled and the "
                "calibration graded THAT path; no ungraded pure-python "
                "fallback exists (register law: no silent estimator "
                "substitution); probe: numba=False",
                "pip install numba")
        return _r3(ms, st, caps)

    # ---------------- plug-in ----------------
    if ms.family == "PLUGIN":
        if req in ("R1", "R2"):
            return RegisterUnavailable(
                f"plug-in models are float-class: only R3 applies "
                f"(requested {req})",
                "register='R3' (or use a built-in model for R1/R2)")
        return _r3(ms, st, caps)

    return RegisterUnavailable(f"unroutable model family {ms.family!r}",
                               "one of JC / K2P / GTR / PlugIn")


def _r2_jcr(ms, st, caps):
    """JC+R R2: the certified enclosure lane (lanes.jcr_r2), any r >= 1
    inside the grid envelope; label by measurement."""
    if not caps.get("flint"):
        return RegisterUnavailable(
            "R2 enclosures need python-flint (arb ball arithmetic); "
            "probe: flint=False",
            "pip install python-flint")
    ok, why = jcr_r2_feasible(st.N, ms.rates)
    if not ok:
        return RegisterUnavailable(
            f"JC+R enclosure lane walled: {why}",
            "truncate the window or lower the rate-class count")
    return RouteDecision("R2", "jcr-r2", ms, notes=(
        f"JC+R enclosure lane: tensor-GL over the branch cube x exact "
        f"weight integral (polynomial integrand, exact quadrature "
        f"identity, arb balls); the label ('R2' two-sided or "
        f"'R2-one-sided') follows the measured lower endpoint; {why}",))


def _r2_jc(ms, st, caps):
    if st.n_taxa != 4:
        return RegisterUnavailable(
            f"R2 stage-1 is the quartet tensor-GL lane (n_taxa={st.n_taxa})",
            "a quartet dataset")
    if not caps.get("flint"):
        return RegisterUnavailable(
            "R2 enclosures need python-flint (arb ball arithmetic); "
            "probe: flint=False",
            "pip install python-flint")
    if st.N > R2_JC_N_MAX:
        return RegisterUnavailable(
            f"R2 stage-1 walled: N={st.N} needs ceil((N+1)/2)^5 = "
            f"{(((st.N + 2) // 2)) ** 5:.2e} certified grid points "
            f"(cutoff N <= {R2_JC_N_MAX})",
            f"truncate to N <= {R2_JC_N_MAX}")
    return RouteDecision("R2", "r2-jc", ms, notes=(
        "stage-1 tensor-GL: two-sided certified enclosure (polynomial "
        "integrand, exact quadrature identity)",))


def _r3(ms, st, caps):
    if not (caps.get("numpy") and caps.get("scipy")):
        return RegisterUnavailable(
            "R3 estimators need numpy+scipy; probe: "
            f"numpy={bool(caps.get('numpy'))}, scipy={bool(caps.get('scipy'))}",
            "pip install numpy scipy")
    eng = {"JC": "r3-jc", "K2P": "r3-k2p", "GTR": "r3-gtr", "HKY": "r3-hky",
           "GTRG4": "r3-gtrg4", "GM": "r3-gm-csmc",
           "PLUGIN": "r3-plugin"}[ms.family]
    notes = (R3_ROUTE_NOTE,)
    if ms.family == "K2P":
        notes += (K2P_R3_ROUTE_NOTE,)
    return RouteDecision("R3", eng, ms, notes=notes)
