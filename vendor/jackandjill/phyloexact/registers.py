"""The register ladder, the register law, and RegisterUnavailable.

  R0  DECIDABILITY    tie/stabilizer theorems -- claims about ALL methods
                      and priors (raw register: any leaf-exchangeable model;
                      folded register: base-symmetric models).
  R1  EXACT           rational numbers, zero error (group-based models).
  R2  ENCLOSURE       rigorous interval results with proof.  A stage-2
                      (adaptive subdivision) result is labeled by what it
                      closed: 'R2' when the certified lower endpoint is
                      positive within the budget, 'R2-one-sided' otherwise.
  R3  ESTIMATE        float Monte Carlo estimators whose accuracy is
                      MEASURED against R1/R2 anchors on a calibration class;
                      every estimate carries its versioned calibration
                      reference, its replicate spread and a label that says
                      graded (with the indicative error figure) or UNGRADED.

REGISTER LAW (inherited from the R3 lane, applied package-wide):
  1. R3 output is an ESTIMATE (float-class).  It NEVER feeds an exact or
     enclosure (R0/R1/R2) claim and is never called one.
  2. R3 accuracy is measured against exact/enclosure anchors, never the
     other way around; the figure is indicative, not a bound.
  3. Every result carries (register, certificate); the certificate names the
     engine/calibration and the capability snapshot it ran under.
  4. Forced registers never silently downgrade: an infeasible request raises
     RegisterUnavailable naming the measured reason (m, N, hardware) AND the
     smallest capability that would unlock it.
  5. A quantity read off several legs (a Bayes factor, a topology posterior,
     a model grade's gap, a PAIL row's delta) carries the WEAKEST register of
     its legs, whatever their order (weakest_register: the ONE helper).
"""

REGISTERS = ("R0", "R1", "R2", "R2-one-sided", "R3")

REGISTER_LAW = (
    "Register law: every number carries (register, certificate). R3 "
    "numbers are ESTIMATES (float-class) -- their accuracy measured against "
    "exact/enclosure anchors, never feeding an exact or enclosure claim. A "
    "multi-leg quantity carries the weakest register of its legs. Infeasible "
    "register requests raise RegisterUnavailable with the measured reason and "
    "the smallest unlocking capability; there are no silent fallbacks anywhere."
)

# ---- the ONE register-strength table and the ONE weakest-register helper.
# The saturated / adequacy lane registers rank with their base rungs:
# R1-saturated / R1-saturated-sup / R1-adequacy are exact (R1 strength);
# R2-adequacy is enclosure-class (R2 strength); R3-adequacy is float-class
# (R3 strength).  A larger rank is a WEAKER register.  Every producer of a
# multi-leg quantity (px.compare, px.compare_models, the topology sum, the
# PAIL row and its deltas, the model grade's gaps) and the verifier read
# this table through weakest_register / register_rank -- no second copy.
REGISTER_RANK = {"R1": 0, "R1-saturated": 0, "R1-saturated-sup": 0,
                 "R1-adequacy": 0, "R2": 1, "R2-adequacy": 1,
                 "R2-one-sided": 2, "R3": 3, "R3-adequacy": 3}


def register_rank(reg):
    """The strength rank of a register label (0 = exact ... 3 = estimate);
    KeyError for a label that is no register."""
    return REGISTER_RANK[reg]


def weakest_register(*regs):
    """The WEAKEST of the given register labels (the claim register of any
    quantity read off legs carrying them) -- order-independent; KeyError
    for a label that is no register, ValueError for no label."""
    regs = [r for r in regs if r is not None]
    if not regs:
        raise ValueError("weakest_register() needs at least one register label")
    worst = max(REGISTER_RANK[r] for r in regs)
    # among labels of the weakest rank the BASE label names the claim ('R1'
    # over 'R1-saturated', 'R3' over 'R3-adequacy'): the shortest, then the
    # alphabetically first -- a function of the SET of labels, never of their order
    return min((r for r in regs if REGISTER_RANK[r] == worst), key=lambda r: (len(r), r))


class RegisterUnavailable(Exception):
    """A register request that cannot be honored on this dataset/hardware.

    Carries the measured ``reason`` (m, N, hardware, model constraints) and
    ``unlock`` -- the smallest capability or change that would unlock the
    request.  The router *returns* instances (so the routing table is a pure,
    exhaustively testable function); ``phyloexact.evidence`` *raises* them.
    """

    def __init__(self, reason, unlock, capability=None):
        super().__init__(f"{reason} [unlock: {unlock}]")
        self.reason = reason
        self.unlock = unlock
        # the capability CLASS the refusal names (phyloexact.capability:
        # 'flint', 'fork', 'numba', 'cuda'), when the refusal is one of
        # capability rather than of the dataset or the request
        self.capability = capability

    def to_dict(self):
        return {"error": "RegisterUnavailable", "reason": self.reason,
                "unlock": self.unlock, "capability": self.capability}
