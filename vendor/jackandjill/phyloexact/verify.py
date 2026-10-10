"""px.verify_certificate — machine-check a certificate from its own fields.

    report = px.verify_certificate(cert, dataset=None, recompute="auto")
    report["ok"]          # True iff every PERFORMED check passed
    report["checks"]      # [(name, "pass"|"fail"|"skipped", info), ...]

ONE law for every register certificate: the engine identity is resolved
from the SHIPPED pin table by the recorded sha (never by path, stage,
model text or the presence of a field; an unknown sha fails by name, a
tampered local copy of the pinned file fails through the pin layer), and
every further requirement -- the lane, the EXACT model / prior labels
that lane emits, the bound, the reference, the recompute -- is derived
from that identity.  What each register's certificate permits (and what
this does):

  R1   engine identity (the K2P engine in gate / pair mode, the JC+R micro
       engine, the K3ST micro engine, the spectral farm kit's runner files
       with the kit module graph bound to its pins); the model label must
       be EXACTLY one the lane emits ('JC69', 'JC-SR4', the K2P-gate
       GATE-PROJECTION label, 'K2P (mech|rect domain)', 'JC+R (r=R ...)',
       'K3ST (phys|rect domain; ...)', 'JC69 | JC-SR4 (<runner>)') with
       that lane's prior; engine stats N bound to the usable-site count
       of the data the lane SAW (the SR4-recoded rows for a JC-SR4 label)
       and to the dataset block's N_used; the denominator-bound recheck
       from first principles; Z > 0 except on the K2P / K3ST rect
       rectangles; the farm's recorded self-gates; and -- when the
       dataset is provided and the recompute is cheap (gate mode N <=
       RECOMPUTE_N_MAX, pair mode inside the shared feasibility envelope,
       JC+R and K3ST micro modes inside their own shared envelopes; a
       farm certificate within the JC gate ceiling through the exact JC
       evaluator) -- a FULL byte-identical recomputation of the exact
       fraction through a fresh engine call.  When the full recompute is
       too expensive the report says so explicitly ("skipped") and the
       verification rests on the engine-id + bound spot checks; a farm
       certificate beyond the JC ceiling on a host without the GPU farm is
       a NAMED skip ('unverifiable on this host'), never a pass and never
       a crash (recompute=True reproduces it on a CUDA host).  A
       CONSISTENT relabel of a JC gate value as a K2P pair value (mode +
       model + prior + domain rewritten together) is refused WITH the
       dataset everywhere: inside the pair lane's feasibility envelope by
       the pair recompute, outside it by name (the front door preflights
       every pair call on that envelope, so no shipped route produces a
       pair value there) and, within the JC gate's recompute ceiling, by
       the exact JC evaluator run as the negative reference.  Documented
       limit: WITHOUT the dataset that relabel is not detectable -- both
       modes share one engine pin and the JC value satisfies the looser
       pair bound (the mixed-site count that decides the envelope needs
       the data).
  R2   engine identity (the v1 enclosure module: stage-1 or the stage-2
       v1 box path by the certificate's structure; the v3 module; the
       JC+R enclosure lane), exact endpoint arithmetic (lo = mid - rad,
       hi = mid + rad, rad >= 0, in Fraction arithmetic on the cert's own
       exact strings), the label law (register and one_sided derived from
       the certified lower endpoint), float-view consistency, the rigor
       document pin, the box path / partition identity the identity
       requires, the labels (stage 1: exactly 'JC69' or 'JC-SR4' with the
       JC prior; the JC+R lane: exactly 'JC+R (r=R ...)' with the JC+R
       prior; stage 2: the model description recomputed from the pinned
       point, who pinned it included; the free-kappa lane: the model and
       prior recomputed from the pinned pi and its mode, every kappa-box
       leg, the tiling, the masses and the total re-derived), and --
       dataset permitting -- containment of an independently recomputed
       exact value wherever an exact reference exists: stage 1 (the JC69
       value on the SR4-recoded rows for a JC-SR4 label), a zoo point
       pinned AT the JC point, and a JC+R enclosure inside the exact JC+R
       micro envelope (through the pinned micro engine; skipped BY NAME
       outside it; recompute=True forces it only inside the receipted
       corner cells JCR_MICRO_FORCE_N_MAX / JCR_MICRO_FORCE_LATTICE_MAX).
       The stage-2 v1 box path has no exact reference away from the JC
       point: its structure (node_count.leaves on the pinned engine's own
       round lattice and inside the ONE leaf ceiling the front door
       shares, budget_minutes, prec_bits, a pinned_point block bound to
       the pinned module's own GTR point or the zoo's form -- an HKY
       s-vector DERIVED from kappa and bound) is checked in every mode,
       its value is the NAMED skip 'UNVERIFIED in this mode: the v1
       box-path value is re-run only under recompute=True' under
       recompute='auto' (strict refuses it), and recompute=True
       REPRODUCES the pinned engine's deterministic state at the
       certificate's own round count (the leaf witness; the clock and
       the budget field never read; the cost capped by
       R2_V1_RERUN_LEAVES_MAX) and compares the whole enclosure endpoint
       for endpoint EXACTLY (tolerance 0), BOTH endpoints whether or not
       the certificate is one-sided, with the register bound to the
       re-run's own lower endpoint -- as every enclosure re-run inside
       the verifier does (the stage-1 JC lane, the JC+R lane, the
       sixteen legs of an R2-adequacy compound).
  R3   engine identity (the estimator package's front end with its
       value-determining modules bound to their pins; the GM lane's own
       module); the model label must be EXACTLY one the R3 lanes emit and
       names the lane (JC / K2P / the GTR+Gamma4 plug-in / the zoo
       plug-ins / the free-kappa model's plug-in with its pinned pi / GM /
       a user 'plugin:<name>'); the calibration table: the LANE's shipped
       table opened through the pin layer only (the pin table's sha the
       authority; a table edited on disk refuses by name), the
       certificate's recorded calibration sha bound to the PIN TABLE's
       sha for that table (never to a file the certificate itself
       locates), its recorded path re-anchored to the pin's relpath, and
       its id, summary and tolerances against that table -- GM ships no
       table, so a GM certificate's calibration is never bound (a named
       failure; the lane's $PHYLOEXACT_GM_CALIBRATION unlock is a
       producer mechanism the verifier never reads); the embedded
       estimator record bound field by field
       to the certificate (point, seed, budget, mode, n_evals, calibration
       version, the estimator's model name and plug-in flag, the prior
       tag); the prior string bound to the lane or, with prior_parameters
       (a caller's BetaPrior on the JC / K2P lanes), recomputed from the
       exact parameters; plus (dataset provided, budget <=
       RECOMPUTE_BUDGET_MAX or recompute=True) bit-reproduction of the
       point from the cert's own budget / seed / mode / prior through the
       SAME shipped lane -- JC, K2P, the GTR+Gamma4 plug-in, both zoo
       plug-ins and the free-kappa plug-in are deterministic and ARE
       reproduced; NOT GM: its point route is refused by name in this
       release (GM_POINT_REFUSAL, every mode; strict refuses the
       certificate).  Documented limit: a user plug-in has no
       shipped lane, so the verifier can only refuse a JC run relabelled
       as it at the RECORDED budget + seed + mode; the point itself stands
       unreproduced, by name.
  R0   engine identity (the general-n stabilizer lane's own module pin,
       with the pinned S_4 / S_5 decidability engine's identity beside it
       as the cross-check engine); the group from its own fields
       (generators -> Schreier-Sims closure order == the claimed order ==
       the chain-orbit product, the chain itself recomputed; listed
       elements == the closure; the subgroup chain raw <= folded_k2p <=
       folded bound to the certificate's chain fields), every listed
       orbit re-closed under the generators (an orbit that is not an
       orbit fails), the orbit-stabilizer identity checked as arithmetic
       on every row and |Stab_G(T)| recounted over the group enumerated
       from the generators (up to GROUP_ENUM_MAX, a named skip beyond),
       forced pairs == within-orbit pairs (a pair across orbits fails),
       the requested orbit re-closed or its refusal's lower bound
       recomputed, the forced-tie witness in the group carrying A to B
       under a register the compared model admits, every label (model,
       prior, base group, register statement, invariant description,
       action convention, refusal / identity texts) EXACTLY the lane's;
       and -- dataset permitting -- every generator and the witness
       re-checked to fix the counts, the invariant classes recomputed,
       the stabilizer recomputed by brute force over S_n (n <= 6) or by
       a fresh search (n >= 7), and the pinned S_4 / S_5 engine re-run
       (n = 4, 5).  search_nodes / wall_seconds named as unverified.
  all  dataset_sha256 recheck (needs the dataset -- the certificate carries
       the hash, not the data), schema-field presence, capability snapshot
       presence.

Tampering with ``value.num``/``value.den``, ``enclosure.Z_lo``/``Z_hi``,
stabilizer orders/ties, the calibration hash, ``dataset_sha256``, the
engine sha, the model / prior labels, the farm gates or the estimator
record is detected (gated in validate.py V9, V28, V29, V36).

  compound  certificates with ``kind == 'topology-sum'`` (from
            px.evidence(topology='all'): every embedded per-topology
            sub-certificate re-verified; exact sum and posterior identities
            in Fraction arithmetic at R1, interval sum at R2)
  compound  certificates with ``kind == 'model-comparison'`` (from
       px.compare_models): both embedded sub-certificates are verified
       recursively, then the compound's own claims are checked -- dataset/
       topology consistency across the three certificates, the
       claim-register law (the compound's register must equal the WEAKER
       sub-register; register upgrades are tampering), and the exact
       Bayes-factor arithmetic (evidence ratio + prior-volume-normalized
       BF recomputed in Fraction arithmetic from the sub-certificates' own
       num/den strings).  Tamper-gated in validate.py V11.
  compound  certificates with ``kind == 'model-grade'`` (from
       px.grade_model, the J3 misspecification meter): the model
       sub-certificate is verified recursively; each saturated
       sub-certificate is verified against its own closed form (value
       parses, logZ float view, K bookkeeping self-consistent and, with
       the dataset, BOUND to it -- n_taxa the dataset's taxon count, the
       ambient K = |ACGT|^n_taxa with the alphabet a verifier constant,
       the observed K the dataset's distinct-pattern count, N the site
       count, none read from the certificate; the declared Dirichlet
       alpha held to the lane's exactness domain and the prior string
       recomputed from it -- and, dataset permitting, a byte-identical
       recomputation of Z from the raw pattern counts at the VERIFIER's K);
       then the compound's own claims: dataset-sha linkage across the
       compound, all four sub-certificates and all three gap certificates;
       the weaker-of-two register law per gap AND at the compound claim
       (upgrades are tampering); the gap arithmetic (exact ratio
       Z_sat/Z_model recomputed in Fraction arithmetic from the sub-
       certificates' own num/den when both sides are exact -- byte-
       identical -- with the float gap a consistent VIEW; the
       exact-ratio-withheld law when either side is float-class); the
       declared-convention field; and the meter summary floats mirroring
       the gap certificates.  Tamper-gated in validate.py V9.

  compound  certificates with ``register == 'R2-adequacy'`` (kind
       'adequacy-check' from px.check_adequacy(register='R2'), gate V30):
       every embedded stage-1 leg enclosure (Z(n) and the fifteen
       Z(n+e_k)) is verified as an R2 certificate and bound to the compound
       (model, prior, topology, taxa, site counts N / N+1, one engine and
       one precision, the Gauss-Legendre exactness law 2n-1 >= N); the
       label law (R2-adequacy iff every leg is two-sided with a positive
       lower endpoint); the whole table -- ratio bounds, sum-identity
       sharpening, residuals, the sum consistency gate, the discrepancy
       backing bounds and the Gibbs floor -- recomputed in Fraction
       arithmetic from the legs' own exact endpoints (byte-identical);
       every float view checked to be an OUTWARD view of its exact bound
       (log views through an arb ball when python-flint is present, else
       skipped by name); the certified sentence verbatim; and, dataset
       permitting, the class counts and every leg's dataset hash re-derived
       from the data, and -- when cheap (N <= ADEQUACY_R2_RECOMPUTE_N_MAX,
       or recompute=True) -- the sixteen enclosures re-run and compared
       EXACTLY (tolerance 0: the lane's assembly is bit-deterministic on
       the pinned engine, so a narrower, wider or shifted leg fails by
       name with the verdict named; a ball assembled by another arb
       build differs and fails the same way -- re-emit the certificate
       on the verifying install's pinned engine, a documented limit) and
       the exact R1 values recomputed and checked to lie inside every
       certified bound.

  compound  certificates with ``kind == 'adequacy-check'`` (from
       px.check_adequacy, the J5 posterior-predictive check): the model
       family bound to the class system and the declared prior; every
       embedded evidence DIGEST bound to the pinned R1 engine (sha256 ==
       the pin authority, mode by family) with its denominator bound
       rechecked from first principles; every table row recomputed from
       the digests in Fraction arithmetic (p_k = w_k Z(n+e_k)/Z(n)), the
       sum identity as an exact identity, the discrepancy D with its
       backing ratio; with the dataset the class counts recomputed and,
       inside declared ceilings (or recompute=True), every summarized
       evidence recomputed through a fresh engine call byte-identically.
       The labeled float route ('R3-adequacy'): the lane's own module pin
       as the engine identity, the site-pattern table, unseen row,
       fold-class view and discrepancy recomputed, and the
       importance-sampling pass re-run from the recorded budget + seed.
       Documented limits: without the live recompute, a CONSISTENT swap
       of two Z(n+e_k) digests between classes of EQUAL multiplicity
       (every table row re-derived from the swapped digests) is not
       detectable -- the sum identity is permutation-invariant within a
       multiplicity class and the digests are individually well-formed;
       and on the float route above RECOMPUTE_ADEQUACY_BUDGET_MAX
       (without recompute=True) the re-run FAILS BY NAME naming the
       ceiling (the R3 point rule): a certificate integer never selects
       a skip of the decisive re-run.  The digest swap is a named skip of
       the recompute, never a pass of the value.
  compound  certificates with ``kind == 'prior-predictive'`` (from
       px.prior_predictive): the zero-site predictive pi_k = w_k Z({rep_k:
       1}) / vol, every one-site digest bound and rechecked, every
       probability and the sum identity recomputed exactly, the prior's
       total mass bound to the model, and every one-site evidence
       recomputed live (the certificate defines its own one-site data).
  compound  certificates with ``kind == 'pail-marginal'`` (from
       px.pail_evidence): every per-topology evidence leg re-verified
       (never a compound); cross-leg identity of dataset sha, taxa
       order, model and parameter prior; the uniform topology prior; the
       claim register the weakest leg; Zbar, its prior-volume-normalized
       form, winner, forced tie, margins, seed-SD diagnostics and the
       propagated error recomputed from the legs (Fractions at R1, the
       protocol's log-mean-exp on the float route; error bounds from the
       SHIPPED calibration files).
  compound  certificates with ``kind == 'pail-row'`` (from px.pail_row):
       every model's marginal block re-verified against its own embedded
       evidence legs, one dataset sha and taxa order across the models,
       the row label law, the claim-register / mixed-register law, and
       every Delta recomputed (ln, register, the exact ratio iff both
       sides are R1, the propagated error).
  All four are tamper-gated in validate.py V31.

Certificates with kind 'misspec-gap' (a standalone gap certificate from
lanes.saturated.misspec_gap) refuse BY NAME: a gap names its inputs by
logZ only and is verified inside the model-grade compound that embeds it.
Any other ``kind`` the dispatch does not name is refused by name as well.
"""
import json
import math
import os
import re
import sys
import time
from itertools import combinations
from fractions import Fraction

from .dataset import Dataset, TOPO_PERM, file_sha256, _ACGT as _DS_ACGT
from . import certs as _cx
from .router import k2p_pair_feasible
from .version import SUITE_VERSION

# ---- the certificate-format window.  A certificate names the package
# version that emitted it (suite_version); this verifier holds the same
# identity law for every version whose certificate FORMAT it can still
# read.  The table records, per verifier branch (kind, else register), the
# package version that last changed what an honest certificate of that
# branch must carry; a certificate whose suite_version predates it is
# refused BY NAME as a version gap ("re-emit"), never read as a tamper,
# and a certificate from a later package than this verifier is refused
# by name as well; a suite_version that is not a phyloexact version string
# (absent, malformed, a pre-release tag) is refused by name on EVERY
# branch, since no window can be read from it.  Branches absent from the
# table have kept the earliest format, 0.1.0 (the receipts pins/r2_measure
# and pins/jcr_r2_measure embed format-0.1.0 R2 certificates and verify on
# this verifier).  Every kind whose format changed at format 0.2.0 is
# listed, and the model-comparison compound from format 0.2.1 (its headline
# the proper-prior log Bayes factor on every compound; gate V36 holds the
# table to the package version: no entry newer than this version).  The window
# is read BEFORE the schema, dataset and identity checks (verify_certificate's
# guard order), so a genuine older certificate is refused on the gap alone:
# gate V36 holds that on shipped format-0.1.0 certificates of every listed
# kind (the legacy-format fixtures, pins/cert_format_0_1_0).  A branch shared by several engines (R2 /
# R2-one-sided) is refined by the RECORDED engine identity -- the engine
# sha resolved through the shipped pin table, never a label the
# certificate declares -- in _CERT_FORMAT_SINCE_ENGINE below.
_CERT_FORMAT_SINCE = {
    "R3": (0, 2, 2),               # the multi-start mixture estimator + the replicate block
                                   # (replicates / replicate_logZ / replicate_spread): an R3
                                   # certificate of an earlier package was produced by the
                                   # estimator since replaced and is refused by name (re-issue)
    "R0": (0, 2, 0),               # general-n stabilizer lane identity
    "adequacy-check": (0, 2, 0),   # register-law text v2 (jill-adequacy/v2)
    "prior-predictive": (0, 2, 0), # full base schema (prior, taxa, dataset_sha256,
                                   # capability_snapshot) + per-class digests
    "pail-marginal": (0, 2, 0),    # per-leg error bounds (error_nats, error_method)
    "pail-row": (0, 2, 0),         # evidence legs embedded per model (never the
                                   # pail-marginal compound) + per-model marginal block
    "model-comparison": (0, 2, 1), # comparison.log_bf_A_over_B the proper-prior log
                                   # Bayes factor on EVERY compound (the legs' prior
                                   # volumes divided out off R1/R1 too; prior_note)
    "model-grade": (0, 2, 1),      # meter.prior_normalisation: every gap's model-side
                                   # evidence the PROPER-PRIOR evidence (the leg's pinned
                                   # prior mass divided out); a grade of the previous form
                                   # carried the K2P / K3ST Lebesgue mass in its headline
}


# the certificate format of an R2 / R2-one-sided certificate is bound by
# the ENGINE that emitted it (the engine sha256 the certificate records,
# resolved through the shipped pin table -- _pin_by_sha -- never the
# certificate's own pin label or its suite_version): the JC+R enclosure
# lane's certificate changed at format 0.2.0 (engine.stats.class_sha256, the
# split digest), so a JC+R R2 certificate labelled 0.1.0 is refused on the
# version gap, whatever its label says.  The shipped R2 receipts of the
# other enclosure engines (pins/r2_measure: stage-1 JC, the v3 box path)
# kept format 0.1.0 and verify.  Gate V36 holds this on a genuine
# format-0.1.0 JC+R certificate (pins/cert_format_0_1_0/cert_0_1_0_R2_jcr_r2_lane.json,
# cut from a ladder receipt a 0.1.0-labelled package emitted).
_CERT_FORMAT_SINCE_ENGINE = {
    "jcr_r2_lane": (0, 2, 0),      # engine.stats.class_sha256 (the split digest)
    "gm_lane": (0, 2, 0),          # the GM collapsed-SMC lane's R3 certificate: its estimator is the
                                   # package's own lane module, untouched by the format-0.2.2
                                   # estimator change, so its format is read from 0.2.0 (the R3
                                   # branch's 0.2.2 entry is the certified_evidence estimator's)
}

# the package version from which an enclosure certificate's float views
# (enclosure.logZ_lo_float / logZ_hi_float, a topology sum's ln_Z_total_lo /
# _hi) are DIRECTED (phyloexact.logview): held to enclose the exact endpoints
# from then on; an earlier certificate's libm views are named, not failed
_R2_DIRECTED_VIEWS_SINCE = (0, 2, 2)

# the version grammar: 'phyloexact-X.Y.Z' with X, Y, Z ASCII decimal
# integers without leading zeros ('0' itself allowed) of at most
# SUITE_VERSION_COMPONENT_DIGITS digits each -- str.isdigit() would admit
# non-ASCII digits and '00.02.000', neither a phyloexact version string, and
# an unbounded component once built a 5000-digit integer from a label and
# echoed the whole string into the refusal (gate V36); the ceiling is named
# in the grammar, so int() runs on at most that many digits
SUITE_VERSION_COMPONENT_DIGITS = 9
_SUITE_VERSION_RE = re.compile(r"phyloexact-(0|[1-9][0-9]{0,%d})\.(0|[1-9][0-9]{0,%d})\.(0|[1-9][0-9]{0,%d})\Z"
                               % ((SUITE_VERSION_COMPONENT_DIGITS - 1,) * 3))


def _text_view(v, keep=48):
    """A BOUNDED text view of a certificate label for a refusal row: the
    string's first ``keep`` characters and its length when longer -- a
    refusal row once carried a five-thousand-character version label."""
    t = repr(v)
    return t if len(t) <= keep else f"{t[:keep]}... ({len(t)} characters)"


def _suite_version_tuple(s):
    """'phyloexact-X.Y.Z' (ASCII decimal integers, no leading zeros) ->
    (X, Y, Z); None for anything else."""
    if not isinstance(s, str):
        return None
    m = _SUITE_VERSION_RE.fullmatch(s)
    if m is None:
        return None
    return tuple(int(x) for x in m.groups())


def _format_branch(cert):
    """The (branch name, format-since version) the window reads for a
    certificate: the kind or register, refined for the R2 registers by the
    RECORDED engine identity (the engine sha resolved through the shipped
    pin table; a sha the table lacks refines nothing here and fails by name
    at the identity check).  Never read from a label the certificate
    declares (its pin name, its suite_version)."""
    branch = cert.get("kind") or cert.get("register")
    since = _CERT_FORMAT_SINCE.get(branch, (0, 1, 0))
    if cert.get("kind") is None and branch in ("R2", "R2-one-sided", "R3"):
        engine = cert.get("engine")
        sha = engine.get("sha256") if isinstance(engine, dict) else None
        key, _sup = _pin_key_of_sha(sha)
        if key in _CERT_FORMAT_SINCE_ENGINE:
            branch = f"{branch} (engine identity {key})"
            # an R2 engine's own format change RAISES the register's floor; the GM
            # lane's R3 certificate keeps ITS floor (the R3 entry belongs to the
            # certified_evidence estimator, a different engine identity)
            since = (_CERT_FORMAT_SINCE_ENGINE[key] if key == "gm_lane"
                     else max(since, _CERT_FORMAT_SINCE_ENGINE[key]))
    return branch, since


def _legs_outside_window(legs):
    """The tags of the embedded legs whose OWN format predates this verifier's
    window for their branch (_format_branch: e.g. an R3 point of an earlier
    format -- the estimator changed at format 0.2.2).  Such a leg is refused BY
    NAME on its window row inside its own report (carried up to the
    compound's aggregate row); a compound row that would READ the leg's
    grading -- its error bound indexed by a calibration table this package
    no longer grades from, its label -- is then not a value comparison but
    the window's informational row (the compound is a re-emission case)."""
    out = []
    for t, leg in legs.items():
        if not isinstance(leg, dict):
            continue
        got = _suite_version_tuple(leg.get("suite_version"))
        _b, since = _format_branch(leg)
        if got is None or got < since:
            out.append(t)
    return out


def _window_informational_row(rep, tags, what):
    """The ONE informational row a compound carries in place of the rows that
    would read the grading of legs outside their format window."""
    rep.add(f"{what} NOT compared: the embedded leg(s) {sorted(tags)} predate this verifier's format window for "
            "their branch (an earlier package's R3 point: the estimator and the calibration record it was graded "
            "from changed since), so their error bounds and grading claims index a table this package no longer "
            "grades from -- each leg is refused BY NAME on its own window row (carried on its aggregate row above); "
            "re-emit the compound with the current package", "skipped",
            {"legs_outside_window": sorted(tags)}, kind="skip", informational=True)


def _version_window(cert, rep):
    """Named refusal of a certificate outside this verifier's format
    window; True when the certificate is inside it."""
    branch, since = _format_branch(cert)
    sv = cert.get("suite_version")
    got = _suite_version_tuple(sv)
    mine = _suite_version_tuple(SUITE_VERSION)
    since_s = "phyloexact-" + ".".join(str(x) for x in since)
    if got is None:
        # no window can be read from a non-version string: refused BY NAME
        # on every branch (an absent, malformed or pre-release suite_version,
        # a non-ASCII digit, a leading zero, a component beyond the grammar's
        # digit ceiling is never 'inside the window'); the label is echoed
        # BOUNDED (_text_view), never whole
        rep.add("certificate suite_version inside this verifier's format window", "fail",
                f"certificate suite_version {_text_view(sv)} is not a phyloexact version string "
                f"('phyloexact-X.Y.Z', ASCII decimal integers without leading zeros, at most "
                f"{SUITE_VERSION_COMPONENT_DIGITS} digits each); the "
                f"{branch} certificate format is read from {since_s} "
                f"on (this verifier: {SUITE_VERSION}) and no window can be read from it; "
                f"re-emit the certificate with the current package", kind="structure")
        return False
    if got < since:
        rep.add("certificate suite_version inside this verifier's format window", "fail",
                f"certificate suite_version {_text_view(sv)} predates this verifier ({SUITE_VERSION}): "
                f"the {branch} certificate format changed in {since_s}; re-emit the "
                f"certificate with the current package", kind="refusal")
        return False
    if got > mine:
        rep.add("certificate suite_version inside this verifier's format window", "fail",
                f"certificate suite_version {_text_view(sv)} was issued by a later package than this "
                f"verifier ({SUITE_VERSION}): upgrade the verifier", kind="refusal")
        return False
    rep.add("certificate suite_version inside this verifier's format window", "pass", kind="refusal")
    return True

RECOMPUTE_N_MAX = 40          # JC gate recompute ceiling (seconds-scale)
RECOMPUTE_BUDGET_MAX = 300000  # R3 point re-run ceiling
ADEQUACY_R2_RECOMPUTE_N_MAX = 12   # sixteen enclosures + sixteen exact
#                                    evidences re-run by default up to here
#                                    (seconds-scale); recompute=True forces
#                                    the enclosures at any stage-1 N and the
#                                    exact legs up to RECOMPUTE_N_MAX
ADEQUACY_R2_RECOMPUTE_PROCS = 8
# EVERY enclosure re-run inside the verifier -- the stage-1 JC lane, the JC+R
# enclosure lane, the sixteen legs of an R2-adequacy compound and the
# stage-2 v1 box path -- is compared with the certified enclosure EXACTLY
# (tolerance 0, _enclosures_agree): the lanes' assembly is bit-deterministic
# (the same exact rationals at every process count and on every repetition;
# gate V9 holds it for the stage-1 and v1 lanes, V32 for JC+R, V30 for the
# adequacy legs), so no slack a certificate can hide in exists -- a
# tolerance of rad_rerun / 2^8 once let a one-sided enclosure claim a
# positive lower bound up to hi / 512 that no run of the lane certified --
# and the REGISTER of every re-run enclosure is bound to the re-run's own
# lower endpoint (lo_rerun <= 0: an upper bound only), never to the
# certificate's Z_lo
JCR_R2_RECOMPUTE_GRID_MAX = 10 ** 6   # JC+R enclosure re-run ceiling inside the
#                                       verifier (certified grid points; seconds-
#                                       scale at JCR_R2_RECOMPUTE_PROCS; recompute=True
#                                       forces the re-run at any grid the lane serves)
JCR_R2_RECOMPUTE_PROCS = 8
from .router import R2_PREC_BITS_MAX, R3_BUDGET_MAX, R2_V1_LEAVES_MAX, R0_N_TAXA_MAX
from .router import JC_CPU_N_MAX, K2P_PAIR_N_MAX, GPU_N_MAX, JCR_R_MAX
# the a-priori denominator bound of an R1 lane (lcm(1..N+1)^5 * 256^N and
# its pair / K3ST / JC+R forms) grows with the certificate's OWN site count,
# so it is built ONLY inside the lane's ONE front-door ceiling -- the same
# constant the router refuses beyond, applied BEFORE any lcm or factorial
# runs (_r1_bound_envelope): router.JC_CPU_N_MAX for the gate lanes (JC69,
# JC-SR4, the K2P gate projection: the CPU exact route serves them up to
# it), router.K2P_PAIR_N_MAX for the K2P pair lane, router.k3st_feasible for
# K3ST, router.GPU_N_MAX for the spectral farm kit (the farm's own 31-bit
# prime supply at the top of its m-envelope), router.jcr_feasible or a
# receipted corner cell for JC+R; and with the dataset only at the
# dataset's own N.  Beyond the ceiling the bound step is refused BY NAME
# in every recompute mode, with or without the dataset -- never a cost one
# certificate integer sets.  The same ceilings bound the digest battery of
# the adequacy kinds (_digest_battery: the gate lane's for JC, the pair
# lane's for K2P), whose digests carry their own site counts.
JCR_R2_RECOMPUTE_PREC_MAX = R2_PREC_BITS_MAX   # the precision ceiling of EVERY enclosure
#                                       re-run inside the verifier (the JC+R lane, the
#                                       stage-1 JC lane, the sixteen legs of an R2-adequacy
#                                       compound): ONE constant, router.R2_PREC_BITS_MAX,
#                                       the same the front door refuses above by name -- so
#                                       an honest certificate the front door emitted is
#                                       always re-run at its own prec_bits, and a
#                                       certificate whose prec_bits lies above it is REFUSED
#                                       BY NAME on the value recompute (recompute='auto' and
#                                       recompute=True alike); one certificate integer never
#                                       sets the verifier's re-run cost
RECOMPUTE_BUDGET_FORCE_MAX = R3_BUDGET_MAX     # recompute=True reproduces an R3 point / an
#                                       R3-adequacy importance-sampling pass at its
#                                       recorded budget only up to this ceiling -- ONE
#                                       constant, router.R3_BUDGET_MAX, the same the front
#                                       door refuses above by name; above it the re-run is
#                                       refused BY NAME in every mode
STAGE1_R2_RECOMPUTE_N_MAX = 150       # recompute=True re-runs the stage-1 JC enclosure
#                                       (lanes.r2.jc_enclosure at the certificate's
#                                       prec_bits) at any N the lane serves, up to the
#                                       lane's own front-door ceiling (router.R2_JC_N_MAX;
#                                       gate V9 asserts the equality) -- named here, never
#                                       a cost field the certificate carries
CERT_RATIONAL_DIGITS_MAX = _cx.CERT_RATIONAL_DIGITS_MAX   # == certs.CERT_RATIONAL_DIGITS_MAX, the ONE digit
#                                       ceiling the producers share: the guarded parser of certificate rationals
#                                       (_cert_fraction): a numerator or denominator
#                                       string above this many digits, or any exponent /
#                                       float notation ('1e30000000', '1.5'), is refused
#                                       BY NAME -- Fraction('1e30000000') once cost the
#                                       verifier minutes on a ten-character string
JCR_R2_PREC_BITS_MAX = 2 ** 16          # the ceiling of prec_bits the structural floor
#                                       check reads (2**prec_bits is built exactly): a
#                                       larger prec_bits fails by name, never an
#                                       unbounded integer
FREE_R2_MASS_PREC_MAX = 4096          # the ceiling of the recorded mass_prec_bits at
#                                       which the free-kappa prior masses are recomputed
#                                       (arb): above it the mass recompute is refused by
#                                       name, never run at a precision a certificate sets
EXACT_Z_ORACLE_WORK_MAX = 1 << 20     # the ONE work ceiling of the free-kappa exact oracle
#                                       under recompute=True: kappa-boxes x 16^N internal-
#                                       state assignments (the oracle evaluates Z(kappa) in
#                                       EVERY kappa-box; the box count is the certificate's,
#                                       so without this ceiling a certificate's box list
#                                       would set the verifier's cost) -- beyond it the
#                                       oracle row is a NAMED skip (strict refuses), never
#                                       an evaluation
JCR_MICRO_FORCE_LATTICE_MAX = 10 ** 7   # recompute=True forces the exact JC+R
#                                         micro engine beyond its measured envelope
#                                         only up to this many stretched-lattice
#                                         points (rN+1)^5 -- the r-bound at each N;
#                                         the N-bound is JCR_MICRO_FORCE_N_MAX.  Both
#                                         ceilings are bound to the SHIPPED record
#                                         pins/jcr_micro_force/JCR_MICRO_FORCE_CEILING.json
#                                         (pin key jcr_micro_force_ceiling, sha-bound by
#                                         the pin table; gate V32 holds the constants to
#                                         it and the admitted corner cells to its cells):
#                                         the engine's cost was measured cell by cell at
#                                         the ceiling lattice and recorded there, and no
#                                         record exists beyond either bound; above them
#                                         the forced reference is the lane re-run,
#                                         stated by name
JCR_MICRO_FORCE_R_MAX = max(r for r in range(1, 10 ** 4) if (r + 1) ** 5 <= JCR_MICRO_FORCE_LATTICE_MAX)
#   the largest rate-class count ANY receipted corner cell admits (the
#   lattice (rN+1)^5 at N = 1), DERIVED from the lattice ceiling: a
#   certificate's r above it is refused BY NAME before the lattice is built
#   or the integer is formatted (a 10^6-digit r once cost the verifier the
#   power (rN+1)^5 and a report row carrying the integer)
JCR_MICRO_FORCE_N_MAX = 6               # the forced exact JC+R micro engine's cost is
#                                         N-DRIVEN (the recorded corner cells at one
#                                         fixed lattice show the wall rising steeply
#                                         with the site count), so recompute=True forces
#                                         the micro engine only for N up to this ceiling
#                                         AND (rN+1)^5 inside the lattice cap, r as the
#                                         certificate records it; every admitted (N, r)
#                                         lies inside a recorded corner cell (N=1..6 at
#                                         the largest r the lattice cap admits; the
#                                         record named above); above either bound the
#                                         forced reference is the lane re-run, stated
#                                         by name
R2_V1_RERUN_LEAVES_MAX = R2_V1_LEAVES_MAX   # recompute=True REPRODUCES a stage-2 v1
#                                         box-path enclosure (lanes.r2.gtr_enclosure /
#                                         lanes.zoo_r2.zoo_enclosure on box_path 'v1'): the
#                                         pinned engine's round sequence is deterministic
#                                         (a heap keyed on the box radii and ids, batches
#                                         split in key order; the clock only stops it), so
#                                         the verifier re-runs it at the certificate's
#                                         pinned point and dataset to the certificate's
#                                         OWN round count -- node_count.leaves on the
#                                         engine's round lattice init_cells^5 + rounds *
#                                         batch, a structural witness recomputed in every
#                                         mode -- and compares the whole enclosure
#                                         endpoint for endpoint EXACTLY (the reproduction
#                                         is bit-deterministic: tolerance 0), with the
#                                         register bound to the re-run's own lower
#                                         endpoint.  ONE ceiling on the
#                                         leaf count, router.R2_V1_LEAVES_MAX, the same
#                                         the front door's v1 lane stops refining at
#                                         (gate V9 asserts the equality): a certificate
#                                         above it names a run no shipped route makes and
#                                         is refused BY NAME in every mode, so no
#                                         certificate field sets the re-run's cost above
#                                         the ceiling.  The leaf witness selects the point
#                                         of reproduction and nothing else: the engine's
#                                         state at that round must be reproduced exactly,
#                                         so no leaf count loosens the check, and a
#                                         budget field (budget_minutes: a clock the lane
#                                         records) is never a strength the verifier reads
R2_V1_RERUN_PROCS = JCR_R2_RECOMPUTE_PROCS   # the verifier's process count for the v1
#                                         reproduction (the engine's values are
#                                         independent of it: only the chunking changes)

_SCHEMA = ("register", "model", "prior", "dataset_sha256", "taxa",
           "topology", "suite_version", "capability_snapshot",
           "wall_seconds")
# the exception classes a malformed certificate CONTENT can raise inside a
# verifier (field access on the wrong type, a missing key, a cast of a
# string); verify_certificate turns them into one named failure
from .dataset import AlphabetError as _AlphabetError   # noqa: E402  (the alphabet law's refusal: named, never structural)
_STRUCTURAL_ERRORS = (AttributeError, KeyError, TypeError, ValueError, IndexError,
                      OverflowError, ZeroDivisionError, RecursionError)

# the report's per-row size law (applied at the sink, _Report.add): a row's
# info at most ROW_INFO_BYTES_MAX bytes as JSON, its title at most
# ROW_TITLE_CHARS_MAX characters -- whatever the certificate carries
ROW_INFO_BYTES_MAX = 3000
ROW_TITLE_CHARS_MAX = 1500

# the TYPE the base schema names for every field the verifier reads (gate
# V9 / V36): a wrongly typed field fails the schema check BY NAME with or
# without a dataset -- presence alone admitted taxa=5, capability_snapshot
# 'x', wall_seconds 'x' (SPEC 'Declared limits')
_SCHEMA_TYPES = {
    "register": "str",
    "model": "str",
    "prior": "str, or a dict (a structured prior block: the zoo's pinned prior, a compound's per-model labels)",
    "dataset_sha256": "sha256 hex string or null (a zero-site certificate)",
    "taxa": "non-empty list of str, or null on a zero-site prior predictive",
    "topology": "str, or null on an R0 decidability certificate (every topology)",
    "suite_version": "str",
    "capability_snapshot": "dict",
    "wall_seconds": "finite non-negative real (never a bool)",
}


def _schema_type_ok(key, v, cert=None):
    cert = cert or {}
    if key in ("register", "model", "suite_version"):
        return isinstance(v, str)
    if key == "prior":
        return isinstance(v, (str, dict))
    if key == "topology":
        return isinstance(v, str) or (v is None and cert.get("register") == "R0" and cert.get("kind") is None)
    if key == "dataset_sha256":
        return v is None or (isinstance(v, str) and re.fullmatch(r"[0-9a-f]{64}", v) is not None)
    if key == "taxa":
        if v is None:
            return cert.get("kind") == "prior-predictive"
        return isinstance(v, list) and bool(v) and all(isinstance(t, str) for t in v)
    if key == "capability_snapshot":
        return isinstance(v, dict)
    if key == "wall_seconds":
        if not isinstance(v, (int, float)) or isinstance(v, bool):
            return False
        try:
            fv = float(v)
        except OverflowError:
            # an integer beyond float range is not a finite real the schema
            # names: refused BY NAME on the field, never as an exception
            return False
        return math.isfinite(fv) and fv >= 0
    return True


_QUARTET_KEYS = ("12|34", "13|24", "14|23")


def _lane_arity(rep, cert, lane_desc, general_n=False):
    """The arity DERIVED from the lane the verifier RESOLVED (the engine
    identity and the exact label), never from the certificate's own
    topology field: every R1 / R2 lane this package ships, and every R3
    lane but the JC69 estimator's, is a quartet lane (five branch variables
    over four taxa), so its certificate must name one of the three quartet
    split keys AND exactly four taxa -- read with or without a dataset.  A
    quartet certificate relabelled to a non-key topology ('xx', '1234', a
    quintet label) with five taxa carries no split key the label-keyed
    arity check (_topology_arity) can read, and once verified without the
    dataset; the lane fixes the arity, so it fails here BY NAME.
    ``general_n`` (the JC69 R3 estimator lane, which serves any taxon
    count): the topology must be the CANONICAL key of a fully resolved
    unrooted tree on exactly the listed taxa -- a quartet split key over
    four taxa, the quintet key 'ab|cd|m' over five, the canonical Newick
    (lanes.r0_general.topology_key) beyond -- parsed and re-canonicalised
    here, so a non-canonical or unresolved label fails by name.  Returns
    True when the arity holds."""
    topo = cert.get("topology")
    taxa = cert.get("taxa")
    if general_n and isinstance(taxa, list) and len(taxa) >= 5 and isinstance(topo, str):
        from .lanes import r0_general as _G
        try:
            _T = _G.parse_topology(topo, len(taxa), list(taxa))
            canon = _G.topology_key(_T, len(taxa), list(taxa))
            good = (canon == topo) and len(set(taxa)) == len(taxa)
            info = None if good else {"topology": _text_view(topo, 40), "canonical": _text_view(canon, 40), "n_taxa": len(taxa)}
        except Exception as exc:
            if _is_resource_exhaustion(exc):
                raise
            good, info = False, {"topology": _text_view(topo, 40), "n_taxa": len(taxa), "why": f"{type(exc).__name__}: {str(exc)[:100]}"}
        rep.add("general-n arity derived from the resolved lane: the JC69 R3 estimator lane (%s) serves any taxon "
                "count on ONE unrooted binary topology, so the topology must be the CANONICAL key of a fully resolved tree on "
                "exactly the listed taxa (the quintet key 'ab|cd|m' over five taxa, the canonical Newick beyond; "
                "parsed and re-canonicalised here) -- read with or without a dataset" % lane_desc,
                "pass" if good else "fail", info, kind="value")
        return good
    okt = topo in _QUARTET_KEYS
    oka = isinstance(taxa, list) and len(taxa) == 4
    good = okt and oka
    rep.add("arity derived from the resolved lane: a quartet lane (%s) serves the three quartet split keys "
            "only, so the topology must be one of '12|34' | '13|24' | '14|23' and the taxa list must name "
            "exactly four taxa -- read with or without a dataset, never keyed on the certificate's own "
            "topology field" % lane_desc, "pass" if good else "fail",
            None if good else {"topology": _text_view(topo, 24), "n_taxa": (len(taxa) if isinstance(taxa, list) else None),
                               "lane": lane_desc, "quartet_keys": list(_QUARTET_KEYS)}, kind="value")
    return good


def _topology_arity(topo):
    """The taxa count a topology label names, READ FROM THE LABEL'S GRAMMAR:
    a quartet split key ('12|34', '13|24', '14|23') names exactly four
    taxa (the split is read in taxa order).  None when the label's
    grammar names no count here (a compound's summary label, an R0
    decidability certificate's null topology): those branches bind the
    taxa list elsewhere (the compound legs, the R0 n_taxa recount)."""
    return 4 if topo in TOPO_PERM else None
# the compound kinds verify_certificate dispatches to (gate V25 holds the
# SPEC's marked lists to this dispatch)
_KINDS = ("model-grade", "model-comparison", "topology-sum",
          "adequacy-check", "prior-predictive", "pail-marginal", "pail-row")


_QUALNAMES = {}


def _code_qualname(code):
    """The qualified name of a code object, the form ``emit`` records: the
    interpreter's own ``co_qualname`` where it carries one (CPython >= 3.11)
    and otherwise the same name read from this module's function and class
    objects (a plain function's 'name', a method's 'Class.method', a nested
    function's 'outer.<locals>.inner') -- the package's declared floor is
    Python 3.10, whose code objects carry ``co_name`` only.  A code object
    this module does not own falls back to its ``co_name``."""
    q = getattr(code, "co_qualname", None)
    if q is not None:
        return q
    if not _QUALNAMES:
        import types

        def walk(c, qual):
            _QUALNAMES.setdefault(c, qual)
            for k in c.co_consts:
                if isinstance(k, types.CodeType):
                    walk(k, f"{qual}.<locals>.{k.co_name}")
        for obj in list(globals().values()):
            if isinstance(obj, types.FunctionType) and obj.__module__ == __name__:
                walk(obj.__code__, obj.__qualname__)
            elif isinstance(obj, type) and obj.__module__ == __name__:
                for m in vars(obj).values():
                    f = getattr(m, "__func__", m)
                    if isinstance(f, types.FunctionType):
                        walk(f.__code__, f.__qualname__)
    return _QUALNAMES.get(code, code.co_name)


class _Report:
    """The verifier's report: one row per check.  Every emit site declares
    the row's CLASS with ``kind=`` (phyloexact.coverage: 'value' -- a
    recomputed / reproduced / recounted quantity or a binding of a
    certificate field to something the verifier derives; 'structure',
    'refusal', 'skip', 'info', 'aggregate' -- the NOT-VALUE classes), and
    the row records its emit site (``emit`` = '<function>:<line>' of the
    calling frame) so gate V37 matches every row of a report to exactly
    one enumerated site of verify.py."""

    def __init__(self):
        self.checks = []
        self.reproduced = None       # the stage-1 enclosure the verifier REPRODUCED (exact endpoints), when it ran
        # named skips INSIDE embedded legs (_leg_report): a compound's counts
        # include them, so n_skipped == 0 on a compound means no value check was
        # skipped anywhere in it (its legs included), never only at its own level
        self.leg_skipped = 0
        self.leg_skipped_informational = 0

    def add(self, name, status, info=None, kind=None, informational=False):
        """``informational=True`` (a kind='skip' row only) types a skipped
        row as INFORMATIONAL: the check is not applicable to this
        certificate's shape and no value is left unverified by it (an R3/R3
        comparison claims no exact ratio to recheck; a zero-site prior
        predictive names no dataset to rehash; the GM lane emits no
        estimator record; an R0 certificate's search counts and walls are
        summaries, not claims) -- strict=True does not refuse on it (the
        row says so).  Every other skipped row is a value NOT verified and
        strict refuses it by name."""
        f = sys._getframe(1)
        # the report's ONE per-row size law, at the sink: whatever a row's
        # emit site put in its title or info, a row never carries more than
        # ROW_INFO_BYTES_MAX of it -- an oversized info is replaced by its
        # bounded view (the site's own bounded views keep every honest row
        # far below this; the sink is the backstop for a field no site
        # thought to bound), an oversized title cut and marked
        try:
            size = len(json.dumps(info, default=str)) if info is not None else 0
        except (TypeError, ValueError, RecursionError):
            size = ROW_INFO_BYTES_MAX + 1
        if size > ROW_INFO_BYTES_MAX:
            info = {"bounded": (_bounded_view(info) if isinstance(info, (dict, list, tuple)) else _text_view(info, 240)),
                    "note": f"the row's info ({size} bytes) exceeded the report's per-row budget ROW_INFO_BYTES_MAX = "
                            f"{ROW_INFO_BYTES_MAX} and is shown as its bounded view"}
            # RE-MEASURED after the substitution: a bounded view still over the
            # budget (keys count too) falls back to a one-line text naming the
            # size and the type -- the law's bound holds whatever the content
            try:
                size2 = len(json.dumps(info, default=str))
            except (TypeError, ValueError, RecursionError):
                size2 = ROW_INFO_BYTES_MAX + 1
            if size2 > ROW_INFO_BYTES_MAX:
                info = (f"<info of {size} bytes ({type(info.get('bounded')).__name__}) exceeds the per-row budget "
                        f"ROW_INFO_BYTES_MAX = {ROW_INFO_BYTES_MAX} even as a bounded view: not printed>")
        if isinstance(name, str) and len(name) > ROW_TITLE_CHARS_MAX:
            name = name[:ROW_TITLE_CHARS_MAX] + " <title cut at the report's per-row budget>"
        self.checks.append({"check": name, "status": status,
                            **({"info": info} if info is not None else {}),
                            "kind": kind, "emit": f"{_code_qualname(f.f_code)}:{f.f_lineno}",
                            **({"informational": True} if informational else {})})

    def result(self, register, strict=False):
        if strict:
            # strict mode (verify_certificate(strict=True)): a consumer's mode
            # with NO opt-out -- every check must be PERFORMED; a named skip
            # (a value recompute beyond its envelope, a dataset not given, an
            # engine absent on this install) is a refusal BY NAME here, never
            # a silent pass of the value it did not verify.  An INFORMATIONAL
            # skip (typed at its emit site: the check is not applicable to
            # this certificate's shape, no value left unverified) is not a
            # value not verified and is not refused: the refusal text is true
            # of the object
            skipped = [c for c in self.checks if c["status"] == "skipped" and not c.get("informational")]
            if skipped:
                self.add("strict mode (strict=True): value not verified -- every check must be performed and "
                         f"{len(skipped)} check(s) were skipped by name (a value recompute beyond its envelope, a "
                         "dataset not given, an engine absent on this install); under strict=True a named skip is "
                         "a refusal, never an opt-out (an informational skip -- a check not applicable to this "
                         "certificate's shape, typed as such at its emit site -- is not counted here)", "fail",
                         {"skipped": [c["check"][:90] for c in skipped],
                          "why": [str(c.get("info"))[:140] for c in skipped]}, kind="refusal")
        performed = [c for c in self.checks if c["status"] != "skipped"]
        ok = bool(performed) and all(c["status"] == "pass"
                                     for c in performed)
        # the report's own register field is the certificate's label only
        # when it is a short string (a 200k-character label once rode the
        # report whole beside its bounded rows)
        register = register if (register is None or (isinstance(register, str) and len(register) <= 40)) else _text_view(register, 40)
        out = {"ok": ok, "register": register, "checks": self.checks,
               "n_performed": len(performed),
               "n_skipped": len(self.checks) - len(performed) + self.leg_skipped + self.leg_skipped_informational,
               "n_skipped_informational": sum(1 for c in self.checks if c["status"] == "skipped" and c.get("informational"))
                                          + self.leg_skipped_informational,
               "n_skipped_in_legs": self.leg_skipped + self.leg_skipped_informational,
               "strict": bool(strict)}
        if self.reproduced is not None:
            # the exact endpoints the verifier's own re-run produced (the
            # stage-1 lane): a compound that embeds this leg binds its
            # inputs to THESE, never to the certificate's copies
            out["reproduced_enclosure"] = {k: f"{v.numerator}/{v.denominator}" for k, v in self.reproduced.items()}
        return out


def _leg_report(rep, title, sub, dataset, recompute, strict):
    """One embedded leg re-verified through verify_certificate with the
    SAME dataset / recompute / strict as the parent, its verdict added to
    the parent's report by name.  Under strict=True a leg whose value
    check was skipped (beyond an envelope, recompute=False, no dataset,
    an engine absent) is a FAILURE at the parent BY NAME -- its own
    'strict mode ... value not verified' check fails inside the leg, and
    the parent adds one more named failure listing the leg's skipped
    checks -- never a leg skip folded into a parent pass.  Returns the
    leg's report."""
    srep = verify_certificate(sub, dataset=dataset, recompute=recompute, strict=strict)
    # the leg's failing rows carried UP with their reason (title AND info), so
    # the compound's aggregate row names why a leg failed, not only that it did
    def _leg_info(i_):
        # the leg's info carried PER KEY (a dict's telling keys -- fact / claim /
        # migration / why / verdict -- kept whole up to 300 characters each, the
        # rest bounded), never one truncated string that cuts the migration text
        if isinstance(i_, dict):
            keep = ("fact", "claim", "migration", "why", "verdict", "law", "field")
            out_ = {k_: (_text_view(v_, 300) if not isinstance(v_, (int, float, bool)) or isinstance(v_, bool) else v_)
                    for k_, v_ in i_.items() if k_ in keep}
            for k_, v_ in list(i_.items())[:6]:
                if k_ not in out_:
                    out_[k_] = _text_view(v_, 80) if not isinstance(v_, (int, float)) or isinstance(v_, bool) else v_
            return out_
        return _text_view(i_, 200)
    failed = [{"row": c["check"][:120], "info": _leg_info(c.get("info"))} for c in srep["checks"] if c["status"] == "fail"]
    # a leg verified against an ACCEPTED PRIOR PIN (an engine / rigor / table
    # sha superseded by a recorded change) carries that verdict UP by name on
    # the aggregate row of every compound (SPEC: the row carrying the verdict)
    sup_leg = [str(c.get("info")) for c in srep["checks"]
               if c["status"] == "pass" and "verified against superseded pin" in str(c.get("info"))]
    skipped = [c for c in srep["checks"] if c["status"] == "skipped" and not c.get("informational")]
    skipped_inf = [c for c in srep["checks"] if c["status"] == "skipped" and c.get("informational")]
    # the leg's named skips COUNT at the parent (report n_skipped /
    # n_skipped_informational include them) and are LISTED on the aggregate
    # row: ok=True with n_skipped > 0 says a value inside a leg was not
    # verified on this host / in this mode, exactly as a lone leg's report does
    rep.leg_skipped += int(srep.get("n_skipped", 0)) - int(srep.get("n_skipped_informational", 0))
    rep.leg_skipped_informational += int(srep.get("n_skipped_informational", 0))
    agg_info = None
    if not srep["ok"]:
        agg_info = failed[:3] or None
    elif sup_leg or skipped or skipped_inf:
        agg_info = {}
        if sup_leg:
            agg_info["superseded_pins"] = [x[:200] for x in sup_leg[:2]]
        if skipped:
            agg_info["skipped_by_name_in_leg"] = [{"row": c["check"][:100], "why": _text_view(c.get("info"), 140)} for c in skipped[:4]]
        if skipped_inf:
            agg_info["informational_skips_in_leg"] = len(skipped_inf)
    rep.add(f"{title} verifies ({srep['n_performed']} checks, {srep['n_skipped']} skipped)",
            "pass" if srep["ok"] else "fail", agg_info, kind="aggregate")
    if strict and skipped:
        rep.add(f"strict mode (strict=True): {title}: value not verified -- {len(skipped)} check(s) "
                f"skipped by name inside the leg (a value recompute beyond its envelope, recompute=False, "
                f"a dataset not given, an engine absent on this install); under strict=True a leg's named "
                f"skip is a refusal at the parent, never folded into a parent pass", "fail",
                {"skipped": [c["check"][:90] for c in skipped],
                 "why": [str(c.get("info"))[:140] for c in skipped]}, kind="refusal")
    return srep


_RATIONAL_RE = re.compile(r"^[+-]?[0-9]+(?:/[0-9]+)?$")


def _cert_fraction(s):
    """The ONE parser of a rational a certificate carries ('num/den' or
    'num' as a decimal-integer string, a {num, den} mapping, or an int):
    exponent and float notation are refused BY NAME (Fraction('1e30000000')
    once cost minutes on a ten-character string), and a numerator or
    denominator above CERT_RATIONAL_DIGITS_MAX digits is refused BY NAME
    before int() runs on it.  Raises ValueError (a structural error the
    verifier names)."""
    if isinstance(s, bool):
        raise ValueError("certificate rational: a bool is not a rational")
    if isinstance(s, int):
        return Fraction(s)
    if isinstance(s, dict):
        return Fraction(_cert_int(s["num"]), _cert_int(s["den"]))
    if not isinstance(s, str):
        raise ValueError(f"certificate rational: a {type(s).__name__} is not a rational string")
    if len(s) > 2 * CERT_RATIONAL_DIGITS_MAX + 2:
        raise ValueError(f"certificate rational: {len(s)} characters exceed the verifier's ceiling "
                         f"CERT_RATIONAL_DIGITS_MAX = {CERT_RATIONAL_DIGITS_MAX} digits per part")
    if not _RATIONAL_RE.match(s):
        raise ValueError(f"certificate rational: {s[:24]!r} is not 'num/den' in decimal integers "
                         f"(exponent / float notation refused by name)")
    num, _, den = s.partition("/")
    return Fraction(_cert_int(num), _cert_int(den) if den else 1)


def _cert_int(v):
    """An integer a certificate carries (an int, or a decimal-integer
    string), the digit count bounded BY NAME before int() runs -- on an int
    OBJECT too (a JSON integer of a million digits is an int the moment it
    is loaded): above CERT_RATIONAL_DIGITS_MAX digits the refusal names the
    ceiling and the digit count, never the integer."""
    if isinstance(v, bool):
        raise ValueError("certificate integer: a bool is not an integer")
    if isinstance(v, int):
        if abs(v) >= _CERT_INT_ABS_MAX:
            raise ValueError(f"certificate integer: about {_int_digits(v)} digits exceed the verifier's ceiling "
                             f"CERT_RATIONAL_DIGITS_MAX = {CERT_RATIONAL_DIGITS_MAX} digits (the integer is not printed)")
        return v
    if not isinstance(v, str):
        raise ValueError(f"certificate integer: a {type(v).__name__} ({_text_view(v, 24)}) is not a decimal integer (an int or "
                         "a bare decimal-integer string; float notation refused by name)")
    t = v
    if len(t.lstrip("-")) > CERT_RATIONAL_DIGITS_MAX:
        raise ValueError(f"certificate integer: {len(t.lstrip('-'))} digits exceed the verifier's ceiling "
                         f"CERT_RATIONAL_DIGITS_MAX = {CERT_RATIONAL_DIGITS_MAX} digits")
    # the lanes emit a bare decimal integer (an optional '-'): whitespace
    # padding, a '+' sign, exponent or float notation are refused by name
    if not re.match(r"^-?(0|[1-9][0-9]*)\Z", t) or t == "-0":
        raise ValueError(f"certificate integer: {t[:24]!r} is not a decimal integer (padding, a '+' sign, a leading "
                         f"zero, '-0', exponent / float notation refused by name: ONE spelling per integer)")
    return _int_from_digits(t)


_INT_CHUNK_DIGITS = 4000     # below CPython's default str->int digit limit (4300)
_CERT_INT_ABS_MAX = 10 ** CERT_RATIONAL_DIGITS_MAX   # the same ceiling on an int object (one comparison, no str())


def _int_digits(v):
    """The decimal digit count of an int, from its bit length (never a
    str() of the value)."""
    return int(abs(int(v)).bit_length() * 0.30102999566398120) + 1


def _int_view(v, keep=60):
    """A BOUNDED text view of a certificate value for a report row: an int
    of more than a few hundred bits is named by its digit count, never
    printed (a refusal row once carried a two-megabyte integer)."""
    if isinstance(v, bool) or not isinstance(v, int):
        return str(v)[:keep]
    if v.bit_length() > 512:
        return f"<an integer of about {_int_digits(v)} digits, not printed>"
    return str(v)


_BOUNDED_VIEW_DEPTH = 4          # containers nested deeper are named, not printed
_BOUNDED_VIEW_ENTRIES = 8        # entries kept per container
_BOUNDED_VIEW_BUDGET = 32        # scalars printed per view in total (the size cap: a view stays under ~2.5 kB)


def _bounded_view(o, keep=60, depth=_BOUNDED_VIEW_DEPTH, _budget=None):
    """A BOUNDED view of a certificate mapping / list / scalar for a report
    row: every integer through _int_view (a large one named by its digit
    count), every other value's text cut to ``keep`` characters, at most
    _BOUNDED_VIEW_ENTRIES entries per container, containers nested deeper
    than ``depth`` levels NAMED ('<nested deeper than N levels, not
    printed>'), and at most _BOUNDED_VIEW_BUDGET scalars in total -- so the
    view's size AND the recursion are bounded whatever the certificate
    carries (a row once carried a 250k-digit node count raw; a 32^3 nest
    once made a 2.9 MB row and a 3000-deep one raised RecursionError)."""
    if _budget is None:
        _budget = [_BOUNDED_VIEW_BUDGET]
    if isinstance(o, (dict, list, tuple)):
        # a CONTAINER costs one unit of the budget like a scalar, and so does
        # every marker the view emits: the view's BYTES are bounded, not only
        # its scalar count (a branching tree of empty containers once made a
        # 200 kB view of markers and keys)
        _budget[0] -= 1
        if _budget[0] <= 0:
            return "<cut: the view's size budget is spent>"
        if depth <= 0:
            return f"<nested deeper than {_BOUNDED_VIEW_DEPTH} levels, not printed>"
        items = list(o.items())[:_BOUNDED_VIEW_ENTRIES] if isinstance(o, dict) else list(o)[:_BOUNDED_VIEW_ENTRIES]
        more = (len(o) - len(items)) if hasattr(o, "__len__") else 0
        out = {} if isinstance(o, dict) else []
        for it in items:
            if _budget[0] <= 0:
                (out.__setitem__("<cut>", "the view's size budget is spent") if isinstance(out, dict)
                 else out.append("<cut: the view's size budget is spent>"))
                break
            if isinstance(o, dict):
                k, v = it
                out[str(k)[:keep]] = _bounded_view(v, keep, depth - 1, _budget)
            else:
                out.append(_bounded_view(it, keep, depth - 1, _budget))
        if more > 0 and _budget[0] > 0:
            _budget[0] -= 1
            (out.__setitem__("<more>", f"{more} further entr{'y' if more == 1 else 'ies'} not printed") if isinstance(out, dict)
             else out.append(f"<{more} further entries not printed>"))
        return out
    _budget[0] -= 1
    if isinstance(o, bool) or not isinstance(o, int):
        return _text_view(o, keep)
    return _int_view(o, keep)


def _cert_float_view(name, v):
    """A float VIEW a certificate carries (lo_float / hi_float / a per-site
    nats view): a JSON real -- a float, the type every lane emits for a
    view -- never a bool, an integer literal or a string ('1e-3', ' 0.5 ',
    'inf' and 0 once passed through float()); finite or an infinity the
    lanes emit for a one-sided view (-inf / inf); NaN refused.  Returns
    the float; raises ValueError naming the field."""
    if isinstance(v, str) and v in _cx._INF_TEXT:
        # the ONE certificate spelling of an infinite view (certs.json_real:
        # the JSON string 'inf' / '-inf' -- RFC 8259 has no infinity literal);
        # a legacy real infinity below reads the same
        return _cx._INF_TEXT[v]
    if isinstance(v, int) and not isinstance(v, bool) and abs(v) <= _JSON_INTEGRAL_MAX:
        # JSON (RFC 8259) has ONE number type: an integral real re-spelled
        # without its '.0' by another serializer (jq, a JavaScript round
        # trip) is the same number -- read numerically, exactly (every
        # integer of magnitude <= 2**53 is a float); a bool is never a number
        v = float(v)
    if isinstance(v, bool) or not isinstance(v, float):
        raise ValueError(f"{name}: a {type(v).__name__} is not a JSON number (the schema names a float view; the "
                         "lanes emit a real; a string, a bool or null is refused by name, never coerced)")
    f = float(v)
    if math.isnan(f):
        raise ValueError(f"{name}: NaN is not a float view")
    return f


# the largest integer magnitude a float holds exactly: an integral JSON
# number up to it is read numerically wherever a float view is expected
_JSON_INTEGRAL_MAX = 2 ** 53


def _json_numbers_canonical(o):
    """A JSON value with its NUMBERS in one canonical spelling for equality:
    an integral finite float and the same integer are one number (JSON has
    one number type; a bool is not a number and stays a bool).  Used by
    _json_equal so a block compared whole (a router availability note, a
    prior's parameters) is compared by value, never by a serializer's
    spelling of 2.0 versus 2."""
    if isinstance(o, bool) or o is None or isinstance(o, str):
        return o
    if isinstance(o, float):
        if math.isinf(o):
            return _cx.json_real(o)         # an infinity in its ONE certificate spelling ('inf' / '-inf')
        return int(o) if (math.isfinite(o) and o == int(o) and abs(o) <= _JSON_INTEGRAL_MAX) else o
    if isinstance(o, dict):
        return {str(k): _json_numbers_canonical(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_json_numbers_canonical(v) for v in o]
    return o


def _cert_int_field(name, v):
    """_cert_int with the FIELD named in the refusal."""
    try:
        return _cert_int(v)
    except ValueError as e:
        raise ValueError(f"{name}: {e}") from None


def _int_from_digits(t):
    """Exact decimal-string -> int in fixed-size chunks, so the ONLY digit
    ceiling a certificate integer meets is CERT_RATIONAL_DIGITS_MAX (named
    above) -- never the host interpreter's int_max_str_digits, whose value
    (and refusal text) differs between hosts."""
    neg = t.startswith("-")
    digits = t.lstrip("+-")
    v = 0
    for i in range(0, len(digits), _INT_CHUNK_DIGITS):
        chunk = digits[i:i + _INT_CHUNK_DIGITS]
        v = v * 10 ** len(chunk) + int(chunk)
    return -v if neg else v


def _cert_beta_parameters(params, d_max):
    """A certificate's prior_parameters block through the verifier's guard
    BEFORE any pinned code reads it (the R3 lanes' Beta prior): None for
    the banked uniform prior; otherwise a mapping whose family is 'Beta'
    and whose alpha and beta are lists of equal length 1..d_max of JSON
    NUMBERS -- an int through _cert_int (the digit ceiling named first), a
    float finite -- every one positive; a string (the lanes emit floats;
    Fraction('1e3000000') once ran unbounded), a bool, a nan / inf, a
    non-positive value or an over-long list is refused BY NAME (ValueError).
    Returns the block with alpha / beta as lists of Python numbers."""
    if params is None:
        return None
    if not isinstance(params, dict):
        raise ValueError(f"prior_parameters: a {type(params).__name__} is not a parameter block")
    if params.get("family") != "Beta":
        raise ValueError(f"prior_parameters.family: {_text_view(params.get('family'))} is not 'Beta'")
    out = {}
    for name in ("alpha", "beta"):
        vals = params.get(name)
        if not isinstance(vals, list) or not (1 <= len(vals) <= int(d_max)):
            raise ValueError(f"prior_parameters.{name}: not a list of 1..{d_max} numbers")
        parsed = []
        for i, v in enumerate(vals):
            if isinstance(v, bool) or not isinstance(v, (int, float)):
                raise ValueError(f"prior_parameters.{name}[{i}]: a {type(v).__name__} is not a JSON number "
                                 f"(a string is refused by name: the lanes emit numbers)")
            if isinstance(v, int):
                v = _cert_int_field(f"prior_parameters.{name}[{i}]", v)
            elif not math.isfinite(v):
                raise ValueError(f"prior_parameters.{name}[{i}]: not finite")
            if v <= 0:
                raise ValueError(f"prior_parameters.{name}[{i}]: not positive")
            parsed.append(v)
        out[name] = parsed
    if len(out["alpha"]) != len(out["beta"]):
        raise ValueError("prior_parameters: alpha and beta differ in length")
    for k, v in params.items():
        if k not in ("alpha", "beta"):
            out[k] = v
    return out


def _cert_pi(pp):
    """The four pinned pi rationals of a free-kappa certificate through the
    guarded parser (exponent / float notation refused by name before the
    lane's own pi_desc_of / plug-in sees them)."""
    pp = pp if isinstance(pp, dict) else {}
    return [_cert_fraction(x) for x in list(pp.get("pi") or [])]


def _cert_pinned_point(pt):
    """A stage-2 pinned_point block through the ONE guarded parser BEFORE
    any lane code reads it: pi (four), s (six, or absent with kappa on an
    HKY point), kappa, alpha as certificate rationals (_cert_fraction:
    exponent / float notation and over-long digit strings refused by
    name), ncat a small positive integer, pinned_by READ from the block --
    one of the strings the lanes emit, never defaulted (an absent
    pinned_by is refused by name).  On a point that carries kappa (the
    HKY form) the exchangeability vector is DERIVED by the verifier,
    s = [1, kappa, 1, 1, kappa, 1] in exact Fractions, and the parsed
    block carries the DERIVED vector as 's' with the recorded one beside
    it ('s_recorded') and the verdict 's_bound' (the recorded s equal to
    the derived one, or absent): the caller emits that binding as its own
    VALUE row before any lane reads either, so the label (which names
    kappa) and the re-run (which runs at s) can never read two different
    points -- a kappa relabel with s kept, or an s edit with kappa kept,
    fails that row by name.  Returns the parsed block (Fractions, s always
    populated); raises ValueError on a structural error (a shape, a type,
    a digit ceiling) the verifier names."""
    if not isinstance(pt, dict):
        raise ValueError("pinned_point is not a mapping")
    if "pinned_by" not in pt:
        raise ValueError("pinned_point.pinned_by is absent: READ from the certificate, never defaulted")
    by = pt.get("pinned_by")
    if by not in ("engine", "ml_fit", "caller"):
        raise ValueError(f"pinned_point.pinned_by {str(by)[:24]!r} is not one of engine / ml_fit / caller")
    ncat = pt.get("ncat")
    if isinstance(ncat, bool) or not isinstance(ncat, int) or not (1 <= ncat <= 64):
        raise ValueError(f"pinned_point.ncat {str(ncat)[:24]!r} is not an integer in 1..64")
    pi = list(pt.get("pi") or [])
    if len(pi) != 4:
        raise ValueError(f"pinned_point.pi has {len(pi)} entries, not four")
    pi = [_cert_fraction(x) for x in pi]
    s_raw = pt.get("s")
    s6 = None
    if s_raw is not None:
        s_raw = list(s_raw)
        if len(s_raw) != 6:
            raise ValueError(f"pinned_point.s has {len(s_raw)} entries, not six")
        s6 = [_cert_fraction(x) for x in s_raw]
    kappa = _cert_fraction(pt["kappa"]) if pt.get("kappa") is not None else None
    alpha = _cert_fraction(pt["alpha"]) if pt.get("alpha") is not None else None
    if sum(pi) != 1 or any(x <= 0 for x in pi):
        raise ValueError("pinned_point.pi is not four positive rationals summing to exactly 1")
    if any(x <= 0 for x in (s6 or [])) or (kappa is not None and kappa <= 0) or (alpha is not None and alpha <= 0):
        raise ValueError("pinned_point s / kappa / alpha must be positive rationals")
    if ncat > 1 and alpha is None:
        # a discrete-Gamma point names its shape: an absent or null alpha is
        # refused by name, never a default the lane fills in (the zoo's v1
        # path once ran alpha=None at ncat 4 as ALPHA = (1, 1) and the
        # certificate's model string read 'alpha=None')
        raise ValueError(f"pinned_point.alpha is absent or null with ncat = {ncat} > 1: a discrete-Gamma point names "
                         f"its shape; the lane never defaults it (refused by name)")
    if ncat == 1 and alpha is not None:
        # a shape on a ONE-category point names a discretization no lane
        # runs (the HKY85 zoo point carries alpha null): the field once rode
        # unread ('dead weight'); refused by name, never ignored
        raise ValueError(f"pinned_point.alpha is present ({_text_view(pt.get('alpha'), 24)}) with ncat = 1: a one-category "
                         f"point carries no Gamma shape (the lanes emit alpha null there); a shape no lane reads is refused "
                         f"by name, never ignored")
    s_recorded, s_bound = s6, True
    if kappa is not None:
        # the HKY form: s is DERIVED from kappa (the one exchangeability the
        # label names); the recorded s is compared to it exactly and the
        # verdict carried out for the caller's own VALUE row (never a parse
        # error: the binding is a value the verifier derives)
        want_s = [Fraction(1), kappa, Fraction(1), Fraction(1), kappa, Fraction(1)]
        s_bound = (s6 is None) or (s6 == want_s)
        s6 = want_s
    elif s6 is None:
        raise ValueError("pinned_point carries neither s (six exchangeabilities) nor kappa (the HKY form)")
    return {"pi": pi, "s": s6, "kappa": kappa, "alpha": alpha, "ncat": ncat, "pinned_by": by,
            "s_recorded": s_recorded, "s_bound": s_bound}


def _frac(s):
    return _cert_fraction(s)


def _sup_ceiling(ds, perm):
    """The theorem-grade ceiling Z <= prod_k (n_k / N)^{n_k} over the
    observed pattern classes (every i.i.d.-site model, every prior of
    total volume <= 1 -- the J3 sup ceiling, lanes/saturated); raw
    patterns when available, the fold classes otherwise (a coarser
    partition only loosens the bound).  Exact Fraction."""
    counts = (ds.raw_pattern_counts(perm) if ds.raw_available
              else ds.fold_counts(perm))
    ns = [int(n) for n in counts.values() if int(n)]
    N = sum(ns)
    num = 1
    for n in ns:
        num *= n ** n
    return Fraction(num, N ** N)


# ---- the CLOSED top-level key sets (SPEC 'Certificate schema'): per kind /
# register, the keys the shipped producers write (certs.base_certificate +
# the kind's block + the by-route options).  A key outside its kind's set is
# an unread field riding a verified certificate and FAILS by name; the R3
# register's by-route options are held per LANE in _verify_r3 as well
# (r2_available bound to the router's own availability, the free-kappa
# blocks only on that lane, prior_parameters only on a parametrised prior).
_BASE_KEYS = frozenset({"register", "model", "prior", "dataset_sha256", "taxa", "topology", "dataset", "suite_version",
                        "capability_snapshot", "wall_seconds", "notes"})
_R2_KEYS = _BASE_KEYS | {"r0_precheck", "enclosure", "engine", "method", "node_count", "one_sided", "prec_bits", "rigor_doc",
                         "box_path", "budget_minutes", "budget_minutes_source", "wall_seconds_round", "wall_seconds_source",
                         "partition_gate", "pinned_point", "ml_fit", "free_parameters", "theta_partition"}
CERT_TOP_LEVEL_KEYS = {
    "R1": _BASE_KEYS | {"r0_precheck", "value", "denominator_bound", "engine"},
    "R2": _R2_KEYS, "R2-one-sided": _R2_KEYS,
    "R3": _BASE_KEYS | {"r0_precheck", "point", "calibration", "budget", "seed", "n_evals", "estimator_mode", "engine",
                        "replicates", "r2_available", "prior_parameters", "free_parameters", "pinned_point", "ml_fit"},
    # 'label': px.decidability's caller-supplied window / run name (its
    # public second parameter): an informational
    # string carried beside the statement, read by no check
    "R0": _BASE_KEYS | {"action_convention", "cross_check", "engine", "n_taxa", "n_topologies", "stabilizer",
                        "subgroup_chain_holds", "subgroup_chain_orders", "forced_tie", "label"},
    "R1-saturated": frozenset({"convention", "dataset", "dataset_sha256", "logZ", "logZ_per_site", "model", "notes", "prior",
                               "register", "suite_version", "value", "wall_seconds", "taxa"}),
    "topology-sum": _BASE_KEYS | {"kind", "summary", "sub_certificates"},
    "model-comparison": _BASE_KEYS | {"kind", "comparison", "sub_certificates"},
    "model-grade": _BASE_KEYS | {"kind", "meter", "sub_certificates"},
    "pail-marginal": _BASE_KEYS | {"kind", "marginal", "sub_certificates"},
    "pail-row": _BASE_KEYS | {"kind", "row", "sub_certificates"},
    "adequacy-check": _BASE_KEYS | {"kind", "N", "class_system", "discrepancy", "module_version", "n_classes",
                                    "predictive_sum_identity", "register_law", "table", "certified_statement", "enclosure",
                                    "enclosure_legs", "engine", "estimator", "evidence_subcerts", "float_class", "fold_class_view"},
    "prior-predictive": _BASE_KEYS | {"kind", "class_system", "evidence_subcerts", "module_version", "prior_volume_total",
                                      "probs", "sum_identity"},
}
CERT_TOP_LEVEL_KEYS["R1-saturated-sup"] = CERT_TOP_LEVEL_KEYS["R1-saturated"]
TITLE_CLOSED_KEYS = ("the certificate's TOP-LEVEL key set is CLOSED for its kind / register (verify.CERT_TOP_LEVEL_KEYS: the keys "
                     "the shipped producers write, the by-route options included): a key outside the set -- an unread field "
                     "riding the certificate -- fails by name")


TITLE_R0PRE = ("the displayed r0_precheck block (the free R0 pre-pass summary: availability, per-register order / "
               "generator count / forced ties / orbit count, applicable registers, ties involving the topology) == the "
               "verifier's own recount on the rows the lane saw (evidence._r0_precheck; recoded rows for a recoded label)")


def _r0pre_model_spec(cert):
    """The model spec the R0 pre-pass keys its applicable-register list on,
    resolved from the certificate's LABEL by the verifier (router.parse_model
    on the label's first token; the GTR+Gamma4 plug-in's display name and a
    user plug-in's 'plugin:<name>' mapped to their families)."""
    import types as _ty
    from .router import parse_model as _pm0
    lab = cert.get("model")
    tok = lab.split(" ")[0] if isinstance(lab, str) and lab else ""
    if tok.startswith("plugin:"):
        return _ty.SimpleNamespace(family="PLUGIN", recode=None)
    tok = {"GTR+Gamma4": "GTR+G"}.get(tok, tok)
    return _pm0(tok)


def _bind_r0_precheck(cert, dataset, rep):
    blk = cert.get("r0_precheck")
    if dataset is None:
        rep.add(TITLE_R0PRE, "skipped", {"why": "NOT BOUND: needs the dataset (the summary is a claim about rows not given)",
                                         "available": (blk or {}).get("available") if isinstance(blk, dict) else None}, kind="skip")
        return None
    try:
        from .evidence import _r0_precheck as _r0p
        from .lanes import r0 as _l0p
        ms = _r0pre_model_spec(cert)
        ds_seen = dataset
        if getattr(ms, "recode", None):
            ds_seen = Dataset.from_rows(_l0p.recode_rows(dataset.rows, ms.recode), taxa=dataset.taxa)
        got = _r0p(ds_seen, cert.get("topology"), ms)
    except Exception as exc:
        if _is_resource_exhaustion(exc):
            raise
        rep.add(TITLE_R0PRE, "fail", f"the recount could not run: {type(exc).__name__}: {str(exc)[:140]}", kind="value")
        return False
    if not isinstance(blk, dict):
        rep.add(TITLE_R0PRE, "fail", {"why": "r0_precheck is not a mapping"}, kind="value")
        return False
    why = []
    # every field the block DISPLAYS is held to the recount (wall_seconds is a clock, not a claim); a previous format's
    # narrower per-register summary {order, forced_ties} is held on the fields it carries
    for k, v in blk.items():
        if k == "wall_seconds":
            continue
        if k not in got:
            why.append({"field": k, "why": "not a field of the verifier's recount"}); continue
        if k in ("raw", "folded_k2p", "folded") and isinstance(v, dict) and isinstance(got[k], dict):
            sub_bad = [kk for kk, vv in v.items() if kk not in got[k] or not _json_equal(vv, got[k][kk])]
            if sub_bad or not v:
                why.append({"register": k, "fields_differing": sub_bad[:4] or "(empty)", "recount": _bounded_view({kk: got[k].get(kk) for kk in sub_bad[:4]})})
        elif not _json_equal(v, got[k]):
            why.append({"field": k, "cert": _bounded_view(v), "recount": _bounded_view(got[k])})
    for k in ("available", "applicable_registers"):
        if k in got and k not in blk:
            why.append({"field": k, "why": "absent from the block"})
    ok = not why
    rep.add(TITLE_R0PRE, "pass" if ok else "fail", None if ok else why[:2], kind="value")
    return ok


def _bind_r1_engine_stats(cert, res, rep):
    """The R1 certificate's displayed engine.stats (N, N_B, m, base_support,
    mixed_support / R, support / domain, support -- the lane's own summary)
    held key by key to the verifier's full exact recomputation's result:
    an unread displayed number fails by name."""
    st = (cert.get("engine") or {}).get("stats") if isinstance(cert.get("engine"), dict) else None
    if not isinstance(st, dict):
        rep.add("engine.stats (the lane's displayed summary) held key by key to the exact recomputation's own", "fail",
                {"why": "engine.stats is absent or not a mapping"}, kind="value")
        return False
    bad = {k: (st[k], res.get(k, "(not a field of the recomputation)")) for k in st
           if k not in res or not _json_equal(st[k], res[k] if not isinstance(res[k], (set, tuple)) else list(res[k]))}
    ok = not bad
    rep.add("engine.stats (the lane's displayed summary) held key by key to the exact recomputation's own", "pass" if ok else "fail",
            None if ok else {"differing": {k: [_bounded_view(a), _bounded_view(b)] for k, (a, b) in list(bad.items())[:4]}}, kind="value")
    return ok


def _bind_top_level_keys(cert, rep):
    branch = cert.get("kind") or cert.get("register")
    allowed = CERT_TOP_LEVEL_KEYS.get(branch)
    if allowed is None:
        return True                      # an unknown kind / register is refused by name at the dispatch
    extra = sorted(k for k in cert if k not in allowed)
    rep.add(TITLE_CLOSED_KEYS, "pass" if not extra else "fail",
            None if not extra else {"kind": _text_view(branch, 24), "extra": [_text_view(k, 32) for k in extra[:6]]}, kind="value")
    if "label" in cert and not isinstance(cert.get("label"), str):
        # px.decidability's caller-supplied name: an informational STRING (read
        # by no check); any other type is a malformed field, named here
        rep.add("label (px.decidability's caller-supplied window / run name) is a string, informational and read by no check",
                "fail", {"type": type(cert.get("label")).__name__}, kind="structure")
        return False
    return not extra


class DatasetArgumentError(ValueError):
    """verify_certificate's dataset= names data that cannot stand for the
    certificate's dataset AS AN ARGUMENT (a taxon the certificate names is not
    among the records supplied): a refusal of the argument by name, never a
    verdict on the certificate."""


def _legacy_alphabet(cert):
    """The READING a certificate without a recorded alphabet was issued under
    (the field-set rule: a dataset block WITHOUT 'alphabet' is an earlier
    producer's form).  Those producers read every row as NUCLEOTIDE letters
    -- a column with a letter outside ACGT dropped as missing data -- except
    the rows of a RECODED request (JC-SR4: the amino-acid rows, disclosed by
    the block's 'recoding' sub-block or by a recoded model label), which are
    protein rows.  Never auto-detection: a nucleotide quartet carrying one
    non-IUPAC letter ('X') was a nucleotide dataset with that column dropped
    to the producer, and is read the same way here."""
    blk = cert.get("dataset") if isinstance(cert.get("dataset"), dict) else {}
    if isinstance(blk.get("recoding"), dict):
        return "protein"
    try:
        from .router import parse_model
        ms = parse_model(str(cert.get("model")))
        if getattr(ms, "recode", None):
            return "protein"
    except Exception as _exc:            # noqa: BLE001 - a compound / earlier label that does not parse: the nucleotide reading
        if _is_resource_exhaustion(_exc):
            raise
    return "nucleotide"


def _rows_for_certificate(records, want, alphabet, what):
    """Rows (a [(name, seq)] list from a FASTA file or a rows mapping) turned
    into the Dataset that stands for the certificate's dataset: the
    certificate's taxa SELECTED AND ORDERED FIRST (the ONE projection
    Dataset.from_rows(taxa=): the equal-length law, the alphabet and the
    normalisation then apply to the selected rows only -- a ragged record
    OUTSIDE the certificate's taxa is not this certificate's data), read
    under ``alphabet``.  A certificate taxon the records do not carry is a
    DatasetArgumentError naming it (the ARGUMENT refused, never the
    certificate failed)."""
    from .dataset import Dataset
    names = [str(n) for n, _ in records]
    if isinstance(want, list) and want and all(isinstance(t, str) for t in want) and len(set(want)) == len(want):
        missing = [t for t in want if t not in names]
        if missing:
            raise DatasetArgumentError(
                f"dataset= ({what}) does not carry the taxa the certificate names: missing {missing[:8]} (the certificate's taxa "
                f"{want[:8]}; the records supplied {names[:8]}) -- the argument cannot stand for the certificate's dataset; hand "
                "the file / rows / Dataset that holds those records (any order, any superset)")
        return Dataset.from_rows(records, taxa=list(want), alphabet=alphabet)
    return Dataset.from_rows(records, alphabet=alphabet)


def _dataset_argument(dataset, cert=None):
    """verify_certificate's dataset= in the forms the package's own readers -- the path and mapping forms (experimental; see README.md 'Experimental features') --
    take: None; a phyloexact.Dataset; a FASTA path (str / os.PathLike); a
    {taxon: sequence} mapping; or a counts mapping (fold labels / raw 'ACGT'
    quadruples with counts the ONE count validator fastaio.count_value
    admits: ints, integral floats, decimal-integer strings a CSV reader
    yields) -- rows vs counts decided by dataset.dataset_from_mapping, the
    ONE mapping reader px.check_adequacy(data=) uses too.  A path or a rows
    mapping is read under the alphabet the certificate's dataset block
    RECORDS; a certificate without the field is read as its producer read
    it (_legacy_alphabet: nucleotide letters, protein rows for a recoded
    request -- never auto-detection).  The certificate's taxa are SELECTED
    AND ORDERED FIRST from a file / mapping / superset Dataset (the ONE
    projection Dataset.from_rows(taxa=), before the equal-length law: a
    ragged record outside the certificate's taxa is not its data), and a
    counts mapping takes the certificate's four taxa names (a counts quartet
    carries no names of its own); a certificate taxon the data does not
    carry is a DatasetArgumentError naming it -- a refusal of the ARGUMENT,
    never a failed certificate.  Anything else is a TypeError naming the
    argument."""
    import os as _os
    from .dataset import Dataset, ALPHABETS, MissingTaxaError, dataset_from_mapping
    from .fastaio import parse_fasta_records, decode_fasta_bytes, count_value
    cert = cert if isinstance(cert, dict) else {}
    blk = cert.get("dataset") if isinstance(cert.get("dataset"), dict) else {}
    alphabet = blk.get("alphabet") if blk.get("alphabet") in ALPHABETS else _legacy_alphabet(cert)
    # the certificate's taxa: an ORDERED list of names (bound.ordered_names,
    # the rule every producer door applies to subset= / taxa=)
    from .bound import ordered_names as _ordered_names
    _ctaxa = cert.get("taxa")
    try:
        want = _ordered_names(_ctaxa, "the certificate's taxa") if isinstance(_ctaxa, (list, tuple)) else _ctaxa
    except TypeError:
        want = _ctaxa          # a malformed taxa list: the certificate's schema rows FAIL it by name (never an exception here)
    want = list(want) if (isinstance(want, list) and want and all(isinstance(t, str) for t in want)) else None
    if dataset is None:
        return None
    if isinstance(dataset, Dataset):
        ds = dataset
        if (str(ds.kind).startswith("counts") and isinstance(want, list) and len(want) == 4 and list(ds.taxa) == ["t1", "t2", "t3", "t4"]
                and all(isinstance(t_, str) for t_ in want) and set(want).isdisjoint({"t1", "t2", "t3", "t4"})):
            # a counts Dataset rebuilt WITHOUT taxa= carries the default names; the
            # certificate names its four taxa: the argument cannot be projected onto
            # them -- refused by name with the unlock, never a failed taxa-order row
            raise DatasetArgumentError(
                f"dataset= is a counts Dataset with the default taxa {list(ds.taxa)}, but the certificate names "
                f"{list(want)}: pass Dataset.from_counts(counts, taxa={list(want)!r}), or hand the counts mapping itself "
                "(it stands for the certificate's four taxa under the names the certificate records)")
        if ("alphabet" not in blk and ds.kind == "sequences" and getattr(ds, "alphabet", None) in ALPHABETS
                and ds.alphabet != alphabet):
            # an earlier certificate (no recorded alphabet) was issued on rows
            # its producer read as `alphabet` (nucleotide letters; protein for
            # a recoded request) -- ONE reading per model, so a caller's Dataset
            # detected under the OTHER alphabet stands for the same supplied
            # rows: they are RE-READ under the producer's reading (the rows a
            # Dataset holds are the supplied letters, upper-cased), exactly as a
            # path or a mapping is read; an earlier-format compound whose legs
            # read the rows differently (a JC-SR4 leg beside a JC69 leg) hands
            # each leg its own reading this way
            ds = Dataset.from_rows(ds.rows, taxa=list(ds.taxa), alphabet=alphabet)
    elif isinstance(dataset, (str, _os.PathLike)):
        p = _os.fspath(dataset)
        with open(p, "rb") as fh:
            records = parse_fasta_records(decode_fasta_bytes(fh.read()), p)
        ds = _rows_for_certificate(records, want, alphabet, "a FASTA path")
    elif hasattr(dataset, "items"):
        # a caller's MAPPING through the ONE mapping reader (dataset.dataset_from_mapping,
        # the reader px.check_adequacy(data=) uses): counts when the shared count
        # validator admits every value -- the table then stands for the certificate's
        # four taxa under the names it records --, rows when every value is a sequence
        # (the certificate's taxa selected FIRST, in its order, read under its
        # alphabet; a ragged record outside them never read), an empty or mixed
        # mapping refused by name as at that door; a missing taxon refuses the ARGUMENT
        from .dataset import dataset_from_mapping, MissingTaxaError
        items = dict(dataset)
        try:
            for _k, _v in items.items():
                count_value(_k, _v)
            _is_counts = bool(items)
        except ValueError:
            _is_counts = False
        if _is_counts or not items or not all(isinstance(v_, (str, bytes, bytearray)) for v_ in items.values()):
            # counts (the table stands for the certificate's four taxa), an EMPTY mapping (the reader's ValueError) or a
            # MIXED mapping (the reader's TypeError): the one mapping reader decides and names it
            ds = dataset_from_mapping(items, taxa=(list(want) if (_is_counts and isinstance(want, list) and len(want) == 4) else None),
                                      alphabet=alphabet, door="dataset=")
        else:
            # rows: the certificate's taxa selected FIRST (a missing taxon refuses the ARGUMENT, naming it and both name lists)
            ds = _rows_for_certificate(list(items.items()), want, alphabet, "a rows mapping")

    else:
        raise TypeError(f"dataset must be a phyloexact.Dataset, a FASTA path, a {{taxon: sequence}} mapping or a counts "
                        f"mapping (or None); got {type(dataset).__name__}")
    # ---- a supplied Dataset (or one built above without the certificate's
    # taxa) projected onto the certificate's taxa: sequences by the ONE
    # projection; a counts quartet built by the caller keeps its own names
    # (the taxa-order row then reads them)
    if want is not None and ds.kind == "sequences" and list(ds.taxa) != want:
        have = list(ds.taxa)
        missing = [t for t in want if t not in have]
        if missing:
            raise DatasetArgumentError(
                f"dataset= does not carry the taxa the certificate names: missing {missing[:8]} (the certificate's taxa "
                f"{want[:8]}; the records supplied {have[:8]}) -- the argument cannot stand for the certificate's dataset; "
                "hand the file / rows / Dataset that holds those records (any order, any superset)")
        if len(set(want)) == len(want):
            try:
                ds = Dataset.from_rows(ds.rows, taxa=want, alphabet=ds.alphabet)
            except MissingTaxaError as exc:      # pragma: no cover - guarded above
                raise DatasetArgumentError(str(exc)) from None
    return ds


def _alphabet_contradiction(cert, dataset):
    """When dataset_sha256 does not match: the info of a NAMED failure if the
    provided rows, read under the OTHER alphabet than the one the certificate's
    dataset block records, reproduce the certificate's hash (in either hash
    form) -- the recorded alphabet is then not the reading the rows were
    hashed under; None otherwise (a plain mismatch: other data)."""
    from .dataset import Dataset, ALPHABETS
    blk = cert.get("dataset") if isinstance(cert.get("dataset"), dict) else {}
    rec = blk.get("alphabet")
    # only a dataset READ UNDER the recorded alphabet can show the record
    # contradicting the rows (a path / mapping the verifier re-read, or a
    # caller's Dataset that agrees with the record); a Dataset read under
    # another alphabet than the record is the 'dataset block alphabet' row's
    # disagreement, named there
    if (rec not in ALPHABETS or getattr(dataset, "kind", None) != "sequences" or not getattr(dataset, "rows", None)
            or getattr(dataset, "alphabet", None) != rec):
        return None
    other = next((a for a in ALPHABETS if a != rec), None)
    try:
        alt = Dataset.from_rows(dict(dataset.rows), taxa=list(dataset.taxa), alphabet=other)
    except Exception:            # noqa: BLE001 - the other reading may be refused (e.g. a letter outside it): no note
        return None
    want = cert.get("dataset_sha256")
    # the hash form a block WITH the field names (Dataset.sha256: the
    # alphabet line for a protein reading, the bare form for a nucleotide one)
    if want == alt.sha256:
        return {"recorded_alphabet": rec, "rows_hash_matches_under": other,
                "text": f"the certificate records alphabet {rec!r} but its dataset_sha256 is the hash of these rows read as {other!r}"}
    return None


def _dataset_sha_expected(cert, dataset):
    """The provided dataset's identity in the FORM the certificate's producer
    wrote (the field-set rule, never a label): a dataset block that records
    'alphabet' was written by a producer whose hash input carries the
    protein-alphabet line (Dataset.sha256); a block without it by one whose
    input did not (Dataset.sha256_untagged) -- the two coincide for every
    nucleotide dataset."""
    blk = cert.get("dataset") if isinstance(cert.get("dataset"), dict) else {}
    return dataset.sha256 if "alphabet" in blk else dataset.sha256_untagged


def _recompute_argument(recompute):
    """recompute= is 'auto', True or False (the ints 1 / 0 read as the
    bools); any other value is refused by name, never read as 'auto'."""
    if isinstance(recompute, bool):
        return recompute
    if isinstance(recompute, int) and recompute in (0, 1):
        return bool(recompute)
    if isinstance(recompute, str) and recompute.lower() == "auto":
        return "auto"
    raise ValueError(f"recompute must be 'auto', True or False; got {recompute!r}")


def verify_certificate(cert, dataset=None, recompute="auto", strict=False):
    """Verify a phyloexact certificate.  See module docstring.

    dataset : the phyloexact.Dataset the certificate was issued for (enables the dataset-hash check and value recomputation);
              also read: a FASTA path, a rows / counts mapping, a superset of the certificate's taxa (experimental; see README.md 'Experimental features').
    recompute : "auto" (recompute inside the verifier's own envelopes --
              RECOMPUTE_N_MAX, JCR_R2_RECOMPUTE_GRID_MAX,
              ADEQUACY_R2_RECOMPUTE_N_MAX, computed from the dataset and the
              certificate's LABEL, never from a cost field the certificate
              carries; beyond an envelope the value check is a NAMED skip
              stating 'UNVERIFIED beyond the recompute envelope' -- the
              exact R1 recompute beyond RECOMPUTE_N_MAX, the stage-1 JC
              enclosure beyond it, the JC+R enclosure re-run beyond
              JCR_R2_RECOMPUTE_GRID_MAX, the R2-adequacy sixteen-enclosure
              re-run beyond ADEQUACY_R2_RECOMPUTE_N_MAX -- and the stage-2
              v1 box-path value is the NAMED skip 'UNVERIFIED in this
              mode: the v1 box-path value is re-run only under
              recompute=True' in this mode at every size; the report's ok
              can be True with the value unverified, and the skip says
              so.  The ONE exception is the R3 point and the labeled R3
              adequacy pass: their budget is part of the CLAIM (the
              calibrated error bound is indexed by it), so a budget above
              the pass's own ceiling -- RECOMPUTE_BUDGET_MAX for the R3
              point, RECOMPUTE_ADEQUACY_BUDGET_MAX for the adequacy pass
              -- is a FAILURE by name in this mode (and under
              recompute=False), never a skip, and recompute=True
              reproduces either up to RECOMPUTE_BUDGET_FORCE_MAX, the
              ceiling the front door shares, above which both refuse by
              name in every mode), True (force the recompute at
              any size the lane serves, up to the verifier's own named
              ceilings: the stage-2 v1 box-path enclosure is REPRODUCED
              at the certificate's pinned point to the certificate's own
              round count -- the leaf witness, capped by
              R2_V1_RERUN_LEAVES_MAX -- and compared endpoint for endpoint
              EXACTLY (the reproduction is bit-deterministic), the
              register bound to the re-run's own lower endpoint; the exact JC+R
              micro engine is forced only inside its recorded corner
              cells, on the R1 and the R2 paths alike; the exact K3ST
              micro engine is never forced beyond the lane's own fence,
              router.k3st_feasible -- refused by name there in every
              mode), False (spot checks
              only; every value check a named skip that names
              recompute=False as its cause).
    strict :  False (default) -- a named skip is reported as 'skipped' and
              is not counted among the performed checks; True -- a mode
              with NO opt-out: ANY skipped check (a value not recomputed,
              a dataset not given, an engine absent on this install) makes
              ok=False BY NAME ('strict mode ... value not verified', the
              skipped checks listed), so a consumer that must never accept
              an unverified value passes strict=True (with the dataset and
              recompute=True where the cost is acceptable).
    """
    if not isinstance(cert, dict) or "register" not in cert:
        raise TypeError("cert must be a phyloexact certificate dict")
    if "suite_version" not in cert and "taxa" not in cert and ("A" in cert or "B" in cert or "verdict" in cert or "log_bf" in cert):
        # px.compare's RESULT mapping (verdict / log_bf / the two legs' reports
        # under 'A' and 'B') carries a 'register' key but is not a certificate:
        # named as such, never read as a certificate with a missing version
        raise TypeError("cert is px.compare's result mapping, not a certificate: verify the certificates it carries -- "
                        "result['certificate'] (the R0 statement: the only one on a forced tie), and on a computed verdict "
                        "the legs' result['A'].certificate / result['B'].certificate")
    dataset = _dataset_argument(dataset, cert)    # a Dataset, a FASTA path or a rows / counts mapping (ONE reader, the recorded alphabet, projected onto the certificate's taxa), else TypeError / DatasetArgumentError by name
    recompute = _recompute_argument(recompute)    # 'auto' | True | False, else ValueError by name (never 'bogus' read as 'auto')
    if not isinstance(strict, bool):
        raise TypeError(f"strict must be True or False; got {strict!r}")
    rep = _Report()
    reg = cert["register"]
    try:
        # guard order (SPEC 'Declared limits of the compound verifiers'): a
        # kind the dispatch refuses is refused by name FIRST; then the
        # certificate-format window; only a certificate INSIDE the window
        # reaches the schema, dataset and identity checks
        if cert.get("kind") in ("misspec-gap",):
            # refusal by name, never a misleading partial pass: a standalone
            # gap certificate names its inputs by logZ only; it is verified
            # inside the model-grade compound that embeds it (_verify_gap)
            raise NotImplementedError(
                f"verify-{cert['kind']}: no standalone verifier for kind="
                f"{cert['kind']!r}; a gap certificate is verified as part of "
                f"the model-grade compound that embeds it (px.grade_model)")
        # the large-scale rung's own certificates (suite_version 'hill-...':
        # the H2 sup ceiling, the H3 weight sidecar) are not register
        # certificates of this verifier's dispatch: refused BY NAME with
        # their own checkers named, never read through the version window as
        # a certificate to 're-emit'
        _sv = cert.get("suite_version")
        _hid = cert.get("certificate")          # the H3 weight sidecar's identifier ('H3-weights/<kind>/v1'; no suite_version)
        if isinstance(_hid, str) and (_hid.startswith("H3-weights/") or _hid.startswith("scope-certificate/H3-weights")):
            raise NotImplementedError(
                f"verify: an H3 weight sidecar of the large-scale rung (certificate {_text_view(_hid, 40)}) is outside "
                f"verify_certificate's dispatch (the register certificates R0-R3 and the kinds {list(_KINDS)}); it has its "
                f"own checker: `python -m phyloexact.hill.verify_cert FILE.certificate.json --scan SCAN.jsonl` (or "
                f"--manifest MANIFEST.json), which re-renders the weight file from the scan rows and binds every field")
        if isinstance(_sv, str) and _sv.startswith("hill-"):
            raise NotImplementedError(
                f"verify: a certificate of the large-scale rung (suite_version {_text_view(_sv, 40)}) is outside "
                f"verify_certificate's dispatch (the register certificates R0-R3 and the kinds {list(_KINDS)}).  "
                f"The H2 sup ceiling is an exact rational of the recorded class counts alone -- recompute it with "
                f"px.hill.sup_ceiling_from_counts(counts) and compare value.num/value.den; an H3 weight sidecar "
                f"verifies with `python -m phyloexact.hill.verify_cert FILE.certificate.json --scan ...`; the "
                f"package's own saturated ceilings (px.grade_model) verify inside the model-grade compound")
        if (isinstance(_sv, str) and _sv.startswith("jill-saturated")
                and cert.get("register") in ("R1-saturated", "R1-saturated-sup") and cert.get("kind") is None):
            # a saturated reference LEG (lanes.saturated: the sup ceiling / the
            # Dirichlet-multinomial evidence a model grade embeds) handed in
            # standalone: it is verified INSIDE the model-grade compound that
            # embeds it (every leg recomputed from the dataset there) -- said by
            # name with the route, never 're-emit with the current package'
            raise NotImplementedError(
                f"verify: a saturated reference leg (suite_version {_text_view(_sv, 40)}, register "
                f"{_text_view(cert.get('register'), 24)}) is verified inside the model-grade compound that embeds it -- "
                "pass the whole px.grade_model certificate to verify_certificate (with the dataset every leg is recomputed "
                "exactly); standalone, the value is the closed form of the recorded counts: recompute it with "
                "px.hill.sup_ceiling_from_counts(counts) (sup) or phyloexact.lanes.saturated.exact_saturated_evidence "
                "(Dirichlet) and compare value.num / value.den")
        kind = cert.get("kind")
        if kind is not None and kind not in _KINDS:
            raise NotImplementedError(
                f"verify: unknown certificate kind {_text_view(kind, 40)}; "
                f"verify_certificate verifies the kinds {list(_KINDS)} and the "
                f"register certificates R0-R3")
        if not _version_window(cert, rep):
            # a version gap is named and the report ends here, BEFORE the
            # schema check: an honest older-format certificate need not
            # carry this format's fields (the 0.1.0 prior predictive carries
            # no prior / dataset_sha256 / taxa / capability_snapshot), and
            # a schema or identity failure read off it would call an honest
            # certificate malformed or tampered -- that wording is false;
            # the version gap is the ONLY failed check (gate V36 holds this
            # on genuine 0.1.0 certificates of every kind in the table)
            return rep.result(reg, strict)
        missing = [k for k in _SCHEMA if k not in cert]
        wrong = {k: f"{type(cert[k]).__name__} (schema: {_SCHEMA_TYPES[k]})"
                 for k in _SCHEMA if k in cert and not _schema_type_ok(k, cert[k], cert)}
        rep.add("schema fields present with the type the base schema names (taxa a non-empty list of "
                "str -- null only on a zero-site prior predictive; topology str -- null only on an R0 "
                "decidability certificate; model / register / suite_version str; prior str or a "
                "structured dict; capability_snapshot a dict; wall_seconds a finite "
                "non-negative real; dataset_sha256 a sha256 hex string or null) -- read with or "
                "without a dataset",
                "pass" if not (missing or wrong) else "fail",
                None if not (missing or wrong) else {"missing": missing, "wrong_type": wrong}, kind="structure")

        # the taxa COUNT is bound to the split label's arity with or without
        # a dataset: a quartet split key read in taxa order over five names
        # (or three) is unreadable, and no dataset is needed to see it -- a
        # recount from the certificate's own fields, never presence alone
        arity = _topology_arity(cert.get("topology"))
        if arity is not None and isinstance(cert.get("taxa"), list):
            oka = len(cert["taxa"]) == arity
            rep.add("taxa count bound to the split label's arity (a quartet split key names exactly "
                    "four taxa, read in taxa order) -- read with or without a dataset",
                    "pass" if oka else "fail",
                    None if oka else {"topology": _text_view(cert.get("topology"), 24), "n_taxa": len(cert["taxa"]),
                                      "arity": arity}, kind="value")
        if dataset is not None and cert.get("dataset_sha256") is None:
            rep.add("dataset_sha256 matches the provided dataset", "fail",
                    "the certificate names no dataset (a prior-predictive certificate "
                    "conditions on zero sites); verify it without dataset=", kind="refusal")
        elif dataset is not None:
            _want_sha = _dataset_sha_expected(cert, dataset)
            ok = _want_sha == cert.get("dataset_sha256")
            rep.add("dataset_sha256 matches the provided dataset",
                    "pass" if ok else "fail",
                    None if ok else {"cert": _text_view(cert.get("dataset_sha256"), 70),
                                     "recomputed": _want_sha}, kind="value")
            # a RECORDED alphabet that contradicts the rows: the same rows read
            # under the other alphabet reproduce the certificate's hash -- the
            # block's 'alphabet' is not the reading the rows were counted and
            # hashed under; said BY NAME (never only as a bare sha mismatch)
            _alt_note = None if ok else _alphabet_contradiction(cert, dataset)
            if _alt_note is not None:
                rep.add("dataset block alphabet is the reading the certificate's rows were hashed under (the same rows "
                        "read under the other alphabet reproduce dataset_sha256: the recorded alphabet contradicts the rows)",
                        "fail", _alt_note, kind="value")
            # the dataset hash is taxa-order independent by design; the
            # (taxa, topology, value) triple is a unit, so the certificate's
            # taxa ORDER must be the dataset's (a consistently reordered
            # certificate names a different split)
            okt = list(cert.get("taxa") or []) == list(dataset.taxa)
            rep.add("taxa order identical to the provided dataset's (the split label "
                    "is read in this order)", "pass" if okt else "fail",
                    None if okt else {"cert": _bounded_view(cert.get("taxa")), "dataset": _bounded_view(list(dataset.taxa)),
                                      "unlock": "pass the Dataset with taxa= in the certificate's order"}, kind="value")
        elif cert.get("dataset_sha256") is None and cert.get("kind") == "prior-predictive":
            # a zero-site prior predictive names no dataset (dataset_sha256
            # null by the schema): nothing to rehash -- informational
            rep.add("dataset_sha256 recheck", "skipped",
                    "not applicable: a zero-site prior-predictive certificate names no dataset (dataset_sha256 "
                    "null by the schema); informational, strict does not refuse it", kind="skip", informational=True)
        else:
            rep.add("dataset_sha256 recheck", "skipped",
                    "no dataset provided (the certificate carries the hash, "
                    "not the data)", kind="skip")

        if True:
            if reg == "R2-adequacy":
                # the R2 register of the adequacy-check kind has its own verifier
                # (gate V30); the R1 / R3 registers of the kind take the
                # adequacy-check branch below (gate V31)
                _verify_adequacy_r2(cert, dataset, recompute, rep)
            # strict is THREADED through every compound / leg path (the
            # sub-certificate calls below re-enter verify_certificate with
            # the same strict), so a skipped value check anywhere in the
            # certificate tree surfaces at the parent BY NAME (_leg_report):
            # a leg's named skip once folded into a parent 'pass'
            elif cert.get("kind") == "model-grade":
                _verify_grade(cert, dataset, recompute, rep, strict=strict)
            elif cert.get("kind") == "model-comparison":
                _verify_compare_all(cert, dataset, recompute, rep, strict=strict)
            elif cert.get("kind") == "topology-sum":
                _verify_topology_sum(cert, dataset, recompute, rep, strict=strict)
            elif cert.get("kind") == "adequacy-check":
                _verify_adequacy(cert, dataset, recompute, rep, strict=strict)
            elif cert.get("kind") == "prior-predictive":
                _verify_prior_predictive(cert, recompute, rep)
            elif cert.get("kind") == "pail-marginal":
                _verify_pail_marginal(cert, dataset, recompute, rep, strict=strict)
            elif cert.get("kind") == "pail-row":
                _verify_pail_row(cert, dataset, recompute, rep, strict=strict)
            elif reg == "R1":
                _verify_r1(cert, dataset, recompute, rep)
            elif reg in ("R2", "R2-one-sided"):
                _verify_r2(cert, dataset, recompute, rep)
            elif reg == "R3":
                _verify_r3(cert, dataset, recompute, rep)
            elif reg == "R0":
                _verify_r0(cert, dataset, rep)
            else:
                rep.add(f"known register ({_text_view(reg, 24)})", "fail", kind="refusal")
            # the certificate's TOP-LEVEL key set is CLOSED for every kind and
            # register (CERT_TOP_LEVEL_KEYS): a key the shipped producers never
            # write on this kind rides no verified certificate; and a register
            # certificate's displayed R0 pre-check summary is BOUND -- recounted
            # on the rows the lane saw (with the dataset) or NOT BOUND by a named
            # skip (without) -- never an unread reader-facing block.  Both rows
            # come AFTER the kind's own rows (the identity / label rows first)
            _bind_top_level_keys(cert, rep)
            if cert.get("kind") is None and reg in ("R1", "R2", "R2-one-sided", "R3"):
                if "r0_precheck" in cert:
                    _bind_r0_precheck(cert, dataset, rep)
                else:
                    # a register certificate WITHOUT its R0 pre-check summary (px.evidence writes one on every
                    # register certificate): a NAMED skip -- and REFUSED under strict, never a silently absent row
                    if strict:
                        rep.add(TITLE_R0PRE, "fail",
                                {"why": "STRICT: the certificate carries no r0_precheck block (px.evidence writes it on every "
                                        "register certificate) -- refused by name"}, kind="value")
                    else:
                        rep.add(TITLE_R0PRE, "skipped",
                                {"why": "SKIPPED BY NAME -- the certificate carries no r0_precheck block (px.evidence writes it on "
                                        "every register certificate; a certificate of an earlier format may lack it): nothing to "
                                        "recount; strict=True refuses its absence"}, kind="skip")
    except Exception as exc:
        if _is_resource_exhaustion(exc):
            # the verifier's own resource exhaustion during a recompute (a
            # MemoryError; the host refusing memory or a process at the shared
            # pool's fork -- OSError / BlockingIOError with errno ENOMEM or
            # EAGAIN -- a file descriptor (EMFILE / ENFILE), disk space
            # (ENOSPC) or a thread ("can't start new thread"); the pool's own
            # wrapped form) is NOT a malformed certificate and NOT its value
            # failure: named as such, by the ONE predicate every re-run guard
            # applies (_is_resource_exhaustion)
            rep.add("verifier resource exhaustion (MemoryError, or the host refusing memory / a process / a file "
                    "descriptor / disk space / a thread at the shared pool or inside a re-run -- OSError / "
                    "BlockingIOError ENOMEM / EAGAIN / EMFILE / ENFILE / ENOSPC, RuntimeError \"can't start new "
                    "thread\" -- during a check): the certificate is not verified here -- neither malformed nor "
                    "tampered by this evidence, never a value failure; re-run on a host with more of that resource "
                    "or with recompute=False",
                    "fail", f"{type(exc).__name__}: {exc}"[:160], kind="refusal")
        elif isinstance(exc, _AlphabetError):
            # the provided dataset's ALPHABET is not one the certificate's
            # lane reads (rows read as amino acids handed to a nucleotide
            # certificate, or nucleotide rows to a JC-SR4 one -- a recorded
            # alphabet that contradicts the rows lands here after the named
            # rows above): the alphabet law's own refusal, BY NAME, never a
            # 'certificate structure' failure
            rep.add("the provided dataset is read under an alphabet the certificate's lane computes on (nucleotide site "
                    "patterns for a nucleotide model, amino-acid rows for a recoded one): the dataset door's alphabet law "
                    "refused the recomputation BY NAME -- the certificate is not verified against these rows",
                    "fail", f"{type(exc).__name__}: {exc}"[:200], kind="refusal")
        elif isinstance(exc, _STRUCTURAL_ERRORS):
            _structural_failure(rep, exc)
        else:
            raise
    return rep.result(reg, strict)


def _structural_failure(rep, exc):
    """A structurally malformed certificate (a load-bearing field missing,
    None, or of the wrong type -- a string where the schema names a block,
    a list where it names a mapping, an int where it names the taxa list,
    an unhashable register) FAILS BY NAME here; the guard covers EVERY
    read of the certificate's content (the schema, dataset and
    version-window checks included), so the verifier never raises on the
    certificate's content (the pin layer's integrity errors are not
    certificate content and still propagate; SPEC 'Declared limits of the
    compound verifiers')."""
    rep.add("certificate structure: every load-bearing field present with the type its "
            "kind's schema names (a missing, null or wrongly typed field fails here BY NAME, "
            "never as an exception)", "fail",
            f"{type(exc).__name__}: {exc}"[:160], kind="structure")


def _is_resource_exhaustion(exc):
    """The ONE predicate every re-run guard applies: is this exception the
    VERIFIER's own resource exhaustion (never the certificate's value
    failure)?  A MemoryError; the host refusing memory or a process --
    OSError / BlockingIOError with errno ENOMEM or EAGAIN (the shared
    pool's fork on an exhausted host, a process limit) -- a file
    descriptor (EMFILE / ENFILE: the pool's pipes, a lane's log), disk
    space (ENOSPC: a lane's checkpoint or log) or a thread (the
    interpreter's RuntimeError "can't start new thread" at the pool's
    handler threads); and the pool layer's own wrapped form
    (lanes._pool.PoolResourceExhaustion, raised when the pool cannot be
    created or grown for one of those reasons).  The class is the pool
    layer's ONE tuple / predicate (lanes._pool._is_exhaustion), read here,
    never a second list.  Any other exception is what it is: an OSError
    with another errno (ENOENT) is a plain failure, a ValueError a
    structural one."""
    from .lanes._pool import PoolResourceExhaustion, _is_exhaustion
    if isinstance(exc, PoolResourceExhaustion):
        return True
    return _is_exhaustion(exc)


def _exhaustion_errnos():
    """The pool layer's errno tuple (the ONE list), for a reader."""
    from .lanes._pool import _EXHAUSTION_ERRNOS
    return _EXHAUSTION_ERRNOS



def _local_path(path, sha256=None):
    """Re-anchor an artifact path recorded by the PRODUCING install onto
    THIS install.  Certificates embed the producer's absolute pin paths
    (engine files, rigor docs, calibration records); the sha256 recorded
    beside each path stays the authority, so a certificate produced on one
    machine must verify on another.  Candidates, in order: the literal
    path when it exists here, then the path's bundle-relative tail (from
    its ``pins/`` or ``phyloexact/`` segment) re-anchored through the
    receiving install's own resolution layers -- ``$PHYLOEXACT_PIN_ROOT``
    / ``--pin-root`` first, then bundle-local.  With ``sha256`` given the
    recorded sha selects among them: the first candidate whose content
    matches wins, so a stale copy sitting at the producer's recorded
    absolute path never shadows the pin layer's correct bytes; when none
    matches, the first existing candidate is returned and the caller
    reports the sha mismatch on it.  Returns None when nothing resolves
    on this install."""
    if not path:
        return None
    from .lanes._pins import _pin_root, bundle_root
    cands = []
    p = str(path).replace("\\", "/")
    if not os.path.isabs(p) and p.split("/")[0] in ("pins", "phyloexact"):
        # a bundle-relative recorded path (shipped records): re-anchor through
        # the pin root and the bundle root, never the process cwd
        for root in (_pin_root(), bundle_root()):
            if root:
                cand = os.path.join(root, *p.split("/"))
                if os.path.exists(cand) and cand not in cands:
                    cands.append(cand)
    elif os.path.exists(path):
        cands.append(path)
    for seg in ("/pins/", "/phyloexact/"):
        i = p.rfind(seg)
        if i < 0:
            continue
        rel = p[i + 1:]
        for root in (_pin_root(), bundle_root()):
            if not root:
                continue
            cand = os.path.join(root, *rel.split("/"))
            if os.path.exists(cand) and cand not in cands:
                cands.append(cand)
    if not cands:
        return None
    if sha256:
        for cand in cands:
            if file_sha256(cand) == sha256:
                return cand
    return cands[0]


def _json_equal(a, b):
    """Equality of two JSON values BY VALUE: key order not read (sort_keys),
    numbers in one canonical spelling (_json_numbers_canonical: 2 and 2.0
    are one JSON number; a bool is not a number)."""
    import json
    try:
        return (json.dumps(_json_numbers_canonical(a), sort_keys=True)
                == json.dumps(_json_numbers_canonical(b), sort_keys=True))
    except Exception as _exc:
        if _is_resource_exhaustion(_exc):
            raise          # the verifier's own exhaustion: named at the top level, never a value failure
        return False


# ---- the SHIPPED R3 calibration tables, by estimator lane: pin keys of
# lanes._pins.  The verifier opens a table ONLY through the pin layer (the
# pin table's sha is the authority; a corrupt or edited table refuses by
# name, PinIntegrityError) and binds a certificate's recorded calibration
# sha to the PIN TABLE's sha for the LANE's table -- never to a file the
# certificate itself locates by path or sha.  The lane is DERIVED from the
# exact model label (_r3_lane_from_label); a lane ships its CURRENT table
# (the last pin of R3_CALIBRATION_PINS[lane]: JC v2, K2P v2 -- banked on
# the current estimator) and the earlier ones (JC v1; K2P v1 and its v1.1
# tail addendum), and the certificate's id selects WHICH shipped table's
# identity is bound, then every field is held to that table while the
# tolerances block is the one derived from the seed-sweep record.  GM
# ships no table: a GM certificate's calibration is never bound (a named
# failure) -- the lane's $PHYLOEXACT_GM_CALIBRATION unlock is a producer
# mechanism the verifier never reads.
# the CLOSED top-level key set of an R3 certificate (certs.base_certificate +
# certs.r3_block; the optional keys by route: the R0 pre-check, the R2
# availability note, a K2P BetaPrior's parameters, the free-kappa route's
# free_parameters / pinned_point / ml_fit)
R3_CERT_KEYS_REQUIRED = frozenset({"register", "model", "prior", "dataset_sha256", "taxa", "topology", "dataset",
                                   "suite_version", "capability_snapshot", "wall_seconds", "point", "calibration",
                                   "budget", "seed", "n_evals", "estimator_mode", "engine", "notes"})
R3_CERT_KEYS_OPTIONAL = frozenset({"r0_precheck", "r2_available", "prior_parameters", "free_parameters",
                                   "pinned_point", "ml_fit"})

def _bind_r3_lane_options(cert, lane_info, rep):
    """The R3 certificate's BY-ROUTE top-level options held per LANE (the
    lane the verifier resolved from the exact label): free_parameters /
    pinned_point / ml_fit only on the free-kappa plug-in lane (where
    pinned_point is required); prior_parameters only on the JC / K2P lanes
    (a BetaPrior's exact parameters, bound to the prior string elsewhere);
    r2_available present EXACTLY when the router names an R2 route for this
    model at this site count, and then EQUAL to the router's own block
    (evidence._r2_availability) -- an option foreign to the lane, or a junk
    value, fails by name."""
    lane = lane_info[0] if lane_info else None
    why = []
    for k in ("free_parameters", "pinned_point", "ml_fit"):
        if k in cert and lane != "free_kappa":
            why.append(f"{k!r} is a free-kappa plug-in option, foreign to the {lane!r} lane")
    if "prior_parameters" in cert and lane not in ("jc", "k2p"):
        why.append(f"'prior_parameters' (a BetaPrior's parameters) is foreign to the {lane!r} lane")
    exp_avail = None
    try:
        from .router import parse_model as _pm_av
        from .evidence import _r2_availability as _r2av
        lab = cert.get("model")
        tok = lab.split(" ")[0] if isinstance(lab, str) and lab else ""
        tok = {"GTR+Gamma4": "GTR+G"}.get(tok, tok)
        ms_ = None
        if lane == "free_kappa":
            pass                                   # its R2 twin is the free-kappa R2 lane; the block is emitted by that route
        elif tok and not tok.startswith("plugin:"):
            ms_ = _pm_av(tok)
        n_used = (cert.get("dataset") or {}).get("N_used") if isinstance(cert.get("dataset"), dict) else None
        if ms_ is not None:
            _tx_av = cert.get("taxa")
            exp_avail = _r2av(ms_, n_used if isinstance(n_used, int) and not isinstance(n_used, bool) else None,
                              len(_tx_av) if isinstance(_tx_av, list) else 4)
    except Exception as exc:
        if _is_resource_exhaustion(exc):
            raise
        exp_avail = "undetermined"
    got_avail = cert.get("r2_available", None)
    if exp_avail == "undetermined":
        if got_avail is not None and not (isinstance(got_avail, dict) and isinstance(got_avail.get("route"), str)):
            why.append("'r2_available' is not the router's availability block {route[, receipt]}")
    elif lane == "free_kappa":
        if got_avail is not None and not (isinstance(got_avail, dict) and isinstance(got_avail.get("route"), str)):
            why.append("'r2_available' is not the router's availability block {route[, receipt]}")
    else:
        if (got_avail is None) != (exp_avail is None) or (got_avail is not None and not _json_equal(got_avail, exp_avail)):
            why.append({"r2_available": "present EXACTLY when the router names an R2 route for this model at this N_used, and then "
                                        "equal to the router's own block", "cert": _bounded_view(got_avail), "router": _bounded_view(exp_avail)})
    ok = not why
    rep.add("R3 by-route options held to the LANE the verifier resolved (free_parameters / pinned_point / ml_fit only on the "
            "free-kappa plug-in lane; prior_parameters only on the JC / K2P lanes; r2_available present exactly when the router "
            "names an R2 route for the model at this N_used and then EQUAL to the router's block): a lane-foreign option or a "
            "junk value fails by name", "pass" if ok else "fail", None if ok else why[:2], kind="value")
    return ok


R3_CALIBRATION_PINS = {
    "jc": ("r3_calibration_table", "r3_calibration_table_v2"),
    "gtr": ("r3_calibration_table", "r3_calibration_table_v2"),
    "zoo": ("r3_calibration_table", "r3_calibration_table_v2"),
    "user": ("r3_calibration_table", "r3_calibration_table_v2"),
    "free_kappa": ("r3_calibration_table", "r3_calibration_table_v2"),
    "k2p": ("r3_calibration_table_k2p", "r3_calibration_table_k2p_v1_1", "r3_calibration_table_k2p_v2"),
    "gm": (),
}


def _cert_mode(cert):
    """The estimator mode an R3 certificate records (a short string), as the
    request coordinate the seeded re-run reproduces the point under; anything
    else (absent, not a string, over-long) reads as None -- the lane's default
    mode then names the rung table, and a point that ran under another mode
    does not reproduce."""
    m = cert.get("estimator_mode") if isinstance(cert, dict) else None
    return m if isinstance(m, str) and 0 < len(m) <= 16 else None


def _current_calibration(lane, mode=None):
    """(pin key, live table info) of the lane's ONE CURRENT calibration table:
    the newest pin of R3_CALIBRATION_PINS[lane] (the last), read through the
    pin layer, its tolerances block DERIVED FROM THE SEED-SWEEP RECORD for
    (lane, mode) (lanes.r3.calibration_info_for_pin); (None, None) for a lane
    that ships no table (GM).  Every grading fact, error bound and strict
    refusal reads THIS -- the certificate's calibration_id or its displayed
    tolerances never choose the reference."""
    from .lanes import r3 as l3
    keys = R3_CALIBRATION_PINS.get(lane, ())
    if not keys:
        return None, None
    return keys[-1], l3.calibration_info_for_pin(keys[-1], mode=mode, lane=lane)


def _shipped_calibration(lane, cal_id, mode=None):
    """(pin key, live table info) of the shipped table the certificate's
    calibration IDENTITY (id, sha, path, summary) is bound to: the lane's
    current table when the id is its id; an OLDER shipped table of the lane
    when the id is that one's (an accepted-prior identity -- _verify_r3 then
    holds its tolerances EQUAL to the current table's, so an older id never
    buys a laxer bound); the current table when no id matches (the id row
    then fails by name); (None, None) for a lane that ships no table (GM)."""
    from .lanes import r3 as l3
    keys = R3_CALIBRATION_PINS.get(lane, ())
    if not keys:
        return None, None
    cur_key, cur = _current_calibration(lane, mode)
    if cur.get("calibration_id") == cal_id:
        return cur_key, cur
    for key in keys[:-1]:
        info = l3.calibration_info_for_pin(key, mode=mode, lane=lane)
        if info.get("calibration_id") == cal_id:
            return key, info
    return cur_key, cur


def _live_r3_tolerance(cert, dataset=None):
    """The R3 leg's MEASURED absolute-deviation tolerance at its budget: the
    tolerances block the verifier DERIVES from the pin-held seed-sweep record
    for the leg's LANE (from the exact model label) and estimator mode, read
    through the ONE reader (lanes.r3.grading_state) at the guarded-integer
    budget with the regime verdict the verifier recomputes -- never the
    leg's own copy: the largest swept rung at or below the budget when it is
    graded and the request lies inside the regime; None otherwise (a lane /
    mode not swept, below the first swept rung, a dropped rung, outside the
    regime, the label naming no lane, a lane with no table)."""
    from .lanes.r3 import grading_state
    lane_info = _r3_lane_from_label(cert)
    if lane_info is None:
        return None
    key, live = _current_calibration(lane_info[0], _cert_mode(cert))   # the lane's ONE current record, never the id's choice
    if live is None:
        return None
    # the budget through the ONE guarded integer parser (never int(): a
    # float, a bool or a digit string is no budget and selects no tolerance)
    try:
        budget = _cert_int(cert.get("budget"))
    except ValueError:
        return None
    inside, why, _this, _decl = _r3_regime_verdict(cert, dataset)
    st = grading_state(live.get("tolerances"), budget, inside, why, _recorded_spread(cert))
    return st["tolerance"] if st["graded"] else None


def _recorded_spread(cert):
    """The replicate spread an R3 certificate's replicates block records
    (lanes.r3.spread_of; None when absent or malformed).  It enters the
    grading state as the producer entered it -- a spread above the class
    tolerance UNGRADES the point, a spread above a third of it widens the
    error figure; it never buys a figure below the class tolerance.  With the
    dataset the recorded replicates are held to the seeded re-run's own
    (_verify_r3: each replicate under law F1's bound, the spread recomputed),
    so a recorded spread is a reproduced number there, a displayed one
    without it (the point itself is unreproduced without the dataset)."""
    from .lanes.r3 import spread_of
    return spread_of(cert.get("replicates")) if isinstance(cert, dict) else None


def _r3_regime_verdict(cert, dataset=None):
    """(inside | None, reasons, this, declared): the calibration-regime
    membership of an R3 certificate's request RECOMPUTED by the verifier --
    the declared regime from the pin-held table the lane's calibration
    identity binds (lanes.r3.table_regime), the request's coordinates from
    the certificate's taxa count, its dataset block's N_used (bound to the
    dataset by _bind_dataset_block) and the mixed-site count m -- from the
    DATASET in the certificate's topology frame when given, else the
    displayed regime block's own m -- and its prior_parameters
    (lanes.r3.regime_verdict).  inside None when the lane ships no table or
    the label names no lane."""
    from .lanes import r3 as l3
    lane_info = _r3_lane_from_label(cert)
    if lane_info is None:
        return None, [], None, None
    cal = cert.get("calibration") if isinstance(cert.get("calibration"), dict) else {}
    try:
        key, _live = _shipped_calibration(lane_info[0], str(cal.get("calibration_id", "")), _cert_mode(cert))
    except Exception as exc:
        if _is_resource_exhaustion(exc):
            raise
        key = None
    if key is None:
        return None, [], None, None
    declared = l3.lane_regime(lane_info[0])            # the sweep lane's regime ('jc' / 'k2p'); any other lane: not swept
    taxa = cert.get("taxa") if isinstance(cert.get("taxa"), list) else []
    blk = cert.get("dataset") if isinstance(cert.get("dataset"), dict) else {}
    N = blk.get("N_used") if isinstance(blk.get("N_used"), int) and not isinstance(blk.get("N_used"), bool) else None
    m = None
    if dataset is not None and getattr(dataset, "n_taxa", None) == 4:
        try:
            from .router import parse_model as _pm
            ds_m = dataset
            if _label_recode(cert.get("model")) == "SR4" and getattr(dataset, "rows", None):
                from .lanes import r0 as _l0
                ds_m = Dataset.from_rows(_l0.recode_rows(dataset.rows, "SR4"), taxa=dataset.taxa, alphabet="nucleotide")
            m = ds_m.stats(cert.get("topology")).m
            N = ds_m.N
        except Exception as exc:
            if _is_resource_exhaustion(exc):
                raise
            m = None
    else:
        rg = cal.get("regime") if isinstance(cal.get("regime"), dict) else {}
        th = rg.get("this") if isinstance(rg.get("this"), dict) else {}
        m = th.get("m") if isinstance(th.get("m"), int) and not isinstance(th.get("m"), bool) else None
    pp = cert.get("prior_parameters") if isinstance(cert.get("prior_parameters"), dict) else None
    inside, why = l3.regime_verdict(declared, len(taxa), N, m, pp)
    return inside, why, {"n_taxa": len(taxa), "N": N, "m": m}, declared


# an R2 leg's error figure in a compound is the WIDTH of its certified log
# interval's float views (what the leg's own report prints: every float in the
# interval is within it of ln Z) -- ONE rule, recomputed from the leg's own
# certified endpoints; an earlier producer wrote the HALF-width, and a stored
# figure of that convention is recognised BY ITS VALUE (equal to the half-
# width recomputation), never by a label the certificate carries about itself
def _leg_error_live(cert, dataset=None, half_width=False):
    reg = cert.get("register")
    if reg == "R1":
        return 0.0
    if reg in ("R2", "R2-one-sided"):
        # the views through the type law (a JSON real, never a string)
        enc = cert.get("enclosure") if isinstance(cert.get("enclosure"), dict) else {}
        lo = _cert_float_view("logZ_lo_float", enc.get("logZ_lo_float"))
        hi = _cert_float_view("logZ_hi_float", enc.get("logZ_hi_float"))
        if not lo > float("-inf"):
            return float("inf")
        return 0.5 * (hi - lo) if half_width else (hi - lo)
    return _live_r3_tolerance(cert, dataset)


def _leg_errors_both(legs, dataset=None):
    """({tag: full-width figure}, {tag: half-width figure} or None): the legs'
    error figures under the ONE rule (an R2 leg's full directed interval
    width) and, when at least one leg is an R2 leg, under the earlier
    producers' half-width convention -- a stored figure is held to the first
    and RECOGNISED under the second by value (an informational row says so)."""
    full = {t: _leg_error_live(c, dataset) for t, c in legs.items()}
    if any(isinstance(c, dict) and c.get("register") in ("R2", "R2-one-sided") for c in legs.values()):
        half = {t: _leg_error_live(c, dataset, half_width=True) for t, c in legs.items()}
    else:
        half = None
    return full, half


def _same_fig(stored, want):
    """A stored error figure equal to the recomputed one (law F2, exact): None
    with None, inf with inf, else the float comparison of _fx_compare."""
    if stored is None or want is None:
        return stored is None and want is None
    if _is_inf_view(stored) or (isinstance(want, float) and math.isinf(want)):
        return _is_inf_view(stored) and isinstance(want, float) and math.isinf(want)
    return _fx_compare("error_nats", stored, want, 0.0, F2_LAW)[0]


_HALF_WIDTH_NOTE = ("the stored error figure(s) are the legs' HALF interval widths -- an earlier producer's convention, recognised "
                    "by VALUE against the legs' certified endpoints (the current rule prints the full width); informational, no "
                    "value is unverified")


# ---------------------------------------------------------------- R1 ----

_PIN_BY_SHA = None


def _pin_by_sha():
    """Reverse of the shipped pin table: sha256 -> pin key (the CURRENT
    authorities only; the accepted prior pins resolve through
    _pin_key_of_sha)."""
    global _PIN_BY_SHA
    if _PIN_BY_SHA is None:
        from .lanes._pins import PIN_SHA256
        _PIN_BY_SHA = {sha: key for key, sha in PIN_SHA256.items()}
    return _PIN_BY_SHA


# the pin keys that ARE engine identities (a certificate's engine.sha256
# resolves to one of these; a document's or a table's sha never names an
# engine): the vendored single-file engines, the spectral kit's two runner
# files, the R3 estimator front end and the package-code lane modules
ENGINE_PIN_KEYS = frozenset({
    "r0_decidability", "r1_engine", "jcr_engine", "k3st_engine", "r2_enclosure", "r2_enclosure_v2",
    "r2_enclosure_v3", "r3_estimator", "gm_lane", "r0_general_lane", "adequacy_lane", "free_r2_lane",
    "jcr_r2_lane", "gpu_kit_gpu_spec", "gpu_kit_core_spec"})


def _pin_key_of_sha(sha):
    """(pin key, HISTORY entry | None) for a recorded sha256: the key whose
    CURRENT authority it is (entry None), else the key whose accepted
    prior pin it is (lanes._pins.PIN_HISTORY: an accepted prior pin --
    superseded by a text-only change or a non-value code change, the class
    per entry -- the entry carried so the row can name the verdict), else
    (None, None) -- a sha in neither table names no pin this package
    ships.  The caller holds an ENGINE identity to ENGINE_PIN_KEYS."""
    if not isinstance(sha, str):
        return None, None
    key = _pin_by_sha().get(sha)
    if key is not None:
        return key, None
    from .lanes._pins import PIN_HISTORY, superseded_pin
    for k in PIN_HISTORY:
        e = superseded_pin(k, sha)
        if e is not None:
            return k, e
    return None, None


def _pin_sha_ok(key, sha):
    """(True, None) when ``sha`` is pin ``key``'s current authority,
    (True, verdict text) when it is an accepted prior pin of that key of a
    VERIFYING class, (False, refusal text) when it is a prior pin of a
    REFUSED class (an estimator change: the certificate is refused by name,
    the text says why), (False, None) otherwise -- the ONE reading of a
    certificate's recorded pin sha against the table and its HISTORY."""
    from .lanes._pins import pin_sha_status, superseded_verdict, superseded_refused, superseded_refusal
    st, e = pin_sha_status(key, sha)
    if st == "current":
        return True, None
    if st == "superseded":
        if superseded_refused(e):
            return False, superseded_refusal(e)
        return True, superseded_verdict(e)
    return False, None


def _engine_identity(cert, rep):
    """ONE sha-bound engine identity per certificate, resolved from the
    SHIPPED pin table by the recorded sha (never by path, stage or model
    text).  Returns the pin key ('r1_engine', 'jcr_engine', 'r2_enclosure'
    = the v1 enclosure module, 'r2_enclosure_v3', ...) or None after a
    named failure.  Every downstream decision -- which containment check
    applies, which box path must be present, which model / prior labels
    are admissible, which rigor document is required -- is DERIVED from
    this identity.  An engine sha the pin table does not carry fails by
    name; the local pinned file is hashed through the pin layer (pin_path),
    so a corrupt local copy also fails."""
    from .lanes._pins import pin_path, PinIntegrityError
    engine = cert.get("engine")
    if not isinstance(engine, dict):
        engine = {}                # a missing / malformed block names no engine
    sha = engine.get("sha256")
    key, sup = _pin_key_of_sha(sha)
    if key is not None and key not in ENGINE_PIN_KEYS:
        # the sha of a pinned DOCUMENT or table (a rigor note, an engine README,
        # a calibration table) is not an engine identity: refused by name here,
        # never a pass naming the document as the engine
        rep.add("engine identity resolved from the shipped pin table", "fail",
                f"engine sha256 {str(sha)[:16]}... resolves to the pin {key!r}, which is not an ENGINE pin (a document, "
                f"a table or a fixture); the certificate names no engine this package ships", kind="value")
        return None
    if key is None:
        # no hatch of any kind: a certificate whose engine sha neither the pin
        # table nor its HISTORY carries names no engine this package ships
        # (the spectral farm's runner files are pins like every other engine)
        rep.add("engine identity resolved from the shipped pin table", "fail",
                f"engine sha256 {_text_view(sha, 16)}... is not a shipped pin nor an accepted prior pin (recorded path "
                f"{str(engine.get('path'))[-60:]}); the certificate names no engine this "
                f"package ships", kind="value")
        return None
    try:
        pin_path(key)          # hashes the local pinned file against the authority
    except PinIntegrityError as exc:
        rep.add("engine identity resolved from the shipped pin table", "fail", str(exc)[:160], kind="refusal")
        return None
    declared = engine.get("pin")
    if declared is not None and declared != key:
        rep.add("engine identity resolved from the shipped pin table", "fail",
                f"the certificate's own pin label {_text_view(declared, 40)} contradicts the sha-resolved "
                f"identity {key!r}", kind="value")
        return None
    if sup is not None:
        # an ACCEPTED PRIOR PIN (lanes._pins.PIN_HISTORY): the recorded sha is
        # the pin's previous authority.  Superseded by a text-only / non-value
        # / reduction-order change: the certificate is an honest certificate of
        # the same engine and the row names the verdict, never a tamper.
        # Superseded by an ESTIMATOR CHANGE: the certificate's values came from
        # an estimator this package no longer ships -- REFUSED BY NAME (kind
        # refusal, the change and its date named), never a tamper and never a
        # reproduction attempt against different bytes
        from .lanes._pins import superseded_verdict, superseded_refused, superseded_refusal
        if superseded_refused(sup):
            rep.add("engine identity resolved from the shipped pin table", "fail",
                    f"{key}: {superseded_refusal(sup)}", kind="refusal")
            return None
        rep.add("engine identity resolved from the shipped pin table", "pass",
                f"{key}: {superseded_verdict(sup)}", kind="value")
        return key
    rep.add("engine identity resolved from the shipped pin table", "pass", key, kind="value")
    return key


def _engine_file_check(engine, rep):
    """Kept for callers outside the register verifiers: the engine sha must
    be a shipped pin (the pin layer hashes the local file)."""
    return _engine_identity({"engine": engine}, rep) is not None


_R1_GATE_SUFFIX = (" GATE-PROJECTION (b-marginal / JC-projection; ts/tv-blind; equals "
                   "JC69 of the folded counts, Thm 4.3)")


def _r1_lane_from_label(ident, cert):
    """The R1 lane a certificate claims, DERIVED from its sha-resolved
    engine identity and the EXACT model label the lanes emit -- never from
    a prefix or from free text alone:

      jcr_engine  -> 'JC+R (r=<R> integer rate classes, ladder 1..<R>,
                     Dirichlet(1,..,1) weights)' with R == engine.stats.R
      r1_engine   -> gate mode: 'JC69' | 'JC-SR4' | '<K2P-gate spec>' +
                     the GATE-PROJECTION suffix (the head parses to a K2P
                     spec with projection 'gate'); pair mode: 'K2P (mech
                     domain)' | 'K2P (rect domain)' with the domain equal
                     to engine.domain
      k3st_engine -> 'K3ST (phys|rect domain; three substitution types
                     alpha/beta/gamma, 64 translation classes)' with the
                     domain equal to engine.stats.domain AND engine.mode
                     byte-equal to lanes.k3st.mode_string(domain)
      the kit     -> 'JC69 (<runner>)' | 'JC-SR4 (<runner>)' with the
                     runner name bound to the runner file's identity

    Returns (lane, base_model, domain, want_prior, n_rates) or None."""
    from .evidence import _JC_PRIOR, _JCR_PRIOR, _K2P_PRIOR, _K3ST_PRIOR
    from .router import parse_model
    from .lanes import gpu as lgpu
    engine = cert.get("engine") or {}
    label = str(cert.get("model", ""))
    mode = str(engine.get("mode", ""))
    stats = engine.get("stats") or {}
    if ident == "k3st_engine":
        from .lanes import k3st as lk3
        for dom in lk3.DOMAINS:
            if label == lk3.model_label(dom):
                # the mode string is bound byte for byte to the lane's own
                # (its domain token can never contradict stats.domain)
                okm = (mode == lk3.mode_string(dom) and stats.get("domain") == dom
                       and dom in _K3ST_PRIOR)
                return ("k3st", "K3ST", dom, _K3ST_PRIOR[dom], None) if okm else None
        return None
    if ident == "jcr_engine":
        try:
            # the rate-class count through the ONE guarded integer parser
            # (the digit ceiling) BEFORE it is formatted into the label
            R = _cert_int(stats.get("R"))
            want = (f"JC+R (r={R} integer rate classes, ladder 1..{R}, "
                    f"Dirichlet(1,..,1) weights)")
        except (TypeError, ValueError):
            return None
        if label != want or "jcr" not in mode:
            return None
        return ("jcr", "JC+R", None, _JCR_PRIOR, R)
    if ident == "r1_engine":
        if label in ("JC69", "JC-SR4"):
            return ("gate", label, None, _JC_PRIOR, None) if "gate" in mode else None
        if label.endswith(_R1_GATE_SUFFIX):
            head = label[:-len(_R1_GATE_SUFFIX)]
            try:
                ms = parse_model(head)
            except ValueError:
                return None
            if ms.family == "K2P" and ms.projection == "gate" and "gate" in mode:
                return ("gate", "K2P-gate", None, _JC_PRIOR, None)
            return None
        for dom in ("mech", "rect"):
            if label == f"K2P ({dom} domain)":
                okm = ("pair" in mode and dom in mode and "gate" not in mode
                       and engine.get("domain") == dom)
                return ("pair", "K2P", dom, _K2P_PRIOR[dom], None) if okm else None
        return None
    for kit_engine, (key, runner, _desc) in lgpu.KIT_RUNNERS.items():
        if ident == key:
            for base in ("JC69", "JC-SR4"):
                if label == lgpu.model_label(base, kit_engine):
                    return ("kit", base, None, _JC_PRIOR, None)
            return None
    return None


_R1_BOUND_FORMS = {
    "gate": "256^N * lcm(1..N+1)^5",
    "pair": "256^N * lcm(1..2N+3)^10 (mech) / 256^N * lcm(1..N+1)^10 (rect)",
    "k3st": "256^N * lcm(1..N+2)^15 (phys) / 256^N * lcm(1..N+1)^15 (rect)",
    "kit": "256^N * lcm(1..N+1)^5 (Lemma-1)",
    "jcr": "256^N * lcm(1..rN+1)^5 * (N+r-1)!/(r-1)!",
}


def _r1_bound_envelope(lane, N, n_rates=None, domain=None):
    """(ok, why): whether an R1 lane's a-priori denominator bound may be
    built at site count N -- the lane's ONE front-door ceiling, the same
    constant the router refuses beyond, read BEFORE any lcm or factorial
    runs: router.JC_CPU_N_MAX for the gate lanes (JC69 / JC-SR4 / the K2P
    gate projection: the CPU exact route serves them up to it),
    router.K2P_PAIR_N_MAX for the K2P pair lane, router.k3st_feasible for
    K3ST, router.GPU_N_MAX for the spectral farm kit (the farm's own 31-bit
    prime supply at the top of its m-envelope), router.jcr_feasible or a
    receipted corner cell (jcr_micro_force_admits) for JC+R.  N is the
    certificate's recorded site count through the guarded integer parser;
    the bound itself is never built here."""
    from .router import jcr_feasible, k3st_feasible
    N = int(N)
    if lane == "jcr":
        r = int(n_rates)
        if r > JCR_MICRO_FORCE_R_MAX:
            # refused by name BEFORE router.jcr_feasible or the corner
            # predicate format the integer: the digit count is named, never
            # the value (router.jcr_feasible's own envelope is r <= JCR_R_MAX)
            return False, (f"r={_int_view(r)} exceeds JCR_MICRO_FORCE_R_MAX = {JCR_MICRO_FORCE_R_MAX}, "
                           f"the largest rate-class count any receipted corner cell admits (router.jcr_feasible's own "
                           f"envelope is r <= JCR_R_MAX = {JCR_R_MAX}); a long integer is not printed and no lattice is built")
        ok_env, why_env = jcr_feasible(N, n_rates)
        admit, why_force = jcr_micro_force_admits(N, n_rates)
        if ok_env or admit:
            return True, ("router.jcr_feasible: " + why_env) if ok_env else ("receipted corner cell: " + why_force)
        return False, f"router.jcr_feasible: {why_env}; receipted corner cells: {why_force}"
    if lane == "k3st":
        ok_env, why_env = k3st_feasible(N)
        return ok_env, f"router.k3st_feasible: {why_env}"
    if lane == "pair":
        ok_env = N <= K2P_PAIR_N_MAX
        return ok_env, (f"router.K2P_PAIR_N_MAX = {K2P_PAIR_N_MAX}, the K2P pair lane's site ceiling: N={N} "
                        f"{'<=' if ok_env else '>'} {K2P_PAIR_N_MAX}")
    if lane == "kit":
        ok_env = N <= GPU_N_MAX
        return ok_env, (f"router.GPU_N_MAX = {GPU_N_MAX}, the spectral farm's site ceiling (its 31-bit prime "
                        f"supply at the top of the m-envelope): N={N} {'<=' if ok_env else '>'} {GPU_N_MAX}")
    ok_env = N <= JC_CPU_N_MAX
    return ok_env, (f"router.JC_CPU_N_MAX = {JC_CPU_N_MAX}, the CPU exact route's site ceiling for the gate "
                    f"lanes: N={N} {'<=' if ok_env else '>'} {JC_CPU_N_MAX}")


def _rerun_register_row(rep, lane, one, lo, lo2):
    """The register of a re-run enclosure BOUND to the re-run's own lower
    endpoint (never to the certificate's Z_lo): lo2 <= 0 means the lane
    certified an upper bound only, so a positive certified lower bound is
    one no run of the lane made -- refused by name; lo2 > 0 forces a
    two-sided certificate.  ``lane`` names the re-run lane in the row's
    text ('stage-1', 'JC+R'); the row is ONE template for every lane.
    Returns True when the registers agree."""
    title = (f"{lane} enclosure register BOUND to the re-run -- one-sidedness READ "
             f"from the re-run's own lower endpoint (lo_rerun <= 0: an upper bound only, so the certificate "
             f"must be R2-one-sided with Z_lo equal to it; lo_rerun > 0: two-sided R2) -- a positive "
             f"certified lower bound where the re-run is non-positive is one no run of the lane certified, "
             f"refused BY NAME")
    one2 = (lo2 <= 0)
    if one2 and not one:
        rep.add(title, "fail",
                {"verdict": "lower bound not certified by the reproduction (the re-run's lower endpoint is "
                            "non-positive: the lane certified an upper bound only, and the certificate's positive "
                            "Z_lo is a lower bound no run of the lane made)",
                 "certified_Z_lo": str(lo)[:40], "reproduced_lo": str(lo2)[:40]}, kind="value")
        return False
    if one and not one2:
        rep.add(title, "fail",
                {"verdict": "certified one-sided, reproduction two-sided (the re-run certified a positive lower "
                            "endpoint; a one-sided certificate is not the lane's state)",
                 "certified_Z_lo": str(lo)[:40], "reproduced_lo": str(lo2)[:40]}, kind="value")
        return False
    rep.add(title, "pass", {"one_sided": bool(one2), "reproduced_lo": str(lo2)[:40]}, kind="value")
    return True


def _verify_r1(cert, dataset, recompute, rep):
    from .lanes import r1 as l1
    ident = _engine_identity(cert, rep)
    if ident is None:
        return
    try:
        Z = _frac(cert["value"])
    except Exception as e:
        if _is_resource_exhaustion(e):
            raise          # the verifier's own exhaustion: named at the top level, never a value failure
        rep.add("value parses as an exact fraction", "fail", repr(e), kind="structure")
        return
    rep.add("value parses as an exact fraction", "pass", kind="structure")

    engine = cert.get("engine") or {}
    mode = str(engine.get("mode", ""))
    stats = engine.get("stats") or {}
    N = stats.get("N")
    # every integer engine.stats carries (N; R on the JC+R lane) goes
    # through the ONE guarded integer parser BEFORE any label, bound or
    # engine reads it: a digit count above CERT_RATIONAL_DIGITS_MAX is
    # refused BY NAME here -- the field and the ceiling named, the integer
    # never printed -- so no cost and no report row follows an integer a
    # certificate sets (a 10^6-digit stats.R once reached the lattice power)
    try:
        N = _cert_int_field("engine.stats.N", N) if N is not None else None
        if stats.get("R") is not None:
            _cert_int_field("engine.stats.R", stats.get("R"))
    except ValueError as e:
        rep.add("engine.stats integers (N, R) through the ONE guarded integer parser BEFORE any label, bound or "
                "engine reads them (a digit count above CERT_RATIONAL_DIGITS_MAX refused by name: the field and the "
                "ceiling named, the integer never printed)", "fail", str(e)[:200], kind="structure")
        return
    # the lane, the model and the prior labels are DERIVED from the
    # sha-resolved engine identity and the EXACT label set the lanes emit
    # (a JC value relabelled 'HKY85', a JC gate value sold as a K2P pair
    # value, a prefix look-alike: all fail by name); the mode string is
    # bound to the value by the lattice bound below and by the recompute
    lane_info = _r1_lane_from_label(ident, cert)
    okb = lane_info is not None and cert.get("prior") == lane_info[3]
    rep.add("model and prior labels admissible for the sha-resolved engine identity: the "
            "EXACT label the lane emits (JC+R engine -> 'JC+R (r=R ...)'; K3ST engine -> "
            "'K3ST (phys|rect domain; ...)' with that domain's Lebesgue prior and engine.mode "
            "byte-equal to the lane's mode string for that domain; K2P engine gate "
            "mode -> 'JC69' | 'JC-SR4' | the K2P-gate GATE-PROJECTION label with the JC "
            "prior; pair mode -> 'K2P (mech|rect domain)' with that domain's Lebesgue prior; "
            "the spectral farm kit -> 'JC69 | JC-SR4 (<runner>)' with the JC prior)",
            "pass" if okb else "fail",
            None if okb else {"identity": ident, "model": str(cert.get("model"))[:70],
                              "mode": mode[:60], "prior": str(cert.get("prior"))[:80]}, kind="value")
    if lane_info is None:
        return
    lane, base, domain, _want_prior, n_rates = lane_info
    # the arity is the LANE's (every R1 lane is a quartet lane), read with
    # or without a dataset -- never the certificate's own topology field
    _lane_arity(rep, cert, f"R1 {lane} lane, {base}")
    is_gate, is_jcr, is_kit = lane == "gate", lane == "jcr", lane == "kit"
    is_k3st = lane == "k3st"

    # the dataset the engine SAW: a JC-SR4 label means the SR4-recoded rows
    # (the raw amino-acid rows have no ACGT site count of their own); a
    # JC-SR4 label over a count dataset is impossible by construction
    ds = dataset
    if base == "JC-SR4" and dataset is not None:
        if dataset.rows is None:
            rep.add("JC-SR4 label needs sequence rows (the SR4 recoding is a row "
                    "operation): a count dataset cannot have produced this value",
                    "fail", {"dataset_kind": dataset.kind}, kind="refusal")
            return
        from .lanes import r0 as l0
        ds = Dataset.from_rows(l0.recode_rows(dataset.rows, "SR4"), taxa=dataset.taxa)
    if is_kit:
        # the farm's self-gates and the kit module graph, bound to the pins
        from .lanes import gpu as lgpu
        from .lanes._pins import pin_sha256
        g = engine.get("farm_gates") or {}
        okg = (isinstance(g, dict) and all(g.get(k) is True for k in
                                            ("two_prime_sets_agree", "lemma1_denominator_divides",
                                             "holdout_residues_ok"))
               and isinstance(g.get("N"), int) and isinstance(g.get("m"), int)
               and N == g.get("N"))
        rep.add("spectral farm self-gates recorded and all passed (two prime sets agree, "
                "Lemma-1 divisibility, holdout residues) with N bound to engine.stats",
                "pass" if okg else "fail", None if okg else {"farm_gates": str(g)[:120]}, kind="value")
        kf = engine.get("kit_files") or {}
        kres = {name: _pin_sha_ok(key, kf.get(name)) for name, key in lgpu.KIT_FILE_PINS.items()}
        for name, key in lgpu.KIT_FILE_PINS.items():
            pin_sha256(key)       # the local pinned file held to its authority
        okk = all(r[0] for r in kres.values())
        sup_k = {name: r[1] for name, r in kres.items() if r[1]}
        rep.add("kit module graph: every recorded kit file sha (runner, CPU reference, "
                "grouping, CRT, kernel table, recurrence, mod-p products, spectral weights, pattern table, latent atoms, "
                "null-space search: the runners' whole import closure) equals its shipped pin or an accepted prior pin",
                "pass" if okk else "fail",
                (sup_k or None) if okk else {"recorded": {k: str(v)[:12] for k, v in kf.items()}}, kind="value")
    if dataset is not None and N is not None:
        okn = int(N) == int(ds.N)
        rep.add("engine stats N == the usable-site count of the dataset the lane saw "
                "(the SR4-recoded rows for a JC-SR4 label)", "pass" if okn else "fail",
                None if okn else {"stats_N": N, "dataset_N": ds.N,
                                  "raw_dataset_N": getattr(dataset, "N", None)}, kind="value")
    nu = (cert.get("dataset") or {}).get("N_used")
    if N is not None and nu is not None:
        try:
            oku = _cert_int_field("dataset.N_used", nu) == int(N)
            info_u = None if oku else {"N_used": _int_view(nu), "stats_N": _int_view(N)}
        except ValueError as e:
            oku, info_u = False, str(e)[:160]
        rep.add("certificate dataset block N_used == engine stats N (the count the engine saw)",
                "pass" if oku else "fail", info_u, kind="value")
    _bind_dataset_block(cert, dataset, rep)      # kind / N_used / dropped_columns held to the provided dataset, as on the compounds
    bound_title = "denominator-bound recheck (a-priori lattice bound)"
    if N is None:
        rep.add("denominator-bound recheck", "fail",
                "certificate lacks engine stats (N) to derive the bound", kind="structure")
    else:
        # the a-priori bound grows with the certificate's OWN site count (and
        # rate-class count), so the lane's ONE front-door ceiling
        # (_r1_bound_envelope: the constant the router refuses beyond) is
        # applied BEFORE any lcm or factorial runs, and with the dataset the
        # bound is built at the DATASET's N only -- beyond the ceiling, or at
        # a stats.N the dataset contradicts, the step is refused BY NAME in
        # every recompute mode, never a cost one certificate integer sets
        N_b = _cert_int(N)
        ok_env, why_env = _r1_bound_envelope(lane, N_b, n_rates, domain)
        if dataset is not None and N_b != int(ds.N):
            rep.add(bound_title, "fail",
                    f"engine stats N={N_b} contradicts the dataset the lane saw (N={ds.N}; failed by name "
                    f"above): the a-priori bound is built at the DATASET's site count only, never at one the "
                    f"certificate sets -- refused by name in every recompute mode", kind="value")
        elif not ok_env:
            rep.add(bound_title, "fail",
                    f"(N={N_b}" + (f", r={n_rates}" if is_jcr else "") + f") is outside the R1 {lane} lane's "
                    f"own front-door ceiling ({why_env}): no shipped route emits an R1 {base} certificate "
                    f"there, and the a-priori bound {_R1_BOUND_FORMS[lane]} is NOT built at a site count the "
                    f"certificate sets -- refused by name in every recompute mode, with or without the dataset", kind="refusal")
        elif is_jcr:
            from .lanes import jcr as ljcr
            desc, ok = ljcr.bound_check(Z, N_b, n_rates)
            rep.add(bound_title, "pass" if ok else "fail", desc, kind="value")
        elif is_k3st:
            from .lanes import k3st as lk3
            desc, ok = lk3.bound_check(Z, N_b, domain)
            rep.add(bound_title, "pass" if ok else "fail", desc, kind="value")
        elif is_kit:
            # the farm's Lemma-1 bound IS the JC gate lane's form
            # (256^N * lcm(1..N+1)^5), built by the same shipped function
            desc, ok = l1.bound_check(Z, N_b, "gate")
            rep.add("denominator-bound recheck (Lemma-1, spectral farm)",
                    "pass" if ok else "fail", desc, kind="value")
        else:
            desc, ok = l1.bound_check(Z, N_b, "gate" if is_gate else "pair",
                                      domain=domain)
            rep.add(bound_title, "pass" if ok else "fail", desc, kind="value")
        # the certificate's DISPLAYED denominator_bound block is the verifier's
        # own recomputation (the same shipped bound_check: its text and its
        # verdict) -- a reader-facing block that says anything else fails by name
        if ok_env and not (dataset is not None and N_b != int(ds.N)):
            _db = cert.get("denominator_bound")
            okdb_ = isinstance(_db, dict) and set(_db) == {"bound", "divides"} and _db.get("bound") == desc and _db.get("divides") is bool(ok)
            rep.add("the displayed denominator_bound block {bound, divides} == the verifier's own recomputed bound (text and "
                    "verdict, the same shipped bound_check)", "pass" if okdb_ else "fail",
                    None if okdb_ else {"cert": _bounded_view(_db), "recomputed": {"bound": desc[:120], "divides": bool(ok)}}, kind="value")
    # positivity: every R1 lane but the K2P certification rectangle
    # integrates a positive likelihood against a positive measure, so Z > 0
    # is derivable (lanes/r1.py: only D-rect may legitimately be negative)
    if domain != "rect":
        okz = Z > 0
        rep.add("value positive (Z > 0: a JC / JC+R / K2P-mech / K3ST-phys evidence is a "
                "positive integral; only the K2P / K3ST rect rectangles may be negative)",
                "pass" if okz else "fail", None if okz else str(Z)[:40], kind="value")

    topo = cert.get("topology")
    perm = TOPO_PERM.get(topo)
    if dataset is not None and perm is not None:
        # the theorem-grade ceiling needs only the data: every R1 lane's
        # prior has total volume <= 1 (JC / JC+R / rect proper or unit, mech
        # (2/3)^5), so Z <= prod_k (n_k/N)^{n_k} -- a fabricated value
        # above it fails here even where the recompute cannot run
        try:
            cap = _sup_ceiling(ds, perm)
            okc = Z <= cap
        except Exception as exc:                            # pragma: no cover
            if _is_resource_exhaustion(exc):
                raise          # the verifier's own exhaustion: named at the top level, never a value failure
            cap, okc = repr(exc), False
        rep.add("value below the sup ceiling of the data the lane saw (theorem: Z <= "
                "prod_k (n_k/N)^{n_k} for every i.i.d.-site model and every prior of "
                "volume <= 1)", "pass" if okc else "fail",
                None if okc else {"value": str(Z)[:40], "ceiling": str(cap)[:40]}, kind="value")
    # full recompute (the decisive check)
    if dataset is None:
        rep.add("full exact recomputation", "skipped", "needs the dataset", kind="skip")
        return
    if recompute is False:
        rep.add("full exact recomputation", "skipped",
                "recompute=False (the caller disabled every recompute; the dataset was given)", kind="skip")
        return
    if perm is None:
        rep.add("full exact recomputation", "skipped",
                f"non-key topology {_text_view(topo, 24)}", kind="skip")
        return
    m_stat = ds.stats(topo).m
    if is_jcr:
        from .lanes import jcr as ljcr
        from .router import jcr_feasible
        okf_env, why_env = jcr_feasible(ds.N, n_rates)
        if not okf_env:
            # the lane's own feasibility envelope, RECOMPUTED from the dataset's N
            # and the rate-class count the label carries: no shipped route emits
            # an R1 JC+R certificate outside it, so the value is unreproduced --
            # a refusal by name, never a skip resting on engine-id + denominator
            # bound.  recompute=True forces the exact micro engine ONLY inside
            # its recorded corner cells (jcr_micro_force_admits: the shared
            # ceilings JCR_MICRO_FORCE_N_MAX / JCR_MICRO_FORCE_LATTICE_MAX, the
            # same the R2 containment path applies); beyond them the certificate's
            # rate-class count never sets the verifier's cost -- refused BY NAME
            # at bounded cost in every mode
            admit, why_force = jcr_micro_force_admits(ds.N, n_rates)
            if not (recompute is True and admit):
                rep.add("full exact recomputation", "fail",
                        f"(N={ds.N}, r={n_rates}) is outside the JC+R lane's own feasibility "
                        f"envelope (router.jcr_feasible recomputed from the dataset's N and the "
                        f"certificate's rate-class count: {why_env}): no shipped route emits an R1 "
                        f"JC+R certificate there and the value is unreproduced"
                        + (f"; recompute=True does not force the exact micro engine beyond its "
                           f"recorded corner cells ({why_force}): the re-run is refused BY NAME, "
                           f"never run at a lattice the certificate's rate-class count sets"
                           if recompute is True else
                           f"; pass recompute=True to force the re-run inside the recorded corner "
                           f"cells (verify.jcr_micro_force_admits)"), kind="refusal")
                return
        _res1 = ljcr.jcr_evidence(ds.fold_counts(TOPO_PERM[topo]), n_rates,
                                  preflight=False)
        Z2 = _res1["Z"]
        ok = (Z2 == Z and str(Z2.numerator) == cert["value"]["num"]
              and str(Z2.denominator) == cert["value"]["den"])
        rep.add("full exact recomputation byte-identical",
                "pass" if ok else "fail",
                None if ok else {"cert": cert["value"],
                                 "recomputed":
                                 f"{Z2.numerator}/{Z2.denominator}"}, kind="value")
        _bind_r1_engine_stats(cert, _res1, rep)
        return
    if is_k3st:
        from .lanes import k3st as lk3
        from .router import k3st_feasible
        if not ds.raw_available:
            rep.add("full exact recomputation", "fail",
                    "a K3ST certificate over a folded-count dataset is "
                    "impossible: the lane needs raw pattern counts, so this "
                    "model label cannot have produced the value", kind="refusal")
            return
        okf_env, why_env = k3st_feasible(ds.N)
        if not okf_env:
            # the K3ST fence RECOMPUTED from the dataset's N (router.k3st_feasible,
            # the ONE fence the front door preflights every K3ST call on): the
            # router refuses beyond it, so no shipped route emits this
            # certificate and the value is unreproduced -- a refusal by name in
            # EVERY recompute mode.  recompute=True never forces the exact
            # micro engine beyond the fence: the engine's support grows by
            # about an order of magnitude per added site and no shipped
            # receipt bounds it there, so a dataset a certificate names must
            # never set the verifier's cost above the front door's own fence
            rep.add("full exact recomputation", "fail",
                    f"N={ds.N} is beyond the K3ST lane's own fence (router.k3st_feasible "
                    f"recomputed from the dataset's N: {why_env}): no shipped route emits an R1 "
                    f"K3ST certificate there and the value is unreproduced; refused BY NAME in "
                    f"every recompute mode -- recompute=True does not force the exact K3ST micro "
                    f"engine beyond the ONE fence the front door shares (router.K3ST_N_MAX), so no "
                    f"dataset a certificate names sets the verifier's cost above it", kind="refusal")
            return
        u64 = lk3.u64_from_raw_counts(ds.raw_pattern_counts(perm))
        _res1 = lk3.k3st_evidence(u64, domain, preflight=False)
        Z2 = _res1["Z"]
        ok = (Z2 == Z and str(Z2.numerator) == cert["value"]["num"]
              and str(Z2.denominator) == cert["value"]["den"])
        rep.add("full exact recomputation byte-identical",
                "pass" if ok else "fail",
                None if ok else {"cert": cert["value"],
                                 "recomputed":
                                 f"{Z2.numerator}/{Z2.denominator}"}, kind="value")
        _bind_r1_engine_stats(cert, _res1, rep)
        return
    if is_kit:
        # the farm computes the JC69 evidence: within the JC gate ceiling the
        # exact JC evaluator recomputes it; beyond it only the farm itself can,
        # which needs the GPU (recompute=True on a CUDA host), else a NAMED
        # skip -- never a pass, never a crash
        if ds.N <= RECOMPUTE_N_MAX:
            u36 = l1.u36_from_raw_counts(ds.raw_pattern_counts(perm) if ds.raw_available
                                         else ds.synth_raw_from_fold(perm))
            Z2 = l1.jc_evidence(u36)["Z"]
            ok = (Z2 == Z and str(Z2.numerator) == cert["value"]["num"]
                  and str(Z2.denominator) == cert["value"]["den"])
            rep.add("full exact recomputation byte-identical (the exact JC evaluator; the farm "
                    "computes the same JC69 evidence)", "pass" if ok else "fail",
                    None if ok else {"cert": cert["value"],
                                     "recomputed": f"{Z2.numerator}/{Z2.denominator}"}, kind="value")
            return
        from .capability import CAPABILITIES
        if recompute is True and CAPABILITIES.get("torch") and CAPABILITIES.get("cuda"):
            from .lanes import gpu as lgpu
            try:
                Z2, _g = lgpu.evidence_jc_large_m(ds.fold_counts(perm))
            except Exception as exc:
                if _is_resource_exhaustion(exc):
                    raise          # the verifier's own exhaustion: named at the top level, never a value failure
                rep.add("full exact recomputation (the GPU farm)", "fail",
                        f"{type(exc).__name__}: {str(exc)[:120]}", kind="refusal")
                return
            ok = (Z2 == Z and str(Z2.numerator) == cert["value"]["num"]
                  and str(Z2.denominator) == cert["value"]["den"])
            rep.add("full exact recomputation byte-identical (the GPU farm)",
                    "pass" if ok else "fail",
                    None if ok else {"cert": cert["value"],
                                     "recomputed": f"{Z2.numerator}/{Z2.denominator}"}, kind="value")
            return
        # the named skip says WHY the farm was not re-run: this host lacks
        # torch + CUDA, or -- on a CUDA host -- the caller did not ask for the
        # re-run (recompute='auto' / False never launches the GPU farm; pass
        # recompute=True); never a cause the host does not have
        has_gpu = bool(CAPABILITIES.get("torch") and CAPABILITIES.get("cuda"))
        why_gpu = (f"not re-run in this mode (recompute={recompute!r}): the GPU farm re-runs only under recompute=True "
                   "on this CUDA host -- pass recompute=True" if has_gpu else
                   "unverifiable on this host: needs the GPU farm (torch + CUDA)")
        rep.add("full exact recomputation", "skipped",
                f"{why_gpu}; N={ds.N} is beyond the exact JC evaluator's ceiling {RECOMPUTE_N_MAX}; the value rests "
                f"on the sha-bound kit identity, the farm's recorded self-gates and the "
                f"Lemma-1 bound", kind="skip")
        return
    if domain:
        # a pair-labelled certificate: the front door preflights EVERY pair
        # call on the lane's own feasibility envelope (router.k2p_pair_feasible,
        # measured on the same split), so no shipped route produces a pair
        # value outside it -- such a certificate is refused by name, never
        # skipped; and where the pair lane's recompute is out of reach but
        # the JC gate's is not, the exact JC evaluator runs as the NEGATIVE
        # reference: a JC gate value relabelled (mode, model, prior, domain
        # rewritten together) as a K2P pair value is reproduced by it and
        # refused by name
        okp, why = k2p_pair_feasible(ds.N, m_stat)
        rep.add("K2P pair certificate inside the pair lane's own feasibility envelope (the "
                "front door preflights every pair call on it: no shipped route produces a "
                "pair value outside it)", "pass" if okp else "fail",
                None if okp else {"envelope": why, "N": ds.N, "m": m_stat}, kind="refusal")
        if not okp:
            if ds.N <= RECOMPUTE_N_MAX:
                u36 = l1.u36_from_raw_counts(ds.raw_pattern_counts(perm) if ds.raw_available
                                             else ds.synth_raw_from_fold(perm))
                Zj = l1.jc_evidence(u36)["Z"]
                same = Zj == Z
                rep.add("a JC gate value relabelled as a K2P pair value is refused (the exact "
                        "JC evaluator, run as the negative reference, must NOT reproduce a "
                        "pair-labelled value)", "fail" if same else "pass",
                        {"cert": cert["value"], "jc_gate_value": f"{Zj.numerator}/{Zj.denominator}"}
                        if same else None, kind="value")
            return
    feasible = ((is_gate and ds.N <= RECOMPUTE_N_MAX)
                or (domain and k2p_pair_feasible(ds.N, m_stat)[0]))
    if not (feasible or recompute is True):
        rep.add("full exact recomputation", "skipped",
                f"UNVERIFIED beyond the recompute envelope (N={ds.N}, mode={mode!r}: beyond the exact "
                f"JC evaluator's ceiling RECOMPUTE_N_MAX = {RECOMPUTE_N_MAX}, computed from the dataset "
                f"and the label): the VALUE IS NOT VERIFIED here -- it rests on the engine identity and "
                f"the denominator bound only; pass recompute=True to force the exact recomputation, or "
                f"strict=True to refuse any certificate whose value check is skipped", kind="skip")
        return
    if ds.raw_available:
        u36 = l1.u36_from_raw_counts(ds.raw_pattern_counts(perm))
    else:
        u36 = l1.u36_from_raw_counts(ds.synth_raw_from_fold(perm))
    _res1 = (l1.jc_evidence(u36) if is_gate
             else l1.k2p_evidence(u36, domain))
    Z2 = _res1["Z"]
    ok = (Z2 == Z and str(Z2.numerator) == cert["value"]["num"]
          and str(Z2.denominator) == cert["value"]["den"])
    rep.add("full exact recomputation byte-identical",
            "pass" if ok else "fail",
            None if ok else {"cert": cert["value"],
                             "recomputed": f"{Z2.numerator}/{Z2.denominator}"}, kind="value")
    _bind_r1_engine_stats(cert, _res1, rep)


# ---------------------------------------------------------------- R2 ----

def _verify_r2(cert, dataset, recompute, rep):
    """R2 / R2-one-sided certificates, verified from ONE sha-bound engine
    identity (the shipped pin table, never path / stage / model text):

    * the v1 enclosure module (pin 'r2_enclosure') serves two lanes that
      the certificate's STRUCTURE separates -- stage-1 (a tensor
      Gauss-Legendre grid: node_count carries gl_nodes_per_axis, no
      budget, no pinned point) and the stage-2 v1 box path (node_count
      carries leaves); the v3 module (pin 'r2_enclosure_v3') is the
      stage-2 v3 box path only;
    * DERIVED requirements: stage-1 -> a JC-class model with the JC prior,
      the RIGOR.md pin, and the exact containment cross-check whenever a
      dataset is given (two-sided containment, or Z <= Z_hi when
      one-sided); stage-2 v1 -> box_path 'v1' if present (absent = v1: the
      module has no other box path), no partition gate claimed, the
      RIGOR.md pin; stage-2 v3 -> box_path 'v3', the partition identity
      PASSED at assembly with deficit 0, the v2 / v1 module shas equal to
      their pins, the RIGOR_V3.md pin; on either stage-2 path the model
      and prior labels are bound to the pinned point: a zoo certificate
      (pinned_point block) must carry the zoo's model description
      recomputed from that block and the zoo's pinned prior; the engine's
      own point must carry the engine's model description and prior;
    * the label law (SPEC rule 3): register and one_sided DERIVED from the
      certified lower endpoint; float views checked (upper always, lower
      iff positive).
    Documented limits: a stage-2 enclosure at a point other than the JC
    point has no exact reference, so a coherent stage-2 certificate with
    false endpoints is not detectable without re-running the engine; a
    narrower enclosure that still contains the reference is not detectable
    either.  A zoo certificate pinned AT the JC point (kappa 1, pi 1/4,
    ncat 1; e.g. the caller-pinned JC-limit leg of the shipped receipts)
    does have one -- the exact JC69 R1 value -- and the containment
    cross-check runs there."""
    from .lanes._pins import pin_sha256
    enc = cert.get("enclosure", {})
    engine = cert.get("engine", {}) or {}
    ident = _engine_identity(cert, rep)
    if ident is None:
        return
    _bind_dataset_block(cert, dataset, rep)      # every R2 lane (stage-1 / JC+R / v1 / v3 / free-kappa): kind / N_used / dropped_columns held to the provided dataset
    try:
        lo, hi = _frac(enc["Z_lo"]), _frac(enc["Z_hi"])
        mid, rad = _frac(enc["Z_mid"]), _frac(enc["Z_rad"])
    except Exception as e:
        if _is_resource_exhaustion(e):
            raise          # the verifier's own exhaustion: named at the top level, never a value failure
        rep.add("enclosure endpoints parse as exact rationals", "fail",
                repr(e), kind="structure")
        return
    rep.add("enclosure endpoints parse as exact rationals", "pass", kind="structure")
    ok = (lo == mid - rad) and (hi == mid + rad) and rad >= 0 and lo <= hi
    rep.add("endpoint arithmetic (lo = mid-rad, hi = mid+rad, rad >= 0), "
            "exact", "pass" if ok else "fail", kind="value")
    one = (lo <= 0)
    okl = (bool(cert.get("one_sided")) == one
           and cert.get("register") == ("R2-one-sided" if one else "R2"))
    rep.add("label-by-measurement law: register and one_sided DERIVED from the "
            "certified lower endpoint (R2-one-sided iff Z_lo <= 0)",
            "pass" if okl else "fail",
            None if okl else {"register": _text_view(cert.get("register"), 24), "one_sided": _text_view(cert.get("one_sided"), 12),
                              "Z_lo_positive": not one}, kind="value")
    # a certified upper bound above 1 is one no run of any R2 lane produced:
    # every lane integrates a site-pattern likelihood (at most 1) against a
    # proper prior of total mass 1 (the JC / JC+R / zoo branch-length cube,
    # the free-kappa law), so Z <= 1 and a wider-than-true enclosure that
    # crosses 1 is refused BY NAME in every mode, with or without a dataset
    okz1 = hi <= 1
    rep.add("certified upper bound Z_hi at most 1 (every R2 lane integrates a site-pattern likelihood, "
            "at most 1, against a proper prior of total mass 1: no run of any lane certifies an upper "
            "bound above 1; refused by name in every mode)", "pass" if okz1 else "fail",
            None if okz1 else {"Z_hi": f"{_int_view(hi.numerator)}/{_int_view(hi.denominator)}"[:120]}, kind="value")
    got_lo = enc.get("logZ_lo_float")
    got_hi = enc.get("logZ_hi_float")
    try:
        # law F3 (SPEC 'The float law'): each view through the type law (a
        # JSON real, never a string) and the log view of its exact endpoint
        # by the lane's one formula under the derived envelope E; the lower
        # view -inf exactly when Z_lo <= 0
        okf, info_f = _fx_all([("logZ_hi_float", got_hi, (_log_view(hi) if hi > 0 else float("nan")), _E_log(hi)),
                               ("logZ_lo_float", got_lo, (_log_view(lo) if lo > 0 else float("-inf")),
                                (_E_log(lo) if lo > 0 else 0.0))])
    except Exception as _exc:
        if _is_resource_exhaustion(_exc):
            raise          # the verifier's own exhaustion: named at the top level, never a value failure
        okf, info_f = False, {"error": f"{type(_exc).__name__}: {_exc}"[:120]}
    rep.add("log float views consistent with exact endpoints (upper always; lower "
            "iff Z_lo > 0, else -inf)", "pass" if okf else "fail", None if okf else info_f, kind="value")
    # the DIRECTED-rounding law of the float views (from _R2_DIRECTED_VIEWS_SINCE
    # on): logZ_lo_float <= ln Z_lo and ln Z_hi <= logZ_hi_float, decided exactly
    # (phyloexact.logview.encloses: the doubles as exact decimals against
    # high-precision logarithms) -- so the float pair encloses what the exact
    # pair encloses.  A certificate of an earlier format carries libm views
    # (nearest, ulps inside on either side): said here, informational; the
    # report's .interval is directed from the exact endpoints regardless
    _dir_title = ("float views DIRECTED: logZ_lo_float <= ln Z_lo and ln Z_hi <= logZ_hi_float, decided exactly "
                  "(the doubles as exact decimals against high-precision logarithms of the exact endpoints), so the "
                  "float pair encloses what the certified exact pair encloses")
    if (_suite_version_tuple(cert.get("suite_version")) or (0, 0, 0)) >= _R2_DIRECTED_VIEWS_SINCE:
        try:
            from .logview import encloses as _encl
            okd = _encl(_cert_float_view("logZ_lo_float", got_lo) if lo > 0 else float("-inf"),
                        _cert_float_view("logZ_hi_float", got_hi), lo, hi) if hi > 0 else True
        except Exception as _exc:
            if _is_resource_exhaustion(_exc):
                raise
            okd = False
        rep.add(_dir_title, "pass" if okd else "fail",
                None if okd else {"logZ_lo_float": _text_view(got_lo, 30), "logZ_hi_float": _text_view(got_hi, 30),
                                  "verdict": "a float view lies INSIDE the exact endpoint it displays (not directed)"}, kind="value")
    else:
        rep.add(_dir_title, "pass",
                f"informational: a certificate of {_text_view(cert.get('suite_version'), 24)} carries libm views (nearest-rounded, "
                f"possibly ulps inside the exact endpoints); directed views are written from "
                f"phyloexact-{'.'.join(map(str, _R2_DIRECTED_VIEWS_SINCE))} on, and the report's .interval is directed from the "
                "exact endpoints for every certificate", kind="info", informational=True)
    # the human-facing TEXT views bound to the exact endpoints: the certified
    # log string and the encoding note are recomputed from Z_mid / Z_rad by
    # the lanes' own formatter (lanes.r2.enclosure_views -- the pinned
    # module's fmpq_interval_log_str at its fixed precision and digit count
    # when Z_lo > 0, the fixed one-sided sentence otherwise, and the encoding
    # constant) and compared byte for byte: the string the shipped records
    # and the ship scripts print as lnZ was free text no check read
    _views_title = ("enclosure text views bound to the exact endpoints: logZ_enclosure and endpoint_encoding "
                    "recomputed byte for byte from Z_mid / Z_rad by the lanes' own pinned formatter "
                    "(lanes.r2.enclosure_views: the pinned module's fmpq_interval_log_str when Z_lo > 0, the fixed "
                    "one-sided sentence otherwise, the encoding constant) -- a display string the endpoints do not "
                    "produce fails here by name; without python-flint the string cannot be recomputed and the row is "
                    "a named skip (strict refuses)")
    try:
        from .lanes import r2 as _l2v
        from flint import fmpq as _fmpq
        want_views = _l2v.enclosure_views(_fmpq(mid.numerator, mid.denominator), _fmpq(rad.numerator, rad.denominator))
    except ImportError as _exc:
        rep.add(_views_title, "skipped",
                f"cannot be recomputed on this install (python-flint absent: the pinned formatter is arb-based): "
                f"{str(_exc)[:80]}", kind="skip")
    except Exception as _exc:
        if _is_resource_exhaustion(_exc):
            raise          # the verifier's own exhaustion: named at the top level, never a value failure
        rep.add(_views_title, "fail", f"the formatter refused the endpoints: {type(_exc).__name__}: {_exc}"[:160], kind="structure")
    else:
        okv_ = (enc.get("logZ_enclosure") == want_views["logZ_enclosure"]
                and enc.get("endpoint_encoding") == want_views["endpoint_encoding"])
        rep.add(_views_title, "pass" if okv_ else "fail",
                None if okv_ else {"recorded": {"logZ_enclosure": str(enc.get("logZ_enclosure"))[:80],
                                                "endpoint_encoding": str(enc.get("endpoint_encoding"))[:60]},
                                   "recomputed": {"logZ_enclosure": str(want_views["logZ_enclosure"])[:80],
                                                  "endpoint_encoding": want_views["endpoint_encoding"]}}, kind="value")
    # ---- the lane, DERIVED from the identity and the certificate's structure
    nc = cert.get("node_count") or {}
    if ident == "jcr_r2_lane":
        lane = "stage-1 JC+R"
    elif ident == "r2_enclosure_v3":
        lane = "stage-2 v3"
    elif ident == "free_r2_lane":
        # the free-kappa lane's own module pin (lanes/free_r2.py): the code
        # that built the kappa-interval transition balls, the tiling, the
        # masses and the assembly; the v3 per-box engine it drove is bound
        # below through engine.v3_engine
        lane = "free-kappa"
    elif ident == "r2_enclosure":
        # the v1 module serves two lanes; the lane is RESOLVED from the
        # engine block the pinned module itself emits for each (the stage
        # string, the entry point and the method sentence of lanes.r2 --
        # recomputed constants, compared byte for byte), and the two sets
        # of witnesses must not mix: a certificate carrying the stage-1
        # witnesses AND a stage-2 field, or neither lane's witnesses, fails
        # here BY NAME -- never a lane chosen by which optional fields the
        # certificate happens to carry (a stage-1 enclosure once opted out
        # of its containment by adding node_count.leaves)
        lane, why_lane = _v1_lane_of(cert, engine)
        if lane is None:
            rep.add("lane RESOLVED from the pinned v1 module's own engine witnesses (stage string, entry "
                    "point, method sentence as lanes.r2 emits them for stage-1 / the stage-2 v1 box path): "
                    "exactly one lane's witnesses present, never a lane chosen by field presence",
                    "fail", _bounded_view(why_lane), kind="value")
            return
    else:
        rep.add("engine identity is an R2 enclosure engine", "fail", _text_view(ident, 60), kind="value")
        return
    rep.add(f"lane derived from the engine identity and the engine block's own witnesses: {lane}", "pass",
            {"identity": ident, "node_count": _bounded_view(nc)}, kind="info")
    # the arity is the LANE's (every R2 enclosure lane integrates the five
    # branch variables of a quartet), read with or without a dataset
    _lane_arity(rep, cert, f"R2 {lane} lane")
    # ---- rigor document bound to the lane
    if lane == "free-kappa":
        # the free-kappa lane's own rigor note, a shipped pin (free_r2_rigor)
        rigor_key = "free_r2_rigor"
    elif lane == "stage-1 JC+R":
        rigor_key = "r2_rigor_jcr"
    else:
        rigor_key = "r2_rigor_v3" if lane == "stage-2 v3" else "r2_rigor"
    want_rigor = pin_sha256(rigor_key)
    rd = cert.get("rigor_doc", {}) or {}
    # the recorded sha against the pin's current authority OR an accepted
    # prior pin of the same key (lanes._pins.PIN_HISTORY: RIGOR.md was
    # rewritten by a text-only change; the certificates issued under the
    # previous bytes verify, the row naming the superseded verdict)
    okr, sup_r = _pin_sha_ok(rigor_key, rd.get("sha256"))
    okr = okr and want_rigor is not None
    rep.add("rigor document bound to the lane (RIGOR_V3.md on the v3 path, RIGOR.md on the stage-1 / "
            "v1 paths, RIGOR_FREE_KAPPA.md on the free-kappa lane; sha == the shipped pin or an accepted prior pin)",
            "pass" if okr else "fail",
            (sup_r if okr else {"recorded": str(rd.get("sha256"))[:16], "want": want_rigor[:16]}), kind="value")
    # ---- box path / partition gate requirements, derived.  The gate and the
    #      node count are held to their lane's EXACT key sets (an extra key
    #      rides no passing certificate) and to their SHAPE (a bare string
    #      where a mapping is expected is a by-name row, never an
    #      AttributeError through the structural backstop)
    bp = cert.get("box_path")
    pg_raw = cert.get("partition_gate")
    pg = pg_raw if isinstance(pg_raw, dict) else {}
    pg_shape = pg_raw is None or isinstance(pg_raw, dict)
    nc_raw = cert.get("node_count")
    nc_shape = nc_raw is None or isinstance(nc_raw, dict)
    if not (pg_shape and nc_shape):
        rep.add("R2 certificate shape: partition_gate and node_count are mappings (or absent)", "fail",
                {"partition_gate": type(pg_raw).__name__, "node_count": type(nc_raw).__name__}, kind="structure")
    if lane in ("stage-1", "stage-2 v3", "free-kappa", "stage-2 v1") and "stats" in engine:
        # only the JC+R lane emits an engine.stats block (held to its exact key
        # set in its own structure row); on these lanes one is an unread rider
        rep.add("R2 certificate shape: no engine.stats block on this lane (only the JC+R lane carries one; an unread "
                "block rides no passing certificate)", "fail", {"lane": lane, "stats": type(engine.get("stats")).__name__}, kind="structure")
    def _finite_real(x):
        return _real_number(x) and math.isfinite(float(x))
    V3_GATE_KEYS = {"passed", "leaves", "deficit", "deficit_float"}
    FREE_GATE_KEYS = {"passed", "deficit", "note"}
    V1_GATE_KEYS = {"passed", "note"}
    if lane == "stage-2 v3":
        # the gate's flags are READ (the certificate carries no leaf-box
        # witness to re-derive the volume sum from); the two leaf witnesses
        # it does carry -- the gate's own leaf count and node_count.leaves
        # -- are BOUND to each other, and the identity itself is a NAMED
        # skip below (strict refuses), never a pass of a flag read
        try:
            _pgl = _cert_int(pg.get("leaves"))
            _ncl = _cert_int((cert.get("node_count") or {}).get("leaves"))
            okw = _pgl == _ncl and _pgl > 0
        except (TypeError, ValueError):
            okw = False
        _nc3 = cert.get("node_count")
        oknc = isinstance(_nc3, dict) and set(_nc3) == {"leaves"}
        okgk = isinstance(pg_raw, dict) and set(pg_raw) == V3_GATE_KEYS and _finite_real(pg.get("deficit_float")) and float(pg.get("deficit_float")) == 0.0
        okp = (bp == "v3" and pg.get("passed") is True and str(pg.get("deficit")) == "0" and okw and oknc and okgk)
        rep.add("v3 box path: box_path 'v3' present; the certificate DECLARES the exact-Fraction "
                "partition identity passed at assembly (partition_gate.passed with deficit 0 -- flags "
                "READ, not recomputed), partition_gate is EXACTLY {passed, leaves, deficit, deficit_float} "
                "(deficit_float the real 0.0) and node_count EXACTLY {'leaves'} (no unread key or value rides the certificate) and the gate's own "
                "leaf count equals node_count.leaves (the two leaf witnesses the certificate carries agree; "
                "a typed gate without the lane's leaf count fails here by name)",
                "pass" if okp else "fail",
                None if okp else {"box_path": _bounded_view(bp), "partition_gate": _bounded_view(pg),
                                  "node_count": _bounded_view(_nc3)}, kind="value")
        rep.add("v3 partition identity (the exact-Fraction volume sum over the leaf boxes)", "skipped",
                "DECLARED by the certificate, not recomputed: the v3 lane emits the gate's verdict and its "
                "leaf count, never the leaf-box list, so the volume sum / deficit cannot be re-derived from "
                "the certificate (a documented limit; the identity rests on the sha-bound engine, which "
                "refuses to emit a failed gate); strict refuses", kind="skip")
        # through _pin_sha_ok (current OR an accepted prior pin of the key,
        # the superseded verdict lifted into the row) like every recorded sha
        okg2, sup2 = _pin_sha_ok("r2_enclosure_v2", engine.get("v2_sha256")); okg1, sup1 = _pin_sha_ok("r2_enclosure", engine.get("v1_sha256"))
        okg = okg2 and okg1
        rep.add("v3 module graph: the recorded v2 and v1 module shas are their shipped pins (current or an accepted prior pin, the verdict named)",
                "pass" if okg else "fail",
                ({"superseded": [x for x in (sup2, sup1) if x]} if (okg and (sup2 or sup1)) else None) if okg else
                {"v2": str(engine.get("v2_sha256"))[:16], "v1": str(engine.get("v1_sha256"))[:16]}, kind="value")
    elif lane == "free-kappa":
        # the lane's top-level gate is its typed summary of the per-box
        # gates (flags READ); the per-box gates' leaf counts are bound to
        # their boxes and summed against node_count.leaves inside
        # _verify_r2_free, where the per-box identities are a NAMED skip
        okgk = (isinstance(pg_raw, dict) and set(pg_raw) <= FREE_GATE_KEYS and {"passed", "deficit"} <= set(pg_raw)
                and ("note" not in pg_raw or (isinstance(pg_raw.get("note"), str) and len(pg_raw["note"]) <= 400)))
        try:
            _boxes = (cert.get("theta_partition") or {}).get("boxes") if isinstance(cert.get("theta_partition"), dict) else None
            oknk = (isinstance(nc_raw, dict) and set(nc_raw) == {"kappa_boxes", "leaves"} and _cert_int(nc_raw.get("kappa_boxes")) > 0
                    and _cert_int(nc_raw.get("leaves")) > 0
                    # BOUND, not only typed: the box count is the theta partition's own box list length
                    and isinstance(_boxes, list) and _cert_int(nc_raw.get("kappa_boxes")) == len(_boxes))
        except (TypeError, ValueError):
            oknk = False
        okp = (bp == "v3" and pg.get("passed") is True and str(pg.get("deficit")) == "0" and okgk and oknk)
        rep.add("free-kappa lane: box_path 'v3' present and the certificate DECLARES every kappa-box's "
                "exact-Fraction u-partition identity passed at assembly (the top-level partition_gate "
                "flags READ, not recomputed; the per-box gates and their leaf witnesses are bound in the "
                "free-kappa rows, the identities themselves a named skip there); partition_gate is EXACTLY "
                "{passed, deficit[, note: a short string]} and node_count EXACTLY {kappa_boxes, leaves} (positive integers "
                "through the guarded parser, kappa_boxes == len(theta_partition.boxes); no unread key or value rides)",
                "pass" if okp else "fail", None if okp else {"box_path": _bounded_view(bp), "partition_gate": _bounded_view(pg_raw),
                                                             "node_count_keys": _bounded_view(sorted(map(str, nc_raw)) if isinstance(nc_raw, dict) else nc_raw)}, kind="value")
        v3e = engine.get("v3_engine")
        v3e = v3e if isinstance(v3e, dict) else {}
        ok3, sup3 = _pin_sha_ok("r2_enclosure_v3", v3e.get("sha256")); ok2, sup2 = _pin_sha_ok("r2_enclosure_v2", engine.get("v2_sha256"))
        ok1, sup1 = _pin_sha_ok("r2_enclosure", engine.get("v1_sha256"))
        okg = (v3e.get("pin") == "r2_enclosure_v3" and ok3 and ok2 and ok1)
        rep.add("free-kappa lane drove the pinned v3 per-box engine: engine.v3_engine names pin "
                "r2_enclosure_v3 with its shipped sha, and the recorded v2 / v1 module shas are their pins (current or an "
                "accepted prior pin, the verdict named)",
                "pass" if okg else "fail",
                ({"superseded": [x for x in (sup3, sup2, sup1) if x]} if (okg and (sup3 or sup2 or sup1)) else None) if okg else
                {"v3_engine": {k: str(v)[:24] for k, v in v3e.items()},
                 "v2": str(engine.get("v2_sha256"))[:16], "v1": str(engine.get("v1_sha256"))[:16]}, kind="value")
    elif lane == "stage-2 v1":
        okgk = pg_raw is None or (isinstance(pg_raw, dict) and set(pg_raw) <= V1_GATE_KEYS
                                  and ("note" not in pg_raw or (isinstance(pg_raw.get("note"), str) and len(pg_raw["note"]) <= 400)))
        okp = (bp in (None, "v1")) and (pg.get("passed") is None) and okgk
        rep.add("v1 box path: box_path absent or 'v1' (the v1 module has no other path); no partition "
                "gate claimed (partition_gate absent or EXACTLY {passed: null[, note: a short string]}: no unread key or value rides)",
                "pass" if okp else "fail",
                None if okp else {"box_path": _bounded_view(bp), "partition_gate": _bounded_view(pg_raw)}, kind="value")
    else:
        okp = (bp is None and pg_raw in (None, {}))
        rep.add("stage-1: no box path and no partition gate claimed", "pass" if okp else "fail",
                None if okp else {"box_path": _bounded_view(bp), "partition_gate": _bounded_view(pg)}, kind="structure")
    # ---- model / prior labels bound to the lane and, on stage 2, to the pinned point
    from .evidence import _JC_PRIOR, _GTR_PRIOR
    model = str(cert.get("model", ""))
    jc_reference = False          # an exact JC69 reference applies to this certificate
    if lane == "free-kappa" or cert.get("free_parameters"):
        # the free-kappa lane (lanes.free_r2) binds its own labels (the
        # model and prior recomputed from the pinned pi and its mode), the
        # tiling and the masses; its identity is its own module pin, and a
        # free-parameter claim on any other R2 identity (or a free_r2_lane
        # identity without one) fails by name
        okfl = (lane == "free-kappa") and bool(cert.get("free_parameters"))
        rep.add("free-parameter certificate: identity == the free-kappa lane's own pin (free_r2_lane) "
                "and the lane identity carries free_parameters (never a free-parameter claim on a "
                "pinned-point engine identity)", "pass" if okfl else "fail",
                None if okfl else {"lane": lane, "free_parameters": cert.get("free_parameters")}, kind="value")
        if okfl:
            _verify_r2_free(cert, lo, hi, engine, rep, dataset=dataset, recompute=recompute)
    elif lane == "stage-1 JC+R":
        # the EXACT label the JC+R enclosure lane emits, with R bound to the
        # certificate's own rate-class count (engine.stats.R)
        from .evidence import _JCR_PRIOR
        try:
            R = _cert_int((engine.get("stats") or {}).get("R"))
            want = (f"JC+R (r={R} integer rate classes, ladder 1..{R}, "
                    f"Dirichlet(1,..,1) weights)")
        except (TypeError, ValueError):
            want = None
        okm = want is not None and model == want and cert.get("prior") == _JCR_PRIOR
        rep.add("JC+R enclosure labels: exactly 'JC+R (r=R integer rate classes, ladder 1..R, "
                "Dirichlet(1,..,1) weights)' with R == engine.stats.R and the JC+R (Dirichlet "
                "weight) prior", "pass" if okm else "fail",
                None if okm else {"model": model[:70], "want": str(want)[:70],
                                  "prior": str(cert.get("prior"))[:60]}, kind="value")
        _verify_r2_jcr_structure(cert, engine, dataset, rep, mid, rad, recompute)
    elif lane == "stage-1":
        # the EXACT label set the stage-1 lane emits (JC69; JC-SR4 on sequence
        # rows, the router serves no other family here), never a prefix
        okm = model in ("JC69", "JC-SR4") and cert.get("prior") == _JC_PRIOR
        rep.add("stage-1 labels: exactly 'JC69' or 'JC-SR4' with the JC prior (the only "
                "models the stage-1 lane serves)", "pass" if okm else "fail",
                None if okm else {"model": model[:60], "prior": str(cert.get("prior"))[:60]}, kind="value")
        if not okm:
            return
        jc_reference = True
    else:
        pt = cert.get("pinned_point")
        ppt = None
        if pt is not None:
            # EVERY pinned-point rational through the ONE guarded parser
            # BEFORE the lane's model_desc / is_jc_point reads it (a pi[0]
            # of '1e30000000' once cost Fraction() seconds inside is_jc_point
            # and verified ok=True)
            try:
                ppt = _cert_pinned_point(pt)
            except _STRUCTURAL_ERRORS as e:
                rep.add("stage-2 pinned_point block parses through the ONE guarded parser (verify._cert_fraction: "
                        "pi, s, kappa, alpha as 'num/den' decimal strings -- exponent / float notation and a digit "
                        "string above CERT_RATIONAL_DIGITS_MAX refused by name; ncat a small integer; pinned_by one "
                        "of engine / ml_fit / caller) BEFORE any lane code reads it", "fail",
                        f"{type(e).__name__}: {e}"[:160], kind="structure")
                return
            rep.add("stage-2 pinned_point block parses through the ONE guarded parser (verify._cert_fraction) "
                    "BEFORE any lane code reads it", "pass", kind="structure")
            if ppt["kappa"] is not None:
                # the HKY form's exchangeability vector is a VALUE the verifier
                # derives from kappa and binds the recorded s to (exact
                # Fractions) before any lane reads either: the label names
                # kappa and the re-run runs at s, so an s edit with kappa
                # kept, or a kappa relabel with s kept, fails HERE by name
                okb = bool(ppt["s_bound"])
                rep.add("stage-2 pinned_point.s BOUND to the exchangeability vector DERIVED from pinned_point.kappa "
                        "([1, kappa, 1, 1, kappa, 1] in exact Fractions; a recorded s must EQUAL it, an absent s is the "
                        "derived vector) -- the label reads kappa and the re-run reads s, so the two are bound here "
                        "before any lane reads either", "pass" if okb else "fail",
                        None if okb else {"recorded_s": [str(x) for x in (ppt["s_recorded"] or [])],
                                          "derived_s": [str(x) for x in ppt["s"]], "kappa": str(ppt["kappa"]),
                                          "why": "pinned_point.s is not the vector derived from pinned_point.kappa"},
                        kind="value")
                if not okb:
                    return
        if ppt is not None and ppt["pinned_by"] != "engine":
            from .lanes import zoo_r2 as lz2
            fam = ("HKY" if ppt["ncat"] == lz2.FAMILY_NCAT["HKY"] and ppt["kappa"] is not None
                   else ("GTRG4" if ppt["ncat"] == lz2.FAMILY_NCAT["GTRG4"] else None))
            try:
                want_model = lz2.model_desc(fam, pt) if fam else None
            except Exception as _exc:
                if _is_resource_exhaustion(_exc):
                    raise          # the verifier's own exhaustion: named at the top level, never a value failure
                want_model = None
            want_prior = {"branch_lengths": "t_e = -(3/4) ln u_e, u_e ~ U(0,1) iid on the 5 edges (the R2 engine's cube)",
                          "substitution_parameters": "pinned (see pinned_point)"}
            by = ppt["pinned_by"]
            okm = (want_model is not None and model == want_model and cert.get("prior") == want_prior
                   and "zoo_lane" in engine and by in ("ml_fit", "caller")
                   and (("ml_fit" in cert) == (by == "ml_fit")))
            rep.add("zoo pinned-point labels: the model description recomputed from the pinned_point "
                    "block (family from ncat / kappa; who pinned it) and the zoo's pinned prior; "
                    "zoo lane recorded; an ml_fit block iff the lane fitted the point",
                    "pass" if okm else "fail",
                    None if okm else {"model": model[:70], "recomputed": str(want_model)[:70]}, kind="value")
            if by == "ml_fit" and "ml_fit" in cert:
                _ml_fit_pi_binding(rep, cert, {"pi": [str(x) for x in ppt["pi"]]},
                                   "zoo pinned point 'rationalized from the ML fit'")
            # the JC point is READ from the PARSED block (ncat 1, every
            # exchangeability 1 -- derived from kappa on an HKY point --
            # every frequency 1/4), never from the raw block's key set: a
            # block with s omitted or null IS the JC point when kappa is 1
            jc_reference = okm and _is_jc_point_parsed(ppt)
        else:
            from .lanes import r2 as l2
            try:
                want_model = l2.gtr_model_desc()
            except Exception as _exc:
                if _is_resource_exhaustion(_exc):
                    raise          # the verifier's own exhaustion: named at the top level, never a value failure
                want_model = None
            okm = (want_model is not None and model == want_model and cert.get("prior") == _GTR_PRIOR
                   and "zoo_lane" not in engine)
            rep.add("engine pinned-point labels: the model description equals the pinned engine's own "
                    "GTR+Gamma point and the prior is the engine's branch prior",
                    "pass" if okm else "fail", None if okm else {"model": model[:70], "recomputed": str(want_model)[:70]}, kind="value")
            if ppt is not None:
                # an engine-pinned point block is BOUND to the pinned module's
                # own constants (lanes.r2._enc(): GTR_PI, GTR_S, ALPHA, NCAT),
                # a witness no relabel forges by strings
                okb, info_b = _engine_point_bound(ppt)
                rep.add("engine pinned_point block bound to the pinned module's own GTR+Gamma point (pi, s, "
                        "alpha, ncat recomputed from lanes.r2._enc()'s constants; pinned_by 'engine')",
                        "pass" if okb else "fail", info_b, kind="value")
                okm = okm and okb
        # the DISPLAYED engine.stage and method texts are BOUND: recomputed from the resolved lane (v3 / v1 box
        # path by the engine identity), the entry point and the parsed pinned point through the producers' ONE table
        # (evidence.r2_stage2_texts) and compared byte for byte -- a reader-facing description of the route rides no
        # passing certificate unless it is the route's own
        from .evidence import r2_stage2_texts as _r2s2t, r2_stage2_texts_v1_fallback_0_2_0 as _r2s2t_prev
        want_prev = []
        try:
            _bp_ = "v3" if lane == "stage-2 v3" else "v1"
            if ppt is not None and ppt["pinned_by"] != "engine":
                want_sm = _r2s2t("zoo", _bp_, family=fam, ncat=ppt["ncat"]) if fam else None
                if _bp_ == "v1" and fam:
                    want_prev = [_r2s2t_prev("zoo", family=fam, ncat=ppt["ncat"]), _r2s2t_prev("zoo", family=fam, ncat=ppt["ncat"], direct=True)]
            else:
                want_sm = _r2s2t("gtr", _bp_)
                if _bp_ == "v1":
                    want_prev = [_r2s2t_prev("gtr"), _r2s2t_prev("gtr", direct=True)]
        except Exception as _exc:
            if _is_resource_exhaustion(_exc):
                raise
            want_sm = None
        got_sm = (engine.get("stage"), cert.get("method"))
        # a v1 certificate of format 0.2.0 carries THAT format's
        # spelling -- a '(v3 refused: <note>)' clause inside method (zoo point)
        # or engine.stage (engine point): the lane's one refusal text when its
        # v3 path refused by name, an EMPTY note when the caller asked for
        # box_path='v1' -- each rebuilt from the same table and bound byte for
        # byte like the current spelling (which carries the refusal in notes)
        oksm = want_sm is not None and (got_sm == tuple(want_sm) or any(got_sm == tuple(w_) for w_ in want_prev))
        rep.add("stage-2 displayed texts BOUND: engine.stage and method are EXACTLY the texts the resolved route writes "
                "(evidence.r2_stage2_texts for the lane's box path, the entry point, the parsed pinned point's family and "
                "ncat; on a v1 lane also the 0.2.0 release's spellings of the same texts with its '(v3 refused: ...)' clause "
                "inside -- the refusal note after a v3 refusal, empty on a direct box_path='v1' request -- "
                "evidence.r2_stage2_texts_v1_fallback_0_2_0) -- no reader-facing description of another route rides the "
                "certificate", "pass" if oksm else "fail",
                None if oksm else {"stage": _text_view(engine.get("stage"), 70), "method": _text_view(cert.get("method"), 70),
                                   "recomputed": ([want_sm[0][:70], want_sm[1][:70]] if want_sm else None)}, kind="value")
        if lane == "stage-2 v1":
            _verify_r2_stage2_v1(cert, dataset, recompute, rep, lo, hi, mid, rad, one, engine, ppt,
                                 jc_reference and okm)
            return
    # ---- the exact containment cross-check: wherever an exact reference exists
    #      (stage-1: the JC69 value of the data the lane saw -- the SR4-recoded
    #      rows for a JC-SR4 label; stage-2: a zoo point pinned AT the JC point;
    #      the JC+R lane: the exact JC+R rational inside its micro envelope)
    if lane == "stage-1 JC+R":
        _verify_r2_jcr_containment(cert, engine, dataset, recompute, rep, lo, hi, one)
        return
    if lane == "stage-1":
        _verify_r2_stage1(cert, dataset, recompute, rep, lo, hi, mid, rad, one, model)
        return
    if not jc_reference:
        if lane == "free-kappa":
            # the free-kappa lane's exact references are its OWN rows above
            # (the JC-point reference where a kappa-box contains kappa = 1 and
            # the 16^N exact oracle inside every kappa-box, performed with the
            # dataset under recompute); this row names them, never 'no exact
            # reference exists' (false of the object once it ran)
            oracle_rows = [c for c in rep.checks if c["check"].startswith("free-kappa exact oracle cross-check")]
            perf = [c for c in oracle_rows if c["status"] != "skipped"]
            rep.add("R1 containment cross-check", "skipped",
                    ("free-kappa: the exact references of this lane are its own rows above -- the JC-point "
                     "reference and the exact oracle cross-check at one rational kappa inside every kappa-box "
                     + (f"(PERFORMED: {len(perf)} oracle row(s), status {sorted({c['status'] for c in perf})}); a separate "
                        "JC69 containment is not defined for a free-kappa enclosure (no single pinned point); "
                        "informational -- no value beyond the oracle rows is left unverified"
                        if perf else
                        "(NOT performed here: the oracle row above names why -- the oracle's ONE work ceiling "
                        f"EXACT_Z_ORACLE_WORK_MAX = {EXACT_Z_ORACLE_WORK_MAX} internal-state assignments is the DESIGN "
                        "LIMIT: the lane's default partition of 18 kappa-boxes x 16^N exceeds it for every dataset of "
                        "N >= 4 sites, so away from the JC point a free-kappa certificate on four or more sites has no "
                        "reproduction path in this verifier; its per-box bounds stand READ, not reproduced, and "
                        "strict=True refuses it by name); a separate JC69 containment is not defined for a free-kappa "
                        "enclosure (no single pinned point)")),
                    kind="skip", informational=bool(perf))
            return
        rep.add("R1 containment cross-check", "skipped",
                f"{lane}: no exact reference exists for a pinned-point enclosure away from the JC "
                f"point; the certificate rests on the sha-bound engine, the label law and the v3 "
                f"partition identity; false endpoints on a coherent stage-2 v3 certificate are not "
                f"detectable without re-running the engine (documented limit; the stage-2 v1 box path "
                f"is re-run under recompute=True)", kind="skip")
        return
    if dataset is None:
        rep.add("R1 containment cross-check", "skipped", "needs the dataset", kind="skip")
        return
    if recompute is False:
        rep.add("R1 containment cross-check", "skipped",
                "recompute=False (the caller disabled every recompute; the dataset was given)", kind="skip")
        return
    ds = dataset
    topo = cert.get("topology")
    perm = TOPO_PERM.get(topo)
    if perm is None or ds.N > RECOMPUTE_N_MAX:
        rep.add("R1 containment cross-check", "skipped",
                f"N={ds.N} > {RECOMPUTE_N_MAX} or non-key topology", kind="skip")
        return
    from .lanes import r1 as l1
    if ds.raw_available:
        u36 = l1.u36_from_raw_counts(ds.raw_pattern_counts(perm))
    else:
        u36 = l1.u36_from_raw_counts(ds.synth_raw_from_fold(perm))
    Z = l1.jc_evidence(u36)["Z"]
    if one:
        okc = Z <= hi
        rep.add("independently recomputed R1 exact value lies below the certified "
                "upper bound Z_hi (one-sided; exact arithmetic)", "pass" if okc else "fail",
                None if okc else str(Z), kind="value")
        return
    okc = lo <= Z <= hi
    rep.add("independently recomputed R1 exact value contained in "
            "[Z_lo, Z_hi] (exact arithmetic)", "pass" if okc else "fail",
            None if okc else str(Z), kind="value")


def _is_jc_point_parsed(ppt):
    """True iff a PARSED stage-2 pinned point (_cert_pinned_point: s always
    populated, derived from kappa on an HKY point) IS the JC69 point --
    ncat 1, every exchangeability 1, every frequency 1/4 -- the one pinned
    point with an exact reference (the JC69 R1 value).  Read from the
    parsed Fractions only, never from which keys the raw block carries
    (an s-less block once dodged the reference silently)."""
    return (ppt is not None and int(ppt["ncat"]) == 1 and len(ppt["s"] or []) == 6
            and all(x == 1 for x in ppt["s"]) and len(ppt["pi"]) == 4
            and all(x == Fraction(1, 4) for x in ppt["pi"]))


def _engine_point_bound(ppt):
    """(ok, info): the parsed engine pinned_point equals lanes.r2._enc()'s
    own constants exactly (Fraction arithmetic)."""
    from .lanes import r2 as l2
    try:
        enc = l2._enc()
        want_pi = [Fraction(int(p), int(q)) for p, q in enc.GTR_PI]
        want_s = [Fraction(int(p), int(q)) for p, q in enc.GTR_S]
        want_alpha = Fraction(int(enc.ALPHA[0]), int(enc.ALPHA[1]))
        want_ncat = int(enc.NCAT)
    except Exception as e:
        if _is_resource_exhaustion(e):
            raise          # the verifier's own exhaustion: named at the top level, never a value failure
        return False, f"the pinned module's point could not be read: {type(e).__name__}: {e}"[:120]
    ok = (ppt["pinned_by"] == "engine" and ppt["pi"] == want_pi and ppt["s"] == want_s
          and ppt["alpha"] == want_alpha and ppt["ncat"] == want_ncat and ppt["kappa"] is None)
    if ok:
        return True, None
    return False, {"recorded": {"pi": [str(x) for x in ppt["pi"]], "s": [str(x) for x in (ppt["s"] or [])],
                                "alpha": str(ppt["alpha"]), "ncat": ppt["ncat"], "pinned_by": ppt["pinned_by"]},
                   "engine": {"pi": [str(x) for x in want_pi], "s": [str(x) for x in want_s],
                              "alpha": str(want_alpha), "ncat": want_ncat}}


_R2_V1_SKIP_AUTO = ("UNVERIFIED in this mode: the v1 box-path value is re-run only under recompute=True")


def _verify_r2_stage2_v1(cert, dataset, recompute, rep, lo, hi, mid, rad, one, engine, ppt, jc_reference):
    """The stage-2 v1 box path (the pinned enclosure.py's gtr_rigorous at
    a pinned point, entered through lanes.r2.gtr_enclosure or
    lanes.zoo_r2.zoo_enclosure(box_path='v1')): the structural witnesses
    the lane forces -- node_count EXACTLY {'leaves': a positive integer}
    (the stage-1 tensor-grid keys are a relabel, refused by name) ON THE
    PINNED ENGINE'S OWN ROUND LATTICE (leaves = init_cells^5 + rounds *
    batch, both read from the engine's entry point: a leaf count no run
    of the engine produces is refused by name) and inside the ONE leaf
    ceiling the front door shares (R2_V1_RERUN_LEAVES_MAX ==
    router.R2_V1_LEAVES_MAX: the v1 lane stops refining there, so a
    certificate above it names a run no shipped route makes -- refused by
    name in every mode), a finite positive budget_minutes (the clock the
    lane recorded; never a strength the verifier reads), prec_bits inside
    the shared ceiling, and a pinned_point block (bound above to the
    pinned module's own GTR point when the engine pinned it, or to the
    zoo's rationalization / caller form; an HKY s-vector derived from
    kappa and bound) -- then the VALUE: under recompute=True the pinned
    engine is REPRODUCED at the certificate's pinned point and dataset to
    the certificate's own round count (the engine's round sequence is
    deterministic; only its stopping point is driven: lanes.r2.
    run_v1_engine(rounds=k)), at the certificate's prec_bits, on the
    verifier's process count, and the certified enclosure is compared
    endpoint for endpoint EXACTLY -- the reproduction is bit-deterministic
    (the engine's exact dyadic-assembled mid / rad are the same rationals
    at every process count and on every repetition; gate V9 holds this),
    so tolerance 0: each certified endpoint and the mid / rad pair must
    EQUAL the re-run's (_enclosures_agree(exact=True); a scaled, shifted,
    narrower or wider enclosure, and an endpoint one unit of its own
    denominator off, fail BY NAME with the verdict named; a disjoint pair
    is named first) -- BOTH endpoints whether or not the certificate is
    one-sided, and the REGISTER is bound to the re-run's own lower
    endpoint, never to the certificate's Z_lo: lo_rerun <= 0 means the
    engine certified an upper bound only, so the certificate must be
    R2-one-sided with Z_lo equal to that endpoint (a positive certified
    lower bound there is 'lower bound not certified by the reproduction',
    refused by name); lo_rerun > 0 forces a two-sided certificate whose
    endpoints equal it.  The leaf witness selects the point of
    reproduction and nothing else: whatever round count a certificate
    names, it must reproduce the engine's true state at that round
    exactly, so no leaf count (and no budget field) loosens the check.  A
    zoo point pinned AT the JC point (the parsed block: ncat 1, every
    exchangeability 1, every frequency 1/4 -- never the raw block's key
    set) has the exact JC69 reference as well, inside RECOMPUTE_N_MAX;
    beyond it, or on a non-key topology, that check is the NAMED skip
    'UNVERIFIED beyond the recompute envelope' (strict=True refuses it).
    Under recompute='auto' the value is the NAMED skip _R2_V1_SKIP_AUTO
    (strict=True refuses it; no opt-out exists under strict, none under
    recompute=True)."""
    from .lanes import r2 as l2
    nc = cert.get("node_count")
    okn = (isinstance(nc, dict) and set(nc) == {"leaves"} and isinstance(nc.get("leaves"), int)
           and not isinstance(nc.get("leaves"), bool) and nc["leaves"] >= 1)
    info_n = None if okn else _bounded_view(nc)
    if okn:
        try:
            _cert_int_field("node_count.leaves", nc["leaves"])     # the digit ceiling, named
        except ValueError as e:
            okn, info_n = False, str(e)[:160]
    rep.add("stage-2 v1 structure: node_count is EXACTLY {'leaves': a positive integer} (the adaptive box "
            "engine's witness; the stage-1 tensor-grid keys gl_nodes_per_axis / total_grid_points beside stage-2 "
            "strings are a relabel, refused by name; the count through the guarded integer parser)",
            "pass" if okn else "fail", info_n, kind="structure")
    rounds = None
    if okn:
        leaves = nc["leaves"]
        # the ONE leaf ceiling FIRST -- before the round witness is built from
        # the count and before the count is echoed into any row (the echo is
        # bounded, _int_view, on every row that carries it)
        if leaves > R2_V1_RERUN_LEAVES_MAX:
            rep.add("stage-2 v1 structure: node_count.leaves inside the ONE leaf ceiling the front door shares "
                    "(R2_V1_RERUN_LEAVES_MAX == router.R2_V1_LEAVES_MAX: the v1 lane stops refining there, so no "
                    "shipped route emits a certificate above it; refused BY NAME in every recompute mode, before "
                    "the round witness is read from the count, never a reproduction whose cost a certificate "
                    "integer sets)", "fail",
                    {"leaves": _int_view(leaves), "ceiling": R2_V1_RERUN_LEAVES_MAX}, kind="refusal")
            okn = False
    if okn:
        try:
            init_leaves, batch = l2.v1_round_witness()
            rounds = l2.v1_rounds_of(leaves)
            info_w = None if rounds is not None else {"leaves": _int_view(leaves), "init_leaves": init_leaves,
                                                      "batch": batch}
        except Exception as e:
            if _is_resource_exhaustion(e):
                raise          # the verifier's own exhaustion: named at the top level, never a value failure
            info_w = f"the pinned engine's round structure could not be read: {type(e).__name__}: {e}"[:140]
        rep.add("stage-2 v1 structure: node_count.leaves lies on the pinned engine's OWN round lattice "
                "(init_cells^5 + rounds * batch, both read from the engine's entry point; the leaf count "
                "after k rounds -- a leaf count no run of the engine produces is refused by name)",
                "pass" if rounds is not None else "fail", info_w if rounds is None else {"rounds": rounds}, kind="value")
        okn = okn and rounds is not None
    bm = cert.get("budget_minutes")
    okb = (isinstance(bm, (int, float)) and not isinstance(bm, bool) and math.isfinite(float(bm)) and float(bm) > 0)
    rep.add("stage-2 v1 structure: budget_minutes a finite positive real (the clock budget the lane recorded; "
            "a cost field the verifier never reads as a strength -- the reproduction runs to the leaf witness)",
            "pass" if okb else "fail", None if okb else repr(bm)[:40], kind="structure")
    pb = cert.get("prec_bits")
    okp = (isinstance(pb, int) and not isinstance(pb, bool) and 1 <= pb <= JCR_R2_RECOMPUTE_PREC_MAX)
    rep.add("stage-2 v1 structure: prec_bits a positive integer at most the shared precision ceiling "
            "(JCR_R2_RECOMPUTE_PREC_MAX == router.R2_PREC_BITS_MAX, refused by name above it; the re-run "
            "never runs at a precision a certificate integer sets above it)",
            "pass" if okp else "fail", None if okp else {"prec_bits": _int_view(pb), "ceiling": JCR_R2_RECOMPUTE_PREC_MAX}, kind="refusal")
    okpt = ppt is not None
    rep.add("stage-2 v1 structure: a pinned_point block present (the engine's own point, pinned_by 'engine', bound "
            "to lanes.r2._enc(); or the zoo's point, pinned_by 'ml_fit' / 'caller') -- the cheap witness the lane "
            "resolution demands beside the engine strings", "pass" if okpt else "fail",
            None if okpt else "no pinned_point block", kind="structure")
    if okpt and ppt["pinned_by"] != "engine":
        # the zoo point's rate-category count is one of the LANE's own
        # families (lanes.zoo_r2.FAMILY_NCAT: 1 for HKY85, 4 for
        # GTR+Gamma4-Yang): the v1 re-run's per-site cost is linear in
        # ncat, so a count the certificate names outside the lane's table
        # is refused BY NAME here, in every mode and before any re-run --
        # never a re-run paid at a certificate integer (up to the parser's
        # 1..64, sixteen times the lane's own) after the label row failed
        from .lanes import zoo_r2 as lz2
        okc = ppt["ncat"] in set(lz2.FAMILY_NCAT.values())
        rep.add("stage-2 v1 structure: the zoo point's rate-category count is one of the lane's own families "
                "(lanes.zoo_r2.FAMILY_NCAT: ncat 1 HKY85, 4 GTR+Gamma4-Yang) -- the re-run's rate-category cost is "
                "set by the LANE's family, never by a certificate integer; refused BY NAME in every mode before any "
                "re-run", "pass" if okc else "fail",
                None if okc else {"ncat": ppt["ncat"], "families": dict(lz2.FAMILY_NCAT)}, kind="value")
        okpt = okpt and okc
    if okpt and ppt["pinned_by"] == "ml_fit":
        # the zoo's rationalization form (lanes.zoo_r2.rationalize_point):
        # pi on the /1000 simplex, kappa / s / alpha on the /100 grid, each
        # at least 1/100 -- recomputed from the block, never from the label
        okf = (all(1000 % x.denominator == 0 for x in ppt["pi"])
               and all(100 % x.denominator == 0 and x >= Fraction(1, 100) for x in (ppt["s"] or []))
               and (ppt["kappa"] is None or (100 % ppt["kappa"].denominator == 0 and ppt["kappa"] >= Fraction(1, 100)))
               and (ppt["alpha"] is None or (100 % ppt["alpha"].denominator == 0 and ppt["alpha"] >= Fraction(1, 100))))
        rep.add("stage-2 v1 structure: an ML-fitted pinned point has the zoo's rationalization form (pi on the 1/1000 "
                "simplex, kappa / s / alpha on the 1/100 grid at least 1/100 -- lanes.zoo_r2.rationalize_point)",
                "pass" if okf else "fail", None if okf else {"pi": [str(x) for x in ppt["pi"]],
                                                            "s": [str(x) for x in (ppt["s"] or [])],
                                                            "alpha": str(ppt["alpha"])}, kind="value")
        okpt = okpt and okf
    if not (okn and okb and okp and okpt):
        return
    if jc_reference:
        # a zoo point pinned AT the JC point on the v1 path: the exact JC69
        # reference applies as well (inside the exact evaluator's ceiling);
        # outside it the omission is a NAMED skip, never silent
        jc_title = "R1 containment cross-check"
        topo = cert.get("topology"); perm = TOPO_PERM.get(topo)
        if dataset is None:
            rep.add(jc_title, "skipped", "needs the dataset", kind="skip")
        elif recompute is False:
            rep.add(jc_title, "skipped", "recompute=False (the caller disabled every recompute; the dataset was given)", kind="skip")
        elif perm is None:
            rep.add(jc_title, "skipped",
                    f"UNVERIFIED: non-key topology {_text_view(topo, 24)} -- the exact JC69 reference of a zoo point pinned AT the "
                    f"JC point is not computed here; strict=True refuses any certificate whose check is skipped", kind="skip")
        elif dataset.N > RECOMPUTE_N_MAX:
            rep.add(jc_title, "skipped",
                    f"UNVERIFIED beyond the recompute envelope (N={dataset.N} > RECOMPUTE_N_MAX = {RECOMPUTE_N_MAX}, "
                    f"the exact JC evaluator's ceiling, computed from the dataset): the exact JC69 reference of a "
                    f"zoo point pinned AT the JC point is NOT computed here; the value rests on the v1 reproduction "
                    f"under recompute=True; strict=True refuses any certificate whose check is skipped", kind="skip")
        else:
            from .lanes import r1 as l1
            u36 = l1.u36_from_raw_counts(dataset.raw_pattern_counts(perm) if dataset.raw_available
                                         else dataset.synth_raw_from_fold(perm))
            Z = l1.jc_evidence(u36)["Z"]
            okc = (Z <= hi) if one else (lo <= Z <= hi)
            rep.add("independently recomputed R1 exact value " + ("lies below the certified upper bound Z_hi "
                    "(one-sided; exact arithmetic)" if one else "contained in [Z_lo, Z_hi] (exact arithmetic)")
                    + " -- the zoo point pinned AT the JC point", "pass" if okc else "fail", None if okc else str(Z), kind="value")
    title = "stage-2 v1 box-path value"
    leaves = nc["leaves"]
    if dataset is None:
        rep.add(title, "skipped", "needs the dataset", kind="skip")
        return
    if recompute is False:
        rep.add(title, "skipped", "recompute=False (the caller disabled every recompute; the dataset was given)", kind="skip")
        return
    if recompute is not True:
        rep.add(title, "skipped",
                f"{_R2_V1_SKIP_AUTO} (the pinned engine reproduced at the certificate's pinned point and dataset to "
                f"the certificate's own round count, rounds = {rounds} / leaves = {leaves}, at the certificate's "
                f"prec_bits; the VALUE IS NOT VERIFIED here; pass recompute=True to reproduce it, or strict=True to "
                f"refuse any certificate whose value check is skipped)", kind="skip")
        return
    rec_title = (f"{title} recompute: the pinned v1 engine REPRODUCED at the certificate's pinned point and dataset "
                 f"to the certificate's OWN round count (rounds = {rounds}, node_count.leaves = {leaves} on the "
                 f"engine's round lattice; the certificate's prec_bits; the verifier's process count "
                 f"R2_V1_RERUN_PROCS; the clock and the budget field never read) -- the engine's round sequence is "
                 f"deterministic and its state bit-reproducible (the same exact rationals at every process count "
                 f"and on every repetition), so the WHOLE enclosure is compared endpoint for endpoint EXACTLY, "
                 f"BOTH endpoints whether or not the certificate is one-sided: each certified endpoint EQUAL to the "
                 f"re-run's exact rational (tolerance 0 -- no slack a certificate integer can hide in; a scaled, "
                 f"shifted, narrower or wider enclosure and an endpoint one unit of its own denominator off fail "
                 f"here BY NAME with the verdict named)")
    reg_title = (f"{title}: the register BOUND to the reproduction -- one-sidedness READ from the re-run's own "
                 f"lower endpoint (lo_rerun <= 0: only an upper bound is certified, so the certificate must be "
                 f"R2-one-sided with Z_lo equal to that endpoint; lo_rerun > 0: the certificate must be two-sided "
                 f"R2 with both endpoints equal) -- a positive certified lower bound where the reproduction is "
                 f"non-positive is a lower bound no run of the engine certified, refused here BY NAME")
    from .capability import CAPABILITIES
    from .registers import RegisterUnavailable
    topo = cert.get("topology")
    procs = max(1, min(int(CAPABILITIES.get("cores") or 1), R2_V1_RERUN_PROCS))
    t0 = time.time()
    try:
        if ppt["pinned_by"] == "engine":
            res = l2.gtr_enclosure(dataset, topo, procs=procs, prec=int(pb), rounds=rounds)
        else:
            from .lanes import zoo_r2 as lz2
            fam = "HKY" if ppt["ncat"] == lz2.FAMILY_NCAT["HKY"] else "GTRG4"
            s6 = ppt["s"]
            point = {"pi_pairs": [(x.numerator, x.denominator) for x in ppt["pi"]],
                     "s_pairs": [(x.numerator, x.denominator) for x in s6],
                     "alpha_pair": ((ppt["alpha"].numerator, ppt["alpha"].denominator)
                                    if ppt["alpha"] is not None else None),
                     "ncat": ppt["ncat"], "pi": [str(x) for x in ppt["pi"]], "s": [str(x) for x in s6],
                     "kappa": (str(ppt["kappa"]) if ppt["kappa"] is not None else None),
                     "alpha": (str(ppt["alpha"]) if ppt["alpha"] is not None else None)}
            res = lz2.zoo_enclosure(dataset, topo, fam, procs=procs, prec=int(pb), box_path="v1", point=point,
                                    rounds=rounds)
    except (RegisterUnavailable, ImportError) as e:
        rep.add(rec_title, "skipped", f"the lane refuses on this install: {str(e)[:140]}", kind="skip")
        return
    except Exception as e:
        if _is_resource_exhaustion(e):
            # the verifier's own exhaustion (a MemoryError, the host refusing
            # memory or a process at the shared pool), named at the top level
            # -- never the certificate's value failure
            raise
        rep.add(rec_title, "fail", f"{type(e).__name__}: {e}"[:160], kind="refusal")
        return
    wall = time.time() - t0
    mid2 = _frac(str(res["mid"])); rad2 = _frac(str(res["rad"]))
    lo2, hi2 = mid2 - rad2, mid2 + rad2
    one2 = (lo2 <= 0)
    base = {"rerun_wall_s": round(wall, 2), "rerun_leaves": res.get("leaves"), "rounds": rounds, "procs": procs,
            "one_sided_certified": bool(one), "one_sided_reproduced": bool(one2)}
    if res.get("leaves") != leaves:
        # the round-driven engine stopped elsewhere (a heap that emptied):
        # the certificate's state was not reproduced -- a failure by name
        rep.add(rec_title, "fail", dict(base, verdict="the engine did not reach the certificate's leaf count "
                                                     "(the reproduction stopped elsewhere)"), kind="value")
        return
    # the register is bound to the RE-RUN's sign, never to the certificate's
    # own Z_lo (the label law above reads the certificate; this row reads
    # the engine): a one-sided reproduction admits no positive lower bound
    if one2 and not one:
        rep.add(reg_title, "fail",
                dict(base, verdict="lower bound not certified by the reproduction (the re-run's lower endpoint "
                                   "is non-positive: the engine certified an upper bound only, and the "
                                   "certificate's positive Z_lo is a lower bound no run of the engine made)",
                     certified_Z_lo=str(lo)[:40], reproduced_lo=str(lo2)[:40]), kind="value")
    elif one and not one2:
        rep.add(reg_title, "fail",
                dict(base, verdict="certified one-sided, reproduction two-sided (the re-run certified a positive "
                                   "lower endpoint; a one-sided certificate is not the engine's state at this "
                                   "round)", certified_Z_lo=str(lo)[:40], reproduced_lo=str(lo2)[:40]), kind="value")
    else:
        rep.add(reg_title, "pass", {"one_sided": bool(one2), "reproduced_lo": str(lo2)[:40]}, kind="value")
    if hi < lo2 or hi2 < lo:
        # two certified enclosures of ONE integral intersect: a disjoint
        # pair is a proof of falsity whatever the widths
        rep.add(rec_title, "fail", dict(base, verdict="disjoint from the re-run (two certified enclosures of "
                                         "one integral must intersect: a different integral -- a wrong model, "
                                         "point or dataset -- or false endpoints)",
                                         certified=[str(lo)[:40], str(hi)[:40]],
                                         recomputed=[str(lo2)[:40], str(hi2)[:40]]), kind="value")
        return
    # EXACT comparison: the reproduction is bit-deterministic (the engine's
    # exact dyadic-assembled rationals at any process count), so tolerance
    # 0 -- the mid / rad pair the engine emits and the endpoints derived
    # from it, all four equal
    okv, verdict, info = _enclosures_agree(lo, hi, lo2, hi2)
    okv = okv and mid == mid2 and rad == rad2
    if okv:
        rep.add(rec_title, "pass", base, kind="value")
    else:
        rep.add(rec_title, "fail", dict(info or {"certified": [str(lo)[:40], str(hi)[:40]],
                                                "recomputed": [str(lo2)[:40], str(hi2)[:40]]},
                                        verdict=verdict if verdict != "agree" else "mid / rad not the engine's",
                                        **base), kind="value")


# the engine witnesses the pinned v1 module (lanes.r2) emits for its two
# lanes -- recomputed constants the verifier compares byte for byte
_STAGE1_STAGE = "stage-1 tensor-GL (certified)"
_STAGE1_ENTRY = "jc_enclosure"
_STAGE1_METHOD = ("tensor Gauss-Legendre, exact for per-axis degree <= 2n-1; "
                  "arb balls throughout; exact fmpq interval assembly")
_STAGE2_V1_ENTRIES = ("gtr_enclosure", "zoo_enclosure")


def _v1_lane_of(cert, engine):
    """(lane, None) or (None, why): the lane the v1 module's OWN engine
    block names -- stage-1 iff engine.stage / engine.entry / method are
    exactly the stage-1 strings lanes.r2 emits; the stage-2 v1 box path
    iff engine.stage names a stage-2 path and engine.entry is a stage-2
    entry point (gtr_enclosure / zoo_enclosure) and neither stage-1
    witness is present.  Both or neither: no lane (refused by name)."""
    stage = engine.get("stage")
    entry = engine.get("entry")
    method = cert.get("method")
    s1 = (stage == _STAGE1_STAGE, entry == _STAGE1_ENTRY, method == _STAGE1_METHOD)
    s2 = (isinstance(stage, str) and stage.startswith("stage-2 "), entry in _STAGE2_V1_ENTRIES)
    if all(s1) and not any(s2):
        return "stage-1", None
    if all(s2) and not any(s1):
        return "stage-2 v1", None
    return None, {"stage": str(stage)[:60], "entry": _text_view(entry, 60), "method": str(method)[:60],
                  "stage1_witnesses": {"stage": s1[0], "entry": s1[1], "method": s1[2]},
                  "stage2_v1_witnesses": {"stage": s2[0], "entry": s2[1]}}


def _verify_r2_stage1(cert, dataset, recompute, rep, lo, hi, mid, rad, one, model):
    """The stage-1 JC enclosure (lanes.r2.jc_enclosure): the structural
    witnesses RECOMPUTED from N (the tensor grid the lane forces: n =
    floor((N+2)/2) nodes per axis, the smallest n with 2n-1 >= N, n^5
    grid points; no stage-2 field; prec_bits inside the shared ceiling
    with the rounding floor rad/mid >= 2^-prec_bits), then the value:
    inside RECOMPUTE_N_MAX the exact JC69 R1 value of the data the lane
    saw (the SR4-recoded rows for a JC-SR4 label) is contained in
    [Z_lo, Z_hi] (below Z_hi when one-sided) AND -- containment alone is
    not a value check where reproduction is possible: a wider-but-true
    enclosure keeps the reference inside -- under recompute=True the
    stage-1 enclosure itself is REPRODUCED (lanes.r2.jc_enclosure at the
    certificate's prec_bits on the tensor grid N forces, from the dataset)
    and compared endpoint for endpoint EXACTLY (the lane's assembly is
    bit-deterministic: tolerance 0, mid / rad equal), the register bound
    to the re-run's own lower endpoint, and the reproduced endpoints
    handed out on the report for a compound to bind its inputs to -- under
    recompute='auto' as well (the mode recomputes every value inside the
    verifier's own envelopes, and RECOMPUTE_N_MAX is one; under
    recompute=False the leg's value check is the named skip naming
    recompute=False, the containment and with it the reproduction,
    strict=True refusing it); beyond RECOMPUTE_N_MAX recompute=True re-runs the enclosure the same
    way up to STAGE1_R2_RECOMPUTE_N_MAX (the lane's own front-door
    ceiling) and recompute='auto' is the NAMED skip 'UNVERIFIED beyond the
    recompute envelope' (strict=True refuses it); a host without
    python-flint cannot re-run the lane: a named skip, strict refuses."""
    from .lanes import r1 as l1
    nc = cert.get("node_count") or {}
    dsb = cert.get("dataset") if isinstance(cert.get("dataset"), dict) else {}
    ds = dataset
    if ds is not None and model == "JC-SR4":
        if dataset.rows is None:
            rep.add("stage-1 structure: a JC-SR4 certificate needs sequence rows (the SR4 recoding "
                    "cannot have produced an enclosure over a count dataset)", "fail",
                    "count dataset given for a JC-SR4 label", kind="refusal")
            return
        from .lanes import r0 as l0
        ds = Dataset.from_rows(l0.recode_rows(dataset.rows, "SR4"), taxa=dataset.taxa)
    try:
        N = _cert_int(dsb.get("N_used"))
    except (ValueError, TypeError):
        N = None
    okN = N is not None and N >= 1 and (ds is None or ds.N == N)
    rep.add("stage-1 structure: the dataset block's N_used is a positive integer"
            + (" == the usable-site count of the data the lane saw (the SR4-recoded rows for a JC-SR4 "
               "label)" if ds is not None else " (the usable-site count of the data when it is given)"),
            "pass" if okN else "fail",
            None if okN else {"N_used": dsb.get("N_used"), "dataset.N": None if ds is None else ds.N}, kind="value")
    if not okN:
        return
    n_want = (N + 2) // 2
    okn = (nc == {"gl_nodes_per_axis": n_want, "total_grid_points": n_want ** 5}
           and 2 * n_want - 1 >= N)
    rep.add("stage-1 structure: node_count is EXACTLY the tensor grid the lane forces for N "
            "(gl_nodes_per_axis == floor((N+2)/2), the smallest n with 2n-1 >= N -- the quadrature "
            "identity's requirement, never reduced; total_grid_points == n^5; no other key) -- "
            "recomputed from N, read with or without a dataset", "pass" if okn else "fail",
            None if okn else {"node_count": _bounded_view(nc), "want": {"gl_nodes_per_axis": n_want,
                                                                         "total_grid_points": n_want ** 5}}, kind="value")
    extra = [k for k in ("pinned_point", "budget_minutes", "box_path", "free_parameters", "ml_fit",
                         "theta_partition") if k in cert]
    rep.add("stage-1 structure: no stage-2 field (pinned_point, budget_minutes, box_path, "
            "free_parameters, ml_fit, theta_partition) -- the stage-1 lane emits none, so a "
            "stage-2 field beside stage-1 witnesses is a relabel, refused by name",
            "pass" if not extra else "fail", extra or None, kind="structure")
    pb = cert.get("prec_bits")
    info = None
    try:
        # a ZERO radius is a legitimate exact outcome (a one-site alignment:
        # the one-node rule integrates the multilinear integrand exactly and
        # the dyadic assembly rounds nothing), never a defect; a POSITIVE radius
        # below the rounding floor of ball arithmetic at the claimed precision
        # is not one any run produces
        okp = (isinstance(pb, int) and not isinstance(pb, bool) and 1 <= pb <= JCR_R2_RECOMPUTE_PREC_MAX
               and mid > 0 and (rad == 0 or rad * (2 ** pb) >= mid))
        if not okp:
            info = {"prec_bits": pb, "ceiling": JCR_R2_RECOMPUTE_PREC_MAX,
                    "why": "prec_bits must be a positive integer at most the shared ceiling "
                           "JCR_R2_RECOMPUTE_PREC_MAX = router.R2_PREC_BITS_MAX (the front door refuses "
                           "above it, so no shipped route emits such a certificate) and the certified "
                           "relative radius rad/mid either exactly 0 (an exact enclosure) or at least "
                           "2^-prec_bits (the rounding floor of ball arithmetic at the claimed precision)"}
    except (TypeError, ValueError, OverflowError, ZeroDivisionError) as e:
        okp, info = False, f"{type(e).__name__}: {e}"[:80]
    rep.add("stage-1 structure: prec_bits a positive integer at most the shared precision ceiling "
            "(JCR_R2_RECOMPUTE_PREC_MAX == router.R2_PREC_BITS_MAX, refused by name above it) and "
            "the certified relative radius rad/mid at least 2^-prec_bits, or exactly 0 (an exact enclosure: "
            "a one-site alignment's one-node rule and dyadic assembly round nothing)", "pass" if okp else "fail", info, kind="value")
    if not (okn and not extra and okp):
        return
    topo = cert.get("topology")
    perm = TOPO_PERM.get(topo)
    if dataset is None:
        rep.add("R1 containment cross-check", "skipped", "needs the dataset", kind="skip")
        return
    if recompute is False:
        rep.add("R1 containment cross-check", "skipped",
                "recompute=False (the caller disabled every recompute; the dataset was given)", kind="skip")
        return
    if perm is None:
        rep.add("R1 containment cross-check", "skipped", f"non-key topology {_text_view(topo, 24)}", kind="skip")
        return
    rec_title = ("stage-1 enclosure value recompute: the lane re-run at the certificate's prec_bits "
                 "(lanes.r2.jc_enclosure on the tensor grid N forces: inside RECOMPUTE_N_MAX beside the exact "
                 "containment under recompute='auto' and recompute=True alike, beyond it under recompute=True up to "
                 "STAGE1_R2_RECOMPUTE_N_MAX) -- the WHOLE enclosure "
                 "compared EXACTLY (tolerance 0: the lane's "
                 "tensor-GL assembly is bit-deterministic, the same exact rationals at every process count and "
                 "on every repetition; each certified endpoint and the mid / rad pair EQUAL to the re-run's; a "
                 "narrower, wider or shifted enclosure -- a wider-but-true one that still contains the exact "
                 "value included -- and an endpoint one unit of its own denominator off fail here BY NAME with "
                 "the verdict named; the reproduced endpoints are handed out on the report for a compound to "
                 "bind its inputs to)")
    if N <= RECOMPUTE_N_MAX:
        if ds.raw_available:
            u36 = l1.u36_from_raw_counts(ds.raw_pattern_counts(perm))
        else:
            u36 = l1.u36_from_raw_counts(ds.synth_raw_from_fold(perm))
        Z = l1.jc_evidence(u36)["Z"]
        if one:
            okc = Z <= hi
            rep.add("independently recomputed R1 exact value lies below the certified "
                    "upper bound Z_hi (one-sided; exact arithmetic)", "pass" if okc else "fail",
                    None if okc else str(Z), kind="value")
        else:
            okc = lo <= Z <= hi
            rep.add("independently recomputed R1 exact value contained in "
                    "[Z_lo, Z_hi] (exact arithmetic)", "pass" if okc else "fail",
                    None if okc else str(Z), kind="value")
        # containment is not a value check where reproduction is possible: a
        # wider-but-true enclosure keeps the reference inside -- inside
        # RECOMPUTE_N_MAX (the verifier's own envelope, computed from the
        # dataset) the enclosure is REPRODUCED below as well, under 'auto' and
        # under recompute=True alike, at the certificate's prec_bits (held to
        # the shared precision ceiling above before any re-run); recompute=False
        # never reaches here (the containment above is its named skip), so no
        # mode passes a width the containment cannot see
    elif recompute is not True:
        rep.add("R1 containment cross-check", "skipped",
                f"UNVERIFIED beyond the recompute envelope (N={N} > RECOMPUTE_N_MAX = {RECOMPUTE_N_MAX}, "
                f"the exact JC evaluator's ceiling, computed from the data the lane saw): the VALUE IS NOT "
                f"VERIFIED here -- pass recompute=True to re-run the stage-1 enclosure at the "
                f"certificate's prec_bits (up to STAGE1_R2_RECOMPUTE_N_MAX = {STAGE1_R2_RECOMPUTE_N_MAX}), "
                f"or strict=True to refuse any certificate whose value check is skipped", kind="skip")
        return
    elif N > STAGE1_R2_RECOMPUTE_N_MAX:
        rep.add(rec_title, "fail",
                {"why": f"N={N} above the stage-1 lane's own ceiling STAGE1_R2_RECOMPUTE_N_MAX = "
                        f"{STAGE1_R2_RECOMPUTE_N_MAX} (== router.R2_JC_N_MAX, the front door's: no shipped "
                        f"route emits this certificate); the re-run is refused by name", "N": N}, kind="refusal")
        return
    from .lanes import r2 as l2
    from .capability import CAPABILITIES
    from .registers import RegisterUnavailable
    try:
        classes = l2.classes_from_dataset(ds, topo)
        procs = max(1, min(int(CAPABILITIES.get("cores") or 1), JCR_R2_RECOMPUTE_PROCS))
        res = l2.jc_enclosure(classes, prec=int(pb), procs=procs)
        mid2 = _frac(str(res["mid"])); rad2 = _frac(str(res["rad"]))
        lo2, hi2 = mid2 - rad2, mid2 + rad2
        rep.reproduced = {"Z_lo": lo2, "Z_hi": hi2}      # handed out on the report: a compound binds to THESE
        _rerun_register_row(rep, "stage-1", one, lo, lo2)
        okv, verdict, info = _enclosures_agree(lo, hi, lo2, hi2)
        okv = okv and mid == mid2 and rad == rad2
        if not okv:
            info = dict(info or {"certified": [str(lo)[:40], str(hi)[:40]],
                                 "recomputed": [str(lo2)[:40], str(hi2)[:40]]},
                        topology=topo, verdict=(verdict if verdict != "agree" else "mid / rad not the lane's"),
                        N=N, gl_nodes=res["gl_nodes"])
    except (RegisterUnavailable, ImportError) as e:
        rep.add(rec_title, "skipped", f"the lane refuses on this install: {str(e)[:140]}", kind="skip")
        return
    except Exception as e:
        if _is_resource_exhaustion(e):
            raise          # the verifier's own exhaustion: named at the top level, never a value failure
        okv, info = False, f"{type(e).__name__}: {e}"[:160]
    rep.add(rec_title, "pass" if okv else "fail", info, kind="value")


# ------------------------------------------------ R2-adequacy ----

def _verify_adequacy_r2(cert, dataset, recompute, rep):
    """kind='adequacy-check', register='R2-adequacy' (px.check_adequacy
    with register='R2'; lanes.adequacy._r2_route).  Module docstring."""
    from .lanes import adequacy as lad
    from .lanes._pins import pin_sha256
    from .capability import CAPABILITIES

    from .evidence import _JC_PRIOR
    okk = cert.get("kind") == "adequacy-check"
    rep.add("kind is 'adequacy-check' on the R2-adequacy register",
            "pass" if okk else "fail", _text_view(cert.get("kind"), 24), kind="value")
    if not okk:
        return
    # the route's one admissible model label: the lane refuses every other
    # label by name (JC69 quartets only; a recoded label is not routed
    # here), so the compound's label is bound EXACTLY, never interpreted
    # (and never handed to an engine as an argument)
    okl = cert.get("model") == "JC69" and cert.get("prior") == _JC_PRIOR
    rep.add("model label is EXACTLY 'JC69' with the JC prior (the only label the R2 "
            "adequacy route emits; 'JC-SR4', K2P and every other label are refused by "
            "the lane by name)", "pass" if okl else "fail",
            None if okl else {"model": str(cert.get("model"))[:40]}, kind="value")
    okv = (cert.get("module_version") in lad.REGISTER_LAW_TEXTS
           and cert.get("register_law") == lad.REGISTER_LAW_TEXTS.get(cert.get("module_version")))
    rep.add("register-law statement and module version are the adequacy lane's (the statement verbatim for the "
            "certificate's module version: lanes.adequacy.REGISTER_LAW_TEXTS, verifier constants)",
            "pass" if okv else "fail", kind="value")
    system = lad._jc_class_system()
    labels = [c["label"] for c in system["classes"]]
    mult = {c["label"]: c["multiplicity"] for c in system["classes"]}
    table = cert.get("table")
    cs = cert.get("class_system")
    N = cert.get("N")
    ok_types = (isinstance(table, list) and all(isinstance(r, dict) for r in table)
                and isinstance(cs, dict) and isinstance(cert.get("enclosure_legs"), dict)
                and isinstance(cert.get("enclosure"), dict)
                and isinstance(cert.get("discrepancy"), dict)
                and isinstance(cert.get("predictive_sum_identity"), dict)
                and isinstance(cert.get("dataset"), dict))
    rep.add("compound structure (table a list of row mappings; class_system, enclosure_legs, "
            "enclosure, discrepancy, predictive_sum_identity and dataset blocks mappings)",
            "pass" if ok_types else "fail", kind="structure")
    if not (ok_types and okl):
        return
    try:
        oks = (cs.get("name") == "fold15" and cert.get("n_classes") == 15
               and cs.get("compression") == system["compression"]
               and cs.get("sufficient_for") == system["sufficient_for"]
               and [r.get("class") for r in table] == labels
               and all(r.get("multiplicity") == mult[r["class"]] for r in table)
               and isinstance(N, int) and N > 0
               and sum(_cert_int_field("table row n", r["n"]) for r in table) == N
               and all(_cert_int_field("table row n", r["n"]) >= 0 for r in table)
               and cert["dataset"].get("N_used") == N)
    except _STRUCTURAL_ERRORS as _exc:
        oks = False
        info_s = f"{type(_exc).__name__}: {_exc}"[:160]
    else:
        info_s = None
    rep.add("class system is the JC fold-15 system (name, compression and sufficiency the "
            "lane's; labels in order, multiplicities 4!/(4-j)!, counts through the guarded "
            "integer parser (a float or float string such as 3.9 refused by name), non-negative and "
            "summing to N == the dataset block's N_used)",
            "pass" if oks else "fail",
            None if oks else {"class_system": cs, "N": N,
                              "labels": [r.get("class") for r in table], "why": info_s}, kind="value")
    if not oks:
        return
    counts = {r["class"]: _cert_int_field("table row n", r["n"]) for r in table}
    try:
        oko = all(_frac(r["observed_freq"]) == Fraction(counts[r["class"]], N)
                  for r in table)
    except Exception as _exc:
        if _is_resource_exhaustion(_exc):
            raise          # the verifier's own exhaustion: named at the top level, never a value failure
        oko = False
    rep.add("observed frequencies are the exact n_k / N", "pass" if oko else "fail", kind="value")
    # the DISPLAYED float view of each observed frequency bound too (the R1 /
    # R3 routes bind it; a displayed number is either bound or not displayed)
    try:
        # law F3: the displayed float the correctly rounded n_k / N (exact)
        okof = all(_cert_float_view("observed_freq.float", (r.get("observed_freq") or {}).get("float")) == counts[r["class"]] / N
                   for r in table)
        info_of = None
    except (TypeError, ValueError, KeyError, ZeroDivisionError) as _exc:
        okof, info_of = False, f"{type(_exc).__name__}: {_exc}"[:120]
    rep.add("observed_freq.float views == n_k / N (the displayed float of every observed frequency bound to the counts)",
            "pass" if okof else "fail", info_of, kind="value")

    # ---- the legs: sixteen R2 evidence certificates bound to the compound
    legs = cert.get("enclosure_legs") or {}
    leg0 = legs.get("Z_data")
    plus = legs.get("Z_plus_class") or {}
    okl = isinstance(leg0, dict) and sorted(plus) == sorted(labels) \
        and all(isinstance(v, dict) for v in plus.values())
    rep.add("sixteen enclosure legs present (Z_data and one Z_plus_class per "
            "fold class)", "pass" if okl else "fail",
            None if okl else sorted(plus), kind="structure")
    if not okl:
        return
    all_legs = [("Z_data", leg0)] + [(lab, plus[lab]) for lab in labels]
    failures = {}
    bad_bind = {}
    bad_block = {}
    leg_cap_skips = {}
    superseded_legs = {}
    precs, engines = set(), set()
    Z0 = None
    Zk = {}
    # the dataset every leg is ABOUT, built from the compound's own table in
    # EVERY mode (_ar2_table_leg_datasets): each leg's dataset block goes
    # through the ONE binder against it -- EXACTLY {kind, N_used,
    # dropped_columns} == ('counts_fold', N for Z_data / N+1 for a
    # Z_plus_class leg, 0), no extra key, no recoding sub-block under the
    # JC69 label -- so no leg's block is bound partially (N_used alone once
    # was: an extra key, another kind or a planted recoding on a leg rode a
    # strict-verified compound)
    try:
        table_leg_ds, tld_why = _ar2_table_leg_datasets(lad, system, counts, cert.get("topology"), cert.get("taxa")), None
    except Exception as _exc:
        if _is_resource_exhaustion(_exc):
            raise          # the verifier's own exhaustion: named at the top level, never a value failure
        table_leg_ds, tld_why = None, f"the legs' fold-count datasets could not be built from the table: {type(_exc).__name__}: {str(_exc)[:100]}"
    for name, leg in all_legs:
        sub = _Report()
        missing = [k for k in _SCHEMA if k not in leg]
        sub.add("schema fields present", "pass" if not missing else "fail",
                missing or None, kind="structure")
        _verify_r2(leg, None, False, sub)
        bad = [c["check"] for c in sub.checks if c["status"] == "fail"]
        if bad:
            failures[name] = bad[:3]
        # a leg's row skipped BY CAPABILITY on this install (the enclosure's
        # text / float views need python-flint) is COUNTED in the compound's
        # n_skipped_in_legs and listed by name -- exactly what the leg verified
        # standalone here would report; its 'no dataset' / 'recompute' skips are
        # by construction (the compound binds every leg's block and re-runs the
        # sixteen enclosures itself below) and are not counted twice
        cap_skips = [c for c in sub.checks if c["status"] == "skipped" and not c.get("informational")
                     and "python-flint" in str(c.get("info"))]
        if cap_skips:
            rep.leg_skipped += len(cap_skips)
            leg_cap_skips[name] = [c["check"][:80] for c in cap_skips]
        dsub = _Report()
        if table_leg_ds is None:
            bad_block[name] = tld_why
        elif not _bind_dataset_block(leg, table_leg_ds[name], dsub):
            bad_block[name] = next((c.get("info") for c in dsub.checks if c["status"] == "fail"), "the binder refused the block")
        # a leg verified against an ACCEPTED PRIOR PIN (its rigor / engine sha
        # superseded by a text-only change) carries that verdict up by name
        sup_leg = [str(c.get("info")) for c in sub.checks
                   if c["status"] == "pass" and "verified against superseded pin" in str(c.get("info"))]
        if sup_leg:
            superseded_legs[name] = sup_leg[0][:240]
        eng = leg.get("engine") or {}
        want_N = N if name == "Z_data" else N + 1
        node = (leg.get("node_count") or {}).get("gl_nodes_per_axis")
        binds = {
            "register R2 two-sided": leg.get("register") == "R2"
                                     and not leg.get("one_sided"),
            "model": leg.get("model") == cert.get("model"),
            "prior": leg.get("prior") == cert.get("prior"),
            "topology": leg.get("topology") == cert.get("topology"),
            "taxa": list(leg.get("taxa") or []) == list(cert.get("taxa") or []),
            "N_used": (leg.get("dataset") or {}).get("N_used") == want_N,
            "stage-1 lane": "stage-1" in str(eng.get("stage", ""))
                            and str(eng.get("lane", "")).endswith("enclosure.py"),
            "engine sha is the pinned stage-1 engine (current or an accepted prior pin)":
                _pin_sha_ok("r2_enclosure", eng.get("sha256"))[0],
            "GL exactness 2n-1 >= N_leg": isinstance(node, int) and 2 * node - 1 >= want_N,
        }
        bb = [k for k, v in binds.items() if not v]
        if bb:
            bad_bind[name] = bb
        precs.add(leg.get("prec_bits"))
        engines.add(eng.get("sha256"))
        try:
            lo, hi = _frac(leg["enclosure"]["Z_lo"]), _frac(leg["enclosure"]["Z_hi"])
        except Exception as _exc:
            if _is_resource_exhaustion(_exc):
                raise          # the verifier's own exhaustion: named at the top level, never a value failure
            lo, hi = None, None
        if name == "Z_data":
            Z0 = (lo, hi)
        else:
            Zk[name] = (lo, hi)
    _agg_info = {}
    if superseded_legs:
        _agg_info.update({"superseded_pins": {k: v for k, v in list(superseded_legs.items())[:2]}, "n_legs_on_superseded_pin": len(superseded_legs)})
    if leg_cap_skips:
        _agg_info.update({"skipped_by_name_in_leg": {k: v for k, v in list(leg_cap_skips.items())[:3]},
                          "n_legs_with_a_capability_skip": len(leg_cap_skips),
                          "why": "python-flint absent on this install: each leg's enclosure text / float views were NOT "
                                 "recomputed (a named skip per leg, counted in n_skipped_in_legs); strict refuses"})
    rep.add("every leg verifies as an R2 certificate (endpoint arithmetic, label law, rigor-doc and engine sha; the "
            "enclosure's text and float views recomputed where python-flint is present -- a named skip per leg, counted "
            "in n_skipped_in_legs and listed here, where it is not)",
            "pass" if not failures else "fail", failures or (_agg_info or None), kind="aggregate")
    rep.add("every leg bound to the compound (register R2 two-sided, model, "
            "prior, topology, taxa, N_used = N or N+1, the pinned stage-1 "
            "engine, Gauss-Legendre exactness 2n-1 >= N_leg)",
            "pass" if not bad_bind else "fail", bad_bind or None, kind="value")
    rep.add("every enclosure leg's dataset block through the ONE binder: EXACTLY {kind, N_used, "
            "dropped_columns} == the fold-count dataset the compound's own table implies for that leg "
            "(Z_data: the base class counts, N sites; Z_plus_class.<label>: the base plus that class's "
            "representative site, N+1) -- no extra key, no other kind or dropped_columns, no recoding "
            "sub-block on any leg, in every mode",
            "pass" if not bad_block else "fail",
            None if not bad_block else {k: _bounded_view(v) for k, v in list(bad_block.items())[:3]}, kind="value")
    encs = cert["enclosure"]
    eng0 = leg0.get("engine") if isinstance(leg0.get("engine"), dict) else {}
    lab0 = system["classes"][0]["label"]
    nodes0 = (leg0.get("node_count") or {}).get("gl_nodes_per_axis") if isinstance(leg0.get("node_count"), dict) else None
    nodes1 = ((plus[lab0].get("node_count") or {}).get("gl_nodes_per_axis")
              if isinstance(plus[lab0].get("node_count"), dict) else None)
    okp = (len(precs) == 1 and len(engines) == 1
           and encs.get("prec_bits") in precs
           and encs.get("legs") == 16
           and isinstance(encs.get("engine"), dict)
           and encs["engine"].get("sha256") in engines
           and all(encs["engine"].get(k) == eng0.get(k) for k in ("lane", "stage", "sha256"))
           and encs.get("gl_nodes_per_axis") == {"Z_data": nodes0, "Z_plus_class": nodes1}
           and encs.get("rigor_doc") == leg0.get("rigor_doc")
           and encs.get("method") == leg0.get("method"))
    rep.add("one precision and one engine across the legs; the enclosure summary mirrors "
            "the legs (legs 16, prec_bits, the engine's lane / stage / sha, the "
            "Gauss-Legendre node counts of Z(n) and Z(n+e_k), the rigor doc, the method)",
            "pass" if okp else "fail",
            None if okp else {"prec_bits": sorted(map(str, precs)),
                              "engines": len(engines)}, kind="value")
    two_sided = (Z0 is not None and Z0[0] is not None and Z0[0] > 0
                 and all(v[0] is not None and v[0] > 0 for v in Zk.values()))
    okr = two_sided and cert.get("register") == "R2-adequacy"
    rep.add("label law: R2-adequacy iff every leg is two-sided with a positive "
            "certified lower endpoint (derived from the legs)",
            "pass" if okr else "fail",
            None if okr else {"two_sided_legs": two_sided,
                              "register": _text_view(cert.get("register"), 24)}, kind="value")
    if not two_sided:
        return

    # ---- the interval arithmetic, recomputed from the legs' own endpoints
    try:
        b = lad.r2_bounds_from_legs(system, counts, N, Z0, Zk)
    except AssertionError as e:
        rep.add("legs consistent with the sum identity (1 in [sum lo, sum hi])",
                "fail", str(e), kind="value")
        return
    rep.add("legs consistent with the sum identity (1 in [sum lo, sum hi])",
            "pass", kind="value")
    mism = {}

    def _pair(field):
        return _frac(field["lo"]), _frac(field["hi"])

    for r in table:
        lab = r["class"]
        try:
            p = r["predictive"]
            if _pair(p["ratio_bounds"]) != b["raw"][lab]:
                mism.setdefault(lab, []).append("ratio_bounds")
            if _pair(p) != b["sharp"][lab]:
                mism.setdefault(lab, []).append("predictive")
            if _pair(r["residual_pred_minus_obs"]) != b["resid"][lab]:
                mism.setdefault(lab, []).append("residual")
        except Exception as e:
            if _is_resource_exhaustion(e):
                raise          # the verifier's own exhaustion: named at the top level, never a value failure
            mism.setdefault(lab, []).append(f"unparseable: {e!r}")
    psi = cert.get("predictive_sum_identity") or {}
    try:
        if _pair(psi["sum_bounds"]) != b["sum"] or psi.get("holds") is not True:
            mism["sum_bounds"] = ["sum_bounds/holds"]
    except Exception as e:
        if _is_resource_exhaustion(e):
            raise          # the verifier's own exhaustion: named at the top level, never a value failure
        mism["sum_bounds"] = [f"unparseable: {e!r}"]
    disc = cert["discrepancy"]
    if not (disc.get("name") == lad.DISCREPANCY_NAME
            and disc.get("float_view_law") == lad.R2_FLOAT_VIEW_LAW):
        mism["discrepancy"] = ["name / float_view_law statement"]
    if psi.get("statement") != lad.R2_SUM_IDENTITY_STATEMENT:
        mism["sum_bounds"] = mism.get("sum_bounds", []) + ["statement"]
    try:
        if _pair(disc["exact_backing_exp_N_D"]) != b["ratio"]:
            mism["discrepancy"] = mism.get("discrepancy", []) + ["exact_backing_exp_N_D"]
        if _pair(disc["exact_backing_prod_p_pow_n"]) != b["P"]:
            mism["discrepancy"] = mism.get("discrepancy", []) + ["exact_backing_prod_p_pow_n"]
        sat = _frac(disc["saturated_logloss_per_site"]["exact_backing_prod_freq_pow_n"])
        if sat != b["sat"]:
            mism["discrepancy"] = mism.get("discrepancy", []) + ["saturated backing"]
        if bool(disc.get("gibbs_floor_applied")) != bool(b["gibbs_floor_applied"]):
            mism["discrepancy"] = mism.get("discrepancy", []) + ["gibbs_floor_applied"]
    except Exception as e:
        if _is_resource_exhaustion(e):
            raise          # the verifier's own exhaustion: named at the top level, never a value failure
        mism["discrepancy"] = [f"unparseable: {e!r}"]
    rep.add("table, sum bounds and discrepancy backing recomputed from the legs "
            "in exact arithmetic (ratio bounds, sum-identity sharpening, "
            "residuals, exp(N D) and prod p_k^n_k bounds, saturated backing, "
            "Gibbs floor) -- byte-identical; the discrepancy name, the float-view "
            "law and the sum-identity statement the lane's", "pass" if not mism else "fail",
            mism or None, kind="value")
    if mism:
        return

    # ---- law F3 (SPEC 'The float law'): every probability / residual / sum
    # float view RECOMPUTED from the certified exact bound with the lane's
    # ONE rounding function (lanes.adequacy._frac_pair: the correctly
    # rounded float, one ulp outward) and compared EXACTLY -- outwardness
    # follows; a view widened to [-1, 7] (still 'outward') is refused by
    # name, and a probability / sum view outside [0, 1] is refused by name
    badf = []
    try:
        for r in table:
            lab = r["class"]
            for key, (lo, hi) in (("predictive", b["sharp"][lab]),
                                  ("residual_pred_minus_obs", b["resid"][lab])):
                f = r[key]
                want = lad._frac_pair(lo, hi)
                for side in ("lo_float", "hi_float"):
                    okv, iv = _fx_compare(f"{lab}.{key}.{side}", f.get(side) if isinstance(f, dict) else None, want[side], 0.0, F3_LAW)
                    if not okv:
                        badf.append(iv)
                    elif key == "predictive" and not (-U_FLOAT <= float(f[side]) <= 1.0 + 2 * U_FLOAT):
                        badf.append({"law": F3_LAW, "field": f"{lab}.{key}.{side}", "verdict": "a probability view outside [0, 1]"})
        sb = psi["sum_bounds"]
        want_s = lad._frac_pair(*b["sum"])
        for side in ("lo_float", "hi_float"):
            okv, iv = _fx_compare(f"sum_bounds.{side}", sb.get(side) if isinstance(sb, dict) else None, want_s[side], 0.0, F3_LAW)
            if not okv:
                badf.append(iv)
    except _STRUCTURAL_ERRORS as exc:
        badf.append(f"missing or non-numeric float view ({type(exc).__name__}: {exc})"[:100])
    rep.add("probability / residual / sum float views are outward views of "
            "the exact bounds (exact comparison: each view RECOMPUTED from the certified bound with the lane's one "
            "rounding function, law F3 -- a widened view is refused)", "pass" if not badf else "fail",
            badf[:3] or None, kind="value")
    # the five LOG float views held to the JSON real type on EVERY install (the
    # type law needs no python-flint; the arb outwardness compare below does):
    # a string '1e-3' / ' x ' / 'inf' once verified on a no-flint install
    badt = []
    try:
        for _nm, _v in (("D_lo_nats_per_site", disc.get("D_lo_nats_per_site")), ("D_hi_nats_per_site", disc.get("D_hi_nats_per_site")),
                        ("predictive_logloss_lo_per_site", disc.get("predictive_logloss_lo_per_site")),
                        ("predictive_logloss_hi_per_site", disc.get("predictive_logloss_hi_per_site")),
                        ("saturated_logloss_per_site.lo_float", (disc.get("saturated_logloss_per_site") or {}).get("lo_float")),
                        ("saturated_logloss_per_site.hi_float", (disc.get("saturated_logloss_per_site") or {}).get("hi_float"))):
            try:
                _cert_float_view(_nm, _v)
            except ValueError as _e:
                badt.append(str(_e)[:100])
    except _STRUCTURAL_ERRORS as exc:
        badt.append(f"missing log view block ({type(exc).__name__}: {exc})"[:100])
    rep.add("log float views (D, predictive and saturated log-loss per site) are JSON reals (the type the lane "
            "emits: a string, an integer literal or a bool refused by name) -- held on every install", "pass" if not badt else "fail",
            badt[:3] or None, kind="structure")
    if badt:
        return
    if CAPABILITIES.get("flint"):
        badl = []
        try:
            # law F3: each log view RECOMPUTED with the lane's one rounding
            # function (lanes.adequacy.ln_bounds_float: the arb ball of the log
            # at R2_LOG_PREC bits, its directed bound, one ulp outward) and
            # compared EXACTLY -- a doubled D_hi (still outward) is refused
            rl, rh = b["ratio"]
            D_lo_w, D_hi_w = lad.ln_bounds_float(rl, rh, N)
            Pl, Ph = b["P"]
            # predictive log-loss = -(1/N) ln prod p^n: lower from P_hi, upper from P_lo
            ll_lo_w = -lad.ln_bounds_float(Ph, Ph, N)[1]
            ll_hi_w = -lad.ln_bounds_float(Pl, Pl, N)[0]
            sat_lo_w, sat_hi_w = lad.ln_bounds_float(b["sat"], b["sat"], N)
            sl = disc["saturated_logloss_per_site"]
            for nm_, got_, want_ in (("D_lo_nats_per_site", disc["D_lo_nats_per_site"], D_lo_w),
                                     ("D_hi_nats_per_site", disc["D_hi_nats_per_site"], D_hi_w),
                                     ("predictive_logloss_lo_per_site", disc["predictive_logloss_lo_per_site"], ll_lo_w),
                                     ("predictive_logloss_hi_per_site", disc["predictive_logloss_hi_per_site"], ll_hi_w),
                                     ("saturated_logloss_per_site.lo_float", sl["lo_float"], -sat_hi_w),
                                     ("saturated_logloss_per_site.hi_float", sl["hi_float"], -sat_lo_w)):
                okv, iv = _fx_compare(nm_, got_, want_, 0.0, F3_LAW)
                if not okv:
                    badl.append(iv)
        except _STRUCTURAL_ERRORS as exc:
            badl.append(f"missing or non-numeric log view ({type(exc).__name__}: {exc})"[:100])
        rep.add("log float views (D, predictive and saturated log-loss per site) are "
                "outward views of the exact backing bounds (arb ball of the log, "
                "certain comparison: each view RECOMPUTED with the lane's one rounding function and compared "
                "EXACTLY, law F3 -- a doubled D_hi is refused)", "pass" if not badl else "fail", badl[:3] or None, kind="value")
    else:
        rep.add("log float views are outward views of the exact backing bounds",
                "skipped", "needs python-flint (arb ball of the log); the exact "
                           "backing bounds above are the certified claim", kind="skip")
    oksent = cert.get("certified_statement") == lad.R2_CERTIFIED_STATEMENT
    rep.add("the certified sentence is present verbatim", "pass" if oksent else "fail",
            None if oksent else str(cert.get("certified_statement"))[:120], kind="value")
    prec = encs.get("prec_bits")
    notes = cert.get("notes") if isinstance(cert.get("notes"), list) else []
    okn = (isinstance(prec, int) and not isinstance(prec, bool) and prec > 0
           and any(isinstance(n, str) and n.startswith("R2 route: sixteen stage-1 enclosures")
                   and f"prec={prec} bits" in n for n in notes))
    rep.add("the route note is present naming the sixteen stage-1 enclosures at the summary's "
            "precision (prec_bits a positive integer)", "pass" if okn else "fail", kind="value")
    # ONE ceiling the front door shares (router.R2_PREC_BITS_MAX): the R2
    # adequacy route refuses prec above it by name, so no shipped route
    # emits a compound above it -- refused BY NAME here in every mode, never
    # a sixteen-enclosure re-run whose precision a certificate integer sets
    okpc = okn and prec <= JCR_R2_RECOMPUTE_PREC_MAX
    rep.add("summary prec_bits at most the shared precision ceiling (JCR_R2_RECOMPUTE_PREC_MAX == "
            "router.R2_PREC_BITS_MAX: the front door refuses above it, the sixteen-enclosure re-run "
            "runs only at or below it; refused by name above, in every recompute mode)",
            "pass" if okpc else "fail",
            None if okpc else {"prec_bits": prec, "ceiling": JCR_R2_RECOMPUTE_PREC_MAX}, kind="refusal")
    okn = okpc

    # ---- the legs' datasets: the verifier HOLDS every leg's data in every
    # mode -- the fold-count datasets the compound's own (bound) table implies
    # (table_leg_ds, built above; equal to the data-derived ones when the
    # caller's data is given and its counts are the table's) -- so the legs'
    # hashes and the sixteen-enclosure re-run below never wait for the
    # caller's dataset; only the TABLE's own counts and the compound's block
    # are claims about the caller's data and need it
    topo = cert.get("topology")
    leg_ds = table_leg_ds
    TITLE_LEGSHA = ("every leg's dataset_sha256 is the hash of the base counts / the base plus that class's representative "
                    "site (re-derived from the compound's own table in every mode; the table bound to the caller's data when "
                    "it is given)")
    badh = ([name for name, leg in all_legs if leg.get("dataset_sha256") != leg_ds[name].sha256]
            if leg_ds is not None else ["the legs' datasets could not be built: " + str(tld_why)[:120]])
    rep.add(TITLE_LEGSHA, "pass" if not badh else "fail", badh or None, kind="value")
    if leg_ds is None:
        return
    # the compound's dataset block through the ONE binder (EXACTLY {kind,
    # N_used, dropped_columns}, no recoding sub-block on a compound, == the
    # provided dataset's; NOT BOUND by name without it) -- every kind's law
    okdb = _bind_dataset_block(cert, dataset, rep)
    if dataset is None:
        okc = True
        rep.add("table counts n_k equal the dataset's fold-class counts (cherry frame)", "skipped",
                "needs the dataset: the table's class counts are NOT bound to any data here (the legs, their hashes "
                "and the sixteen-enclosure re-run are bound to the TABLE, which this row would bind to the data)", kind="skip")
    else:
        if topo not in TOPO_PERM or dataset.n_taxa != 4:
            rep.add("table counts n_k equal the dataset's fold-class counts (cherry frame)",
                    "fail", f"non-key topology {_text_view(topo, 24)} or n_taxa={dataset.n_taxa}", kind="refusal")
            return
        base = lad._base_dataset(dataset, system)
        dcounts = lad._class_counts(base, topo, system)
        okc = dcounts == counts and base.N == N and base.sha256 == leg_ds["Z_data"].sha256
        rep.add("table counts n_k equal the dataset's fold-class counts (cherry frame)",
                "pass" if okc else "fail", None if okc else {"table": counts, "dataset": dcounts}, kind="value")
    if not okc or badh or not okdb or not okn:
        return
    if recompute is False:
        rep.add("enclosures re-run and exact R1 values contained", "skipped",
                "recompute=False (the caller disabled every recompute): the sixteen "
                "enclosures are NOT re-run here and the VALUE IS NOT VERIFIED", kind="skip")
        return
    cheap = N <= ADEQUACY_R2_RECOMPUTE_N_MAX or recompute is True
    if not cheap or not CAPABILITIES.get("flint"):
        rep.add("enclosures re-run and exact R1 values contained", "skipped",
                (f"UNVERIFIED beyond the recompute envelope (N={N} > ADEQUACY_R2_RECOMPUTE_N_MAX = "
                 f"{ADEQUACY_R2_RECOMPUTE_N_MAX}, computed from the dataset): the sixteen enclosures are NOT "
                 f"re-run here and the VALUE IS NOT VERIFIED; pass recompute=True to force the re-run, or "
                 f"strict=True to refuse any certificate whose value check is skipped"
                 if CAPABILITIES.get("flint") else "needs python-flint"), kind="skip")
        return
    from .evidence import evidence
    from .lanes import r1 as l1
    from .registers import RegisterUnavailable
    bad = {}
    exactZ = {}
    r1_cheap = N + 1 <= RECOMPUTE_N_MAX
    for name, leg in all_legs:
        dsl = leg_ds[name]
        try:
            # the re-run names the route's one label literally (bound above),
            # never the certificate's text as an engine argument
            rr = evidence(dsl, topology=topo, model="JC69", register="R2",
                          prec=prec, procs=ADEQUACY_R2_RECOMPUTE_PROCS)
        except (RegisterUnavailable, ValueError) as exc:
            rep.add("the sixteen enclosures re-run intersect the certified legs", "fail",
                    f"leg {name}: the re-run refused ({type(exc).__name__}: {exc})"[:160], kind="refusal")
            return
        e2 = rr.certificate["enclosure"]
        lo2, hi2 = _frac(e2["Z_lo"]), _frac(e2["Z_hi"])
        mid2, rad2 = _frac(e2["Z_mid"]), _frac(e2["Z_rad"])
        lo1, hi1 = _frac(leg["enclosure"]["Z_lo"]), _frac(leg["enclosure"]["Z_hi"])
        mid1, rad1 = _frac(leg["enclosure"]["Z_mid"]), _frac(leg["enclosure"]["Z_rad"])
        # the WHOLE leg compared endpoint for endpoint against the re-run
        # EXACTLY (the lane's assembly is bit-deterministic: tolerance 0,
        # mid / rad equal) with the leg's two-sided register bound to the
        # RE-RUN's own lower endpoint: a narrower, wider or shifted leg, or
        # a positive lower bound the re-run does not certify, fails BY NAME
        # with the verdict named -- a tolerance of rad_rerun / 2^8 once
        # admitted a leg narrowed inside it
        if lo2 <= 0:
            bad[name] = {"verdict": "lower bound not certified by the re-run (the re-run's lower endpoint is "
                                    "non-positive: the lane certified an upper bound only, and the leg's positive "
                                    "lower bound is one no run of the lane made)",
                         "certified": [str(lo1)[:40], str(hi1)[:40]], "recomputed": [str(lo2)[:40], str(hi2)[:40]]}
        else:
            okv, verdict, vinfo = _enclosures_agree(lo1, hi1, lo2, hi2)
            okv = okv and mid1 == mid2 and rad1 == rad2
            if not okv:
                bad[name] = dict(vinfo or {"certified": [str(lo1)[:40], str(hi1)[:40]],
                                           "recomputed": [str(lo2)[:40], str(hi2)[:40]]},
                                 verdict=(verdict if verdict != "agree" else "mid / rad not the lane's"))
        if r1_cheap:
            perm = TOPO_PERM[topo]
            u36 = l1.u36_from_raw_counts(dsl.synth_raw_from_fold(perm))
            exactZ[name] = l1.jc_evidence(u36)["Z"]
    rep.add(f"the sixteen enclosures re-run at prec={prec} bits reproduce the certified legs "
            f"ENDPOINT for endpoint EXACTLY (tolerance 0: the lane's assembly is bit-deterministic; each "
            f"certified endpoint and the mid / rad pair EQUAL to the re-run's, the leg's two-sided register "
            f"bound to the re-run's own lower endpoint; a narrower, a wider or a shifted leg, an endpoint one "
            f"unit of its own denominator off and a positive lower bound the re-run does not certify each "
            f"fail here BY NAME with the verdict named; {16 - len(bad)} bit-identical, {len(bad)} refused)",
            "pass" if not bad else "fail",
            {"refused": bad} if bad else None, kind="value")
    if not r1_cheap:
        rep.add("exact R1 values contained in every certified bound", "skipped",
                f"N+1={N + 1} > {RECOMPUTE_N_MAX} (exact JC engine too expensive)", kind="skip")
        return
    badz = [name for name, leg in all_legs
            if not (_frac(leg["enclosure"]["Z_lo"]) <= exactZ[name]
                    <= _frac(leg["enclosure"]["Z_hi"]))]
    Zx = exactZ["Z_data"]
    badp, ratio = [], Fraction(1)
    for r in table:
        lab = r["class"]
        p = mult[lab] * exactZ[lab] / Zx
        lo, hi = b["sharp"][lab]
        if not (lo <= p <= hi):
            badp.append(lab)
        if counts[lab]:
            ratio *= (Fraction(counts[lab], N) / p) ** counts[lab]
    okd = b["ratio"][0] <= ratio <= b["ratio"][1]
    okx = not badz and not badp and okd
    rep.add("independently recomputed exact R1 values contained: every leg "
            "encloses its exact evidence, every exact predictive p_k lies in "
            "its certified bound, exp(N D) lies in its backing bound (exact "
            "arithmetic)", "pass" if okx else "fail",
            None if okx else {"legs": badz, "classes": badp, "D_backing": okd}, kind="value")


def _ml_fit_pi_binding(rep, cert, pp, tag):
    """The provenance a label asserts -- 'rationalized from the ML fit' /
    '(rationalized ML point, /1000 simplex)' -- BOUND to the certificate's
    own fit record: the pinned pi is on the /1000 simplex (every
    denominator divides 1000, the form the label names) AND the fitted
    frequencies the ml_fit block records (four positive floats summing to
    1) rationalize to EXACTLY the pinned pi through the lane's ONE
    rounding rule (lanes.zoo_r2.rationalize_point: round to /1000, the
    largest entry absorbing the remainder) -- never a presence test on
    the block.  The remaining limit is stated by name in the row: the fit
    itself (a numerical optimum of the data) is not re-run here, so a fit
    record forged consistently with its pinned pi is not detectable
    without re-fitting."""
    from .lanes import zoo_r2 as lz2
    fit = cert.get("ml_fit")
    fit = fit if isinstance(fit, dict) else {}
    info = None
    try:
        pi = [_cert_fraction(x) for x in list(pp.get("pi") or [])]
        okform = len(pi) == 4 and sum(pi) == 1 and all(p > 0 and 1000 % p.denominator == 0 for p in pi)
        fpi = list(fit.get("pi") or [])
        # the fit record's form, held EXACTLY (no absolute float band): four finite reals in (0, 1] whose /1000
        # roundings sum to 1000 within the rounding rule's own reach -- four roundings, each at most 1/2 off, so
        # |sum(round(1000 p_i)) - 1000| <= 2 in INTEGER arithmetic for any vector on the simplex (the remainder the
        # lane's rule lets the largest entry absorb); a record off the simplex by more than the rule can absorb fails
        okfit = (len(fpi) == 4 and all(isinstance(x, (int, float)) and not isinstance(x, bool)
                                       and math.isfinite(float(x)) and 0 < float(x) <= 1 for x in fpi)
                 and abs(sum(round(float(x) * 1000) for x in fpi) - 1000) <= 2)
        if okfit:
            want = lz2.rationalize_point({"pi": [float(x) for x in fpi], "kappa": 1.0}, "HKY")["pi"]
            okfit = [str(p) for p in pi] == list(want)
            if not okfit:
                info = {"pinned_pi": [str(p) for p in pi], "ml_fit_pi_rationalized": list(want)}
        else:
            info = {"ml_fit_pi": str(fit.get("pi"))[:80]}
        ok = okform and okfit
        if not okform:
            info = {"pinned_pi": [str(p) for p in pi], "why": "not on the 1/1000 simplex"}
    except Exception as _exc:
        if _is_resource_exhaustion(_exc):
            raise          # the verifier's own exhaustion: named at the top level, never a value failure
        ok, info = False, f"{type(_exc).__name__}: {_exc}"[:160]
    rep.add(f"{tag}: the label's provenance BOUND to the certificate's own fit record -- the pinned pi on "
            f"the 1/1000 simplex and the ml_fit block's fitted frequencies rationalizing to EXACTLY the "
            f"pinned pi through the lane's one rounding rule (lanes.zoo_r2.rationalize_point: the 1/1000 grid, the "
            f"largest entry absorbing the remainder); the fit itself is not re-run (a stated limit)",
            "pass" if ok else "fail", info, kind="value")


def _verify_r2_free(cert, lo, hi, engine, rep, dataset=None, recompute="auto"):
    """The free-kappa additions (lanes.free_r2; RIGOR_FREE_KAPPA.md §2):
    the kappa tiling as a Fraction identity, every embedded kappa-box leg
    (exact endpoints, mass bounds in [0,1], Z bounds in [0,1], its
    u-partition gate declaring passed with deficit 0 and its leaf count
    equal to the box's own; the boxes' leaf counts summing to
    node_count.leaves), the prior masses RECOMPUTED from the exact
    endpoints at the recorded precision (arb; bit-identical outward
    bounds -- skipped by name without python-flint), the total recomputed
    from the legs (lo = sum m_lo Z_lo, hi = sum m_hi Z_hi, exact) and
    equal to the enclosure endpoints.  The lane identity itself (the sha
    of lanes/free_r2.py against its shipped pin) is resolved by
    _engine_identity before this runs.  The per-box u-subdivisions are
    not re-run and the certificate carries no leaf list: the kappa-box Z
    bounds are READ, a NAMED skip (strict refuses); with the dataset and
    N <= lanes.free_r2.EXACT_Z_N_MAX the lane's own exact oracle
    (exact_Z_at_kappa: termwise rational integration) evaluates Z(kappa)
    at one rational kappa inside EVERY kappa-box and the value must lie
    inside that box's certified [Z_lo, Z_hi] -- the per-box form encloses
    Z(kappa) for every kappa in its box -- the one exact reference this
    lane has (skipped by name beyond the oracle's envelope, and beyond
    its ONE work ceiling EXACT_Z_ORACLE_WORK_MAX: kappa-boxes x 16^N,
    so the certificate's box count never sets the verifier's cost)."""
    from .lanes import free_r2 as lf
    tp = cert.get("theta_partition") or {}
    boxes = tp.get("boxes") or []
    okf = (list(cert.get("free_parameters")) == ["kappa"] and tp.get("parameter") == "kappa"
           and bool(boxes))
    rep.add("free-kappa certificate names its one free parameter and carries the kappa partition",
            "pass" if okf else "fail", kind="value")
    if not okf:
        return
    # the EXACT labels the lane emits, recomputed from the certificate's own
    # pinned_point block (pi and its mode: 1/4 exact, or the rationalized ML
    # point -- with an ml_fit block iff the lane fitted it) and the lane's
    # declared kappa prior (theta_partition.prior)
    pp = cert.get("pinned_point")
    pp = pp if isinstance(pp, dict) else {}
    parse_err = None
    try:
        pi_desc = lf.pi_desc_of(_cert_pi(pp), pp.get("pi_mode"))
        want_model, want_prior = lf.model_desc(pi_desc), lf.prior_desc(pi_desc)
    except (ValueError, TypeError) as e:
        # the guarded parser's own refusal (exponent / float notation, an
        # over-long digit string) is carried into the failing check's info:
        # the deterministic witness that the guard fired, never a wall
        pi_desc, want_model, want_prior = None, None, None
        parse_err = f"{type(e).__name__}: {e}"[:160]
    # the block's SHAPE is the one the lane emits (evidence._run_free_r2: pi,
    # pi_mode, s null, kappa null, alpha null, ncat 1) -- kappa is integrated
    # (unpinned), a one-category point carries no Gamma shape and the
    # free-kappa law has no exchangeability vector: a present s / kappa /
    # alpha, an ncat other than 1 or an extra key names a point no run of
    # the lane made and is refused BY NAME (an alpha of '999' and an s of
    # sevens once rode along unread)
    _FK_PP_KEYS = {"pi", "pi_mode", "s", "kappa", "alpha", "ncat"}
    pp_shape_bad = sorted(str(k)[:16] for k in set(pp) - _FK_PP_KEYS) + \
        [k for k in ("s", "kappa", "alpha") if pp.get(k) is not None]
    okm = (want_model is not None and cert.get("model") == want_model
           and cert.get("prior") == want_prior and tp.get("prior") == lf.KAPPA_PRIOR
           and pp.get("ncat") == 1 and not isinstance(pp.get("ncat"), bool) and not pp_shape_bad
           and (("ml_fit" in cert) == (pp.get("pi_mode") == "ml")))
    rep.add("free-kappa labels: the model description and the prior recomputed from the "
            "pinned_point block (pi and its mode; ml_fit iff the lane fitted pi) with the "
            "lane's declared kappa prior; kappa itself unpinned", "pass" if okm else "fail",
            None if okm else {"model": str(cert.get("model"))[:70], "want": str(want_model)[:70],
                              "prior": str(cert.get("prior"))[:80], "parse_error": parse_err,
                              "pinned_point_shape": (pp_shape_bad[:4] or None) and
                              ("keys present that no run of the free-kappa lane emits with a value (s / kappa / alpha are "
                               "null, ncat is 1, no other key): %s" % pp_shape_bad[:4])}, kind="value")
    if pp.get("pi_mode") == "ml":
        _ml_fit_pi_binding(rep, cert, pp, "free-kappa 'ml' pi mode")
    # the DISPLAYED engine.stage and method texts are the free-kappa route's own (evidence.r2_stage2_texts: the
    # pinned lane's engine block text and the producers' one method table), compared byte for byte
    from .evidence import r2_stage2_texts as _r2s2f
    try:
        want_sf = _r2s2f("free", "v3")
    except Exception as _exc:
        if _is_resource_exhaustion(_exc):
            raise
        want_sf = None
    oksf = want_sf is not None and engine.get("stage") == want_sf[0] and cert.get("method") == want_sf[1]
    rep.add("free-kappa displayed texts BOUND: engine.stage is the pinned lane's own engine-block text and method the "
            "route's (evidence.r2_stage2_texts), byte for byte", "pass" if oksf else "fail",
            None if oksf else {"stage": _text_view(engine.get("stage"), 70), "method": _text_view(cert.get("method"), 70)}, kind="value")
    tiling_info = None
    try:
        kb = [(_cert_fraction(b["kappa_lo"]), (None if b["kappa_hi"] == "inf" else _cert_fraction(b["kappa_hi"])))
              for b in boxes]
        tiling = lf.tiling_identity(kb) and (tp.get("tiling") or {}).get("passed") is True
    except Exception as e:
        if _is_resource_exhaustion(e):
            raise          # the verifier's own exhaustion: named at the top level, never a value failure
        # the parser's refusal (or a malformed box) named in the info, the
        # deterministic witness of WHY the identity was not established
        tiling = False; kb = None
        tiling_info = f"{type(e).__name__}: {e}"[:160]
    rep.add("kappa tiling identity: the boxes tile [0, inf) exactly (exact Fractions)",
            "pass" if tiling else "fail", None if tiling else tiling_info, kind="value")
    legs_ok = True
    lo_sum, hi_sum = Fraction(0), Fraction(0)
    leaves_sum = 0
    legs_info = None
    for b in boxes:
        try:
            mlo, mhi = _cert_fraction(b["mass_lo"]), _cert_fraction(b["mass_hi"])
            zlo, zhi = _cert_fraction(b["Z_lo"]), _cert_fraction(b["Z_hi"])
            pg = b.get("partition_gate") or {}
            # the box's two leaf witnesses (the gate's own count and the
            # box's) bound to each other; the gate flags READ (declared)
            _bl, _gl = _cert_int(b.get("leaves")), _cert_int(pg.get("leaves"))
            legs_ok &= (0 <= mlo <= mhi <= 1 and 0 <= zlo <= zhi <= 1
                        and pg.get("passed") is True and str(pg.get("deficit")) == "0"
                        and _bl == _gl and _bl > 0)
            leaves_sum += _bl
            lo_sum += mlo * zlo
            hi_sum += mhi * zhi
        except Exception as _exc:
            if _is_resource_exhaustion(_exc):
                raise          # the verifier's own exhaustion: named at the top level, never a value failure
            legs_ok = False
            legs_info = f"{type(_exc).__name__}: {_exc}"[:160]
    try:
        _ncl = _cert_int((cert.get("node_count") or {}).get("leaves"))
    except (TypeError, ValueError):
        _ncl = None
    legs_ok = legs_ok and _ncl is not None and leaves_sum == _ncl
    rep.add("every kappa-box leg: exact mass bounds in [0,1], Z bounds in [0,1] (READ, not "
            "reproduced -- the named skip below), its u-partition gate DECLARING passed with deficit 0 "
            "(flags read) and the gate's leaf count equal to the box's own; the boxes' leaf counts sum "
            "to node_count.leaves", "pass" if legs_ok else "fail",
            None if legs_ok else {"leaves_sum": _int_view(leaves_sum), "node_count_leaves": _int_view(_ncl), "error": legs_info}, kind="value")
    tot = tp.get("total_from_boxes") or {}
    try:
        okt = (lo_sum == _cert_fraction(tot["Z_lo"]) and hi_sum == _cert_fraction(tot["Z_hi"])
               and lo_sum == lo and hi_sum == hi)
    except Exception as _exc:
        if _is_resource_exhaustion(_exc):
            raise          # the verifier's own exhaustion: named at the top level, never a value failure
        okt = False
    rep.add("assembled total recomputed from the legs (lo = sum m_lo Z_lo, hi = sum m_hi Z_hi, "
            "exact) equals the certified endpoints", "pass" if okt else "fail", kind="value")
    # the kappa-box Z bounds themselves: NOT reproduced -- a NAMED skip
    # (the lane's per-box u-subdivision is not re-run here and the
    # certificate carries no leaf list; strict refuses), and the one exact
    # reference this lane has: the lane's own exact oracle inside its
    # envelope, at one rational kappa in EVERY kappa-box
    rep.add("free-kappa per-box enclosures (every kappa-box's certified [Z_lo, Z_hi])", "skipped",
            "NOT reproduced: the per-box Z bounds are READ from the certificate (the lane's per-box "
            "u-subdivision is not re-run by the verifier and the certificate carries no leaf list to "
            "re-evaluate); the value rests on the sha-bound lane identity, the recomputed tiling, masses "
            "and total, and the exact oracle cross-check where it runs (documented limit; strict refuses)", kind="skip")
    # the JC point: for pi = 1/4 the model AT kappa = 1 IS JC69, so the
    # kappa-box containing kappa = 1 must contain the exact JC69 R1 value
    # (lanes.r1.jc_evidence on the same branch cube; exact arithmetic) --
    # the cheap exact reference every quarter-pi certificate has, performed
    # with the dataset inside RECOMPUTE_N_MAX in every recompute mode but
    # recompute=False
    _jc_title = ("free-kappa exact reference at the JC point: with pi = 1/4 the model at kappa = 1 IS JC69, so "
                 "every kappa-box containing kappa = 1 must contain the independently recomputed exact JC69 R1 "
                 "value (lanes.r1.jc_evidence on the lane's branch cube; exact arithmetic; N <= RECOMPUTE_N_MAX)")
    _oracle_title = ("free-kappa exact oracle cross-check: Z(kappa) at one rational kappa INSIDE every "
                     "kappa-box (the lane's own exact_Z_at_kappa -- termwise rational integration of the "
                     "closed form, independent of the interval layer; recompute=True, N <= EXACT_Z_N_MAX) lies "
                     "inside that box's certified [Z_lo, Z_hi] (exact arithmetic; the per-box form encloses "
                     "Z(kappa) for every kappa in its box)")
    topo = cert.get("topology")
    perm = TOPO_PERM.get(topo)
    if dataset is None:
        rep.add(_jc_title, "skipped", "needs the dataset", kind="skip")
        rep.add(_oracle_title, "skipped", "needs the dataset", kind="skip")
    elif recompute is False:
        rep.add(_jc_title, "skipped",
                "recompute=False (the caller disabled every recompute; the dataset was given)", kind="skip")
        rep.add(_oracle_title, "skipped",
                "recompute=False (the caller disabled every recompute; the dataset was given)", kind="skip")
    elif perm is None:
        rep.add(_jc_title, "skipped", f"non-key topology {_text_view(topo, 24)}", kind="skip")
        rep.add(_oracle_title, "skipped", f"non-key topology {_text_view(topo, 24)}", kind="skip")
    elif kb is None or not tiling:
        rep.add(_jc_title, "fail", "the kappa boxes did not parse / tile (the rows above name why)", kind="structure")
        rep.add(_oracle_title, "fail", "the kappa boxes did not parse / tile (the rows above name why)", kind="structure")
    else:
        try:
            pi = _cert_pi(pp)
        except Exception as _exc:
            if _is_resource_exhaustion(_exc):
                raise          # the verifier's own exhaustion: named at the top level, never a value failure
            pi = None
        if pi is None:
            rep.add(_jc_title, "fail", "the pinned pi did not parse (the label row names why)", kind="structure")
            rep.add(_oracle_title, "fail", "the pinned pi did not parse (the label row names why)", kind="structure")
        elif any(p != Fraction(1, 4) for p in pi):
            rep.add(_jc_title, "skipped",
                    "the pinned pi is not 1/4 (the 'ml' pi mode): the model has no JC point; the exact oracle "
                    "below is its only exact reference", kind="skip")
        elif dataset.N > RECOMPUTE_N_MAX:
            rep.add(_jc_title, "skipped",
                    f"UNVERIFIED beyond the recompute envelope: N = {dataset.N} > RECOMPUTE_N_MAX = "
                    f"{RECOMPUTE_N_MAX} (strict refuses)", kind="skip")
        else:
            try:
                from .lanes import r1 as l1
                if dataset.raw_available:
                    u36 = l1.u36_from_raw_counts(dataset.raw_pattern_counts(perm))
                else:
                    u36 = l1.u36_from_raw_counts(dataset.synth_raw_from_fold(perm))
                Zjc = l1.jc_evidence(u36)["Z"]
                hits, okj = [], True
                for (a, b), leg in zip(kb, boxes):
                    if a <= 1 and (b is None or 1 <= b):
                        zlo, zhi = _cert_fraction(leg["Z_lo"]), _cert_fraction(leg["Z_hi"])
                        inside = zlo <= Zjc <= zhi
                        okj &= inside
                        hits.append({"kappa_lo": leg["kappa_lo"][:40], "kappa_hi": str(leg["kappa_hi"])[:40],
                                     "contains_Z_JC": inside})
                okj = okj and bool(hits)
                rep.add(_jc_title, "pass" if okj else "fail",
                        None if okj else {"Z_JC": str(Zjc)[:60], "boxes_containing_kappa_1": hits}, kind="value")
            except Exception as _exc:
                if _is_resource_exhaustion(_exc):
                    raise          # the verifier's own exhaustion: named at the top level, never a value failure
                rep.add(_jc_title, "fail", f"{type(_exc).__name__}: {_exc}"[:160], kind="refusal")
        if pi is None:
            pass
        elif recompute is not True:
            rep.add(_oracle_title, "skipped",
                    "UNVERIFIED in this mode: the 16^N oracle runs only under recompute=True (the per-box bounds "
                    "away from the JC point stand unreproduced under 'auto'; strict refuses)", kind="skip")
        elif not dataset.raw_available:
            rep.add(_oracle_title, "skipped", "the oracle needs raw pattern counts (folded-only dataset)", kind="skip")
        elif dataset.N > lf.EXACT_Z_N_MAX:
            rep.add(_oracle_title, "skipped",
                    f"UNVERIFIED beyond the oracle's envelope: N = {dataset.N} > EXACT_Z_N_MAX = "
                    f"{lf.EXACT_Z_N_MAX} (the oracle expands 16^N internal-state assignments); the per-box "
                    f"bounds stand unreproduced (strict refuses)", kind="skip")
        elif len(kb) * 16 ** dataset.N > EXACT_Z_ORACLE_WORK_MAX:
            # the oracle evaluates EVERY kappa-box and the box count is the
            # certificate's: the ONE work ceiling is applied before any
            # evaluation is paid, never a cost a certificate's box list sets
            rep.add(_oracle_title, "skipped",
                    f"UNVERIFIED beyond the oracle's ONE work ceiling: {len(kb)} kappa-boxes x 16^{dataset.N} = "
                    f"{len(kb) * 16 ** dataset.N} internal-state assignments > EXACT_Z_ORACLE_WORK_MAX = "
                    f"{EXACT_Z_ORACLE_WORK_MAX} (the oracle evaluates every box; a certificate's box count never "
                    f"sets an unbounded cost); the per-box bounds stand unreproduced (strict refuses)", kind="skip")
        else:
            try:
                pats = lf._patterns(dataset, topo)
                oks, probes = True, []
                for (a, b), leg in zip(kb, boxes):
                    if b is None:
                        kappa = a + 1 if a > 0 else Fraction(1)
                    elif a > 0:
                        kappa = (a + b) / 2
                    else:
                        kappa = b / 2
                    Z = lf.exact_Z_at_kappa(pats, pi, kappa)
                    zlo, zhi = _cert_fraction(leg["Z_lo"]), _cert_fraction(leg["Z_hi"])
                    inside = zlo <= Z <= zhi
                    oks &= inside
                    probes.append({"kappa": str(kappa), "inside": inside,
                                   **({} if inside else {"Z": str(Z)[:60], "Z_lo": leg["Z_lo"][:60],
                                                         "Z_hi": leg["Z_hi"][:60]})})
                rep.add(_oracle_title, "pass" if oks else "fail",
                        None if oks else {"boxes": [p for p in probes if not p["inside"]]}, kind="value")
            except Exception as _exc:
                if _is_resource_exhaustion(_exc):
                    raise          # the verifier's own exhaustion: named at the top level, never a value failure
                rep.add(_oracle_title, "fail", f"{type(_exc).__name__}: {_exc}"[:160], kind="refusal")
    try:
        import flint  # noqa: F401
        # the recorded precision is READ, never defaulted: a missing, null,
        # zero or non-integer mass_prec_bits is refused by name (the lane
        # always records it), never silently verified at the lane's default
        prec = tp.get("mass_prec_bits")
        if isinstance(prec, bool) or not isinstance(prec, int):
            prec = -1
        if not (1 <= prec <= FREE_R2_MASS_PREC_MAX):
            # a certificate integer never sets the verifier's cost: refused
            # by name above the verifier's own ceiling
            rep.add("prior masses recomputed from the exact kappa endpoints (arb, recorded precision "
                    "at most FREE_R2_MASS_PREC_MAX, refused by name above it) reproduce the recorded "
                    "outward bounds", "fail",
                    {"mass_prec_bits": tp.get("mass_prec_bits"), "ceiling": FREE_R2_MASS_PREC_MAX,
                     "why": "recorded mass_prec_bits missing, null, non-integer or outside "
                            "1..FREE_R2_MASS_PREC_MAX: the mass recompute is refused by name, never run at "
                            "a default the certificate did not record (no shipped route records a "
                            "precision above the ceiling)"}, kind="refusal")
        else:
            okm = kb is not None
            for (a, b), leg in zip(kb or [], boxes):
                mlo, mhi, _ball = lf.kappa_box_mass(a, b, prec=prec)
                okm &= (str(mlo) == leg["mass_lo"] and str(mhi) == leg["mass_hi"])
            rep.add("prior masses recomputed from the exact kappa endpoints (arb, recorded precision "
                    "at most FREE_R2_MASS_PREC_MAX, refused by name above it) reproduce the recorded "
                    "outward bounds", "pass" if okm else "fail", kind="value")
    except ImportError:
        rep.add("prior masses recomputed from the exact kappa endpoints", "skipped",
                "python-flint absent (unlock: pip install python-flint)", kind="skip")
    okl = engine.get("pin") == "free_r2_lane" and engine.get("lane") == "phyloexact/lanes/free_r2.py"
    rep.add("free-kappa engine block: pin label 'free_r2_lane' and lane path 'phyloexact/lanes/free_r2.py' "
            "(the sha itself resolved the identity from the shipped pin table)", "pass" if okl else "fail",
            None if okl else {"pin": engine.get("pin"), "lane": engine.get("lane")}, kind="value")


def _enclosures_agree(lo, hi, lo2, hi2):
    """The WHOLE-enclosure comparison of a certified [lo, hi] against the
    verifier's re-run [lo2, hi2] (SPEC rule 3), EXACT: every enclosure
    re-run inside the verifier (the stage-1 JC lane, the JC+R enclosure
    lane, the sixteen legs of an R2-adequacy compound, the stage-2 v1 box
    path) is bit-deterministic -- the same exact rationals at every
    process count and on every repetition -- so the tolerance is 0 and
    each certified endpoint must EQUAL the re-run's (a tolerance of
    rad_rerun / 2^8 once let a one-sided enclosure claim a positive lower
    bound no run of the lane certified).  Exact Fraction arithmetic.
    Returns (ok, verdict, info): the verdict names what a failing
    certificate did (narrower / wider / shifted up or down / one endpoint
    moved), so a certificate that is narrower than the re-run (a false
    precision claim), wider (a false width) or shifted (a different
    integral) fails BY NAME; a midpoint inside both intervals is never
    enough."""
    tol = Fraction(0)
    tol_desc = "0 (exact: the reproduction is bit-deterministic, every endpoint must be equal)"
    dlo, dhi = lo - lo2, hi - hi2
    ok = abs(dlo) <= tol and abs(dhi) <= tol
    if ok:
        return True, "agree", None
    if dlo > tol and dhi < -tol:
        verdict = "narrower than the re-run (a precision the re-run does not reproduce)"
    elif dlo < -tol and dhi > tol:
        verdict = "wider than the re-run (a width the re-run does not reproduce)"
    elif dlo > tol and dhi > tol:
        verdict = "shifted up relative to the re-run (both endpoints above)"
    elif dlo < -tol and dhi < -tol:
        verdict = "shifted down relative to the re-run (both endpoints below)"
    elif abs(dlo) > tol:
        verdict = "lower endpoint moved relative to the re-run"
    else:
        verdict = "upper endpoint moved relative to the re-run"
    info = {"certified": [str(lo)[:40], str(hi)[:40]], "recomputed": [str(lo2)[:40], str(hi2)[:40]],
            "tolerance": tol_desc, "delta_lo": str(dlo)[:40], "delta_hi": str(dhi)[:40]}
    return False, verdict, info


_JCR_REC_TITLE = ("JC+R enclosure value recompute: the lane re-run under the certificate's split at its "
                  "prec_bits (lanes.jcr_r2.jcr_enclosure, grid_points(N, R) <= JCR_R2_RECOMPUTE_GRID_MAX "
                  "or recompute=True; prec_bits <= JCR_R2_RECOMPUTE_PREC_MAX, refused by name above it in "
                  "every mode) -- the WHOLE enclosure compared EXACTLY (tolerance 0: the lane's assembly is "
                  "bit-deterministic; each certified endpoint and the mid / rad pair EQUAL to the re-run's; a "
                  "narrower, wider or shifted enclosure and an endpoint one unit of its own denominator off "
                  "fail here BY NAME with the verdict named; a split relabel with a consistently rewritten "
                  "digest fails here by the value)")


def _verify_r2_jcr_structure(cert, engine, dataset, rep, mid, rad, recompute="auto"):
    """The JC+R enclosure's STRUCTURAL witnesses, bound to the label
    (SPEC rule 3, the identity law): the rate-class count R names a
    quadrature identity, and every structural field the certificate
    carries must be the one that identity forces for (N, R) -- so a
    consistent r-relabel (R, model, mode and method rewritten together)
    must falsify the witnesses, not just the label.  With N = engine.stats.N
    and R = engine.stats.R, recomputed from lanes.jcr_r2 (pure integer
    arithmetic, no flint):
      * stats.N == the dataset block's N_used and, with the dataset, the
        usable-site count of the data the lane saw;
      * node_count.gl_nodes_per_axis == stats.gl_nodes == grid_shape(N, R)[0]
        (the smallest n with 2n-1 >= RN, the identity's requirement, never
        reduced), node_count.outer_stick_nodes == stats.outer_stick_nodes ==
        grid_shape(N, R)[1], node_count.total_grid_points == stats.grid_points
        == grid_points(N, R);
      * engine.mode, engine.lane, engine.stage and method are EXACTLY the
        strings the lane emits for (R, n) (recomputed, never a prefix);
      * the topology is a quartet split key (the lane serves quartets only)
        and, with the dataset, stats.classes == the number of populated
        fold classes of the data under that split;
      * prec_bits is a positive integer and the certified relative radius
        rad/mid is at least 2^-prec_bits: ball arithmetic at prec bits adds
        one ulp of the midpoint to the radius on every inexact operation,
        so a radius below that floor is not one the claimed precision can
        have produced (a prec_bits understated below the working precision
        fails here; an overstatement changes no value and is a cost claim).
      * the split: stats.class_sha256 is the digest of the split-dependent
        class list the lane integrated, recomputed from the data under the
        certificate's split -- the class-weight MULTISET is invariant under
        every leaf permutation (the three quartet splits share it at every
        N), so the count check above binds no split and the digest is the
        only structural witness of the topology.  The check is bound to
        the JC+R engine identity: every certificate of this lane carries
        the digest, a missing one fails as a dropped witness, and no field
        the certificate declares (suite_version, a label) switches it off
        (a 0.1.0-labelled JC+R certificate is refused earlier, on the
        version gap the engine identity binds: _CERT_FORMAT_SINCE_ENGINE);
      * (N, R) inside the lane's own feasibility envelope (router.jcr_r2_feasible,
        recomputed from N and R): the front door preflights every JC+R
        enclosure call on it, so no shipped route emits a certificate
        outside it -- such a certificate FAILS BY NAME (as the K2P pair
        lane's does), with or without the dataset, never a skip;
      * prec_bits at most JCR_R2_PREC_BITS_MAX (2**prec_bits is built exactly
        for the floor check: a larger value fails by name, never an unbounded
        integer);
      * the value: inside the enclosure recompute envelope (grid_points(N, R)
        <= JCR_R2_RECOMPUTE_GRID_MAX, or recompute=True at any grid the lane
        serves) the lane is re-run under the certificate's split at its
        prec_bits -- at most JCR_R2_RECOMPUTE_PREC_MAX, above which the
        re-run is REFUSED BY NAME in every recompute mode, so no certificate
        integer sets the verifier's cost -- and the WHOLE enclosure is
        compared EXACTLY: the lane is deterministic and exact in its
        assembly (the same exact rationals at every process count and on
        every repetition), so each certified endpoint and the mid / rad
        pair must EQUAL the re-run's (tolerance 0) and the register is
        bound to the re-run's own lower endpoint; a narrower, a wider or a
        shifted enclosure, an endpoint one unit of its own denominator off,
        and a positive lower bound the re-run does not certify each fail
        here BY NAME -- a split relabel with a consistently rewritten
        digest (a different integral) fails here by the value.
    Documented limits (SPEC rule 3): outside the exact micro envelope a
    relabel that rewrites every witness CONSISTENTLY for another (N, R) --
    including the node counts and the grid -- is a different computation
    the verifier cannot re-run without the engine; the digest binds the
    class LIST, so when two splits yield the same list (data symmetric
    under the leaf swap) the relabelled certificate is a true statement
    (equal Z) and passes; a quartet-split relabel is not detectable
    WITHOUT the dataset (the digest cannot be recomputed, the lane cannot
    be re-run) -- the digest check is a NAMED SKIP stating the limit, never
    a pass of the split; beyond the recompute envelope a consistent split
    relabel with a recomputed digest is not detectable from the certificate
    alone (named skip); inside the micro envelope the exact containment
    cross-check (below) catches the value too."""
    from .lanes import jcr_r2 as lj2
    stats_raw = engine.get("stats")
    nc_raw = cert.get("node_count")
    stats = stats_raw if isinstance(stats_raw, dict) else {}
    nc = nc_raw if isinstance(nc_raw, dict) else {}
    # the SHAPE and the EXACT key sets first (a bare string where a mapping is
    # expected is a by-name row, never an AttributeError through the backstop;
    # an extra key rides no passing certificate)
    JCR_NC_KEYS = {"gl_nodes_per_axis", "outer_stick_nodes", "total_grid_points"}
    JCR_STATS_KEYS = {"N", "R", "class_sha256", "classes", "gl_nodes", "grid_points", "outer_stick_nodes", "wall_s"}
    okk = (isinstance(stats_raw, dict) and isinstance(nc_raw, dict) and set(nc_raw) == JCR_NC_KEYS
           and set(stats_raw) == JCR_STATS_KEYS)
    if okk:
        # the two values no later row reads on every path are TYPED here: the
        # wall a finite non-negative real, the class count a positive integer
        # through the guarded parser (bound to the data below when given)
        try:
            okk = (_real_number(stats_raw.get("wall_s")) and math.isfinite(float(stats_raw["wall_s"])) and float(stats_raw["wall_s"]) >= 0
                   and _cert_int(stats_raw.get("classes")) > 0)
        except (TypeError, ValueError):
            okk = False
    rep.add("JC+R enclosure structure: node_count is EXACTLY {gl_nodes_per_axis, outer_stick_nodes, total_grid_points} "
            "and engine.stats EXACTLY {N, R, class_sha256, classes, gl_nodes, grid_points, outer_stick_nodes, wall_s} -- "
            "both mappings, stats.wall_s a finite real and stats.classes a positive integer, no unread key or value riding "
            "the certificate", "pass" if okk else "fail",
            None if okk else {"node_count": (_bounded_view(sorted(map(str, nc_raw))) if isinstance(nc_raw, dict) else type(nc_raw).__name__),
                              "stats": (_bounded_view(sorted(map(str, stats_raw))) if isinstance(stats_raw, dict) else type(stats_raw).__name__)},
            kind="structure")
    try:
        # N and R through the ONE guarded integer parser (the digit ceiling
        # named; the integer never printed) BEFORE any witness is built
        N = _cert_int_field("engine.stats.N", stats.get("N"))
        R = _cert_int_field("engine.stats.R", stats.get("R"))
    except (TypeError, ValueError) as e:
        rep.add("JC+R enclosure structure: engine.stats names N and R as integers through the ONE guarded integer "
                "parser (a digit count above CERT_RATIONAL_DIGITS_MAX refused by name; the integer never printed)",
                "fail", f"{type(e).__name__}: {e}"[:200], kind="structure")
        return
    if N < 1 or R < 1:
        rep.add("JC+R enclosure structure: engine.stats names N and R as positive integers", "fail",
                {"N": _int_view(N), "R": _int_view(R)}, kind="structure")
        return
    # (N, R) inside the lane's own feasibility envelope FIRST, recomputed
    # from N and R (router.jcr_r2_feasible, the preflight every front-door
    # JC+R enclosure call passes; it bounds r by JCR_R2_R_MAX before any grid
    # is built): no shipped route emits a certificate outside it, so one is
    # refused BY NAME -- as the K2P pair lane's is -- with or without the
    # dataset, never a skip the certificate's own (N, R) selects, and the
    # grid witnesses below are built ONLY inside it (the outer-stick node
    # list has r - 2 entries: a rate-class count a certificate sets once
    # drove it past the host's memory)
    from .router import jcr_r2_feasible
    okf_env, whyf_env = jcr_r2_feasible(N, R)
    rep.add("JC+R enclosure structure: (N, R) inside the lane's own feasibility envelope "
            "(router.jcr_r2_feasible, recomputed from N and R BEFORE any grid witness is built: the front door "
            "preflights every JC+R enclosure call on it, so no shipped route emits a certificate outside it; "
            "refused BY NAME, never skipped) -- read with or without a dataset",
            "pass" if okf_env else "fail",
            None if okf_env else {"N": _int_view(N), "R": _int_view(R), "envelope": whyf_env[:160]}, kind="refusal")
    if not okf_env:
        # the value recompute cannot be asked of the lane: FAILED by name in
        # every mode, with or without the dataset -- never a skip the
        # certificate's own (N, R) selects; no grid witness is built
        rep.add(_JCR_REC_TITLE, "fail",
                {"why": "the lane's own feasibility envelope refuses (N, R): no shipped route emits "
                        "this certificate (refused by name above, never skipped; no grid witness built)",
                 "envelope": whyf_env[:120]}, kind="refusal")
        return
    n_want, outer_want = lj2.grid_shape(N, R)
    g_want = lj2.grid_points(N, R)
    _ci = _cert_int_field           # the guarded integer parser: the digit ceiling named first
    try:
        okn = (_ci("node_count.gl_nodes_per_axis", nc.get("gl_nodes_per_axis"))
               == _ci("engine.stats.gl_nodes", stats.get("gl_nodes")) == n_want
               and [_ci("node_count.outer_stick_nodes", v) for v in (nc.get("outer_stick_nodes") or [])]
               == [_ci("engine.stats.outer_stick_nodes", v) for v in (stats.get("outer_stick_nodes") or [])]
               == list(outer_want)
               and _ci("node_count.total_grid_points", nc.get("total_grid_points"))
               == _ci("engine.stats.grid_points", stats.get("grid_points")) == g_want
               and 2 * n_want - 1 >= R * N)
        info_n = None
    except (TypeError, ValueError) as _exc:
        okn, info_n = False, f"{type(_exc).__name__}: {_exc}"[:160]

    _bounded = _bounded_view          # keys, list lengths and values all bounded
    rep.add("JC+R enclosure structure: node_count and engine.stats carry the node counts the "
            "quadrature identity forces for (N, R) -- gl_nodes_per_axis == ceil((RN+1)/2), the "
            "outer-stick node counts, total_grid_points == grid_points(N, R) (lanes.jcr_r2, "
            "recomputed; every count through the guarded integer parser, echoed bounded)",
            "pass" if okn else "fail",
            None if okn else {"node_count": _bounded(nc), "stats": _bounded({k: stats.get(k) for k in
                              ("N", "R", "gl_nodes", "outer_stick_nodes", "grid_points")}),
                              "want": {"gl_nodes": n_want, "outer": list(outer_want), "grid": g_want}, "why": info_n},
            kind="value")
    dsb = cert.get("dataset") or {}
    okN = dsb.get("N_used") == N and (dataset is None or dataset.N == N)
    rep.add("JC+R enclosure structure: engine.stats.N == the dataset block's N_used"
            + (" == the dataset's usable-site count" if dataset is not None else
               " (the dataset's usable-site count when it is given)"),
            "pass" if okN else "fail",
            None if okN else {"stats.N": N, "N_used": dsb.get("N_used"),
                              "dataset.N": None if dataset is None else dataset.N}, kind="value")
    want_mode = (f"jcr-r2 (integer-rate mixture, r={R}, ladder 1..{R}; tensor-GL x exact "
                 f"weight integral)")
    want_id = lj2.lane_id(want_mode)
    want_method = (f"tensor Gauss-Legendre over the 5 branch variables (n = ceil(({R}N+1)/2) = "
                   f"{n_want} nodes per axis, exact for per-axis degree <= 2n-1 >= {R}N) x the "
                   f"Dirichlet(1,..,1) weight integral in stick-breaking coordinates (outer sticks "
                   f"by certified GL, the last stick integrated exactly in arb_poly); arb balls "
                   f"throughout; exact fmpq interval assembly")
    oks = (engine.get("mode") == want_mode and engine.get("lane") == want_id["lane"]
           and engine.get("stage") == want_id["stage"] and cert.get("method") == want_method)
    rep.add("JC+R enclosure structure: engine.mode, engine.lane, engine.stage and method are "
            "exactly the strings the lane emits for (R, n) (recomputed)", "pass" if oks else "fail",
            None if oks else {"mode": str(engine.get("mode"))[:80], "lane": _text_view(engine.get("lane"), 60),
                              "stage": str(engine.get("stage"))[:60], "method": str(cert.get("method"))[:80]}, kind="value")
    topo = cert.get("topology")
    okt = topo in TOPO_PERM
    info = None
    if okt and dataset is not None:
        from .lanes import r2 as l2
        try:
            n_cls = len([1 for _, w in l2.classes_from_dataset(dataset, topo) if int(w)])
        except Exception as e:
            if _is_resource_exhaustion(e):
                raise          # the verifier's own exhaustion: named at the top level, never a value failure
            n_cls, info = None, repr(e)[:80]
        okt = n_cls is not None and stats.get("classes") == n_cls
        info = info or (None if okt else {"stats.classes": stats.get("classes"), "populated": n_cls})
    rep.add("JC+R enclosure structure: the topology is a quartet split key (the lane serves "
            "quartets only)" + ("; stats.classes == the populated fold classes of the data under "
                                "that split (a COUNT: the class-weight multiset is invariant under "
                                "every leaf permutation, so this binds no split -- the split is "
                                "bound by the class digest below)" if dataset is not None else ""),
            "pass" if okt else "fail", info if info is not None else (None if okt else _text_view(topo, 24)), kind="value")
    # the split itself: the digest of the split-dependent class list the
    # lane integrated (stats.class_sha256).  The check is UNCONDITIONAL for
    # the JC+R lane -- the engine identity that reached this function -- and
    # no field the certificate declares (its suite_version, its labels) can
    # switch it off: a certificate of this lane without the digest fails by
    # name as a dropped witness (a 0.1.0-labelled JC+R certificate never
    # reaches here: the format window refuses it on the version gap, bound
    # by the engine identity, _CERT_FORMAT_SINCE_ENGINE).  With the dataset
    # the digest is recomputed under the certificate's split.  The EXACT
    # guarantee: the digest binds the split-dependent CLASS LIST the lane
    # integrated, so a split relabel under which the class list differs
    # fails here at every N; when two splits yield the same class list (a
    # dataset symmetric under the leaf swap) the relabelled certificate is
    # a TRUE statement (the same integral, the same Z) and passes.  A
    # relabel that rewrites the digest consistently is caught only by
    # recomputing the value -- the enclosure recompute below inside its
    # envelope, the exact containment inside the micro envelope -- and
    # beyond the recompute envelope it is not detectable from the
    # certificate alone (SPEC rule 3; the limit stated by name).  Without
    # the dataset the digest cannot be recomputed -- named limit.
    dig = stats.get("class_sha256")
    dig_title = ("JC+R enclosure structure: the split bound by the class digest (stats.class_sha256 == "
                 "the sha256 of the split-dependent class list under the certificate's split, recomputed "
                 "from the data; a split relabel under which the class list differs fails here at every N; "
                 "a relabel with the digest rewritten consistently is detectable only by the value "
                 "recompute; the check is bound to the JC+R engine identity, never to a version label)")
    if not (isinstance(dig, str) and len(dig) == 64):
        rep.add(dig_title, "fail",
                {"class_sha256": _text_view(dig, 70), "why": "every JC+R enclosure certificate carries the split digest "
                 "(engine.stats.class_sha256): absent or malformed here -- a dropped witness; the check is "
                 "bound to the engine identity and cannot be switched off by the certificate's suite_version"}, kind="structure")
    elif topo not in TOPO_PERM:
        rep.add(dig_title, "fail", {"topology": _text_view(topo, 24), "class_sha256": _text_view(dig, 70)}, kind="refusal")
    elif dataset is None:
        # present and well-formed, but the split it binds cannot be
        # recomputed without the data: a NAMED SKIP stating the limit (SPEC
        # rule 3: never a pass of the split), not counted as performed
        rep.add(dig_title, "skipped",
                {"class_sha256": _text_view(dig, 70), "limit": "no dataset: the digest is present and well-formed but "
                 "cannot be recomputed, so a quartet-split relabel is not detectable here "
                 "(documented limit, SPEC rule 3); verify with dataset= to bind the split"}, kind="skip")
    else:
        from .lanes import r2 as l2
        from .certs import jcr_classes_digest
        try:
            want = jcr_classes_digest(l2.classes_from_dataset(dataset, topo))
        except Exception as e:
            if _is_resource_exhaustion(e):
                raise          # the verifier's own exhaustion: named at the top level, never a value failure
            want = repr(e)[:80]
        okd = dig == want
        rep.add(dig_title, "pass" if okd else "fail",
                None if okd else {"class_sha256": _text_view(dig, 70), "recomputed": want, "topology": _text_view(topo, 24)}, kind="value")
    pb = cert.get("prec_bits")
    rad_over_mid = None
    try:
        # the exponent is capped by a verifier constant BEFORE 2**pb is
        # built: a prec_bits above JCR_R2_PREC_BITS_MAX fails by name, never
        # an unbounded integer (a 10^14 exponent once hung the verifier)
        okp = (isinstance(pb, int) and not isinstance(pb, bool) and 1 <= pb <= JCR_R2_PREC_BITS_MAX
               and mid > 0 and (rad == 0 or rad * (2 ** pb) >= mid))     # a zero radius: an exact enclosure (one site)
        if isinstance(pb, int) and not isinstance(pb, bool) and pb > JCR_R2_PREC_BITS_MAX:
            rad_over_mid = (f"prec_bits {pb} above the verifier's ceiling JCR_R2_PREC_BITS_MAX = "
                            f"{JCR_R2_PREC_BITS_MAX} (refused by name; no shipped route emits above it)")
        elif not okp and mid:
            # the exact ratio as a string, never a float cast that can
            # overflow on a tampered endpoint (a 10^400 radius)
            q = rad / mid
            rad_over_mid = f"{q.numerator}/{q.denominator}"[:80]
    except (TypeError, ValueError, OverflowError, ZeroDivisionError) as e:
        okp = False
        rad_over_mid = f"{type(e).__name__}: {e}"[:80]
    rep.add("JC+R enclosure structure: prec_bits is a positive integer at most JCR_R2_PREC_BITS_MAX "
            "(the exponent capped by a verifier constant before 2^prec_bits is built) and the certified "
            "relative radius rad/mid is at least 2^-prec_bits (the rounding floor of ball arithmetic at "
            "the claimed precision) or exactly 0 (an exact enclosure: one site); the endpoint arithmetic exact "
            "(an overflowing endpoint fails here by name, never as an exception)", "pass" if okp else "fail",
            None if okp else {"prec_bits": _int_view(pb), "rad_over_mid": rad_over_mid}, kind="value")
    # ---- the value recompute inside the enclosure recompute envelope: the
    # lane re-run under the CERTIFICATE'S split at the certificate's
    # precision; two rigorous enclosures of one integral contain each
    # other's midpoints, so a split relabel with a consistently rewritten
    # digest (a different integral) fails here by the value.  Beyond the
    # envelope (grid_points(N, R) > JCR_R2_RECOMPUTE_GRID_MAX unless
    # recompute=True) the limit is stated by name: a named skip, never a
    # pass of the split.
    rec_title = _JCR_REC_TITLE
    if dataset is None:
        rep.add(rec_title, "skipped",
                "no dataset: the enclosure cannot be re-run (documented limit, SPEC rule 3)", kind="skip")
    elif recompute is False:
        rep.add(rec_title, "skipped", "recompute=False", kind="skip")
    elif topo not in TOPO_PERM or not okp:
        rep.add(rec_title, "skipped", "the split key or prec_bits failed above", kind="skip")
    else:
        # the envelope is COMPUTED by the verifier from the dataset's N (the
        # certificate's stats.N when no dataset is given, bound to N_used)
        # and the LABEL's R -- never a cost field the certificate carries;
        # inside it the re-run is under the label's R, so a consistent
        # r-relabel inside the envelope fails by the value
        N_env = int(dataset.N) if dataset is not None else N
        g = lj2.grid_points(N_env, R)
        if not okf_env:
            # already FAILED by name above (the envelope check): the re-run
            # cannot be asked of the lane, stated by name -- never a skip the
            # certificate's own (N, R) selects
            rep.add(rec_title, "fail",
                    {"why": "the lane's own feasibility envelope refuses (N, R): no shipped route emits "
                            "this certificate (refused by name above, never skipped)",
                     "envelope": whyf_env[:120]}, kind="refusal")
        elif int(pb) > JCR_R2_RECOMPUTE_PREC_MAX:
            # one certificate integer never sets the verifier's re-run cost:
            # refused BY NAME above the verifier's own precision ceiling, in
            # recompute='auto' and recompute=True alike
            rep.add(rec_title, "fail",
                    {"why": f"prec_bits {int(pb)} above the verifier's re-run precision ceiling "
                            f"JCR_R2_RECOMPUTE_PREC_MAX = {JCR_R2_RECOMPUTE_PREC_MAX}: the lane re-run is "
                            f"refused by name (recompute='auto' and recompute=True alike); re-emit the "
                            f"certificate at prec <= {JCR_R2_RECOMPUTE_PREC_MAX} to have its value recomputed",
                     "prec_bits": int(pb)}, kind="refusal")
        elif g > JCR_R2_RECOMPUTE_GRID_MAX and recompute is not True:
            rep.add(rec_title, "skipped",
                    f"UNVERIFIED beyond the recompute envelope (grid_points(N={N_env}, R={R}) = {g} > "
                    f"JCR_R2_RECOMPUTE_GRID_MAX = {JCR_R2_RECOMPUTE_GRID_MAX}, the envelope computed by the "
                    f"verifier from the dataset's N and the label's R): the VALUE IS NOT VERIFIED here -- "
                    f"beyond the recompute envelope a consistent split relabel with a recomputed digest is not "
                    f"detectable from the certificate alone, nor is a rate-class relabel with every structural "
                    f"witness rewritten for it (documented limit, SPEC rule 3); pass "
                    f"recompute=True to re-run the lane at this grid, or strict=True to refuse any "
                    f"certificate whose value check is skipped", kind="skip")
        else:
            from .lanes import r2 as l2
            from .capability import CAPABILITIES
            try:
                classes = l2.classes_from_dataset(dataset, topo)
                procs = max(1, min(int(CAPABILITIES.get("cores") or 1), JCR_R2_RECOMPUTE_PROCS))
                res = lj2.jcr_enclosure(classes, R, prec=int(pb), procs=procs)
                mid2 = _frac(str(res["mid"])); rad2 = _frac(str(res["rad"]))
                lo2, hi2 = mid2 - rad2, mid2 + rad2
                _rerun_register_row(rep, "JC+R", (mid - rad) <= 0, mid - rad, lo2)
                okv, verdict, info = _enclosures_agree(mid - rad, mid + rad, lo2, hi2)
                okv = okv and mid == mid2 and rad == rad2
                if not okv:
                    info = dict(info or {"certified": [str(mid - rad)[:40], str(mid + rad)[:40]],
                                         "recomputed": [str(lo2)[:40], str(hi2)[:40]]},
                                topology=topo, verdict=(verdict if verdict != "agree" else "mid / rad not the lane's"),
                                ln_mid_certified=(math.log(mid.numerator) - math.log(mid.denominator)),
                                ln_mid_recomputed=(math.log(mid2.numerator) - math.log(mid2.denominator))
                                if mid2 > 0 else None)
            except Exception as e:
                if _is_resource_exhaustion(e):
                    raise          # the verifier's own exhaustion: named at the top level, never a value failure
                # a lane refusal (python-flint absent on this install, an
                # envelope refusal) is a named skip; a malformed value fails
                from .registers import RegisterUnavailable
                if isinstance(e, RegisterUnavailable):
                    rep.add(rec_title, "skipped", f"the lane refuses on this install: {str(e)[:140]}", kind="skip")
                    return
                okv, info = False, f"{type(e).__name__}: {e}"[:160]
            rep.add(rec_title, "pass" if okv else "fail", info, kind="value")


def jcr_micro_force_admits(N, n_rates):
    """(ok, why): whether recompute=True may force the exact JC+R micro
    engine at (N, r) -- BOTH bounds, the measured cost driver N
    (JCR_MICRO_FORCE_N_MAX) and the stretched lattice (rN+1)^5
    (JCR_MICRO_FORCE_LATTICE_MAX, the r-bound at each N); every admitted
    cell lies inside a receipted corner (the receipt named at the
    constants).  r is the certificate's recorded rate-class count, never a
    cost knob."""
    N, r = int(N), int(n_rates)
    if r > JCR_MICRO_FORCE_R_MAX:
        # BEFORE the lattice is built or the integer formatted: the digit
        # count is named, never the value
        return False, (f"r={_int_view(r)} > JCR_MICRO_FORCE_R_MAX = {JCR_MICRO_FORCE_R_MAX}, the largest rate-class "
                       f"count any receipted corner admits: the lattice (rN+1)^5 is not built and a long integer is "
                       f"not printed")
    lattice = (r * N + 1) ** 5
    if N > JCR_MICRO_FORCE_N_MAX:
        return False, (f"N={N} > JCR_MICRO_FORCE_N_MAX = {JCR_MICRO_FORCE_N_MAX}, the ceiling on the "
                       f"engine's measured cost driver (lattice (rN+1)^5 = {lattice}"
                       + (" inside" if lattice <= JCR_MICRO_FORCE_LATTICE_MAX else " above")
                       + f" JCR_MICRO_FORCE_LATTICE_MAX = {JCR_MICRO_FORCE_LATTICE_MAX}; the lattice "
                       f"alone once admitted cells no receipt bounds)")
    if lattice > JCR_MICRO_FORCE_LATTICE_MAX:
        return False, (f"lattice (rN+1)^5 = {lattice} > JCR_MICRO_FORCE_LATTICE_MAX = "
                       f"{JCR_MICRO_FORCE_LATTICE_MAX} at N={N} <= JCR_MICRO_FORCE_N_MAX = "
                       f"{JCR_MICRO_FORCE_N_MAX} (the r-bound at this N; no receipt beyond it)")
    return True, (f"N={N} <= JCR_MICRO_FORCE_N_MAX = {JCR_MICRO_FORCE_N_MAX} and lattice {lattice} <= "
                  f"JCR_MICRO_FORCE_LATTICE_MAX = {JCR_MICRO_FORCE_LATTICE_MAX} (a receipted corner)")


def _verify_r2_jcr_containment(cert, engine, dataset, recompute, rep,
                               lo, hi, one):
    """The JC+R enclosure's exact cross-check: inside the exact JC+R micro
    envelope (router.jcr_feasible on the dataset's N and the certificate's
    rate-class count) the independently recomputed exact JC+R rational
    (lanes.jcr, the pinned micro engine) must lie inside [Z_lo, Z_hi]
    (below Z_hi when one-sided); outside the envelope no exact reference
    exists and the check is skipped BY NAME -- the enclosure then rests on
    the quadrature identity (rigor doc), the engine sha and the label
    law.  A narrower enclosure that still contains the reference is not
    detectable (documented limit)."""
    stats = engine.get("stats") or {}
    try:
        n_rates = _cert_int_field("engine.stats.R", stats.get("R"))
    except (TypeError, ValueError) as e:
        rep.add("JC+R R2 certificate names its rate-class count (engine.stats.R, through the guarded integer parser)",
                "fail", f"{type(e).__name__}: {e}"[:160], kind="structure")
        return
    rep.add("JC+R R2 certificate names its rate-class count (engine.stats.R)",
            "pass", _int_view(n_rates), kind="info")
    if dataset is None:
        rep.add("R1 containment cross-check", "skipped", "needs the dataset", kind="skip")
        return
    if recompute is False:
        rep.add("R1 containment cross-check", "skipped",
                "recompute=False (the caller disabled every recompute; the dataset was given)", kind="skip")
        return
    topo = cert.get("topology")
    perm = TOPO_PERM.get(topo)
    if perm is None:
        rep.add("R1 containment cross-check", "skipped",
                f"non-key topology {_text_view(topo, 24)}", kind="skip")
        return
    from .router import jcr_feasible
    okf, why = jcr_feasible(dataset.N, n_rates)
    # recompute=True forces the exact micro engine beyond its measured
    # envelope only up to a NAMED lattice ceiling ((rN+1)^5 stretched-lattice
    # points, JCR_MICRO_FORCE_LATTICE_MAX; no cost receipt bounds the engine
    # beyond it) -- above it the forced value reference is the lane re-run
    # (the enclosure value recompute, _verify_r2_jcr_structure), stated here
    # by name (the corner predicate bounds r before any lattice power)
    admit, why_force = jcr_micro_force_admits(dataset.N, n_rates)
    force_ok = recompute is True and admit
    if okf or force_ok:
        from .lanes import jcr as ljcr
        Z = ljcr.jcr_evidence(dataset.fold_counts(perm), n_rates,
                              preflight=not (recompute is True))["Z"]
        src = "pinned micro engine, r=%d" % n_rates
    elif n_rates == 1 and dataset.N <= RECOMPUTE_N_MAX:
        # r = 1 IS JC69 (the reduction law, gate V24): the JC gate engine
        # is the exact reference up to its own recompute ceiling
        from .lanes import r1 as l1
        if dataset.raw_available:
            u36 = l1.u36_from_raw_counts(dataset.raw_pattern_counts(perm))
        else:
            u36 = l1.u36_from_raw_counts(dataset.synth_raw_from_fold(perm))
        Z = l1.jc_evidence(u36)["Z"]
        src = "JC69 gate engine: r=1 is plain JC69"
    else:
        # beyond the exact micro envelope the value reference is the LANE
        # RE-RUN (the enclosure value recompute row above): when that row was
        # PERFORMED in this report no value is left unverified and this skip
        # is informational (strict does not refuse it); otherwise it is the
        # named skip strict refuses
        rerun = [c for c in rep.checks if c["check"].startswith(_JCR_REC_TITLE[:60]) and c["status"] == "pass"]
        rep.add("R1 containment cross-check", "skipped",
                f"no exact reference: the dataset lies outside the exact "
                f"JC+R micro envelope ({why}); the enclosure rests on the "
                f"quadrature identity (rigor doc), the engine sha and the "
                f"label law"
                + (f"; recompute=True does not force the exact micro engine beyond its receipted "
                   f"corner cells ({why_force}) -- the forced "
                   f"value reference is the lane re-run (the enclosure value recompute)"
                   if recompute is True else "")
                + ("; the lane re-run above REPRODUCED the enclosure (performed, pass): informational -- no value "
                   "is left unverified" if rerun else ""), kind="skip", informational=bool(rerun))
        return
    if one:
        okc = Z <= hi
        rep.add("independently recomputed exact JC+R value (%s) lies below the "
                "certified upper bound Z_hi (one-sided; exact arithmetic)" % src,
                "pass" if okc else "fail", None if okc else str(Z), kind="value")
        return
    okc = lo <= Z <= hi
    rep.add("independently recomputed exact JC+R value (%s) contained in "
            "[Z_lo, Z_hi] (exact arithmetic)" % src,
            "pass" if okc else "fail", None if okc else str(Z), kind="value")


# ---------------------------------------------------------------- R3 ----

def _zoo_block_bound(engine):
    """engine.zoo BOUND byte for byte to the zoo lane's own identity block
    (lanes.zoo.lane_id(): the lane string and its model list) -- never a
    presence test on a dict.  The zoo module itself carries no pin in this
    tree (a stated limit: the plug-in log-likelihood the re-run calls is
    the local module's); the free-kappa plug-in module IS pinned and is
    hashed on disk against its pin in the free-kappa lane row."""
    from .lanes import zoo as lzoo
    return _json_equal(engine.get("zoo"), lzoo.lane_id())


def _r3_lane_from_label(cert):
    """The R3 lane a certificate claims, DERIVED from the EXACT model label
    the lanes emit (evidence._run_r3 / _run_r3_gm) and the calibration
    table it names -- never from a prefix, a note or a free field:

      'JC69' | 'JC-SR4'                       -> jc    (R3-cal-synth)
      the K2P estimator-rung label            -> k2p   (R3-cal-k2p)
      the GTR+Gamma4 plug-in label            -> gtr   (R3-cal-synth, plug-in)
      the HKY85 / GTR+Gamma4-Yang zoo labels  -> zoo   (R3-cal-synth, plug-in,
                                                 engine.zoo recorded)
      the free-kappa model's plug-in label    -> free_kappa (R3-cal-synth,
                                                 plug-in, engine.zoo recorded;
                                                 the label recomputed from the
                                                 pinned_point block: pi and
                                                 its mode, lanes.free_r2)
      the GM lane label                       -> gm    (R3-cal-gm)
      'plugin:<name>'                         -> user  (R3-cal-synth, plug-in;
                                                 no shipped lane reproduces it)

    Returns (lane, base) or None."""
    from .evidence import (_R3_GTR_MODEL, _R3_ZOO_MODEL, _R3_K2P_MODEL)
    label = str(cert.get("model", ""))
    cal_id = str((cert.get("calibration") or {}).get("calibration_id", ""))
    engine = cert.get("engine") or {}
    if cert.get("free_parameters") is not None or "pinned_point" in cert:
        # the R3 plug-in of the free-kappa model (engine r3-hky-free-kappa):
        # the label names the model and its pinned pi, both rebuilt here
        from .lanes import free_r2 as lf
        pp = cert.get("pinned_point")
        pp = pp if isinstance(pp, dict) else {}
        try:
            pi_desc = lf.pi_desc_of(_cert_pi(pp), pp.get("pi_mode"))
        except (ValueError, TypeError):
            return None
        for name, pmode in (("HKY85-free-kappa", "quarter"), ("HKY85-free-kappa-mlpi", "ml")):
            if label == lf.r3_model_desc(name, pi_desc):
                okl = (pp.get("pi_mode") == pmode and list(cert.get("free_parameters") or []) == ["kappa"]
                       and (("ml_fit" in cert) == (pmode == "ml"))
                       and cal_id.startswith("R3-cal-synth") and _zoo_block_bound(engine))
                return ("free_kappa", name) if okl else None
        return None
    if label in ("JC69", "JC-SR4"):
        return ("jc", label) if cal_id.startswith("R3-cal-synth") else None
    if label == _R3_K2P_MODEL:
        return ("k2p", "K2P") if cal_id.startswith("R3-cal-k2p") else None
    if label == _R3_GTR_MODEL:
        return ("gtr", "GTR+Gamma4") if cal_id.startswith("R3-cal-synth") else None
    for base, want in _R3_ZOO_MODEL.items():
        if label == want:
            return ("zoo", base) if (cal_id.startswith("R3-cal-synth")
                                     and _zoo_block_bound(engine)) else None
    if label.startswith("GM (general Markov, Barry-Hartigan 1987;"):
        return ("gm", "GM") if cal_id.startswith("R3-cal-gm") else None
    if label.startswith("plugin:") and len(label) > 7:
        # a USER plug-in names a log-likelihood no shipped lane reproduces; it
        # is refused BY NAME (the lane row) when the certificate also carries a
        # zoo engine block (engine.zoo: a shipped zoo / free-kappa lane's own
        # identity block -- a shipped lane relabelled 'plugin:<name>' once turned
        # its reproduction into the user plug-in's named skip) or when <name> is
        # a shipped lane's base label (HKY85, GTR+Gamma4, GTR+Gamma4-Yang, K2P,
        # JC69, JC-SR4, GM, the free-kappa models)
        name = label[7:]
        if isinstance(engine, dict) and engine.get("zoo") is not None:
            return None
        # the ONE name rule px.PlugIn applies before any computation (the
        # bound-field table's plugin_name_refusal): a shipped lane's label,
        # a first word that is one, an empty / padded name never resolve
        from .bound import plugin_name_refusal
        if plugin_name_refusal(name) is not None:
            return None
        return ("user", name) if cal_id.startswith("R3-cal-synth") else None
    return None


def _r3_label_parse_error(cert):
    """The guarded parser's own refusal on a free-kappa R3 certificate's
    pinned pi (the lane resolver returns None on it): carried into the
    failing lane row as the deterministic witness that the guard fired;
    None when the block parses or the certificate carries none."""
    if cert.get("free_parameters") is None and "pinned_point" not in cert:
        return None
    pp = cert.get("pinned_point")
    try:
        _cert_pi(pp if isinstance(pp, dict) else {})
    except (ValueError, TypeError) as e:
        return f"{type(e).__name__}: {e}"[:160]
    return None


def _verify_r3_gm_record(cert, engine, rep):
    """The GM lane's own record (engine.gm_csmc) bound to the certificate
    by the lane's ONE set of rules (lanes.gm.gm_evidence): the point is
    EXACTLY the numpy mean of the recorded replicate logZ values and
    seed_replicate_sd EXACTLY their numpy sample SD (ddof 1) -- the lane's
    own arithmetic on the same floats, so equality is bit-equality, no
    band (a point nudged inside a 1e-9 band once passed); n_rep ==
    lanes.gm.GM_NREP with that many replicates recorded, budget_particles
    == the certificate's budget, and replicate_seeds == the lane's
    deterministic derivation from the certificate's seed (lanes.gm.
    _rep_seed), every integer through the guarded parser (_cert_int: an
    int or a bare decimal-integer string; a padded or '+'-signed string, a
    float or a non-ASCII digit refused by name) -- so
    point / seed / budget / n_rep are bound to the record the lane writes,
    never by a short-circuit.  The replicates themselves are RECORDS,
    unverified: the GM point route is refused by name in this release
    (GM_POINT_REFUSAL), so no re-run binds them."""
    from .lanes import gm as lgm
    import numpy as _np
    gc = engine.get("gm_csmc")
    info = None
    try:
        gc = gc if isinstance(gc, dict) else {}
        rl_raw = list(gc.get("replicate_logZ") or [])
        if any(isinstance(x, bool) or not isinstance(x, (int, float)) for x in rl_raw):
            raise ValueError("replicate_logZ: every entry must be a JSON number")
        rl = [float(x) for x in rl_raw]
        n_rep = _cert_int(gc.get("n_rep"))
        seed = _cert_int(cert["seed"])
        budget = _cert_int(cert["budget"])
        point = cert.get("point")
        sd_rec = gc.get("seed_replicate_sd")
        if any(isinstance(x, bool) or not isinstance(x, (int, float)) for x in (point, sd_rec)):
            raise ValueError("point and seed_replicate_sd must be JSON numbers")
        ok = (n_rep == int(lgm.GM_NREP) and len(rl) == n_rep and n_rep >= 2
              and all(math.isfinite(x) for x in rl))
        if ok:
            arr = _np.asarray(rl, dtype=float)
            mean = float(arr.mean())
            sd = float(arr.std(ddof=1))
            want_seeds = [lgm._rep_seed(seed, r) for r in range(n_rep)]
            seeds_rec = [_cert_int(x) for x in list(gc.get("replicate_seeds") or [])]
            # each arm named: the row's info lists WHICH equality failed (a
            # plant's fragment discriminates the arm, not merely the row)
            arms = {"point != replicate_mean": mean == float(point),
                    "seed_replicate_sd != replicate_sd": float(sd_rec) == sd,
                    "budget_particles != budget": _cert_int(gc.get("budget_particles")) == budget,
                    "replicate_seeds != the seed's derivation": seeds_rec == want_seeds}
            ok = all(arms.values())
            if not ok:
                info = {"failed": [a for a, good in arms.items() if not good],
                        "point": cert.get("point"), "replicate_mean": mean,
                        "seed_replicate_sd": gc.get("seed_replicate_sd"), "replicate_sd": sd,
                        "budget_particles": _bounded_view(gc.get("budget_particles")), "budget": budget,
                        "replicate_seeds": _bounded_view(gc.get("replicate_seeds")), "want_seeds": want_seeds}
        else:
            info = {"n_rep": gc.get("n_rep"), "GM_NREP": int(lgm.GM_NREP),
                    "replicate_logZ": str(gc.get("replicate_logZ"))[:80]}
    except Exception as _exc:
        if _is_resource_exhaustion(_exc):
            raise          # the verifier's own exhaustion: named at the top level, never a value failure
        ok, info = False, f"{type(_exc).__name__}: {_exc}"[:160]
    rep.add("GM lane record (engine.gm_csmc) bound to the certificate by the lane's own rules: point == the "
            "numpy mean of the recorded replicate logZ values EXACTLY, seed_replicate_sd == their numpy sample SD "
            "(ddof 1) EXACTLY (the lane's own arithmetic; no band), "
            "n_rep == lanes.gm.GM_NREP with that many replicates recorded, budget_particles == budget, "
            "replicate_seeds == the lane's derivation from the seed (lanes.gm._rep_seed; every integer through the "
            "guarded parser); the replicates themselves are RECORDS, unverified (the GM point route is refused by name in "
            "this release: no re-run binds them)", "pass" if ok else "fail", info, kind="value")


# the record FORM of each estimator mode the pinned estimator package SERVES
# (certified_evidence.estimator.MODES: 'v2', 'v1', 'survey'), read from the
# package's own EvidenceResult constructions: a 'v1' / 'v2' record's meta is
# the model's build_loglik meta (model, and plug_in True for the plug-in
# lanes) plus the tree; a 'survey' record's meta is the lockstep quartet
# engine's (topology, taxa, tree) with NO model key, its n_evals the budget
# (the engine's own count), the banked uniform prior only, the fold-symmetric
# JC lane only (the estimator refuses every other model at that mode).  The
# estimator-record row binds a record BY ITS MODE'S FORM; a mode outside the
# served modes or outside this table is refused by name (an honest survey
# record once failed on the v2 form's meta.model, and a v2 record relabelled
# 'survey' passed without the dataset).  Gate V9 holds this table to the
# package's MODES.
# the calibration block's identity row (one title at both emit sites: the refusal when no table is bound, the
# value row otherwise): id, anchor-grading summary AND anchor_register held to the pin-held table
_CAL_ID_TITLE = ("calibration id + anchor-grading summary match the shipped table, and anchor_register too (every displayed "
                 "identity field of the calibration block bound to the pin-held table)")

R3_ESTIMATOR_RECORD_FORMS = {
    "v2": {"meta_model": True, "meta_forbidden": ("topology",), "n_evals_is_budget": False, "banked_prior_only": False, "lanes": None},
    "v1": {"meta_model": True, "meta_forbidden": ("topology",), "n_evals_is_budget": False, "banked_prior_only": True, "lanes": None},
    "survey": {"meta_model": False, "meta_required": ("topology", "taxa", "tree"), "meta_forbidden": ("model", "plug_in"),
               "n_evals_is_budget": True, "banked_prior_only": True, "lanes": ("jc",)},
}


def _r3_estimator_record_form_why(cert, est, meta, lane, est_model, plugin_lane, params, served, register_const=None):
    """The reasons (empty when bound) an embedded estimator record is not of
    its served mode's OWN form (R3_ESTIMATOR_RECORD_FORMS); ``register_const``
    the pinned estimator package's own register label the record's
    'register' field must equal (a displayed label, bound)."""
    from .dataset import newick_for_topology
    mode_c = cert.get("estimator_mode")
    form = R3_ESTIMATOR_RECORD_FORMS.get(mode_c) if isinstance(mode_c, str) else None
    why = []
    if form is None:
        why.append(f"no record form for estimator mode {str(mode_c)[:20]!r} (the forms: {sorted(R3_ESTIMATOR_RECORD_FORMS)})")
        return why
    if served is not None and mode_c not in served:
        why.append(f"estimator mode {mode_c!r} is not one the pinned estimator serves ({list(served)})")
    if form["lanes"] is not None and lane not in form["lanes"]:
        why.append(f"mode {mode_c!r} serves the {form['lanes']} lane(s) only, not the {lane!r} lane")
    if form["meta_model"]:
        if not (meta.get("model") == est_model and (str(meta.get("plug_in")) == "True") == plugin_lane):
            why.append("meta.model / meta.plug_in are not the lane's (the model's build_loglik meta)")
    else:
        taxa = list(cert.get("taxa") or [])
        try:
            # the survey engine ran in the CANONICAL frame (lanes.r3.canonical_labels: taxa sorted by name under
            # tokens, the key re-derived there): its meta names that frame's key, tokens and tree
            from .lanes.r3 import canonical_labels as _canlab
            want_taxa, want_topo, want_tree = _canlab(taxa, cert.get("topology"))
        except Exception:
            want_taxa = want_topo = want_tree = None
        if not (want_tree is not None and meta.get("topology") == want_topo and list(meta.get("taxa") or []) == list(want_taxa)
                and meta.get("tree") == want_tree):
            why.append("meta.topology / meta.taxa / meta.tree are not the certificate's quartet in the canonical frame (the "
                       "survey engine's meta: taxa sorted by name under tokens, the key re-derived there)")
        for k_ in form.get("meta_required", ()):
            if k_ not in meta:
                why.append(f"meta lacks {k_!r} (the survey record's form)")
    for k_ in form.get("meta_forbidden", ()):
        if k_ in meta:
            why.append(f"meta carries {k_!r}, a key of another mode's record form")
    if form["n_evals_is_budget"] and _cert_int(est.get("n_evals")) != _cert_int(cert.get("budget")):
        why.append("n_evals != budget (the lockstep survey engine's own count)")
    if form["banked_prior_only"] and (params is not None or est.get("prior") != "uniform (banked)"):
        why.append(f"mode {mode_c!r} integrates the banked uniform prior only (no prior_parameters, the record's prior tag 'uniform (banked)')")
    if register_const is not None and est.get("register") != register_const:
        why.append(f"the record's register label {str(est.get('register'))[:30]!r} is not the pinned estimator package's own "
                   f"({register_const!r})")
    return why


def _r3_estimator_register(l3):
    """The register label the pinned estimator package writes on its own
    records (certified_evidence.REGISTER through the lane's pinned import);
    None when the package does not expose one."""
    try:
        r = getattr(l3._ce(), "REGISTER", None)
        return r if isinstance(r, str) else None
    except Exception as _exc:                                   # pragma: no cover
        if _is_resource_exhaustion(_exc):
            raise
        return None


def _r3_estimator_modes(l3):
    """The estimator modes the pinned JC / K2P estimator package SERVES,
    read from the package's own module (certified_evidence.estimator.MODES
    through the lane's pinned import) -- the verifier never keeps a second
    list.  None when the package does not expose one (then no mode
    membership is asserted; the run itself refuses an unserved mode)."""
    try:
        l3._ce()
        import importlib
        est = importlib.import_module("certified_evidence.estimator")
        modes = getattr(est, "MODES", None)
        return tuple(modes) if modes else None
    except Exception as _exc:
        if _is_resource_exhaustion(_exc):
            raise          # the verifier's own exhaustion: named at the top level, never a value failure
        return None


def _verify_r3(cert, dataset, recompute, rep):
    """R3 certificates, from ONE sha-bound engine identity (the estimator
    package's front end, pin r3_estimator, with its value-determining
    modules bound to their pins; the GM lane's own module pin) and the
    EXACT model label the R3 lanes emit, which names the estimator lane:

    * the calibration table: the LANE's shipped table opened through the
      pin layer only (R3_CALIBRATION_PINS; the pin table's sha the
      authority, a table edited on disk refuses by name), the
      certificate's recorded calibration sha bound to the PIN TABLE's
      sha for that table and its recorded path re-anchored to the pin's
      relpath -- never a file the certificate itself locates -- and its
      id / anchor-grading summary / tolerances against that table (JC
      and the plug-ins -> the JC table, K2P -> its v1 table or the v1.1
      addendum by id; GM ships none: never bound, a named failure);
    * the embedded estimator record (engine.estimator_certificate) bound
      field by field to the outer certificate: logZ == point, seed,
      budget, estimator mode, calibration version, the estimator's model
      name for the lane (meta.model; meta.plug_in for the plug-in lanes),
      and the prior tag ('uniform (banked)' unless the certificate carries
      prior_parameters, in which case the tag is that BetaPrior's);
    * the prior string bound to the lane: the lane's own declared prior,
      or -- with prior_parameters -- the description recomputed from
      those exact parameters;
    * with the dataset: bit-reproduction of the point at budget + seed +
      mode (+ the recorded prior) through the SAME shipped lane -- the JC
      and K2P estimator lanes, the GTR+Gamma4 plug-in, the zoo's HKY85 /
      GTR+Gamma4-Yang plug-ins (all deterministic) -- NOT the GM lane: its
      point route is refused by name in this release (GM_POINT_REFUSAL in
      every mode; strict refuses the certificate);
      a budget above the reproduction ceiling fails by name unless
      recompute=True.  A user plug-in ('plugin:<name>') has no shipped
      lane: the verifier can only refuse a JC run relabelled as it at the
      RECORDED budget + seed + mode (a stated limit -- the same run at
      another seed is not detectable), and the point stands unreproduced
      by name."""
    from .lanes import r3 as l3
    from .lanes._pins import PIN_RELPATH, PIN_SHA256, PinIntegrityError
    # the R3 certificate's REQUIRED top-level keys (the closed set itself is
    # the dispatch's row): an absent required key fails by name
    _keys = set(cert) if isinstance(cert, dict) else set()
    _missing = sorted(R3_CERT_KEYS_REQUIRED - _keys)
    rep.add("R3 certificate: every key the shipped R3 producers write is present (verify.R3_CERT_KEYS_REQUIRED); an absent "
            "required key fails by name", "pass" if not _missing else "fail", None if not _missing else {"missing": _missing[:6]}, kind="value")
    ident = _engine_identity(cert, rep)
    if ident is None:
        return
    engine = cert.get("engine") or {}
    cal = cert.get("calibration", {})
    lane_info = _r3_lane_from_label(cert)
    cal_id = str(cal.get("calibration_id", ""))
    rep.add("model label is EXACTLY one the R3 lanes emit and names its estimator lane "
            "(JC69 / JC-SR4 -> R3-cal-synth; the K2P rung -> R3-cal-k2p; the GTR+Gamma4 and "
            "zoo plug-in labels -> R3-cal-synth with engine.zoo byte-equal to the zoo lane's own "
            "identity block (lanes.zoo.lane_id()) for the zoo; the free-kappa "
            "model's plug-in label rebuilt from its pinned pi -> R3-cal-synth with that engine.zoo; "
            "GM -> R3-cal-gm; 'plugin:<name>' -> a user plug-in on the JC table, refused by name when engine.zoo is "
            "present or <name> is a shipped lane's base label: a shipped lane is never relabelled into the plug-in's "
            "named skip)",
            "pass" if lane_info else "fail",
            None if lane_info else {"model": str(cert.get("model"))[:70], "calibration_id": cal_id,
                                    "parse_error": _r3_label_parse_error(cert),
                                    "engine.zoo": str(engine.get("zoo"))[:80]}, kind="value")
    _bind_r3_lane_options(cert, lane_info, rep)
    if lane_info is None:
        return
    lane, base = lane_info
    if lane == "free_kappa":
        # the plug-in log-likelihood the re-run calls is the free-kappa
        # lane module's: hashed ON DISK against its shipped pin here (a
        # PinIntegrityError refuses by name); the zoo module the zoo lane's
        # plug-ins call carries no pin in this tree (a stated limit)
        try:
            from .lanes._pins import pin_sha256 as _psha
            _fk_sha = _psha("free_r2_lane")
            okfk = _fk_sha == PIN_SHA256["free_r2_lane"]
            info_fk = None if okfk else {"on_disk": _fk_sha[:16], "pin": PIN_SHA256["free_r2_lane"][:16]}
        except PinIntegrityError as exc:
            okfk, info_fk = False, f"PinIntegrityError: {exc}"[:200]
        rep.add("free-kappa R3 plug-in module identity: lanes/free_r2.py (the plug-in log-likelihood the "
                "re-run calls) hashed on disk at this verification equals its shipped pin (free_r2_lane); "
                "engine.zoo bound to the zoo lane's own identity block (the zoo module carries no pin in "
                "this tree: a stated limit)", "pass" if okfk else "fail", info_fk, kind="refusal")
    # the arity is the LANE's (every R3 estimator lane but the JC69 one is a
    # quartet lane; the JC69 lane serves any taxon count on one canonical
    # unrooted topology), read with or without a dataset -- never the
    # certificate's own field
    _lane_arity(rep, cert, f"R3 {lane} lane, {base}", general_n=(lane == "jc"))
    # the engine identity the lane requires: the estimator package for every
    # lane but GM, whose engine is the package's own lane module
    want_ident = "gm_lane" if lane == "gm" else "r3_estimator"
    oki = ident == want_ident
    info_i = None if oki else {"identity": ident, "lane": lane}
    if oki and lane != "gm":
        # every value-determining module HASHED ON DISK NOW (pin_sha256 reads
        # and hashes the served bytes on every call; never a per-process
        # memo): a module edited in place after an earlier verification in
        # the same process refuses here by name -- whatever the certificate
        # records.  Of the RECORDED shas (engine.package_files): a present
        # entry that is null or differs from its pin (current authority or an
        # accepted prior pin) FAILS by name; an ABSENT entry is informational
        # (named in the row's info, never a failure): the verifier holds and
        # hashes every module itself, so an unrecorded sha withholds nothing
        # it needs -- a format-0.2.0 certificate (which recorded the modules
        # bound before format 0.2.1: len(R3_PACKAGE_PINS) - len(
        # R3_PACKAGE_PINS_SINCE) of them) verifies, strict or not, with the
        # unrecorded modules named.  Nothing here reads the suite label.
        from .lanes._pins import pin_sha256
        pf = engine.get("package_files")
        pf = pf if isinstance(pf, dict) else {}
        bad_pf, absent_pf = [], []
        try:
            for name, key in l3.R3_PACKAGE_PINS.items():
                pin_sha256(key)                   # the served bytes hashed and held to the authority now
                if name not in pf:
                    absent_pf.append(name)
                    continue
                okm, sup_m = _pin_sha_ok(key, pf.get(name))
                if not okm:
                    bad_pf.append(f"{name} ({'null' if pf.get(name) is None else ('a prior pin superseded by an estimator change: re-issue' if sup_m else 'differs from its pin')})")
            extra_pf = sorted(set(map(str, pf)) - set(l3.R3_PACKAGE_PINS))[:4]
            oki = not bad_pf and not extra_pf
            info_i = ({"identity": ident, "lane": lane,
                       "package_files": "a recorded sha is null or differs from its pin, or names a module the identity block "
                                        "does not carry",
                       "modules": (bad_pf + [f"{e} (not a module of the block)" for e in extra_pf])[:4]} if not oki else
                      ({"unrecorded_modules": absent_pf,
                        "note": (f"informational: these modules' shas are not recorded on the certificate (a format-0.2.0 "
                                 f"certificate records {len(l3.R3_PACKAGE_PINS) - len(l3.R3_PACKAGE_PINS_SINCE)} of the "
                                 f"{len(l3.R3_PACKAGE_PINS)}: those bound before format 0.2.1); the verifier hashed every module on "
                                 "disk against its pin itself")} if absent_pf else None))
        except PinIntegrityError as exc:
            oki, info_i = False, f"PinIntegrityError: {exc}"[:200]
    rep.add("engine identity is the lane's (the estimator package front end with its "
            "value-determining modules equal to their pins, each hashed on disk at this verification -- the "
            "estimator, engine, models, prior, likelihood, K2P and calibration modules, the survey engine, the "
            "dataset fold, the register label and the package entry; a RECORDED module sha that is null or differs "
            "from its pin fails by name, an unrecorded one is named as informational; the GM lane module for GM)",
            "pass" if oki else "fail", info_i, kind="value")
    # ---- the calibration table: the LANE's shipped table, through the pin
    # layer ONLY (R3_CALIBRATION_PINS).  Nothing here keys on the
    # certificate's own path or sha: the pin key follows from the lane the
    # label resolved to, the bytes come from the pin layer (a corrupt or
    # edited table refuses by name), and the certificate's recorded sha is
    # held to the PIN TABLE's authority for that table
    _cal_check = ("calibration table is the lane's SHIPPED table opened through the pin layer "
                  "only: the certificate's recorded calibration_sha256 == the PIN TABLE's sha "
                  "authority for that table and its recorded path re-anchors to the pin's "
                  "bundle-relative path (never a file located by the certificate's own path or "
                  "sha; a table edited on disk refuses here by name)")
    live, cal_key = None, None
    try:
        cal_key, live = _shipped_calibration(lane, cal_id, _cert_mode(cert))
    except PinIntegrityError as exc:
        rep.add(_cal_check, "fail", f"PinIntegrityError: {exc}"[:220], kind="refusal")
    else:
        if cal_key is None:
            env_set = bool(os.environ.get("PHYLOEXACT_GM_CALIBRATION"))
            rep.add(_cal_check, "fail",
                    f"the {lane} lane ships no calibration table (no pin in the pin table): the "
                    f"certificate's calibration cannot be bound to shipped bytes"
                    + ("; $PHYLOEXACT_GM_CALIBRATION is set in this environment and is refused by "
                       "name -- the verifier never reads an env-overridden calibration"
                       if env_set else
                       "; the lane's $PHYLOEXACT_GM_CALIBRATION unlock is a producer mechanism "
                       "the verifier never reads"), kind="refusal")
        else:
            want_sha = PIN_SHA256[cal_key]
            rel = PIN_RELPATH[cal_key]
            rec_path = str(cal.get("calibration_path", "")).replace("\\", "/")
            okpath = rec_path == rel or rec_path.endswith("/" + rel)
            # the recorded sha against the table's current authority or an
            # ACCEPTED PRIOR PIN of it (PIN_HISTORY: a table whose citations
            # were scrubbed -- the runs, anchors and tolerances unchanged)
            oksha, sup_c = _pin_sha_ok(cal_key, cal.get("calibration_sha256"))
            rep.add(_cal_check, "pass" if (okpath and oksha) else "fail",
                    (sup_c if (okpath and oksha) else
                     {"pin": cal_key, "recorded_path": rec_path[-90:],
                      "recorded_sha256": str(cal.get("calibration_sha256"))[:16],
                      "pin_table_sha256": want_sha[:16], "path_bound": okpath, "sha_bound": oksha}), kind="value")
    if live is None:
        rep.add(_CAL_ID_TITLE, "fail",
                "no shipped table bound (the calibration-table check above names why)", kind="refusal")
        rep.add("calibration tolerances block byte-equal to the shipped table's "
                "(the error bounds a compound propagates come from the file, never "
                "from the certificate alone)", "fail",
                "no shipped table bound (the calibration-table check above names why)", kind="refusal")
    else:
        oks = (live["calibration_id"] == cal.get("calibration_id")
               and live["anchor_grading_summary"]
               == cal.get("anchor_grading_summary")
               and live.get("anchor_register") == cal.get("anchor_register"))
        rep.add(_CAL_ID_TITLE, "pass" if oks else "fail",
                None if oks else {"pin": cal_key, "cert_id": cal_id[:40],
                                  "shipped_id": str(live["calibration_id"])[:40],
                                  "anchor_register": [_text_view(cal.get("anchor_register"), 30), _text_view(live.get("anchor_register"), 30)]},
                kind="value")
        okt = _json_equal(live.get("tolerances"), cal.get("tolerances"))
        _ct = cal.get("tolerances") if isinstance(cal.get("tolerances"), dict) else {}
        rep.add("calibration tolerances block byte-equal to the shipped table's "
                "(the error bounds a compound propagates come from the file, never "
                "from the certificate alone)", "pass" if okt else "fail",
                None if okt else {"cert": _bounded_view(cal.get("tolerances")), "file": _bounded_view(live.get("tolerances")),
                                  "what": ("the block the verifier DERIVES from the pin-held seed-sweep record for this lane and "
                                           "estimator mode (lanes.r3.sweep_tolerances: the measured tolerance per swept rung); a "
                                           "certificate displaying the previous format's block (the estimator table's own anchor "
                                           "summary, which nothing grades from any more) is re-emitted with the current package"
                                           if "record_id" not in _ct else
                                           "the block the verifier DERIVES from the pin-held seed-sweep record for this lane and "
                                           "estimator mode differs from the certificate's copy")}, kind="value")
        # the ONE current table of the lane grades the certificate: an older
        # calibration_id is an accepted-prior IDENTITY only -- its tolerances
        # must be the current table's, so the certificate never selects a
        # laxer reference by naming an older table
        try:
            cur_key, cur = _current_calibration(lane, _cert_mode(cert))
        except PinIntegrityError as exc:
            cur_key, cur = None, None
        okcur = cur is not None and (cal_key == cur_key or _json_equal(live.get("tolerances"), cur.get("tolerances")))
        rep.add("graded against the lane's ONE current calibration table (the newest pin, "
                "verify.R3_CALIBRATION_PINS[lane][-1]): an older calibration_id is an accepted-prior identity that "
                "must resolve to the SAME tolerances as the current table -- the certificate never chooses its "
                "reference (a superseded, laxer table named by id is refused by name)",
                "pass" if okcur else "fail",
                ({"current_pin": cur_key, "bound_pin": cal_key} if okcur else
                 {"current_pin": cur_key, "bound_pin": cal_key, "bound_tolerances": (live or {}).get("tolerances"),
                  "current_tolerances": (cur or {}).get("tolerances")}), kind="value")
    for k in ("budget", "seed", "n_evals", "point"):
        if k not in cert:
            rep.add(f"field {k!r} present", "fail", kind="structure")
            return
    # the certified value is a FINITE JSON number: the front door refuses a
    # non-finite point by name (certs.R3PointNotFinite) and emits no such
    # certificate, so one here is refused by name too -- never failed only
    # incidentally (nan != nan on a later row)
    _pt = cert.get("point")
    okpt = isinstance(_pt, (int, float)) and not isinstance(_pt, bool) and math.isfinite(float(_pt))
    rep.add("point is a finite JSON number (the front door refuses a non-finite R3 point by name at the ONE block "
            "constructor and emits no such certificate)",
            "pass" if okpt else "fail", None if okpt else {"point": _text_view(_pt)}, kind="refusal")
    if not okpt:
        return
    # the estimator mode's FLOOR (router.R3_BUDGET_MIN: the ONE table the
    # front door and the block constructor read): a budget below it is a
    # number known wrong (measured: nats low) -- refused by name for every
    # suite version
    from .router import R3_BUDGET_MIN as _R3MIN
    _mode = cert.get("estimator_mode")
    if _mode in _R3MIN:
        try:
            _b = _cert_int(cert.get("budget"))
            okfl = _b >= _R3MIN[_mode]
            info_fl = None if okfl else {"budget": _b, "estimator_mode": _mode, "floor": _R3MIN[_mode],
                                          "why": "below the floor the fitted proposal is degenerate and the point reads nats low (measured)"}
        except (TypeError, ValueError) as _e:
            okfl, info_fl = False, f"{type(_e).__name__}: {_e}"[:120]
        rep.add("budget at or above the estimator mode's floor (router.R3_BUDGET_MIN[estimator_mode], the ONE table the "
                "front door reads; refused by name below it for every suite version)", "pass" if okfl else "fail",
                info_fl, kind="refusal")
    # SPEC 'Verifier-stated disclosures': the grading FACT is the verifier's
    # own -- the guarded budget against the SHIPPED calibration table's first
    # graded budget, read through the pin layer -- stated as its own row on
    # every R3 certificate whatever the certificate says about itself.  A
    # certificate CLAIM that contradicts the fact fails by name (a graded
    # label or an earlier package's graded-route note on an
    # ungraded budget; an 'ungraded:' note on a graded budget); an ABSENT
    # claim is not a failure: the verifier's row carries the fact.  Nothing
    # here reads the suite label or the recorded engine sha.
    _r3_grading_rows(cert, rep, dataset=dataset)
    _bind_dataset_block(cert, dataset, rep)
    # ---- the calibration REGIME block (displayed) bound to the verifier's own
    # recomputation: the declared regime from the pin-held table, this
    # request's taxon count / N / m from the certificate's taxa, its dataset
    # block and -- with the dataset -- the data itself, the verdict and its
    # reasons from both (lanes.r3.regime_verdict); the error bound every
    # compound propagates reads the RECOMPUTED verdict, never the block
    _rg = cal.get("regime") if isinstance(cal.get("regime"), dict) else None
    _ri, _rwhy, _rthis, _rdecl = _r3_regime_verdict(cert, dataset)
    if _rdecl is not None and _rg is None:
        # no regime block recorded (the previous certificate format, or a
        # certificate that displays none): an ABSENT claim is never a failure
        # -- the verdict is the verifier's OWN recomputation, stated here (the
        # declared regime from the pin-held table; this request's taxon count
        # and N; m from the dataset when given, undetermined otherwise), and
        # the error bound every compound propagates reads that recomputation
        rep.add("calibration regime (no regime block recorded; an absent claim is not a failure): the verdict is the "
                "verifier's own -- the declared regime from the pin-held table, this request's taxon count / N / m "
                "recomputed (m from the dataset when given, undetermined without it) -- and an outside verdict makes "
                "the point UNGRADED by name",
                "pass", {"recomputed": {"this": _rthis, "inside": _ri, "reasons": _rwhy[:3],
                                        "m_determined": _rthis is not None and _rthis.get("m") is not None}},
                kind="info", informational=True)
    elif _rdecl is not None:
        from .lanes.r3 import REGIME_DECLARED_KEYS as _RDK
        _pp_this = isinstance(cert.get("prior_parameters"), dict)
        okrg = (_rg is not None and set(_rg) == {"declared", "declared_text", "this", "inside", "reasons"}
                and _json_equal(_rg.get("declared"), {k: _rdecl.get(k) for k in _RDK})
                and _rg.get("declared_text") == _rdecl.get("text")
                and isinstance(_rg.get("this"), dict) and _rg["this"].get("n_taxa") == _rthis["n_taxa"]
                and _rg["this"].get("N") == _rthis["N"]
                and (_rthis["m"] is None and dataset is None or _rg["this"].get("m") == _rthis["m"])
                and _rg["this"].get("caller_prior") is _pp_this
                and _rg.get("inside") is _ri and list(_rg.get("reasons") or []) == list(_rwhy))
        rep.add("calibration regime bound: calibration.regime.declared == the regime of the lane's swept cases in the pin-held "
                "seed-sweep record (lanes.r3.lane_regime: taxon counts, largest N, largest mixed-site count m, the lane's "
                "default prior only), .this == this request's taxon count, its dataset block's N_used, whether a caller prior "
                "was passed and -- with the dataset -- the data's own mixed-site count m in the certificate's topology frame, "
                ".inside / .reasons == the verdict recomputed from both (lanes.r3.regime_verdict); outside the regime the "
                "point is UNGRADED by name and no compound propagates an error bound from it (a block claiming 'inside' for a "
                "saturated or larger data class, a caller prior or another regime than the record's fails)",
                "pass" if okrg else "fail",
                None if okrg else {"recomputed": {"this": _rthis, "inside": _ri, "reasons": _rwhy[:3]},
                                   "certificate": (_bounded_view({k: _rg.get(k) for k in ("this", "inside")}) if _rg else None)},
                kind="value")
    # ---- the prior: the lane's declared string, or the exact Beta parameters
    from .evidence import _JC_PRIOR, _K2P_PRIOR, _GTR_PRIOR, _R3_PLUGIN_PRIOR
    from .lanes import zoo as lzoo
    params = cert.get("prior_parameters")
    if lane in ("jc", "k2p"):
        base_prior = _JC_PRIOR if lane == "jc" else _K2P_PRIOR["mech"]
        try:
            # the block through the verifier's guarded parser FIRST
            # (_cert_beta_parameters: JSON numbers only, ints under the digit
            # ceiling, finite positive floats, at most the lane's cube
            # dimension of them) -- the pinned BetaPrior's Fraction() never
            # sees a string a certificate carries ('1e3000000' once ran
            # unbounded and the refusal was the host's OverflowError text)
            # the prior's dimension is the estimator's for THIS tree: the
            # bound-field table's cube_dimension(lane, n) -- the function the
            # producer wrote prior_parameters with (2n-3 JC69 edges; 10 K2P)
            from .bound import cube_dimension as _cube_dimension
            _dim = _cube_dimension(lane, len(cert.get("taxa") or []) or 4)
            prior_obj = l3.prior_from_parameters(_cert_beta_parameters(params, _dim))
            want_prior, want_params = l3.beta_prior_desc(base_prior, prior_obj, _dim)
        except Exception as e:
            if _is_resource_exhaustion(e):
                raise          # the verifier's own exhaustion: named at the top level, never a value failure
            prior_obj, want_prior, want_params = None, None, None
            rep.add("prior_parameters block parses as a Beta prior (through the guarded parser: JSON "
                    "numbers only, the digit ceiling on integers, finite positive values, at most the "
                    "lane's cube dimension of them)", "fail", repr(e)[:160], kind="structure")
        okp = (want_prior is not None and cert.get("prior") == want_prior
               and _json_equal(params, want_params)
               and (params is None or cert.get("estimator_mode") == "v2"))
    else:
        prior_obj = None
        want_prior = {"gtr": _GTR_PRIOR, "zoo": lzoo.HKY_PRIOR if base == "HKY85" else lzoo.GTRG4_PRIOR,
                      "user": _R3_PLUGIN_PRIOR}.get(lane)
        if lane == "gm":
            from .lanes import gm as lgm
            want_prior = lgm.GM_PRIOR
        elif lane == "free_kappa":
            from .lanes import free_r2 as lf
            pp = cert.get("pinned_point") or {}
            want_prior = lf.r3_prior_desc(lf.pi_desc_of(pp.get("pi"), pp.get("pi_mode")))
        okp = cert.get("prior") == want_prior and params is None
    rep.add("prior string bound to the lane: the lane's declared prior, or (JC / K2P with "
            "prior_parameters, estimator mode 'v2') the description recomputed from the exact "
            "Beta parameters the verifier reuses", "pass" if okp else "fail",
            None if okp else {"prior": str(cert.get("prior"))[:80], "want": str(want_prior)[:80],
                              "prior_parameters": params}, kind="value")
    if lane == "free_kappa" and (cert.get("pinned_point") or {}).get("pi_mode") == "ml":
        _ml_fit_pi_binding(rep, cert, cert.get("pinned_point") or {}, "free-kappa R3 plug-in 'ml' pi mode")
    # ---- the estimator record bound to the outer certificate, field by field
    est = engine.get("estimator_certificate") or {}
    meta = est.get("meta") or {}
    est_model = {"jc": "JC69", "k2p": "K2P", "gtr": "GTR+Gamma4", "zoo": base, "user": base,
                 "free_kappa": base}.get(lane)
    plugin_lane = lane in ("gtr", "zoo", "user", "free_kappa")
    want_tag = repr(prior_obj) if prior_obj is not None else "uniform (banked)"
    _est_title = ("embedded estimator record bound to the certificate (logZ == point; seed, budget, "
                  "mode, n_evals, calibration version; the estimator's model name and plug-in flag "
                  "for the lane; the prior tag) BY THE SERVED MODE'S OWN RECORD FORM (R3_ESTIMATOR_RECORD_FORMS: "
                  "'v1' / 'v2' the model's meta -- model, plug_in; 'survey' the lockstep quartet engine's meta -- "
                  "topology, taxa, tree, no model key -- n_evals == budget, the banked prior, the JC lane only; a mode "
                  "outside the pinned estimator's served modes or the forms table refused by name)")
    if lane == "gm":
        # the GM lane emits NO estimator record (its record is engine.gm_csmc,
        # bound below): the estimator-record row is a NAMED skip here, never
        # a vacuous pass, and a record planted on the GM identity is refused
        rep.add(_est_title, "skipped",
                "not applicable to the GM lane: the collapsed-SMC lane emits no estimator record (its "
                "own record, engine.gm_csmc, is bound in the GM rows below); informational, strict does not "
                "refuse it", kind="skip", informational=True)
        okg = "estimator_certificate" not in engine
        rep.add("GM lane: no estimator_certificate block on the GM identity (the lane emits none; a planted "
                "record is refused by name)", "pass" if okg else "fail",
                None if okg else {"estimator_certificate": str(engine.get("estimator_certificate"))[:80]}, kind="structure")
        _verify_r3_gm_record(cert, engine, rep)
    else:
        # the record's form is its SERVED MODE's own (R3_ESTIMATOR_RECORD_FORMS, held
        # to the package's MODES by gate V9): the survey record carries the quartet
        # engine's meta and no model key, the v1 / v2 records the model's meta
        form_why = []
        try:
            form_why = _r3_estimator_record_form_why(cert, est if isinstance(est, dict) else {}, meta, lane, est_model,
                                                    plugin_lane, params, _r3_estimator_modes(l3), _r3_estimator_register(l3))
            # the record's logZ IS the point (law F3's type law on both: a JSON
            # real, never a padded string; compared exactly)
            oke = (isinstance(est, dict) and not form_why
                   and _cert_float_view("estimator_certificate.logZ", est.get("logZ")) == _cert_float_view("point", cert["point"])
                   and _cert_int(est.get("seed")) == _cert_int(cert["seed"])
                   and _cert_int(est.get("budget")) == _cert_int(cert["budget"])
                   and est.get("estimator_mode") == cert.get("estimator_mode")
                   and _cert_int(est.get("n_evals")) == _cert_int(cert["n_evals"])
                   and est.get("calibration_version") == cal_id
                   and est.get("model") == est_model
                   and est.get("prior") == want_tag)
        except (TypeError, ValueError):
            oke = False
        rep.add(_est_title, "pass" if oke else "fail",
                None if oke else {"estimator_record": {k: est.get(k) for k in
                                                       ("logZ", "seed", "budget", "estimator_mode", "model", "prior")},
                                  "meta": meta, "want_model": est_model, "want_prior_tag": want_tag,
                                  "form": form_why or None}, kind="value")
    # ---- the refusals that need NO reproduction run FIRST, in every mode
    # (with or without the dataset, recompute True / 'auto' / False): the
    # budget ceilings and the estimator mode's presence are read off the
    # certificate alone, so a recompute=False return must never pre-empt
    # them (it once turned 'refused by name in every mode' into a skip
    # naming the caller)
    budget = _cert_int(cert["budget"])
    if budget > RECOMPUTE_BUDGET_FORCE_MAX:
        # ONE ceiling the front door shares (router.R3_BUDGET_MAX): no shipped
        # route emits a budget above it, and recompute=True never reproduces
        # above it -- refused BY NAME in every mode, never a re-run whose
        # cost a certificate integer sets
        rep.add("point bit-reproduction from budget+seed", "fail",
                f"budget {budget} is above the shared R3 budget ceiling RECOMPUTE_BUDGET_FORCE_MAX = "
                f"router.R3_BUDGET_MAX = {RECOMPUTE_BUDGET_FORCE_MAX} (the front door refuses such a "
                f"request by name, so no shipped route emitted this certificate): the reproduction is "
                f"refused by name in every recompute mode, with or without the dataset", kind="refusal")
        return
    if budget > RECOMPUTE_BUDGET_MAX and recompute is not True:
        # an unreproduced budget would leave the point AND the calibrated error
        # bound (indexed by the budget) unverified; that is a failure by name,
        # not a silent skip -- recompute=True reproduces it at full cost
        rep.add("point bit-reproduction from budget+seed", "fail",
                f"budget {budget} is above the reproduction ceiling RECOMPUTE_BUDGET_MAX = "
                f"{RECOMPUTE_BUDGET_MAX}: the point and the error bound indexed by this budget are "
                f"unreproduced (a failure by name under recompute='auto' and recompute=False alike, with "
                f"or without the dataset); pass recompute=True to reproduce at full cost", kind="refusal")
        return
    mode = cert.get("estimator_mode")
    if not isinstance(mode, str) or not mode:
        # the mode is READ from the certificate, never defaulted: no re-run at
        # a mode the certificate did not record -- refused in every mode
        rep.add("point bit-reproduction from budget+seed", "fail",
                "estimator_mode missing or not a string: the estimator mode is READ from the "
                "certificate, never defaulted -- no reproduction at a mode the certificate did "
                "not record (refused by name in every recompute mode, with or without the dataset)", kind="structure")
        return
    try:
        # the seed through the ONE guarded integer parser (a float, a bool or
        # exponent notation refused by name; int() once read 1.9 as 1)
        seed = _cert_int_field("seed", cert["seed"])
    except ValueError as e:
        rep.add("point bit-reproduction from budget+seed", "fail",
                f"the seed is refused by the guarded integer parser (never int()-coerced): {e}"[:200], kind="structure")
        return
    if dataset is not None and base == "JC-SR4" and dataset.rows is None:
        # a refusal that needs NO reproduction, run BEFORE the recompute=False
        # return (the R1 path refuses the same relabel before its own): a
        # JC-SR4 label over a count dataset is impossible by construction
        rep.add("point bit-reproduction from budget+seed", "fail",
                "a JC-SR4 certificate over a count dataset is impossible: the SR4 recoding "
                "needs sequences, so this model label cannot have produced the value (refused by "
                "name in every recompute mode, before any recompute=False return)", kind="refusal")
        return
    if dataset is None:
        rep.add("point bit-reproduction from budget+seed", "skipped", "needs the dataset", kind="skip")
        return
    if recompute is False:
        rep.add("point bit-reproduction from budget+seed", "skipped",
                "recompute=False (the caller disabled every recompute; the dataset was given)", kind="skip")
        return
    topo = cert["topology"]
    if lane == "user":
        # no shipped lane reproduces a user plug-in: with the dataset, the JC
        # lane must NOT reproduce the point at the RECORDED budget + seed +
        # mode -- a JC run relabelled as the plug-in is refused there.  The
        # same relabel at another seed / budget / mode is NOT detectable (a
        # stated limit, SPEC rule 3): the plug-in claim rests on the estimator
        # record's plug-in flag, which is a record, not a reproduction.
        # The negative reference is a check only when the JC lane RAN: the
        # recorded mode must be one the JC estimator serves (refused by
        # name BEFORE the run), and any refusal inside the run other than the
        # host's named exhaustion is a FAILURE by name carrying the exception
        # class -- never the 'pass' of a reference that never produced a point
        _neg_title = ("a user plug-in's point is NOT the JC estimator's point at the recorded "
                      "budget + seed + mode (the JC lane RUN at the recorded triple and its point compared; "
                      "a relabelled JC run is refused; a JC lane that cannot run -- a mode outside the "
                      "estimator's own served modes, any exception inside the run -- fails here by name; "
                      "the same relabel at another seed is a stated limit)")
        served = _r3_estimator_modes(l3)
        if served is not None and mode not in served:
            rep.add(_neg_title, "fail",
                    {"estimator_mode": mode, "served_modes": list(served),
                     "why": "the recorded estimator mode is not one the JC estimator serves: the negative "
                            "reference cannot be run at the recorded triple (refused by name, never a pass)"},
                    kind="refusal")
            rep.add("point bit-reproduction from budget+seed", "skipped",
                    "user plug-in: no shipped lane reproduces it (the negative check above stands; "
                    "stated limit)", kind="skip")
            return
        try:
            res = l3.evidence_jc(dataset, topo, budget=budget, seed=seed, mode=mode)
            if not (_real_number(res.logZ) and math.isfinite(res.logZ)):
                # a reference that produced no finite point is no reference:
                # a failure by name, never the 'pass' of a comparison that
                # cannot be made (nan compares unequal to everything)
                same = None
                info_n = {"why": "the negative reference produced no finite point (the JC lane returned nan / "
                                 "inf at the recorded triple): the comparison cannot be made -- a failure by "
                                 "name, never a pass", "jc_point": _float_view(res.logZ)}
            else:
                # 'the same point' under law F1's derived reproduction bound
                # (the bound a JC point relabelled as the plug-in meets on any build)
                same = abs(res.logZ - _cert_float_view("point", cert["point"])) <= _repro_bound(dataset.N, 4, budget)
                info_n = "the JC lane reproduces this point bit-for-bit (within law F1's derived reproduction bound)" if same else None
        except Exception as _exc:
            if _is_resource_exhaustion(_exc):
                raise          # the verifier's own exhaustion: named at the top level, never a value failure
            same = None
            info_n = {"why": "the negative reference could not be run: the JC lane raised inside the "
                             "re-run at the recorded triple (a failure by name, never a pass)",
                      "exception": f"{type(_exc).__name__}: {str(_exc)[:140]}"}
        rep.add(_neg_title, "pass" if same is False else "fail", info_n, kind="value")
        rep.add("point bit-reproduction from budget+seed", "skipped",
                "user plug-in: no shipped lane reproduces it (the negative check above stands; "
                "stated limit)", kind="skip")
        return
    ds = dataset
    if base == "JC-SR4":
        from .lanes import r0 as l0
        ds = Dataset.from_rows(l0.recode_rows(dataset.rows, "SR4"),
                               taxa=dataset.taxa)
    try:
        if lane == "jc":
            res = l3.evidence_jc(ds, topo, budget=budget, seed=seed, mode=mode, prior=prior_obj)
            got = res.logZ
        elif lane == "k2p":
            res = l3.evidence_k2p(ds, topo, budget=budget, seed=seed, mode=mode, prior=prior_obj)
            got = res.logZ
        elif lane == "gtr":
            res = l3.evidence_gtr(ds, topo, budget=budget, seed=seed, mode=mode)
            got = res.logZ
        elif lane == "zoo":
            from .router import PlugIn
            if base == "HKY85":
                fn, d = lzoo.hky_cube_loglik(ds, topo), lzoo.HKY_D
            else:
                fn, d = lzoo.gtrg4_cube_loglik(ds, topo), lzoo.GTRG4_D
            res = l3.evidence_plugin(PlugIn(fn, d, name=base, _shipped_lane=True), budget=budget, seed=seed,
                                     mode=mode)
            got = res.logZ
        elif lane == "free_kappa":
            # the plug-in of the free-kappa model at the certificate's own
            # pinned pi (the point IS the model named; no ML fit is re-run)
            from .router import PlugIn
            from .lanes import free_r2 as lf
            pi = _cert_pi(cert.get("pinned_point"))
            fn = l3.free_kappa_cube_loglik(ds, topo, pi)
            res = l3.evidence_plugin(PlugIn(fn, lf.R3_CUBE_D, name=base, _shipped_lane=True), budget=budget,
                                     seed=seed, mode=mode)
            got = res.logZ
        else:                                            # gm
            # The GM (collapsed annealed-SMC) point: its reproduction route is
            # REFUSED BY NAME (SPEC 'The float law', GM).  Law F1's bound B is
            # the rounding envelope of a FIXED reduction (depth ceil(log2 n) of
            # a pairwise sum the verifier itself performs); a resampling
            # particle estimator BRANCHES on float comparisons -- systematic
            # resampling thresholds, the adaptive temperature step's bisection
            # -- so a one-ulp libm difference between two builds can change a
            # resampling index and move the estimate by its Monte-Carlo scale,
            # not by ulps: no cross-build bound is derivable from N, the state
            # count and the particle budget, and no count the record reports
            # (its site-update total once fed B, budget-linear) may stand in.
            # No GM calibration pin ships either.  So the point is NOT
            # VERIFIED in this release: a named refusal in every mode (strict
            # refuses the certificate); the front door refuses to emit GM R3
            # certificates for the same reason (evidence._run_r3_gm).
            if mode != "csmc":
                rep.add("point bit-reproduction from budget+seed", "fail",
                        f"GM estimator mode must be 'csmc'; the certificate says {mode!r}", kind="value")
                return
            rep.add("point bit-reproduction from budget+seed", "skipped",
                    GM_POINT_REFUSAL, kind="skip")
            return
    except Exception as exc:
        if _is_resource_exhaustion(exc):
            raise          # the verifier's own exhaustion: named at the top level, never a value failure
        rep.add("point bit-reproduction from budget+seed", "fail",
                f"{type(exc).__name__}: {str(exc)[:140]}", kind="refusal")
        return
    # law F1 (SPEC 'The float law'): the point is a SEEDED REPRODUCTION --
    # recomputed on this build from (dataset, budget, seed, mode) and held to
    # |cert - recomputed| <= B, B DERIVED from the site count and the state
    # count the verifier reads off the dataset and the model and from the
    # summed-term count it derives from the budget (never from a field the
    # certificate carries about itself: the recorded capability snapshot is
    # printed, not read).  The estimator is bit-deterministic on one build
    # (gate V36 holds the re-run at 1 and 4 threads to the same float): there
    # the difference is 0; across builds it is ulps, below B; B grows with
    # log2 of the budget (the pairwise reduction depth), so a 3e-10 relative
    # nudge is above B over the whole served envelope -- 1.4e-13 nats at
    # budget = router.R3_BUDGET_MAX, N = 1 (the cross-build matrix carries
    # that corner).
    n_terms = budget                        # one log-weight per likelihood evaluation, reduced pairwise
    B_pt = _repro_bound(ds.N, _repro_k_states(base), n_terms)
    formula = (f"B = 2*{REPRO_SAFETY}*2^-53*({REPRO_C0}*k*N + d(n)) with N = {ds.N} sites, k = {_repro_k_states(base)}, "
               f"n = {n_terms} summed terms, d(n) = ceil(log2 n) + {REPRO_C1} = {_repro_depth(n_terms)} (pairwise reduction depth)")
    okp, how_p = _f1_compare(cert, "point", cert["point"], got, B_pt, formula)
    if not okp:
        how_p.update(lane=lane, prior=want_tag)
    rep.add("point bit-reproduction from budget+seed", "pass" if okp else "fail", how_p, kind="value")
    # the REPLICATES: the run's internal replicates are part of the seeded
    # reproduction -- the recorded block's R equals the re-run's replicate
    # count, every recorded replicate log-evidence is the re-run's own under
    # law F1's bound (the same B: each replicate reduces at most `budget`
    # terms), and the recorded spread is the re-run's max - min (so the spread
    # that entered the grading state above is a reproduced number, never a
    # free claim).  A certificate without the block (an earlier format) is
    # refused by the version window before this row
    _rep_title = ("replicates reproduced: the recorded replicate block (R, every replicate log-evidence, the spread) is the "
                  "seeded re-run's own -- each replicate under law F1's derived bound, the spread recomputed as max - min; "
                  "the spread that grades the point is thereby a reproduced number")
    rl = [float(z) for z in (getattr(res, "replicate_logZ", None) or [])]
    rb = cert.get("replicates") if isinstance(cert.get("replicates"), dict) else None
    if rb is None:
        rep.add(_rep_title, "fail", "the certificate carries no replicates block (every R3 certificate of this format records "
                                    "its internal replicates)", kind="structure")
    else:
        why_r = []
        rec_l = rb.get("logZ") if isinstance(rb.get("logZ"), list) else None
        if _cert_int(rb.get("R")) != len(rl) or rec_l is None or len(rec_l) != len(rl):
            why_r.append(f"R / logZ length: recorded {rb.get('R')!r} / {None if rec_l is None else len(rec_l)}, re-run {len(rl)}")
        else:
            for i_, (zc, zr) in enumerate(zip(rec_l, rl)):
                try:
                    okz, how_z = _f1_compare(cert, f"replicates.logZ[{i_}]", zc, zr, B_pt, formula)
                except (TypeError, ValueError) as e_:
                    okz, how_z = False, {"refused": str(e_)[:120]}
                if not okz:
                    why_r.append({f"logZ[{i_}]": how_z}); break
            sp_rerun = (max(rl) - min(rl)) if rl else None
            sp_rec = _recorded_spread(cert)
            if sp_rerun is None or sp_rec is None or abs(sp_rec - sp_rerun) > 4 * B_pt:
                why_r.append({"spread_nats": {"recorded": sp_rec, "rerun": sp_rerun, "bound": 4 * B_pt}})
        rep.add(_rep_title, "pass" if not why_r else "fail",
                ({"R": len(rl), "spread_nats": (max(rl) - min(rl)) if rl else None} if not why_r else {"why": why_r[:3]}), kind="value")
    # the recorded evaluation count is the RE-RUN's own (an integer the
    # verifier determines; the estimator record's n_evals is held to the
    # certificate's above): a fabricated count fails by name
    _ne_rerun = getattr(res, "n_evals", None)
    _ne_cert = _cert_int(cert.get("n_evals"))
    okne = _ne_rerun is not None and _ne_cert is not None and int(_ne_rerun) == _ne_cert
    rep.add("n_evals == the re-run's own evaluation count (an integer the verifier determines from budget + seed + mode "
            "through the same lane; the estimator record's count is held to the certificate's)",
            "pass" if okne else "fail", None if okne else {"cert": _ne_cert, "rerun": _ne_rerun}, kind="value")


# ------------------------------------------- one row set across legs ----
#
# SPEC 'Compounds bind one row set': a compound's legs are statements about
# ONE set of rows.  Each register leg records the rows it binds: its taxa (in
# order), the dataset_sha256 of the rows as supplied, its dataset block's
# N_used, and -- for a recoded model (JC-SR4) -- the recoding sub-block
# {scheme, recoded_sha256} naming the rows its engine actually saw.  The
# verifier holds every leg of a compound to the SAME row set (and the
# compound's own taxa / dataset_sha256 to the legs'): a recoded leg beside a
# raw leg once let a model comparison certify an 'exact' Bayes factor between
# likelihoods of two different datasets and a model grade print a NEGATIVE
# 'theorem-grade' ceiling gap; both are refused by name here and by the
# producers (evidence.mixed_rowset_refusal).  With the dataset each leg's own
# block is ALSO bound to the data by the ONE binder inside the leg's report.

TITLE_ONE_ROWSET = ("ONE row set across the compound's legs: every leg binds the same rows -- taxa in order, "
                    "dataset_sha256, N_used, dropped_columns, and the recoding each leg's MODEL LABEL names (scheme and "
                    "recoded identity; none = the rows as supplied; a block whose recoding disagrees with its label is "
                    "named) -- and the compound's own taxa / dataset_sha256 / dataset block (N_used, dropped_columns, "
                    "recoding) are the legs'; a recoded leg beside a raw leg (likelihoods of DIFFERENT row sets: their "
                    "ratio is no Bayes factor, a saturated ceiling of one is no bound on the other) is refused by name")


def _label_recode(label):
    """The recoding scheme a register certificate's MODEL LABEL names, as the
    verifier resolves it (router.parse_model on the label's first token:
    'JC-SR4' -> 'SR4'); None for a label naming no recoding or one the
    parser does not read back (a compound's display name, a saturated
    reference)."""
    try:
        from .router import parse_model as _pm_lr
        if isinstance(label, str) and 0 < len(label) <= 64:
            return getattr(_pm_lr(label.split(" ")[0]), "recode", None) or None
    except Exception as exc:
        if _is_resource_exhaustion(exc):
            raise
    return None


def _compound_leg_certs(cert):
    """Every embedded REGISTER certificate of a compound (its legs), the PAIL
    row's per-model nesting flattened: [(name, leg)]."""
    subs = cert.get("sub_certificates") if isinstance(cert.get("sub_certificates"), dict) else {}
    out = []
    for k, v in subs.items():
        if isinstance(v, dict) and "register" in v:
            out.append((str(k), v))
        elif isinstance(v, dict):
            for k2, v2 in v.items():
                if isinstance(v2, dict) and "register" in v2:
                    out.append((f"{k}/{k2}", v2))
    return out


def _compound_recode(cert):
    """The ONE recoding scheme of a compound, decided on its legs' model
    LABELS (never on any dataset block): the scheme when every leg's label
    names the same recoding, None when no leg is recoded or the legs
    disagree (a mixed compound is refused by the one-row-set row)."""
    schemes = {_label_recode(leg.get("model")) for _n, leg in _compound_leg_certs(cert)}
    return next(iter(schemes)) if len(schemes) == 1 and None not in schemes else None


def _leg_rowset(leg):
    """The row set a register leg binds: taxa in order, dataset_sha256,
    N_used, dropped_columns, the recoding its MODEL LABEL names (the
    verifier's resolution, never the block's claim), the scheme its block
    declares (which must agree), and the rows' identity (recoded_sha256 for
    a recoded leg, dataset_sha256 otherwise)."""
    blk = leg.get("dataset") if isinstance(leg.get("dataset"), dict) else {}
    rec = blk.get("recoding") if isinstance(blk.get("recoding"), dict) else None
    taxa = leg.get("taxa")
    lab = _label_recode(leg.get("model"))
    return {"taxa": tuple(taxa) if isinstance(taxa, list) else taxa, "dataset_sha256": leg.get("dataset_sha256"),
            "N_used": blk.get("N_used"), "dropped_columns": blk.get("dropped_columns"), "recoding": lab,
            "block_scheme": (rec.get("scheme") if rec else None),
            "rows_sha256": ((rec.get("recoded_sha256") if rec else None) if lab else leg.get("dataset_sha256"))}


_ROWSET_KEYS = ("taxa", "dataset_sha256", "N_used", "dropped_columns", "recoding", "rows_sha256")


def _bind_one_rowset(rep, cert, legs, tag="", allow_recoded=True):
    """Hold every leg of a compound to ONE row set and the compound's own
    taxa / dataset_sha256 / dataset block to it (TITLE_ONE_ROWSET).
    ``legs``: (name, leg) pairs.  ``allow_recoded``: False for a compound
    whose reference legs are defined on the rows as supplied only (the model
    grade's saturated ceilings) -- there ANY recoded leg is refused.  A leg
    whose model label names a recoding its block does not declare (a
    stripped recoding sub-block) or the reverse is named here.  Returns the
    verdict."""
    pre = f"{tag}: " if tag else ""
    rs = {name: _leg_rowset(leg) for name, leg in legs if isinstance(leg, dict)}
    # which rows the compound's OWN block describes, read off the FIELD SETS
    # (the bound-field table's compound_block_form): 'recoded-rows' (this
    # package: the block equals the legs' recoded block) or 'supplied-rows'
    # (an earlier format's compound over recoded legs: its block is the
    # supplied rows' nucleotide-letter reading, each leg's block its own
    # model's reading, every leg on the same supplied rows)
    from .bound import compound_block_form
    _cblk0 = cert.get("dataset") if isinstance(cert.get("dataset"), dict) else {}
    form = compound_block_form(_cblk0, [leg.get("dataset") for _n, leg in legs if isinstance(leg, dict)]) if allow_recoded else "recoded-rows"
    why = []
    if not rs:
        why.append("no register legs")
    elif form == "supplied-rows":
        for name, r in rs.items():
            if r["recoding"] != r["block_scheme"]:
                why.append({"leg": name, "model_label_recoding": r["recoding"], "block_recoding": r["block_scheme"],
                            "why": "the leg's model label (as the verifier resolves it) and its dataset block disagree on the recoding"})
                break
        ref_name, ref = next(iter(rs.items()))
        # every leg on the SAME supplied rows (taxa, dataset_sha256, column count); legs whose labels name the same
        # recoding agree on their whole row set (N_used, dropped_columns, recoded rows' sha)
        ncols = {name: (r["N_used"] + r["dropped_columns"]) if isinstance(r["N_used"], int) and isinstance(r["dropped_columns"], int) else None
                 for name, r in rs.items()}
        for name, r in rs.items():
            if r["taxa"] != ref["taxa"] or r["dataset_sha256"] != ref["dataset_sha256"] or ncols[name] is None or ncols[name] != ncols[ref_name]:
                why.append({"legs": [ref_name, name], "why": "not the same supplied rows (taxa, dataset_sha256 and column count must agree)",
                            ref_name: {"taxa": ref["taxa"], "sha": _text_view(ref["dataset_sha256"], 16), "columns": ncols[ref_name]},
                            name: {"taxa": r["taxa"], "sha": _text_view(r["dataset_sha256"], 16), "columns": ncols[name]}})
                break
        groups = {}
        for name, r in rs.items():
            groups.setdefault(r["recoding"], []).append((name, r))
        for scheme, members in groups.items():
            n0, r0_ = members[0]
            for name, r in members[1:]:
                diff = [k for k in _ROWSET_KEYS if r[k] != r0_[k]]
                if diff:
                    why.append({"legs": [n0, name], "recoding": scheme, "differ_on": diff})
                    break
        if any(r["dataset_sha256"] is None or r["taxa"] is None for r in rs.values()):
            why.append("a leg names no dataset_sha256 / taxa")
        ctaxa = cert.get("taxa")
        if not (isinstance(ctaxa, list) and tuple(ctaxa) == ref["taxa"]):
            why.append({"compound_taxa": ctaxa, "legs_taxa": list(ref["taxa"]) if isinstance(ref["taxa"], tuple) else ref["taxa"]})
        if cert.get("dataset_sha256") != ref["dataset_sha256"]:
            why.append({"compound_dataset_sha256": _text_view(cert.get("dataset_sha256"), 16), "legs": _text_view(ref["dataset_sha256"], 16)})
        # the compound's block: the supplied rows' reading -- its column count equals the legs' (N_used and
        # dropped_columns themselves are bound to the supplied rows by the dataset-block row when the data is given)
        cN, cD = _cblk0.get("N_used"), _cblk0.get("dropped_columns")
        if not (isinstance(cN, int) and not isinstance(cN, bool) and isinstance(cD, int) and not isinstance(cD, bool) and cN + cD == ncols[ref_name]):
            why.append({"compound_block": {"N_used": cN, "dropped_columns": cD}, "legs_columns": ncols[ref_name],
                        "why": "an earlier format's compound block describes the SUPPLIED rows: its N_used + dropped_columns is the legs' column count"})
    else:
        for name, r in rs.items():
            if r["recoding"] != r["block_scheme"]:
                why.append({"leg": name, "model_label_recoding": r["recoding"], "block_recoding": r["block_scheme"],
                            "why": "the leg's model label (as the verifier resolves it) and its dataset block disagree on the "
                                   "recoding: a stripped or planted recoding sub-block"})
                break
        ref_name, ref = next(iter(rs.items()))
        # the model grade's saturated reference legs carry the lane's own block {kind, N_used, K_observed} (no
        # dropped_columns: they are built on the model leg's usable columns); dropped_columns is held across the
        # legs that are register certificates, and the compound's to the model leg's below
        keys_ = _ROWSET_KEYS if allow_recoded else tuple(k for k in _ROWSET_KEYS if k != "dropped_columns")
        for name, r in rs.items():
            diff = [k for k in keys_ if r[k] != ref[k]]
            if diff:
                why.append({"legs": [ref_name, name], "differ_on": diff,
                            ref_name: {k: _text_view(ref[k], 20) if isinstance(ref[k], str) else ref[k] for k in diff},
                            name: {k: _text_view(r[k], 20) if isinstance(r[k], str) else r[k] for k in diff}})
                break
        if any(r["dataset_sha256"] is None or r["taxa"] is None for r in rs.values()):
            why.append("a leg names no dataset_sha256 / taxa")
        ctaxa = cert.get("taxa")
        if not (isinstance(ctaxa, list) and tuple(ctaxa) == ref["taxa"]):
            why.append({"compound_taxa": ctaxa, "legs_taxa": list(ref["taxa"]) if isinstance(ref["taxa"], tuple) else ref["taxa"]})
        if cert.get("dataset_sha256") != ref["dataset_sha256"]:
            why.append({"compound_dataset_sha256": _text_view(cert.get("dataset_sha256"), 16), "legs": _text_view(ref["dataset_sha256"], 16)})
        # the compound's OWN dataset block describes the legs' one row set: N_used, dropped_columns and, for a
        # recoded compound, the recoding scheme and the recoded rows' sha (the model grade's block describes the
        # rows as supplied, its reference legs' rows)
        cblk = cert.get("dataset") if isinstance(cert.get("dataset"), dict) else {}
        crec = cblk.get("recoding") if isinstance(cblk.get("recoding"), dict) else None
        cview = {"N_used": cblk.get("N_used"), "dropped_columns": cblk.get("dropped_columns"),
                 "recoding": (crec.get("scheme") if crec else None),
                 "rows_sha256": (crec.get("recoded_sha256") if crec else cert.get("dataset_sha256"))}
        cdiff = [k for k in ("N_used", "dropped_columns", "recoding", "rows_sha256") if cview[k] != ref[k]]
        if cdiff and allow_recoded:
            why.append({"compound_block_differs_from_legs_on": cdiff,
                        "compound": {k: _text_view(cview[k], 20) if isinstance(cview[k], str) else cview[k] for k in cdiff},
                        "legs": {k: _text_view(ref[k], 20) if isinstance(ref[k], str) else ref[k] for k in cdiff}})
        elif cdiff and not allow_recoded:
            mleg = rs.get("model") or ref
            cd2 = [k for k in ("N_used", "dropped_columns") if cview[k] != mleg[k]]
            if cd2 or cview["recoding"] is not None:
                why.append({"compound_block_differs_from_the_model_leg_on": cd2 or ["recoding"], "why": "the grade's block describes the rows as supplied (the model leg's rows)"})
        if not allow_recoded:
            recoded = [name for name, r in rs.items() if r["recoding"] is not None or r["block_scheme"] is not None]
            if recoded:
                why.append({"recoded_legs_refused": recoded, "why": "this compound's reference legs are defined on the rows as supplied; "
                                                                      "a recoded model leg is about other rows"})
    ok = not why
    rep.add(pre + TITLE_ONE_ROWSET, "pass" if ok else "fail", None if ok else why[:2], kind="value")
    return ok


# ------------------------------------------------- model comparison ----

# weaker-of-two strength map (V11 pattern); the saturated/adequacy lane
# registers rank with their base rungs (exact vs float-class)
from .registers import REGISTER_RANK as _REG_ORDER, weakest_register as _weakest_register   # noqa: E402  the ONE table


def _leg_admits_model_name(name, leg):
    """Whether a model-comparison compound's model NAME (the display name
    compare_models writes into cert.model and comparison.order, parsed
    back through router.parse_model) is the model the LEG's EXACT label
    names.  The leg's lane and base model are resolved by the verifier's
    own exact-label resolvers from the leg's sha-resolved engine identity
    (_r1_lane_from_label, _r3_lane_from_label; the R2 lanes' label rows)
    -- never a prefix or free text -- and the parsed spec's family,
    domain, projection, recoding, rate count and free parameters must be
    the ones that lane / base names.  False on any refusal."""
    from .router import parse_model, PlugIn
    if not isinstance(leg, dict) or not isinstance(name, str) or not name:
        return False
    try:
        ms = parse_model(name)
    except Exception as _exc:
        if _is_resource_exhaustion(_exc):
            raise          # the verifier's own exhaustion: named at the top level, never a value failure
        ms = None          # a display name the parser does not read back (the GTR+Gamma4 plug-in's, a user plug-in's): matched by the router's own naming below
    reg = leg.get("register")
    ident = _engine_identity(leg, _Report())     # a throwaway report: the leg's own verification carries the identity row
    if ident is None:
        return False
    if reg == "R1":
        info = _r1_lane_from_label(ident, leg)
        if info is None or ms is None:
            return False
        lane, base, domain, _prior, R = info
        if lane in ("gate", "kit"):
            if base == "K2P-gate":
                return ms.family == "K2P" and ms.projection == "gate"
            return ms.family == "JC" and (ms.recode == "SR4") == (base == "JC-SR4") and not ms.free
        if lane == "pair":
            return ms.family == "K2P" and ms.projection != "gate" and ms.domain == domain
        if lane == "jcr":
            return ms.family == "JCR" and ms.rates == R
        if lane == "k3st":
            return ms.family == "K3ST" and ms.domain == domain
        return False
    if reg == "R3":
        info = _r3_lane_from_label(leg)
        if info is None:
            return False
        lane, base = info
        if lane == "jc":
            return ms is not None and ms.family == "JC" and (ms.recode == "SR4") == (base == "JC-SR4") and not ms.free
        if lane == "k2p":
            return ms is not None and ms.family == "K2P" and ms.projection != "gate" and ms.domain == "mech"
        if lane == "gtr":
            # the router's own display name for the GTR+Gamma4 plug-in spec
            return name == parse_model("GTR+G").name
        if lane == "user":
            # the router's own naming of a user plug-in spec (a dummy plug-in
            # of that name: the name is the only field read)
            return name == parse_model(PlugIn(lambda U: U, 1, name=base, _shipped_lane=True)).name
        if ms is None:
            return False
        if lane == "zoo":
            return ((base == "HKY85" and ms.family == "HKY" and not ms.free)
                    or (base == "GTR+Gamma4-Yang" and ms.family == "GTRG4" and not ms.free))
        if lane == "free_kappa":
            return ms.name == base and tuple(ms.free) == ("kappa",)
        if lane == "gm":
            return ms.family == "GM"
        return False
    if reg in ("R2", "R2-one-sided"):
        from .lanes import r2 as _l2r
        pt_ = leg.get("pinned_point")
        if (ident in ("r2_enclosure", "r2_enclosure_v3") and str(leg.get("model", "")) == _l2r.gtr_model_desc()) \
                or (isinstance(pt_, dict) and pt_.get("pinned_by") == "engine"):
            # the stage-2 GTR+Gamma4 lane at the ENGINE's pinned point (the exact
            # label the lane emits on the v3 path; the engine-pinned point block on
            # the v1 path): its display name is the router's own for the GTR+Gamma4
            # spec, which the parser does not read back -- matched as the R3 gtr
            # lane's is, never by a prefix
            if isinstance(pt_, dict):
                try:
                    ppt_ = _cert_pinned_point(pt_)
                except _STRUCTURAL_ERRORS:
                    return False
                if ppt_["pinned_by"] != "engine":
                    return False
            return name == parse_model("GTR+G").name
        if ms is None:
            return False
        label = str(leg.get("model", ""))
        engine = leg.get("engine") or {}
        if ident == "free_r2_lane":
            pp = leg.get("pinned_point") if isinstance(leg.get("pinned_point"), dict) else {}
            return (tuple(ms.free) == ("kappa",) and ms.family == "HKY"
                    and ms.pi_mode == pp.get("pi_mode") and list(leg.get("free_parameters") or []) == ["kappa"])
        if ident == "jcr_r2_lane" or "R" in (engine.get("stats") or {}):
            try:
                R = _cert_int((engine.get("stats") or {}).get("R"))
            except (TypeError, ValueError):
                return False
            return ms.family == "JCR" and ms.rates == R and label.startswith("JC+R (r=")
        if label in ("JC69", "JC-SR4") and "pinned_point" not in leg:
            return ms.family == "JC" and (ms.recode == "SR4") == (label == "JC-SR4") and not ms.free
        pt = leg.get("pinned_point")
        if isinstance(pt, dict):
            try:
                ppt = _cert_pinned_point(pt)
            except _STRUCTURAL_ERRORS:
                return False
            from .lanes import zoo_r2 as lz2
            if ppt["pinned_by"] == "engine":
                return ms.family == "GTR" and not ms.free
            if ppt["ncat"] == lz2.FAMILY_NCAT["HKY"] and ppt["kappa"] is not None:
                return ms.family == "HKY" and not ms.free
            if ppt["ncat"] == lz2.FAMILY_NCAT["GTRG4"]:
                return ms.family == "GTRG4" and not ms.free
        return False
    return False


def _leg_log_view(leg):
    """A leg's log-evidence VIEW as the verifier recomputes it (the
    producer's rule is evidence.EvidenceReport.logZ): R1 -> ln of the exact
    value through libm (the producer writes the NEAREST double; the two agree
    inside law F3's envelope E(Z), which _leg_log_view_env supplies; None
    when the value is not positive: no view exists), R3 -> the point, R2 /
    R2-one-sided -> the midpoint of the certificate's own certified log
    endpoints (bound to the exact endpoints inside the leg), the upper
    endpoint when the lower one is -inf.  Any other shape raises ValueError
    (refused by name)."""
    reg = leg.get("register")
    if reg == "R1" and isinstance(leg.get("value"), dict):
        z = _frac(leg["value"])
        return (math.log(z.numerator) - math.log(z.denominator)) if z > 0 else None
    if reg == "R3":
        # the type law (law F3): a JSON real, never a padded string
        return _cert_float_view("point", leg.get("point"))
    if reg in ("R2", "R2-one-sided") and isinstance(leg.get("enclosure"), dict):
        enc = leg["enclosure"]
        lo_f = _cert_float_view("logZ_lo_float", enc.get("logZ_lo_float"))
        hi_f = _cert_float_view("logZ_hi_float", enc.get("logZ_hi_float"))
        return 0.5 * (lo_f + hi_f) if lo_f > float("-inf") else hi_f
    raise ValueError(f"no log-view rule for a leg of register {str(reg)[:16]!r}")


def _leg_log_view_env(leg):
    """Law F2's envelope of a leg's log view AS THE VERIFIER RECOMPUTES IT
    from the leg's own bound fields: 0.0 for an R3 point and an R2 midpoint
    (IEEE arithmetic on the leg's own floats, identical everywhere), law
    F3's E(Z) for an R1 leg's ln of its exact value (libm)."""
    if leg.get("register") == "R1" and isinstance(leg.get("value"), dict):
        z = _frac(leg["value"])
        return _E_log(z) if z > 0 else 0.0
    return 0.0


def _leg_prior_volume(leg):
    """The total prior volume of a model-comparison LEG, resolved by the
    leg's LANE IDENTITY -- the verifier's own exact-label resolvers off the
    sha-resolved engine identity -- and its prior's form, never by a
    free-text lookup that reads 1 on a string it does not know:

      R1               the prior string the R1 lane resolver binds to the
                       leg (_r1_lane_from_label: the K2P mech pair lane's
                       (D-mech) Lebesgue prior, the K3ST phys lane's
                       (D-phys) one, every other R1 lane's proper prior)
                       through the bound-field table's ONE volume rule
                       (bound.lane_prior_volume) -- (2/3)^5, (1/4)^5, else 1;
      R3, JC / K2P     the estimator lane's BASE prior through the table
                       whether or not a caller's Beta prior replaced the
                       banked uniform one (prior_parameters, estimator mode
                       'v2'): the K2P lane integrates the Lebesgue measure
                       of the mech domain (mass 2/3 per edge) times a proper
                       density on the estimator's unit cube, so its total
                       mass is (2/3)^5 under any Beta prior (a Beta(1.001, 1)
                       compound's headline sits beside the R1/R1 one; the
                       raw point difference is 2.03 nats off); the JC lane's
                       cube prior is proper, 1;
      R3, other lanes  the GTR+Gamma4 plug-in, the zoo, the free-kappa
                       plug-in, the GM lane, a user plug-in: proper, 1;
      R2 / one-sided   every R2 lane's prior is proper -- the stage-1 / JC+R
                       / GTR lanes' strings, the zoo and free-kappa lanes'
                       structured mapping: 1.

    Raises ValueError by name when the leg's lane cannot be resolved (the
    leg's own verification names why); the caller's volume row fails on
    it.  The leg's own verification binds its prior string (or its Beta
    parameters) to the same lane, so the string and the lane never
    disagree on a verified compound."""
    from .bound import lane_prior_volume
    from .evidence import _JC_PRIOR, _K2P_PRIOR, _K3ST_PRIOR
    if not isinstance(leg, dict):
        raise ValueError("a leg is not a certificate mapping")
    reg = leg.get("register")
    if reg in ("R2", "R2-one-sided"):
        return lane_prior_volume(reg, None)
    ident = _engine_identity(leg, _Report())     # a throwaway report: the leg's own verification carries the identity row
    if ident is None:
        raise ValueError(f"the {str(reg)[:8]} leg's engine identity does not resolve to a shipped pin (the leg's own rows name why)")
    if reg == "R1":
        info = _r1_lane_from_label(ident, leg)
        if info is None:
            raise ValueError("the R1 leg's lane does not resolve from its exact label (the leg's own rows name why)")
        # the lane's pinned prior string names its family / domain (the
        # resolver bound it to the sha-resolved engine): the volume by the
        # bound-field table's ONE rule
        pstr = info[3]
        if pstr == _K2P_PRIOR["mech"]:
            return lane_prior_volume("R1", "K2P", "mech", None)
        if pstr == _K3ST_PRIOR["phys"]:
            return lane_prior_volume("R1", "K3ST", "phys", None)
        return lane_prior_volume("R1", "JC" if pstr == _JC_PRIOR else "other")
    if reg == "R3":
        info = _r3_lane_from_label(leg)
        if info is None:
            raise ValueError("the R3 leg's lane does not resolve from its exact label (the leg's own rows name why)")
        lane, _base = info
        return lane_prior_volume("R3", "K2P" if lane == "k2p" else ("JC" if lane == "jc" else "other"),
                                 "mech" if lane == "k2p" else None, None)
    raise ValueError(f"no prior-volume rule for a leg of register {str(reg)[:16]!r}")


def _verify_compare_all(cert, dataset, recompute, rep, strict=False):
    """Compound (kind='model-comparison') certificates: recursively verify
    BOTH embedded sub-certificates, then check the compound's own claims
    from its own fields -- dataset/topology consistency, the claim-register
    law (claim == the WEAKER sub-register; upgrades are tampering), and the
    exact ratio arithmetic (evidence ratio and prior-volume-normalized
    Bayes factor recomputed in Fraction arithmetic from the sub-certs'
    num/den strings).  Gated (incl. tamper cases) in validate.py V11.
    The compound's dataset-block row, the verifier-stated error-bound
    disclosure and the strict refusal of an ungraded leg are emitted on
    EVERY path (also when the exact-ratio rows fail early), so a planted
    recoding sub-block or an ungraded leg is named whatever else failed."""
    _verify_compare(cert, dataset, recompute, rep, strict=strict)     # returns early on some failure paths
    subs = cert.get("sub_certificates", {})
    comp = cert.get("comparison", {})
    if isinstance(subs, dict) and isinstance(subs.get("A"), dict) and isinstance(subs.get("B"), dict) and isinstance(comp, dict):
        # an UNGRADED R3 leg (below its calibration table's first graded budget): the VERIFIER states the
        # error-bound fact as its own row (SPEC 'Verifier-stated disclosures'); a contradicting error_note fails
        # by name; under strict=True the comparison is REFUSED on the fact -- an ungraded float carries no error
        # bound, so no strict claim can rest on the log BF
        _bind_dataset_block(cert, dataset, rep)
        _error_bound_disclosure(rep, {t: (subs.get(t) or {}) for t in ("A", "B")}, comp.get("error_note"),
                                "the log Bayes factor", notes=cert.get("notes"), dataset=dataset)
        _strict_refuse_ungraded(rep, {t: (subs.get(t) or {}) for t in ("A", "B")}, strict, "a model comparison's log Bayes factor",
                                dataset=dataset)


def _verify_compare(cert, dataset, recompute, rep, strict=False):
    """The comparison's structure, legs, one-row-set, claim-register and
    exact-ratio / log-BF rows (see _verify_compare_all, which the dispatch
    calls and which adds the rows emitted on every path)."""
    subs = cert.get("sub_certificates", {})
    comp = cert.get("comparison", {})
    ok_struct = (isinstance(subs.get("A"), dict)
                 and isinstance(subs.get("B"), dict)
                 and isinstance(comp, dict))
    rep.add("compound structure (sub_certificates A+B, comparison block)",
            "pass" if ok_struct else "fail", kind="structure")
    if not ok_struct:
        return
    ca, cb = subs["A"], subs["B"]

    nested = [name for name, sub in (("A", ca), ("B", cb)) if isinstance(sub, dict) and ("kind" in sub or "sub_certificates" in sub)]
    rep.add("legs are register certificates, never compounds (no nesting)",
            "pass" if not nested else "fail", nested or None, kind="structure")
    if nested:
        return
    for name, sub in (("A", ca), ("B", cb)):
        _leg_report(rep, f"sub-certificate {name} ({sub.get('register')}, "
                         f"{str(sub.get('model'))[:40]})", sub, dataset, recompute, strict)

    okd = (ca.get("dataset_sha256") == cert.get("dataset_sha256")
           == cb.get("dataset_sha256"))
    rep.add("dataset_sha256 identical across compound and both sub-"
            "certificates", "pass" if okd else "fail", kind="value")
    okt = (ca.get("topology") == cert.get("topology") == cb.get("topology"))
    rep.add("topology identical across compound and both sub-certificates",
            "pass" if okt else "fail", kind="value")
    # ONE row set across both legs (taxa in order, N_used, recoding): a
    # JC-SR4 leg (the SR4-recoded rows) beside a JC69 leg (the rows as
    # supplied) once certified an 'exact' log Bayes factor between two
    # different datasets; the compound's taxa were once free text
    _bind_one_rowset(rep, cert, (("A", ca), ("B", cb)))

    regA, regB = ca.get("register"), cb.get("register")
    claim = cert.get("register")
    known = all(r in _REG_ORDER for r in (regA, regB, claim))
    weaker = (_weakest_register(regA, regB) if known
              else None)
    okc = (known and claim == weaker
           and comp.get("claim_register") == claim
           and bool(comp.get("mixed_registers")) == (regA != regB))
    rep.add("claim-register law (claim == weaker sub-register; no "
            "upgrades; mixed flag consistent)", "pass" if okc else "fail",
            None if okc else {"claim": _text_view(claim, 24), "A": _text_view(regA, 24), "B": _text_view(regB, 24)}, kind="value")

    # ---- the prior volumes: RECOMPUTED for each leg by its LANE IDENTITY
    # (_leg_prior_volume: the verifier's exact-label resolvers off the
    # sha-resolved engine identity, the lane's prior through the ONE shared
    # rule bound.lane_prior_volume -- never a free-text lookup on the
    # leg's prior string, which read 1 on the Beta-prior description of a K2P
    # R3 leg and refused the honest compound while admitting the raw headline
    # on a volume of 1), the compound's own copies held to them, and the
    # recomputed volumes -- never the copies -- used in the Bayes-factor
    # identities below (the volume is the one quantity that turns the raw
    # evidence ratio into the proper-prior Bayes factor; the leg's prior string
    # or Beta parameters are bound to the same lane inside the leg's own
    # verification)
    vA = vB = None
    try:
        vA_want, vB_want = _leg_prior_volume(ca), _leg_prior_volume(cb)
        cA, cB = (comp.get("A") or {}), (comp.get("B") or {})
        okv = (_frac(cA["prior_volume_total"]) == vA_want and _frac(cB["prior_volume_total"]) == vB_want)
        info_v = None if okv else {"A": {"recorded": str(cA.get("prior_volume_total"))[:40], "resolved": str(vA_want)},
                                   "B": {"recorded": str(cB.get("prior_volume_total"))[:40], "resolved": str(vB_want)}}
        if okv:
            vA, vB = vA_want, vB_want
    except Exception as _exc:
        if _is_resource_exhaustion(_exc):
            raise          # the verifier's own exhaustion: named at the top level, never a value failure
        okv, info_v = False, f"{type(_exc).__name__}: {_exc}"[:120]
    rep.add("comparison.A/B.prior_volume_total == the volume bound to each leg's pinned prior BY THE LEG'S LANE "
            "IDENTITY (the verifier's exact-label resolvers off the sha-resolved engine identity, the lane's prior "
            "through the ONE volume rule bound.lane_prior_volume, never a free-text lookup: R1 the "
            "lane's declared prior -- K2P D-mech (2/3)^5, K3ST D-phys (1/4)^5, the others 1; R3 on the JC / K2P "
            "estimator lanes the lane's BASE prior whether or not a caller's Beta prior replaced the banked uniform "
            "one -- the K2P lane's Lebesgue mass (2/3)^5 is carried under any proper Beta density on its unit cube; "
            "the other R3 lanes and every R2 lane proper, 1 -- the zoo / free-kappa lanes' structured mapping among "
            "them); the Bayes-factor and BF-interval identities below use these RECOMPUTED volumes, never the "
            "compound's copies", "pass" if okv else "fail", info_v, kind="value")
    # ---- the compound's reader-facing labels BOUND to the legs: cert.model
    # names the two models (A vs B, the direction of the headline BF) and
    # each name must be the model the corresponding leg's EXACT label names
    # (the leg's lane and base model resolved by the verifier's own
    # exact-label resolvers from its sha-resolved identity); comparison.order
    # rebuilt from those names; comparison.A/B.model and .register equal to
    # the legs'; cert.prior == the legs' prior strings, A and B in order
    _m = re.match(r"^(.+) vs (.+) \(model comparison\)$", str(cert.get("model", "")))
    info_l = None
    if _m is None:
        okl = False
        info_l = {"model": str(cert.get("model"))[:80], "why": "not of the form '<A> vs <B> (model comparison)'"}
    else:
        nameA, nameB = _m.group(1), _m.group(2)
        okA, okB = _leg_admits_model_name(nameA, ca), _leg_admits_model_name(nameB, cb)
        cA, cB = (comp.get("A") or {}), (comp.get("B") or {})
        okl = (okA and okB
               and comp.get("order") == f"BF = evidence[A={nameA}] : evidence[B={nameB}]"
               and cA.get("model") == ca.get("model") and cB.get("model") == cb.get("model")
               and cA.get("register") == regA and cB.get("register") == regB
               and _json_equal(cert.get("prior"), {"A": ca.get("prior"), "B": cb.get("prior")}))
        if not okl:
            info_l = {"model": str(cert.get("model"))[:80], "A_name_admitted_by_leg_A": okA,
                      "B_name_admitted_by_leg_B": okB, "order": str(comp.get("order"))[:80],
                      "comparison.A": {"model": str(cA.get("model"))[:50], "register": cA.get("register")},
                      "comparison.B": {"model": str(cB.get("model"))[:50], "register": cB.get("register")},
                      "leg_A": {"model": str(ca.get("model"))[:50], "register": regA},
                      "leg_B": {"model": str(cb.get("model"))[:50], "register": regB},
                      "prior_bound": _json_equal(cert.get("prior"), {"A": ca.get("prior"), "B": cb.get("prior")})}
    rep.add("model-comparison labels bound to the legs: cert.model == '<A> vs <B> (model comparison)' with "
            "each name the model the corresponding leg's EXACT label names (resolved by the verifier's "
            "exact-label resolvers from the leg's sha-resolved identity: family, domain, projection, "
            "recoding, rate count, free parameters), comparison.order rebuilt from those names (the "
            "direction of the headline BF), comparison.A/B.model and .register equal to the legs', "
            "cert.prior == {A: leg A's prior, B: leg B's prior}", "pass" if okl else "fail", info_l, kind="value")

    bf = comp.get("bayes_factor_A_over_B")
    ratio = comp.get("evidence_ratio_A_over_B")
    both_r1 = (regA == regB == "R1")
    okr = False
    if bf is None and ratio is None:
        # the withheld law (the topology-sum and model-grade compounds' law
        # mirrored): a comparison whose legs are BOTH exact carries the exact
        # ratio and the Bayes factor -- withholding them leaves the headline
        # unbound and is refused BY NAME, never a skip whose text names
        # another cause
        okwh = not both_r1
        rep.add("exact-ratio-withheld law: the exact evidence ratio and the Bayes factor are absent only "
                "when a leg is not R1 (an R1/R1 comparison carries both exact fractions -- withholding "
                "them leaves the headline unbound and is refused by name)", "pass" if okwh else "fail",
                None if okwh else {"A": regA, "B": regB,
                                   "why": "both legs are R1 (exact) but the exact ratio and the Bayes factor are withheld"},
                kind="value")
        if not both_r1:
            rep.add("exact ratio recheck", "skipped",
                    f"no exact ratio claimed: a {regA}/{regB} comparison carries no exact fraction (the log BF "
                    f"is bound below to the legs' own views); informational -- not applicable to this compound's "
                    f"shape, no value left unverified, strict does not refuse it", kind="skip", informational=True)
    else:
        if not both_r1:
            rep.add("exact ratio recheck", "fail",
                    f"exact ratio claimed but sub-registers are "
                    f"{regA}/{regB} (only R1/R1 may claim one)", kind="value")
            return
        try:
            ZA, ZB = _frac(ca["value"]), _frac(cb["value"])
            if vA is None or vB is None:
                raise ValueError("the prior volumes are not bound to the legs (the volume row above "
                                 "names why): no Bayes-factor identity is recomputed on unbound volumes")
            okr = (ratio is not None and _frac(ratio) == ZA / ZB
                   and bf is not None
                   and _frac(bf) == (ZA / vA) / (ZB / vB))
        except Exception as e:
            if _is_resource_exhaustion(e):
                raise          # the verifier's own exhaustion: named at the top level, never a value failure
            rep.add("exact ratio recheck (Fraction arithmetic from the "
                    "sub-certificates' own num/den)", "fail", repr(e), kind="structure")
            return
        rep.add("exact ratio recheck (Fraction arithmetic from the sub-certificates' own num/den; the "
                "Bayes factor with the prior volumes RECOMPUTED from the legs' prior strings through the "
                "shared table)", "pass" if okr else "fail", kind="value")
        lb = comp.get("log_bf_A_over_B")
        if bf is not None and okr:
            q = _frac(bf)
            if q > 0:
                # law F3: the log view of the exact fraction by the package's
                # one log-view formula, under its derived envelope E(q)
                want = math.log(q.numerator) - math.log(q.denominator)
                okl, how_l = _fx_compare("log_bf_A_over_B", lb, want, _E_log(q))
                rep.add("log BF float view consistent with the exact "
                        "fraction", "pass" if okl else "fail", how_l, kind="value")

    iv = comp.get("bf_interval_A_over_B")
    iv_bounds = None
    # the interval-withheld law (the R1/R1 withheld law mirrored): two
    # two-sided R2 legs (register 'R2' on both -- the label law inside each
    # leg binds 'R2' to a positive certified lower endpoint, so the BF
    # enclosure their endpoints define exists) carry the BF interval the
    # producer emits from them; a compound that withholds it ships an
    # enclosure-grade claim without its enclosure (the headline then rests
    # on the float midpoint views alone) and is refused BY NAME
    both_r2 = (regA == regB == "R2")
    if iv is None:
        okwi = not both_r2
        rep.add("BF-interval-withheld law: the BF enclosure endpoints are absent only when a leg is not a two-sided "
                "R2 leg (an R2/R2 comparison of two-sided legs carries the interval its legs' enclosures define -- "
                "withholding it ships an enclosure-grade compound without its enclosure and is refused by name)",
                "pass" if okwi else "fail",
                None if okwi else {"A": regA, "B": regB,
                                   "why": "both legs are two-sided R2 but comparison.bf_interval_A_over_B is absent"},
                kind="value")
    if iv is not None:
        try:
            lo, hi = _frac(iv["lo"]), _frac(iv["hi"])
            encA, encB = ca["enclosure"], cb["enclosure"]
            loA, hiA = _frac(encA["Z_lo"]), _frac(encA["Z_hi"])
            loB, hiB = _frac(encB["Z_lo"]), _frac(encB["Z_hi"])
            if vA is None or vB is None:
                raise ValueError("the prior volumes are not bound to the legs (the volume row above "
                                 "names why): no BF-interval identity is recomputed on unbound volumes")
            oki = (lo <= hi and loB > 0
                   and lo == (loA / hiB) * (vB / vA)
                   and hi == (hiA / loB) * (vB / vA))
            if oki:
                iv_bounds = (lo, hi)
        except Exception as e:
            if _is_resource_exhaustion(e):
                raise          # the verifier's own exhaustion: named at the top level, never a value failure
            oki, lo = False, repr(e)
        rep.add("BF enclosure endpoints recomputed from the sub-enclosures (exact; the prior volumes "
                "RECOMPUTED from the legs' prior strings through the shared table)",
                "pass" if oki else "fail", None if oki else str(lo)[:120], kind="value")
    # ---- the headline log BF BOUND to the legs on EVERY compound, never a free
    # field: each leg's log view recomputed by the producer's ONE rule (R1: ln
    # of the exact value; R3: the point; R2 / R2-one-sided: the midpoint of the
    # certified log endpoints -- the certificate's own float views, bound to
    # the exact endpoints inside the leg -- or the upper endpoint when
    # one-sided) and log_bf == (view(A) - ln vA) - (view(B) - ln vB) EXACTLY
    # (evidence._proper_log_bf: the same float arithmetic; the volumes the
    # RECOMPUTED ones of the volume row, so a Lebesgue-prior leg's volume is
    # divided out -- the number the certificate's prior_note defines); with
    # both legs R1 the proper-prior Bayes factor's ln (ZA / vA) / (ZB / vB)
    # on the RECOMPUTED volumes, whether or not the compound carried the
    # fraction; a BF interval (both legs two-sided R2) must bracket it as
    # well; null only where no view exists (a leg's exact value not positive)
    lb = comp.get("log_bf_A_over_B")
    info_b = None
    try:
        if both_r1:
            ZA, ZB = _frac(ca["value"]), _frac(cb["value"])
            if vA is None or vB is None:
                raise ValueError("the prior volumes are not bound to the legs (the volume row above "
                                 "names why): the log BF is not recomputed on unbound volumes")
            q = (ZA / vA) / (ZB / vB)
            want_lb = (math.log(q.numerator) - math.log(q.denominator)) if q > 0 else None
            env_lb = _E_log(q) if q > 0 else 0.0           # law F3: the log view's derived envelope
            rule = "ln of the proper-prior Bayes factor (ZA / vA) / (ZB / vB) on the RECOMPUTED volumes"
        else:
            vwA, vwB = _leg_log_view(ca), _leg_log_view(cb)
            if vA is None or vB is None:
                raise ValueError("the prior volumes are not bound to the legs (the volume row above "
                                 "names why): the log BF is not recomputed on unbound volumes")
            from .evidence import _proper_log_bf
            want_lb = (_proper_log_bf(vwA, vA, vwB, vB) if (vwA is not None and vwB is not None) else None)
            # law F2: the producer's one formula on the legs' bound views; the
            # envelope is the R1 legs' log-view envelopes, the volumes' log
            # views and the three float operations of the formula
            env_lb = (0.0 if want_lb is None else
                      _leg_log_view_env(ca) + _leg_log_view_env(cb) + _E_log(vA) + _E_log(vB) + _E_ops(want_lb, vwA, vwB, ops=3))
            rule = ("(view(A) - ln vol(A)) - (view(B) - ln vol(B)) on the RECOMPUTED volumes: R1 ln of the exact value, "
                    "R3 the point, R2 the midpoint of the certified log endpoints (ln Z_hi when one-sided); a proper "
                    "prior's ln vol is 0")
        if want_lb is None:
            okb = lb is None
            if not okb:
                info_b = {"recorded": _float_view(lb), "rule": rule,
                          "why": "no log view exists (a leg's exact value is not positive): the producer emits null"}
        else:
            okb, info_b = _fx_compare("log_bf_A_over_B", lb, want_lb, env_lb, F2_LAW if not both_r1 else F3_LAW)
            info_b["rule"] = rule
            if okb and iv_bounds is not None:
                lo_iv, hi_iv = iv_bounds
                # inside the verified BF interval's log endpoints (each endpoint's
                # log view under its own law-F3 envelope)
                okb = (lo_iv > 0 and _log_view(lo_iv) - _E_log(lo_iv) <= float(lb) <= _log_view(hi_iv) + _E_log(hi_iv))
                if not okb:
                    info_b = {"recorded": _float_view(lb), "rule": rule,
                              "why": "the log BF lies outside the log endpoints of the verified BF interval"}
            elif not okb:
                info_b.update(A=regA, B=regB)
    except Exception as e:
        if _is_resource_exhaustion(e):
            raise          # the verifier's own exhaustion: named at the top level, never a value failure
        okb, info_b = False, f"{type(e).__name__}: {e}"[:140]
    rep.add("comparison.log_bf_A_over_B BOUND to the legs on every compound (R1/R1: the ln of the proper-prior "
            "Bayes factor on the RECOMPUTED volumes, compared exactly; otherwise the proper-prior log Bayes factor "
            "(view(A) - ln vol(A)) - (view(B) - ln vol(B)) on the RECOMPUTED volumes with each leg's view by the "
            "producer's rule -- R1 the ln of the exact value, R3 the point, R2 the midpoint of the certified log "
            "endpoints or ln Z_hi when one-sided; a Lebesgue-prior leg's volume (K2P D-mech (2/3)^5, K3ST D-phys "
            "(1/4)^5) divided out, a proper prior's ln 1 = 0 -- compared by law F2 (the same float formula on the "
            "legs' bound views: exact up to the derived libm envelope), and inside the log endpoints of a "
            "verified BF interval; the raw view difference on such a leg is refused by name; null only where no "
            "view exists)", "pass" if okb else "fail", info_b, kind="value")
    # what the headline IS (comparison.log_bf_kind: exact / bracketed point /
    # point view / a one-sided BOUND) derived from the legs by the ONE rule
    # (certs.log_bf_kind) -- a one-sided leg's bound relabelled a point, or a
    # point relabelled exact, is refused by name
    try:
        want_kind = _cx.log_bf_kind(ca.get("register"), cb.get("register"))
        okk = comp.get("log_bf_kind") == want_kind
        info_k = None if okk else {"recorded": _text_view(comp.get("log_bf_kind"), 60), "derived": want_kind[:60]}
    except _STRUCTURAL_ERRORS as e:
        okk, info_k = False, f"{type(e).__name__}: {e}"[:140]
    rep.add("comparison.log_bf_kind (what the headline is: exact, a point inside a certified interval, a point "
            "view, or a ONE-SIDED BOUND -- an upper bound when leg A is one-sided, a lower bound when leg B is) "
            "DERIVED from the two legs' registers alone (each bound to its measurement inside the leg), equal to "
            "the recorded text",
            "pass" if okk else "fail", info_k, kind="value")
    # the compound's own STATEMENT of the headline law (comparison.prior_note)
    # bound verbatim to the ONE statement the producer emits
    # (evidence.PRIOR_NOTE): the row above binds the NUMBER to the law, this
    # row binds the reader-facing text that names it -- a note reworded to
    # call the headline the raw pinned-prior ratio while the number is the
    # proper-prior one, an empty note or a missing one is refused by name
    # (the PAIL row's prior_note is bound the same way)
    from .evidence import PRIOR_NOTE
    okn = comp.get("prior_note") == PRIOR_NOTE
    rep.add("comparison.prior_note is the ONE statement of the headline law (evidence.PRIOR_NOTE verbatim: the proper-prior "
            "log Bayes factor on every compound, each leg's view minus the ln of its total prior volume, the Lebesgue-prior "
            "volumes named); a reworded, empty or missing note is refused by name -- the text a reader takes the headline "
            "by is the law the number is bound to", "pass" if okn else "fail",
            None if okn else {"recorded": (None if comp.get("prior_note") is None else str(comp.get("prior_note"))[:120]),
                              "expected_head": PRIOR_NOTE[:80]}, kind="value")
    # the log BF's ERROR FIGURE (comparison.error_nats, written from format 0.2.2 on):
    # the two legs' live figures summed (law F2: exact), None exactly when a leg
    # is UNGRADED; an earlier certificate without the field is not failed
    if "error_nats" in comp:
        _legs_c = {t_: subs.get(t_) for t_ in ("A", "B") if isinstance(subs.get(t_), dict)}
        try:
            _full_c, _half_c = _leg_errors_both(_legs_c, dataset) if len(_legs_c) == 2 else ({}, None)
        except Exception as _exc_e:
            if _is_resource_exhaustion(_exc_e):
                raise
            _full_c, _half_c = {}, None
        def _sum2(errs_):
            if len(errs_) != 2 or any(e is None for e in errs_.values()):
                return None
            return float(sum(errs_.values()))
        want_e = _sum2(_full_c); want_h = _sum2(_half_c) if _half_c is not None else None
        got_e = comp.get("error_nats")
        oke_ = _same_fig(got_e, want_e)
        okh_ = (not oke_) and _half_c is not None and _same_fig(got_e, want_h)
        rep.add("comparison.error_nats is the two legs' live error figures summed (R1 0, R2 its interval width -- an earlier producer's half width recognised by value, R3 the estimate's "
                "figure from the pin-held record and the leg's replicate spread; None exactly when a leg is UNGRADED)",
                "pass" if (oke_ or okh_) else "fail", None if (oke_ or okh_) else {"stored": repr(got_e)[:40], "live": want_e}, kind="value")
        if okh_:
            rep.add("comparison.error_nats convention", "skipped", {"why": _HALF_WIDTH_NOTE, "stored": repr(got_e)[:40], "full_width_sum": want_e}, kind="skip", informational=True)


# ------------------------------------------------------ model grade ----

_GRADE_SUBS = ("model", "saturated_sup", "saturated_ambient",
               "saturated_observed")
_GRADE_GAPS = (("sup", "saturated_sup", "R1-saturated-sup"),
               ("ambient", "saturated_ambient", "R1-saturated"),
               ("observed", "saturated_observed", "R1-saturated"))


def _grade_counts(dataset):
    """Raw pattern counts the way px.grade_model derives them (the count
    MULTISET is leaf-permutation invariant, so no topology perm needed)."""
    if dataset is None:
        return None
    try:
        if dataset.n_taxa == 4 and dataset.raw_available:
            return dataset.raw_pattern_counts()
        if dataset.kind == "sequences":
            counts = {}
            for col in zip(*dataset.rows_list()):
                if set(col) <= set("ACGT"):
                    pat = "".join(col)
                    counts[pat] = counts.get(pat, 0) + 1
            return counts
    except Exception as _exc:                                   # pragma: no cover
        if _is_resource_exhaustion(_exc):
            raise          # the verifier's own exhaustion: named at the top level, never a value failure
        return None
    return None


def _verify_topology_sum(cert, dataset, recompute, rep, strict=False):
    """Compound (kind='topology-sum') certificates (px.evidence with
    topology='all').  Every claim is recomputed FROM THE EMBEDDED LEGS:
    each per-topology sub-certificate is re-verified (a leg carrying a
    compound kind is refused by name -- legs are never compounds); the
    legs must share the compound's dataset sha, taxa (in order), model and
    parameter prior, and each must carry its own topology exactly once;
    the prior weights are non-negative exact Fractions summing to 1 and
    the 'uniform' label is bound to equal weights; the claim-register law
    (weakest leg; any one-sided leg or a leg enclosure with Z_lo <= 0
    makes an R2 sum one-sided -- derived, never read); then the
    arithmetic by route: R1 -> every leg's evidence positive, the exact
    sum, the posteriors in [0, 1], sum P(T) = 1 and the first-key MAP
    winner from the legs' num/den; interval (every leg R1 or R2, R1 legs
    as exact points) -> the interval sum, the sharp posterior bounds, the
    float views and the dominance winner from the legs' endpoints; float
    (an R3 leg present) -> the log-sum-exp, the posteriors, their sum,
    the winner and the propagated error bound from the legs' own points
    and the SHIPPED calibration files (never the legs' copies), R2 legs
    entering with their interval widths.  Every displayed per-topology field
    (register, value/point, logZ, Z_lo/Z_hi, prior, error) is bound to
    its leg.  Gated (incl. the tamper battery) in validate.py V28."""
    topos = ("12|34", "13|24", "14|23")
    subs = cert.get("sub_certificates", {})
    summ = cert.get("summary", {})
    ok_struct = (isinstance(subs, dict) and set(subs) == set(topos)
                 and all(isinstance(subs[t], dict) for t in topos)
                 and isinstance(summ, dict)
                 and list(summ.get("topologies", [])) == list(topos)
                 and isinstance(summ.get("per_topology"), dict)
                 and set(summ["per_topology"]) == set(topos))
    rep.add("compound structure (one sub-certificate per unrooted quartet "
            "topology; summary + per_topology blocks; topology set complete)",
            "pass" if ok_struct else "fail", kind="structure")
    if not ok_struct:
        return
    per = summ["per_topology"]
    nested = [t for t in topos if "kind" in subs[t] or "sub_certificates" in subs[t]]
    rep.add("legs are register certificates, never compounds (no nesting)",
            "pass" if not nested else "fail", nested or None, kind="structure")
    if nested:
        return
    _bind_dataset_block(cert, dataset, rep)
    _strict_refuse_ungraded(rep, {t: subs[t] for t in topos}, strict, "a topology sum / posterior", dataset=dataset)
    for t in topos:
        _leg_report(rep, f"sub-certificate {t} ({subs[t].get('register')})", subs[t],
                    dataset, recompute, strict)
    okd = all(subs[t].get("dataset_sha256") == cert.get("dataset_sha256") for t in topos)
    rep.add("dataset_sha256 identical across compound and every leg", "pass" if okd else "fail", kind="value")
    _bind_one_rowset(rep, cert, [(t, subs[t]) for t in topos])
    okt = all(subs[t].get("topology") == t for t in topos) and cert.get("topology") == "all(12|34,13|24,14|23)"
    rep.add("each leg carries its own topology exactly once; compound topology label",
            "pass" if okt else "fail", kind="value")
    taxa = cert.get("taxa")
    okx = (isinstance(taxa, list) and all(subs[t].get("taxa") == taxa for t in topos))
    rep.add("taxa identical (same order) across compound and every leg",
            "pass" if okx else "fail", None if okx else {"compound": taxa, "legs": [subs[t].get("taxa") for t in topos]}, kind="value")
    # model IDENTITY, never the display string: under register='auto' one
    # model's legs may come from two lanes (the exact K2P pair lane on one
    # topology, the R3 rung on another) whose labels spell the model differently
    okm = _same_model([subs[t].get("model") for t in topos] + [cert.get("model")])
    rep.add("model identical across legs and compound", "pass" if okm else "fail",
            None if okm else {"legs": [str(subs[t].get("model"))[:60] for t in topos], "compound": str(cert.get("model"))[:60]}, kind="value")
    pr = cert.get("prior") if isinstance(cert.get("prior"), dict) else {}
    okp0 = (all(subs[t].get("prior") == subs[topos[0]].get("prior") for t in topos)
            and pr.get("parameters") == subs[topos[0]].get("prior"))
    rep.add("parameter prior identical across legs and compound", "pass" if okp0 else "fail", kind="value")
    perr = None
    try:
        pri = {t: _cert_fraction(summ["topology_prior"][t]) for t in topos}
        okp = all(p >= 0 for p in pri.values()) and sum(pri.values(), Fraction(0)) == 1
        okp &= all(_cert_fraction(per[t]["prior"]) == pri[t] for t in topos)
        okp &= (pr.get("topology_weights") == summ["topology_prior"])
        uniform = all(p == Fraction(1, 3) for p in pri.values())
        desc = summ.get("topology_prior_desc")
        # the description bound EXACTLY to the lane's enumerated strings for
        # the weights (uniform: the lane's string, with or without its
        # explicit-weights suffix; otherwise the lane's weights string) --
        # never a prefix a planted suffix could ride
        from .evidence import (TOPOLOGY_PRIOR_DESC_UNIFORM as _TU, TOPOLOGY_PRIOR_DESC_EXPLICIT_SUFFIX as _TX,
                               TOPOLOGY_PRIOR_DESC_WEIGHTS as _TW)
        okd = (desc in (_TU, _TU + _TX)) if uniform else (desc == _TW)
        okp &= okd and (pr.get("topology") == desc)
    except Exception as _exc:
        if _is_resource_exhaustion(_exc):
            raise          # the verifier's own exhaustion: named at the top level, never a value failure
        pri, okp = None, False
        # the guarded parser's own refusal carried into the failing row: the
        # deterministic witness that the guard fired (gate V9 keys on it)
        perr = f"{type(_exc).__name__}: {_exc}"[:160]
    rep.add("topology prior: non-negative exact weights summing to 1, bound to the "
            "per_topology block and the compound prior; the description EXACTLY the lane's uniform "
            "string iff all 1/3 (its weights string otherwise), never a prefix",
            "pass" if okp else "fail",
            None if okp else {"parse_error": perr, "topology_prior_desc": str(summ.get("topology_prior_desc"))[:90]},
            kind="value")
    regs = {t: subs[t].get("register") for t in topos}
    okr = all(per[t].get("register") == regs[t] for t in topos)
    rep.add("per_topology register labels bound to the legs", "pass" if okr else "fail", kind="value")
    claim = cert.get("register")
    known = all(r in _REG_ORDER for r in list(regs.values()) + [claim])
    weakest = _weakest_register(*regs.values()) if known else None
    all_r1 = all(regs[t] == "R1" for t in topos)
    interval_route = (not all_r1) and all(regs[t] in ("R1", "R2", "R2-one-sided") for t in topos)
    derived_one_sided = None
    if interval_route:
        try:
            derived_one_sided = any(
                regs[t] != "R1" and (_cert_fraction(subs[t]["enclosure"]["Z_lo"]) <= 0 or subs[t].get("one_sided")
                                     or regs[t] == "R2-one-sided") for t in topos)
        except Exception as _exc:
            if _is_resource_exhaustion(_exc):
                raise          # the verifier's own exhaustion: named at the top level, never a value failure
            derived_one_sided = None
    expect = ("R2-one-sided" if (interval_route and derived_one_sided) else weakest)
    okc = (known and claim == expect and summ.get("claim_register") == claim
           and bool(summ.get("mixed_registers")) == (len(set(regs.values())) > 1)
           and (not interval_route or bool(summ.get("one_sided")) == bool(derived_one_sided)))
    rep.add("claim-register law (claim == weakest leg; one-sidedness DERIVED from the "
            "legs' enclosures/flags; mixed flag consistent)",
            "pass" if okc else "fail", None if okc else {"claim": claim, "legs": regs, "expect": expect}, kind="value")
    from .evidence import ARITHMETIC_EXACT as _AE, ARITHMETIC_INTERVAL as _AI, ARITHMETIC_FLOAT as _AF
    arith = summ.get("arithmetic")
    want_arith = _AE if all_r1 else _AI if interval_route else _AF
    oka = arith == want_arith
    rep.add("arithmetic label bound to the leg registers (exact / interval / float): EXACTLY the lane's string "
            "for the route, never a prefix", "pass" if oka else "fail",
            None if oka else {"arithmetic": str(arith)[:80], "want": want_arith}, kind="value")
    if not (known and okp):
        return

    def first_mode(post):
        return max(topos, key=lambda t: (post[t], -topos.index(t)))

    if all_r1:
        try:
            z = {t: _cert_fraction(subs[t]["value"]) for t in topos}
            okz = all(z[t] > 0 for t in topos if pri[t] > 0)
            rep.add("every leg with positive prior weight has positive evidence (Z_T > 0: a "
                    "probability normalizer exists)", "pass" if okz else "fail",
                    None if okz else {t: str(z[t]) for t in topos if z[t] <= 0}, kind="value")
            okv = all(per[t]["value"] == subs[t]["value"] for t in topos)
            # law F3: each logZ the log view of the leg's exact value under E(Z_T)
            okv3, info_v3 = _fx_all([(f"per_topology[{t}].logZ", per[t].get("logZ"), _log_view(z[t]), _E_log(z[t]))
                                     for t in topos if z[t] > 0])
            okv = okv and okv3
            rep.add("per_topology value / logZ bound to the legs' num/den", "pass" if okv else "fail",
                    None if okv else info_v3, kind="value")
            z_total = sum((pri[t] * z[t] for t in topos), Fraction(0))
            ok_sum = _cert_fraction(summ["Z_total"]) == z_total and z_total > 0
            rep.add("exact sum identity Z_total == sum_T prior_T Z_T > 0 (Fraction recompute "
                    "from the legs' num/den)", "pass" if ok_sum else "fail", kind="value")
            post = {t: _cert_fraction(per[t]["posterior"]) for t in topos}
            ok_post = (z_total > 0 and all(post[t] == pri[t] * z[t] / z_total for t in topos)
                       and all(0 <= post[t] <= 1 for t in topos)
                       and sum(post.values(), Fraction(0)) == 1
                       and _cert_fraction(summ.get("posterior_sum_identity")) == 1)
            rep.add("posterior identities P(T) == prior_T Z_T / Z_total, 0 <= P(T) <= 1 and "
                    "sum_T P(T) == 1 (exact)", "pass" if ok_post else "fail", kind="value")
            if z_total > 0:
                # law F3: the log view of the exact sum under E(Z_total)
                okl, info_l = _fx_compare("ln_Z_total", summ.get("ln_Z_total"), _log_view(z_total), _E_log(z_total))
                rep.add("ln Z_total float view consistent with the exact sum", "pass" if okl else "fail", info_l, kind="value")
                win = first_mode(post)
                rep.add("winner == posterior mode (exact; ties -> the first topology)",
                        "pass" if summ.get("winner") == win else "fail",
                        None if summ.get("winner") == win else {"stored": summ.get("winner"), "recomputed": win}, kind="value")
        except Exception as exc:
            if _is_resource_exhaustion(exc):
                raise          # the verifier's own exhaustion: named at the top level, never a value failure
            rep.add("exact sum / posterior identities", "fail", f"{type(exc).__name__}: {exc}", kind="structure")
    elif interval_route:
        try:
            lo, hi, okz, gpairs = {}, {}, True, []
            for t in topos:
                if regs[t] == "R1":
                    z = _cert_fraction(subs[t]["value"])
                    if pri[t] > 0 and z <= 0:
                        raise ValueError(f"leg {t} has non-positive exact evidence {z}")
                    lo[t] = hi[t] = z
                    # law F3: the log view of the leg's exact value under E(Z)
                    gpairs.append((f"per_topology[{t}].logZ", per[t].get("logZ"), _log_view(z), _E_log(z)))
                else:
                    enc = subs[t]["enclosure"]
                    raw = _cert_fraction(enc["Z_lo"]); hi[t] = _cert_fraction(enc["Z_hi"])
                    # the same law as the producer: a one-sided leg (flagged, labelled,
                    # or non-positive lower endpoint) contributes NO certified lower endpoint
                    one = (raw <= 0) or bool(subs[t].get("one_sided")) or regs[t] == "R2-one-sided"
                    lo[t] = Fraction(0) if one else raw
                    # law F2: the midpoint of the leg's OWN bound log views (IEEE
                    # arithmetic on the same floats: exact)
                    gpairs.append((f"per_topology[{t}].logZ", per[t].get("logZ"), _leg_log_view(subs[t]), 0.0))
                okz &= (_cert_fraction(per[t]["Z_lo"]) == lo[t] and _cert_fraction(per[t]["Z_hi"]) == hi[t])
            okg, info_g = _fx_all(gpairs, F2_LAW)
            rep.add("per_topology Z_lo / Z_hi bound to the legs (enclosure endpoints; R1 legs as "
                    "exact points; one-sided legs contribute Z_lo = 0)", "pass" if okz else "fail", kind="value")
            rep.add("per_topology logZ bound to each leg's own view (interval midpoint, upper "
                    "endpoint when one-sided, ln Z for an R1 leg)", "pass" if okg else "fail", None if okg else info_g, kind="value")
            lo_t = sum((pri[t] * lo[t] for t in topos), Fraction(0)); hi_t = sum((pri[t] * hi[t] for t in topos), Fraction(0))
            ok_int = (_cert_fraction(summ["Z_total_lo"]) == lo_t and _cert_fraction(summ["Z_total_hi"]) == hi_t)
            rep.add("interval sum identity [Z_total_lo, Z_total_hi] == sum_T prior_T [Z_lo, Z_hi] "
                    "(exact endpoints from the legs)", "pass" if ok_int else "fail", kind="value")
            ln_lo = _log_view(lo_t) if lo_t > 0 else float("-inf")
            ln_hi = _log_view(hi_t)
            mid = 0.5 * (ln_lo + ln_hi) if ln_lo > float("-inf") else ln_hi
            # law F3 on the endpoint views (E(lo), E(hi)), law F2 on their midpoint
            e_lo = _E_log(lo_t) if lo_t > 0 else 0.0
            e_hi = _E_log(hi_t)
            okv, info_v = _fx_all([("ln_Z_total_hi", summ.get("ln_Z_total_hi"), ln_hi, e_hi),
                                   ("ln_Z_total_lo", summ.get("ln_Z_total_lo"), ln_lo, e_lo),
                                   ("ln_Z_total", summ.get("ln_Z_total"), mid, e_lo + e_hi + _E_ops(mid, ops=2))])
            rep.add("ln views (lo, hi, midpoint) consistent with the exact interval sum", "pass" if okv else "fail",
                    None if okv else info_v, kind="value")
            # the directed-rounding law of the summary's endpoint views (from _R2_DIRECTED_VIEWS_SINCE on)
            _dirt = ("summary float views DIRECTED: ln_Z_total_lo <= ln(Z_total_lo) and ln(Z_total_hi) <= ln_Z_total_hi, "
                     "decided exactly, so the float interval encloses what the exact interval sum encloses")
            if (_suite_version_tuple(cert.get("suite_version")) or (0, 0, 0)) >= _R2_DIRECTED_VIEWS_SINCE:
                try:
                    from .logview import encloses as _encl2
                    okd2 = _encl2(_cert_float_view("ln_Z_total_lo", summ.get("ln_Z_total_lo")) if lo_t > 0 else float("-inf"),
                                  _cert_float_view("ln_Z_total_hi", summ.get("ln_Z_total_hi")), lo_t, hi_t)
                except Exception as _exc2:
                    if _is_resource_exhaustion(_exc2):
                        raise
                    okd2 = False
                rep.add(_dirt, "pass" if okd2 else "fail", None if okd2 else {"verdict": "a view lies inside the exact endpoint"}, kind="value")
            else:
                rep.add(_dirt, "pass", "informational: an earlier certificate's libm views; the report's .interval is directed "
                        "from the exact endpoints regardless", kind="info", informational=True)
            pb = {}
            for t in topos:
                num_lo = pri[t] * lo[t]; den_lo = num_lo + sum((pri[s] * hi[s] for s in topos if s != t), Fraction(0))
                num_hi = pri[t] * hi[t]; den_hi = num_hi + sum((pri[s] * lo[s] for s in topos if s != t), Fraction(0))
                p_lo = (num_lo / den_lo) if den_lo > 0 else Fraction(0)
                p_hi = min((num_hi / den_hi) if den_hi > 0 else Fraction(1), Fraction(1))
                pb[t] = (p_lo, p_hi)
            okb = all(_cert_fraction(per[t]["posterior_bounds"]["lo"]) == pb[t][0] and _cert_fraction(per[t]["posterior_bounds"]["hi"]) == pb[t][1] for t in topos)
            rep.add("sharp posterior bounds recomputed from the legs (never above 1)", "pass" if okb else "fail", kind="value")
            dom = [t for t in topos if all(pb[t][0] > pb[s][1] for s in topos if s != t)]
            win = dom[0] if dom else None
            rep.add("winner == the dominating topology (or None)", "pass" if summ.get("winner") == win else "fail", kind="value")
        except Exception as exc:
            if _is_resource_exhaustion(exc):
                raise          # the verifier's own exhaustion: named at the top level, never a value failure
            rep.add("interval sum / posterior bounds", "fail", f"{type(exc).__name__}: {exc}", kind="structure")
    else:
        try:
            # every leg's log view by the producer's ONE rule from the leg's own
            # BOUND fields (R1 ln of the exact value; R2 the midpoint of its
            # certified log views; R3 the point, itself held to the re-run by
            # law F1 inside the leg) -- the verifier's own lnZ_T
            lz = {t: _leg_log_view(subs[t]) for t in topos}
            if any(v is None for v in lz.values()):
                raise ValueError("a leg's exact evidence is not positive: no log view exists")
            lenv = {t: _leg_log_view_env(subs[t]) for t in topos}
            # law F2: per_topology point / logZ are COPIES of the leg views (exact
            # for R3 / R2 legs, the log envelope for an R1 leg)
            okpt, info_pt = _fx_all([(f"per_topology[{t}].{f}", per[t].get(f), lz[t], lenv[t])
                                     for t in topos for f in ("point", "logZ")], F2_LAW)
            rep.add("per_topology point / logZ bound to the legs' own values", "pass" if okpt else "fail",
                    None if okpt else info_pt, kind="value")
            # law F2: ln Z_total and the posteriors recomputed by the verifier from
            # ITS lnZ_T with the producer's one arithmetic (evidence.float_route_sum)
            from .evidence import float_route_sum
            want, post = float_route_sum(lz, pri, topos)
            T = len(topos); m = max(lz.values()); lnS = want - m
            env_tot = sum(lenv.values()) + 8.0 * U_FLOAT * (abs(want) + abs(lnS) + T + 2)
            ok_f, info_f = _fx_compare("ln_Z_total", summ.get("ln_Z_total"), want, env_tot, F2_LAW)
            rep.add("float log-sum-exp identity recomputed from the legs", "pass" if ok_f else "fail", info_f, kind="value")
            okq, info_q = _float_route_posteriors_ok(per, summ, lz, pri, topos, lenv)
            rep.add("posteriors and their sum recomputed from the legs (sum == 1 within float)", "pass" if okq else "fail",
                    info_q, kind="value")
            win = first_mode(post)
            rep.add("winner == posterior mode (ties -> the first topology)", "pass" if summ.get("winner") == win else "fail", kind="value")
            _old_legs = _legs_outside_window({t: subs[t] for t in topos})
            if _old_legs:
                # the legs' grading is not this package's to read: ONE informational
                # row in place of the error-bound / disclosure rows (the legs'
                # window refusals are the failed rows, nothing beside them)
                _window_informational_row(rep, _old_legs, "per-topology and propagated error bounds and the error-bound disclosure")
                return
            errs, errs_h = _leg_errors_both({t: subs[t] for t in topos}, dataset)
            def _all_legs_match(e_):
                return all(_same_fig(per[t].get("error_nats"), e_[t]) for t in topos)
            okpe = _all_legs_match(errs)
            okpe_h = (not okpe) and errs_h is not None and _all_legs_match(errs_h)
            if okpe_h:
                errs = errs_h              # the certificate's convention, recognised by value: the propagated bound follows it
            rep.add("per_topology error bounds == each leg's own bound from the SHIPPED calibration "
                    "file (R3: largest graded budget <= run budget; R2: interval width, an earlier producer's half width recognised by value; R1: 0)",
                    "pass" if (okpe or okpe_h) else "fail", None if (okpe or okpe_h) else {"stored": {t: per[t].get("error_nats") for t in topos}, "live": errs}, kind="value")
            if okpe_h:
                rep.add("per_topology error bounds convention", "skipped", {"why": _HALF_WIDTH_NOTE}, kind="skip", informational=True)
            if any(e is None for e in errs.values()):
                want_err = None
            else:
                want_err = max(errs.values())
            stored = summ.get("error_nats")
            oke = _same_fig(stored, want_err)   # law F2: the max of the leg bounds, EXACT
            rep.add("propagated error bound == max leg bound from the shipped calibration files "
                    "(None exactly when a leg is ungraded: the verifier's error-bound row states which)",
                    "pass" if oke else "fail", None if oke else {"stored": stored, "recomputed": want_err}, kind="value")
            _error_bound_disclosure(rep, {t: subs[t] for t in topos}, summ.get("error_note"), "the topology posterior", notes=cert.get("notes"), dataset=dataset)
        except Exception as exc:
            if _is_resource_exhaustion(exc):
                raise          # the verifier's own exhaustion: named at the top level, never a value failure
            rep.add("float log-sum-exp / posteriors / error", "fail", f"{type(exc).__name__}: {exc}", kind="structure")


# the alphabet of the shipped saturated lane's ambient pattern simplex
# (lanes.saturated: K_ambient = 4^n_taxa over ACGT; the dataset's usable
# columns are ACGT columns, dataset._ACGT) -- a VERIFIER constant, never a
# certificate field
SATURATED_ALPHABET = tuple(sorted(_DS_ACGT))
assert len(SATURATED_ALPHABET) & (len(SATURATED_ALPHABET) - 1) == 0   # a power of two: the test below reads bits


def _is_alphabet_power(K, n):
    """K == |ACGT|^n decided WITHOUT building the power: the alphabet size is
    a power of two, so |ACGT|^n is the single bit 1 << (n * log2 |ACGT|) --
    read off K's own bit length and its single set bit (K is the
    certificate's own integer, its size the certificate's; n a taxon count
    the certificate declares, never an exponent the verifier raises to)."""
    if isinstance(K, bool) or not isinstance(K, int) or isinstance(n, bool) or not isinstance(n, int):
        return False
    if K <= 0 or n < 0 or (K & (K - 1)) != 0:
        return False
    return K.bit_length() == n * (len(SATURATED_ALPHABET).bit_length() - 1) + 1
# the saturated lane's exactness domain for the declared Dirichlet
# concentration (lanes.saturated.exact_saturated_evidence: integer >= 1)
SATURATED_ALPHA_MIN = 1
# the ONE ceiling on the declared Dirichlet concentration, read from the
# lane (lanes.saturated.ALPHA_MAX, the front door's own refusal): an alpha
# above it is refused by name in every mode BEFORE any rising product --
# the closed form's cost grows with the digit count of alpha, so alpha is a
# bounded model parameter, never a cost a certificate integer sets
from .lanes.saturated import ALPHA_MAX as SATURATED_ALPHA_MAX


def _verify_saturated(cert, dataset, recompute, rep, tag, want_reg,
                      want_conv):
    """A saturated-reference sub-certificate against its own closed form.

    Nothing the closed form depends on is READ from the certificate and
    trusted: with the dataset, n_taxa is the dataset's taxon count, the
    ambient K is |ACGT|^n_taxa (SATURATED_ALPHABET, a verifier constant),
    the observed K is the dataset's distinct-pattern count and N its site
    count -- every one recomputed here and the certificate's convention
    block BOUND to them (a reference re-emitted on another simplex, e.g. a
    four-taxon grade re-emitted at n_taxa=3 / K=64, fails by name); the
    declared Dirichlet alpha is a model parameter (like an R3 prior's Beta
    parameters), held to the lane's exactness domain and bound to the
    prior string the verifier recomputes from (alpha, K); Z is then
    recomputed at the VERIFIER's K and the bound alpha.  Without the
    dataset the binding is a NAMED skip (strict=True refuses it); with the
    dataset under recompute=False the closed-form recomputation is a named
    skip naming recompute=False as its cause."""
    from .lanes import saturated as lsat
    conv = cert.get("convention", {}) or {}
    okr = (cert.get("register") == want_reg
           and conv.get("name") == want_conv)
    rep.add(f"{tag}: register + convention name ({want_reg}, {want_conv})",
            "pass" if okr else "fail",
            None if okr else {"register": cert.get("register"),
                              "convention": conv.get("name")}, kind="value")
    try:
        Z = _frac(cert["value"])
    except Exception as e:
        if _is_resource_exhaustion(e):
            raise          # the verifier's own exhaustion: named at the top level, never a value failure
        rep.add(f"{tag}: value parses as an exact fraction", "fail",
                repr(e), kind="structure")
        return
    rep.add(f"{tag}: value parses as an exact fraction", "pass", kind="structure")
    lz = cert.get("logZ")
    # law F3: the log view of the exact value by the lane's one formula
    # (log_fraction), under its derived envelope E(Z)
    okl, info_l = (_fx_compare("logZ", lz, lsat.log_fraction(Z), _E_log(Z)) if Z > 0 else (False, {"why": "Z <= 0"}))
    rep.add(f"{tag}: logZ float view consistent with the exact value",
            "pass" if okl else "fail", None if okl else info_l, kind="value")
    # the per-site view is a DISPLAYED number: bound to logZ / N_used (the
    # dataset block's site count; the count itself is bound to the dataset
    # below) by law F2 -- the bound float divided by N, exact
    lps = cert.get("logZ_per_site")
    _nu = (cert.get("dataset") or {}).get("N_used") if isinstance(cert.get("dataset"), dict) else None
    try:
        okps = (okl and isinstance(_nu, int) and not isinstance(_nu, bool) and _nu > 0
                and _fx_compare("logZ_per_site", lps, _cert_float_view("logZ", lz) / _nu, 0.0, F2_LAW)[0])
    except (TypeError, ValueError, ZeroDivisionError, OverflowError):
        okps = False
    rep.add(f"{tag}: logZ_per_site == logZ / N_used (the displayed per-site view bound to the bound total and the site count)",
            "pass" if okps else "fail", None if okps else {"logZ_per_site": _text_view(lps, 24), "logZ": _text_view(lz, 24), "N_used": _int_view(_nu) if isinstance(_nu, int) else _text_view(_nu, 12)},
            kind="value")
    # ---- what the verifier computes from the dataset (None without one)
    counts = _grade_counts(dataset) if dataset is not None else None
    if dataset is not None and counts is None:
        rep.add(f"{tag}: raw pattern counts derived from the dataset", "fail",
                f"the dataset (kind {dataset.kind!r}) yields no raw pattern counts: no saturated "
                f"reference can have been produced on it (the producer refuses folded data by name)", kind="refusal")
        return
    ns = [int(n) for n in counts.values() if int(n)] if counts is not None else None
    N_v = sum(ns) if ns is not None else None
    K_obs_v = len(ns) if ns is not None else None
    n_taxa_v = dataset.n_taxa if dataset is not None else None
    # the leg's dataset block BOUND: EXACTLY {kind, N_used, K_observed}, the
    # kind the saturated lane writes for labelled pattern counts ('counts_raw'),
    # N_used == the dataset's site count and K_observed == its distinct-pattern
    # count (with the dataset; without it the SHAPE alone) -- an extra key, a
    # recoding sub-block, another kind or K_observed + 1 once rode the leg
    _dbs = cert.get("dataset")
    _shape_ok = (isinstance(_dbs, dict) and set(_dbs) == {"kind", "N_used", "K_observed"}
                 and _dbs.get("kind") in ("counts_raw", "counts_anonymous")
                 and isinstance(_dbs.get("N_used"), int) and not isinstance(_dbs.get("N_used"), bool)
                 and isinstance(_dbs.get("K_observed"), int) and not isinstance(_dbs.get("K_observed"), bool))
    if dataset is None:
        okdb_s, idb_s = _shape_ok, (None if _shape_ok else {"block": _bounded_view(_dbs), "why": "not EXACTLY {kind, N_used, K_observed} with the lane's kind"})
    else:
        okdb_s = (_shape_ok and _dbs.get("kind") == "counts_raw" and _dbs.get("N_used") == N_v and _dbs.get("K_observed") == K_obs_v)
        idb_s = None if okdb_s else {"block": _bounded_view(_dbs), "dataset": {"kind": "counts_raw", "N_used": N_v, "K_observed": K_obs_v}}
    rep.add(f"{tag}: the leg's dataset block is EXACTLY {{kind, N_used, K_observed}} == ('counts_raw', the dataset's site count, "
            f"its distinct-pattern count) -- the shape alone without the dataset", "pass" if okdb_s else "fail", idb_s, kind="value")
    # no early return: the convention-binding rows below run (and fail by name)
    # on the same planted block, so a leg reading them finds them performed
    K_amb_v = (len(SATURATED_ALPHABET) ** n_taxa_v) if n_taxa_v is not None else None
    alpha_v = None
    if want_conv == "sup":
        # the sup reference's binding to the dataset in EVERY mode where the
        # dataset is given (never only inside the closed-form step): the
        # dataset block's N_used is the site count and a recorded K_observed
        # the distinct-pattern count -- a sup leg with N_used doubled and the
        # per-site HEADLINE rebuilt once verified under recompute=False
        bind_sup = (f"{tag}: convention block BOUND to the dataset -- the dataset block's N_used == the site "
                    f"count and, when the convention records K_observed, K_observed == the dataset's "
                    f"distinct-pattern count (recomputed from the dataset in every mode where it is given, "
                    f"before any recompute=False return)")
        nu_rec = (cert.get("dataset") or {}).get("N_used")
        ko_rec = conv.get("K_observed")
        if dataset is None:
            rep.add(bind_sup, "skipped",
                    "UNVERIFIED without the dataset: N_used / K_observed are bound to the dataset's site and "
                    "pattern counts", kind="skip")
        else:
            okb = (nu_rec == N_v) and (ko_rec is None or ko_rec == K_obs_v)
            rep.add(bind_sup, "pass" if okb else "fail",
                    None if okb else {"N_used_recorded": _int_view(nu_rec), "K_observed_recorded": _int_view(ko_rec),
                                      "dataset": {"N": N_v, "K_observed": K_obs_v}}, kind="value")
            if not okb:
                return
    if want_conv != "sup":
        # self-consistency of the certificate's own K bookkeeping (no binding yet)
        try:
            n_taxa_c = _cert_int_field("convention.n_taxa", conv.get("n_taxa"))
            K_used_c, K_amb_c, K_obs_c = (_cert_int_field("convention.K_used", conv.get("K_used")),
                                          _cert_int_field("convention.K_ambient", conv.get("K_ambient")),
                                          _cert_int_field("convention.K_observed", conv.get("K_observed")))
            okk = ((K_used_c == K_obs_c) if want_conv == "observed" else
                   (K_used_c == K_amb_c and _is_alphabet_power(K_amb_c, n_taxa_c)))
            okk &= K_used_c >= K_obs_c >= 1 and n_taxa_c >= 1
        except (TypeError, ValueError):
            okk = False
        rep.add(f"{tag}: K bookkeeping self-consistent (K_used == K_ambient == |ACGT|^n_taxa "
                f"under 'ambient' -- the power READ off K_ambient's own bit length, never built at a taxon "
                f"count the certificate sets; K_used == K_observed under 'observed'; K_used >= K_observed)",
                "pass" if okk else "fail",
                None if okk else {k: _int_view(conv.get(k)) for k in
                                  ("K_used", "K_ambient", "K_observed", "n_taxa")}, kind="value")
        if not okk:
            return
        # the binding to the dataset: every quantity RECOMPUTED here
        bind_check = (f"{tag}: convention block BOUND to the dataset -- n_taxa == the dataset's taxon "
                      f"count, K_ambient == |ACGT|^n_taxa (the alphabet a verifier constant), "
                      f"K_observed == the dataset's distinct-pattern count, K_used the convention's K "
                      f"from those, N_used == the site count: all recomputed from the dataset, the "
                      f"certificate's values held to them (a reference re-emitted on another simplex "
                      f"fails here by name)")
        if dataset is None:
            rep.add(bind_check, "skipped",
                    "UNVERIFIED without the dataset: n_taxa / K_ambient / K_observed / N_used are "
                    "bound to the dataset's taxa and pattern counts", kind="skip")
            K_v = K_used_c
        else:
            K_v = K_amb_v if want_conv == "ambient" else K_obs_v
            labels_ok = all(len(lab) == n_taxa_v and set(lab) <= set(SATURATED_ALPHABET)
                            for lab in counts)
            okb = (n_taxa_c == n_taxa_v and K_amb_c == K_amb_v and K_obs_c == K_obs_v
                   and K_used_c == K_v and labels_ok
                   and (cert.get("dataset") or {}).get("N_used") == N_v)
            rep.add(bind_check, "pass" if okb else "fail",
                    None if okb else {"certificate": {k: conv.get(k) for k in
                                                      ("n_taxa", "K_ambient", "K_observed", "K_used")},
                                      "dataset": {"n_taxa": n_taxa_v, "K_ambient": K_amb_v,
                                                  "K_observed": K_obs_v, "K_used": K_v, "N": N_v},
                                      "N_used_recorded": (cert.get("dataset") or {}).get("N_used")}, kind="value")
            if not okb:
                return
        # alpha: the declared concentration through the ONE guarded integer
        # parser (the digit ceiling) and inside the lane's own ceiling
        # (SATURATED_ALPHA_MAX == lanes.saturated.ALPHA_MAX, the front door's),
        # refused by name in EVERY mode BEFORE any rising product; then the
        # prior string recomputed from (alpha, K) by the verifier
        alpha_raw = conv.get("alpha")
        info_a = None
        oka = isinstance(alpha_raw, int) and not isinstance(alpha_raw, bool)
        if oka:
            try:
                alpha_v = _cert_int_field("convention.alpha", alpha_raw)
                oka = alpha_v >= SATURATED_ALPHA_MIN
                if alpha_v > SATURATED_ALPHA_MAX:
                    oka, alpha_v = False, None
                    info_a = (f"convention.alpha (about {_int_digits(alpha_raw)} digits) exceeds the lane's ceiling "
                              f"SATURATED_ALPHA_MAX = lanes.saturated.ALPHA_MAX = {SATURATED_ALPHA_MAX} (the front door "
                              f"refuses above it): refused by name in every mode before any rising product; the "
                              f"integer is not printed")
            except ValueError as e:
                oka, alpha_v, info_a = False, None, str(e)[:200]
        if oka:
            want_prior = (f"Dirichlet(alpha={alpha_v}) symmetric on the "
                          f"(K-1)-simplex, K={K_v}")
            oka = cert.get("prior") == want_prior
        rep.add(f"{tag}: alpha is the declared Dirichlet concentration in the lane's exactness "
                f"domain (an integer >= {SATURATED_ALPHA_MIN} and at most SATURATED_ALPHA_MAX, through the "
                f"guarded integer parser BEFORE any rising product) and the prior string equals the one "
                f"the verifier recomputes from (alpha, K)",
                "pass" if oka else "fail",
                None if oka else (info_a or {"alpha": _int_view(alpha_raw), "prior": str(cert.get("prior"))[:80],
                                             "K": K_v}), kind="value")
        if not oka:
            return
    if dataset is None:
        rep.add(f"{tag}: closed-form recomputation from raw pattern "
                f"counts", "skipped",
                "needs the dataset (raw pattern counts)", kind="skip")
        return
    if recompute is False:
        rep.add(f"{tag}: closed-form recomputation from raw pattern "
                f"counts", "skipped",
                "recompute=False (the caller disabled every recompute; the dataset was given)", kind="skip")
        return
    if want_conv == "sup":
        num = 1
        for n in ns:
            num *= n ** n
        Z2 = Fraction(num, N_v ** N_v)
    else:
        # the VERIFIER's K (from the dataset) and the bound alpha
        K = K_amb_v if want_conv == "ambient" else K_obs_v
        num = 1
        for n in ns:
            num *= lsat.rising(alpha_v, n)
        Z2 = Fraction(num, lsat.rising(K * alpha_v, N_v))
    okc = (conv.get("K_observed") in (None, K_obs_v)
           and (cert.get("dataset") or {}).get("N_used") == N_v)
    okz = (Z2 == Z and str(Z2.numerator) == cert["value"]["num"]
           and str(Z2.denominator) == cert["value"]["den"])
    rep.add(f"{tag}: closed-form recomputation byte-identical at the verifier's "
            f"K and N (+ N/K_observed match the dataset)",
            "pass" if okz and okc else "fail",
            None if okz and okc else
            {"recomputed": f"{_int_view(Z2.numerator)}/{_int_view(Z2.denominator)}"[:120],
             "N": N_v, "K_observed": K_obs_v}, kind="value")


def _verify_gap(name, g, cm, sc, rep, leg_enclosure=None, vol=None):
    """One misspec-gap certificate against the two sub-certificates it
    claims to gap: register bookkeeping, the weaker-of-two law, and the
    gap arithmetic (Fraction recompute of the exact ratio when both sides
    are exact; float-view consistency otherwise).  ``leg_enclosure``: the
    (Z_lo, Z_hi) the verifier REPRODUCED for an R2 model leg (the stage-1
    re-run's own exact endpoints, from the leg's report) -- when given,
    the gap's model-side logZ is bound to THOSE, never to the
    certificate's copies; without it (the re-run did not run in this
    mode) to the leg's certified endpoints, and the row says which."""
    from .lanes import saturated as lsat
    model_reg, sat_reg = cm.get("register"), sc.get("register")
    ins = g.get("inputs", {}) or {}
    sat_in = ins.get("saturated", {}) or {}
    model_key = next((k for k in ins if k != "saturated"), None)
    mod_in = (ins.get(model_key) or {}) if model_key else {}

    okf = (mod_in.get("register") == model_reg
           and sat_in.get("register") == sat_reg)
    rep.add(f"gap '{name}': input registers match the embedded "
            f"sub-certificates", "pass" if okf else "fail",
            None if okf else {"inputs": {model_key:
                                         mod_in.get("register"),
                                         "saturated":
                                         sat_in.get("register")},
                              "sub_certs": [model_reg, sat_reg]}, kind="value")

    known = model_reg in _REG_ORDER and sat_reg in _REG_ORDER
    weaker = (_weakest_register(model_reg, sat_reg)
              if known else None)
    okw = known and g.get("register") == weaker
    rep.add(f"gap '{name}': weaker-of-two register law (gap register == "
            f"weaker(model, saturated); upgrades are tampering)",
            "pass" if okw else "fail",
            None if okw else {"gap": g.get("register"),
                              "model": model_reg, "saturated": sat_reg}, kind="value")

    # input logZ linkage back to the sub-certificates (SPEC 'The float
    # law'): the saturated input's logZ is a COPY of the reference's own
    # bound logZ (law F2, exact); the model input's logZ by register below
    try:
        ok_sat = _fx_compare("inputs.saturated.logZ", sat_in.get("logZ"),
                             _cert_float_view("saturated logZ", sc.get("logZ")), 0.0, F2_LAW)[0]
    except ValueError:
        ok_sat = False
    info_mod = None
    from .evidence import _lnfrac as _lnvol
    if vol is None:
        # the model leg's prior mass did not resolve from its lane (the
        # normalisation row above failed by name): no model-side binding runs
        # on an unbound mass
        ok_mod = False
        info_mod = {"model_register": model_reg, "why": "the model leg's prior mass is not bound to its lane (the "
                                                      "prior-normalisation row names why): the gap's model side is not bound"}
    elif model_reg == "R1" and isinstance(cm.get("value"), dict):
        try:
            # law F3: the log view of the model leg's PROPER-PRIOR exact value Z / mass under E(Z / mass)
            _zm = _frac(cm["value"]) / vol
            ok_mod, info_mod = _fx_compare("inputs.model.logZ", mod_in.get("logZ"), lsat.log_fraction(_zm), _E_log(_zm))
        except Exception as _exc:
            if _is_resource_exhaustion(_exc):
                raise          # the verifier's own exhaustion: named at the top level, never a value failure
            ok_mod = False
    elif model_reg == "R3" and "point" in cm:
        # law F2: the R3 leg's point minus ln mass in the producer's one
        # arithmetic (evidence._lnfrac; exact for mass 1 where ln 1 = 0.0, the
        # log view's envelope E(mass) plus one subtraction otherwise)
        try:
            _pt = _cert_float_view("point", cm.get("point"))
            _wm = _pt - _lnvol(vol)
            _env = 0.0 if vol == 1 else (_E_log(vol) + _E_ops(_wm, _pt, ops=1))
            ok_mod, info_mod = _fx_compare("inputs.model.logZ", mod_in.get("logZ"), _wm, _env, F2_LAW)
        except ValueError as _exc:
            ok_mod, info_mod = False, {"refused": str(_exc)[:120]}
    elif model_reg in ("R2", "R2-one-sided") and isinstance(cm.get("enclosure"), dict):
        # an R2 model leg: the gap's model-side logZ is BOUND to the leg's
        # own certified endpoints, recomputed here from the exact Z_lo /
        # Z_hi (the leg's verifier holds those to the dataset / the lane's
        # re-run) by the producer's ONE rule (grade_model reads
        # EvidenceReport.value: the midpoint 0.5 (ln Z_lo + ln Z_hi) of a
        # two-sided enclosure, ln Z_hi of a one-sided one) -- never a
        # presence test on the gap's own field
        try:
            if leg_enclosure is not None:
                _zlo, _zhi = leg_enclosure
                _src = "the leg's enclosure REPRODUCED by the verifier (the stage-1 re-run's own exact endpoints)"
            else:
                _enc = cm["enclosure"]
                _zlo, _zhi = _frac(_enc["Z_lo"]), _frac(_enc["Z_hi"])
                _src = ("the leg's certified endpoints (the re-run did not run: recompute=False, a host without "
                        "python-flint, or a leg beyond its envelope under 'auto' -- the leg's own containment / "
                        "named skip stands)")
            # law F2: the producer's rule IN ITS OWN ARITHMETIC -- the midpoint
            # of the leg's bound log float views (exact) -- and law F3: those
            # views the log views of the exact endpoints named (the leg's
            # REPRODUCED endpoints where the re-run ran), each under E
            _enc_c = cm["enclosure"]
            _lo_f = _cert_float_view("logZ_lo_float", _enc_c.get("logZ_lo_float"))
            _hi_f = _cert_float_view("logZ_hi_float", _enc_c.get("logZ_hi_float"))
            _vw = 0.5 * (_lo_f + _hi_f) if _lo_f > float("-inf") else _hi_f
            want_mod = _vw - _lnvol(vol)                 # every R2 lane's prior is proper: ln 1 = 0.0, exact
            _env2 = 0.0 if vol == 1 else (_E_log(vol) + _E_ops(want_mod, _vw, ops=1))
            ok_mod, info_mod = _fx_compare("inputs.model.logZ", mod_in.get("logZ"), want_mod, _env2, F2_LAW)
            if ok_mod:
                ok_mod, info_mod = _fx_all([("logZ_hi_float", _hi_f, lsat.log_fraction(_zhi), _E_log(_zhi)),
                                            ("logZ_lo_float", _lo_f, (lsat.log_fraction(_zlo) if _zlo > 0 else float("-inf")),
                                             (_E_log(_zlo) if _zlo > 0 else 0.0))])
            if not ok_mod:
                info_mod.update({"model_register": model_reg, "endpoints": _src,
                                 "rule": "0.5 (ln Z_lo + ln Z_hi) when Z_lo > 0, else ln Z_hi"})
        except Exception as _exc:
            if _is_resource_exhaustion(_exc):
                raise          # the verifier's own exhaustion: named at the top level, never a value failure
            ok_mod = False
            info_mod = {"model_register": model_reg, "error": f"{type(_exc).__name__}: {_exc}"[:120]}
    else:
        # no binding rule for this register: a FAILURE by name, never a
        # presence test (an R2 leg's gap once rested on 'is not None')
        ok_mod = False
        info_mod = {"model_register": model_reg,
                    "why": "the gap's model-side logZ has no binding rule for this register / leg "
                           "shape (R1 needs an exact value, R3 a point, R2 / R2-one-sided an "
                           "enclosure): not bound, refused by name"}
    rep.add(f"gap '{name}': input logZ values trace to the sub-certificates (saturated: the "
            f"reference's logZ; model: the PROPER-PRIOR view -- R1 the ln of the exact value over the "
            f"lane's prior mass, R3 the point minus ln mass, R2 / R2-one-sided the producer's midpoint / "
            f"upper-endpoint rule recomputed from the leg's exact endpoints (the endpoints the verifier "
            f"REPRODUCED where the stage-1 re-run ran, the certified ones otherwise) minus ln mass; the "
            f"mass the one the normalisation row bound to the leg's lane; any other register fails by name)",
            "pass" if ok_sat and ok_mod else "fail",
            None if (ok_sat and ok_mod) else {"saturated_bound": ok_sat, "model_bound": ok_mod,
                                              **(info_mod if not ok_mod else {})}, kind="value")

    # exact-ratio law + gap arithmetic
    ratio = g.get("exact_ratio_sat_over_model")
    has_exact_model = (model_reg == "R1"
                       and isinstance(cm.get("value"), dict))
    ok_flag = (bool(mod_in.get("exact")) == has_exact_model
               and sat_in.get("exact") is True)
    rep.add(f"gap '{name}': exactness flags match the sub-certificates",
            "pass" if ok_flag else "fail", kind="value")
    N = g.get("N")
    if ratio is not None:
        if not has_exact_model:
            rep.add(f"gap '{name}': exact ratio recheck", "fail",
                    f"exact ratio claimed but the model sub-certificate "
                    f"is {model_reg} without an exact value (weaker-of-"
                    f"two law: the ratio must be withheld)", kind="value")
            return
        if vol is None:
            rep.add(f"gap '{name}': exact ratio Z_sat/Z_model recomputed in "
                    f"Fraction arithmetic from the sub-certificates' own "
                    f"num/den (byte-identical; Z_model the proper-prior evidence, the leg's value over its lane's "
                    f"prior mass)", "fail", "the model leg's prior mass is not bound to its lane (the prior-normalisation "
                    "row names why): no exact ratio is recomputed on an unbound mass", kind="value")
            return
        try:
            # the PROPER-PRIOR ratio Z_sat / (Z_model / mass) = Z_sat * mass / Z_model, exact
            want = _frac(sc["value"]) * vol / _frac(cm["value"])
            okr = (_frac(ratio) == want
                   and ratio["num"] == str(want.numerator)
                   and ratio["den"] == str(want.denominator))
        except Exception as e:
            if _is_resource_exhaustion(e):
                raise          # the verifier's own exhaustion: named at the top level, never a value failure
            rep.add(f"gap '{name}': exact ratio recheck (Fraction "
                    f"recompute)", "fail", repr(e), kind="structure")
            return
        rep.add(f"gap '{name}': exact ratio Z_sat/Z_model recomputed in "
                f"Fraction arithmetic from the sub-certificates' own "
                f"num/den (byte-identical; Z_model the proper-prior evidence, the leg's value over its lane's "
                f"prior mass)", "pass" if okr else "fail", kind="value")
        # law F3: the gap is the log view of the exact ratio, under E(ratio)
        okg, info_g = (_fx_compare("gap_nats", g.get("gap_nats"), lsat.log_fraction(want), _E_log(want))
                       if (okr and want > 0) else (False, None))
        rep.add(f"gap '{name}': gap_nats is a consistent float VIEW of "
                f"the exact ratio", "pass" if okg else "fail", None if okg else info_g, kind="value")
    else:
        okwh = not has_exact_model
        rep.add(f"gap '{name}': exact-ratio-withheld law (ratio absent "
                f"only when an input is float-class)",
                "pass" if okwh else "fail",
                None if okwh else "both inputs exact but ratio withheld", kind="value")
        # law F2: the gap is the DIFFERENCE of the two bound input floats
        # (IEEE subtraction: exact)
        try:
            okg, info_g = _fx_compare("gap_nats", g.get("gap_nats"),
                                      _cert_float_view("inputs.saturated.logZ", sat_in.get("logZ"))
                                      - _cert_float_view("inputs.model.logZ", mod_in.get("logZ")), 0.0, F2_LAW)
        except ValueError as _exc:
            okg, info_g = False, {"refused": str(_exc)[:120]}
        rep.add(f"gap '{name}': gap_nats == logZ_saturated - logZ_model "
                f"(float path)", "pass" if okg else "fail", None if okg else info_g, kind="value")
    try:
        # law F2: the per-site view is the bound gap divided by N (exact)
        okn = (isinstance(N, int) and not isinstance(N, bool) and N > 0
               and _fx_compare("gap_nats_per_site", g.get("gap_nats_per_site"),
                               _cert_float_view("gap_nats", g.get("gap_nats")) / N, 0.0, F2_LAW)[0]
               and sc.get("dataset", {}).get("N_used") == N)
    except (ValueError, TypeError, ZeroDivisionError):
        okn = False
    rep.add(f"gap '{name}': per-site view (gap_nats / N, N from the "
            f"saturated sub-certificate)", "pass" if okn else "fail", kind="value")


def _verify_grade(cert, dataset, recompute, rep, strict=False):
    """Compound (kind='model-grade') certificates from px.grade_model.
    See the module docstring; tamper-gated in validate.py V9."""
    subs = cert.get("sub_certificates", {}) or {}
    meter = cert.get("meter", {}) or {}
    gaps = meter.get("gaps", {}) or {}
    ok_struct = (all(isinstance(subs.get(k), dict) for k in _GRADE_SUBS)
                 and all(isinstance(gaps.get(n), dict)
                         for n, _, _ in _GRADE_GAPS))
    rep.add("compound structure (model + three saturated sub-certificates,"
            " meter with sup/ambient/observed gap certificates)",
            "pass" if ok_struct else "fail", kind="structure")
    if not ok_struct:
        return
    cm = subs["model"]
    nested = [k for k in _GRADE_SUBS if isinstance(subs.get(k), dict)
              and ("kind" in subs[k] or "sub_certificates" in subs[k])]
    rep.add("sub-certificates are register certificates, never compounds (no nesting)",
            "pass" if not nested else "fail", nested or None, kind="structure")
    if nested:
        return

    _srep = _leg_report(rep, f"model sub-certificate ({cm.get('register')}, {str(cm.get('model'))[:40]})",
                        cm, dataset, recompute, strict)
    # the ONE ungraded law for compounds: the grade's gaps are headlines read
    # off the model leg (N x (gap_A - gap_B) of two grades IS the log Bayes
    # factor a model comparison of the same legs prints), so a grade whose
    # model leg is an UNGRADED R3 estimate is refused under strict=True exactly
    # as the model comparison is; a graded estimate leg is admitted
    _strict_refuse_ungraded(rep, {"model": cm}, strict, "a model grade's gap (the misspecification meter's headline)",
                            dataset=dataset)
    if cm.get("register") in ("R2", "R2-one-sided"):
        # the graded-leg precision floor (router.R2_PREC_BITS_MIN, the ONE
        # constant the grade front door shares): a lower precision widens an
        # honest enclosure and moves the point HEADLINE inside the leg's own
        # width -- refused by name by grade_model and here
        from .router import R2_PREC_BITS_MIN
        pb = cm.get("prec_bits")
        okp = isinstance(pb, int) and not isinstance(pb, bool) and pb >= R2_PREC_BITS_MIN
        rep.add("graded R2 model leg at or above the graded-leg precision floor (router.R2_PREC_BITS_MIN, the ONE "
                "constant the grade front door shares: an honest enclosure at a lower precision is wider and the "
                "grade's point HEADLINE moves inside the leg's own width; refused by name by grade_model and here)",
                "pass" if okp else "fail", None if okp else {"prec_bits": pb, "floor": R2_PREC_BITS_MIN}, kind="value")
    # the model leg's enclosure as the verifier REPRODUCED it (the stage-1
    # re-run's exact endpoints, on the leg's report): the gaps bind to these
    _renc = _srep.get("reproduced_enclosure") if isinstance(_srep, dict) else None
    try:
        _leg_enc = (_frac(_renc["Z_lo"]), _frac(_renc["Z_hi"])) if _renc else None
    except Exception as _exc:
        if _is_resource_exhaustion(_exc):
            raise          # the verifier's own exhaustion: named at the top level, never a value failure
        _leg_enc = None

    _bind_dataset_block(cert, dataset, rep)
    for name, tag, want_reg in _GRADE_GAPS:
        _verify_saturated(subs[tag], dataset, recompute, rep, tag,
                          want_reg, name)

    shas = {cert.get("dataset_sha256")}
    shas.update(subs[k].get("dataset_sha256") for k in _GRADE_SUBS)
    shas.update(gaps[n].get("dataset_sha256") for n, _, _ in _GRADE_GAPS)
    okd = len(shas) == 1 and None not in shas
    rep.add("dataset_sha256 linkage identical across the compound, all "
            "four sub-certificates, and all three gap certificates",
            "pass" if okd else "fail",
            None if okd else sorted(str(s)[:12] for s in shas), kind="value")
    # ONE row set across the model leg and the three saturated references
    # (taxa, dataset_sha256, N_used), and NO recoded leg: the ceilings are
    # likelihood suprema / Dirichlet references of the rows AS SUPPLIED, a
    # JC-SR4 leg's evidence is about the SR4-recoded rows -- the theorem
    # Z_M <= prod (n_k/N)^{n_k} holds on one row set only (a recoded model
    # graded against raw ceilings once printed a NEGATIVE theorem-grade gap)
    _sat_legs = [(k, dict(subs[k], taxa=subs[k].get("taxa") if subs[k].get("taxa") is not None else cm.get("taxa")))
                 for k in _GRADE_SUBS if k != "model"]
    _bind_one_rowset(rep, cert, [("model", cm)] + _sat_legs, allow_recoded=False)

    # the compound's OWN top-level labels bound to the model leg (the
    # topology-sum compound binds the same three): cert.model is the model
    # leg's model in the lane's own frame, cert.topology the leg's split
    # and cert.taxa the leg's taxa in order (every reference leg naming taxa
    # names the same) -- a reader of cert.model / cert.topology was once
    # misled while every number stayed honest
    want_model = f"{cm.get('model')} vs saturated ceiling (misspecification meter)"
    taxa_legs = [subs[k].get("taxa") for k in _GRADE_SUBS if subs[k].get("taxa") is not None]
    okl = (cert.get("model") == want_model and cert.get("topology") == cm.get("topology")
           and isinstance(cert.get("taxa"), list) and all(t == cert.get("taxa") for t in taxa_legs)
           and cm.get("taxa") is not None)
    rep.add("compound labels bound to the model leg: cert.model == '<the model leg's model> vs saturated ceiling "
            "(misspecification meter)', cert.topology == the model leg's topology and cert.taxa == the model leg's "
            "taxa (in order; every sub-certificate naming taxa names the same) -- the top-level model / topology / "
            "taxa a reader sees are read off the legs, never free text",
            "pass" if okl else "fail",
            None if okl else {"model": str(cert.get("model"))[:70], "want_model": want_model[:70],
                              "topology": _text_view(cert.get("topology"), 24), "leg_topology": _text_view(cm.get("topology"), 24),
                              "taxa": cert.get("taxa"), "leg_taxa": taxa_legs[:1]}, kind="value")
    conv = meter.get("declared_convention")
    alpha = meter.get("alpha")
    info_c = None
    try:
        # meter.alpha an int (never a bool or a float) through the guarded
        # integer parser and inside the lane's ceiling
        okc = isinstance(alpha, int) and not isinstance(alpha, bool)
        if okc:
            okc = SATURATED_ALPHA_MIN <= _cert_int_field("meter.alpha", alpha) <= SATURATED_ALPHA_MAX
    except ValueError as e:
        okc, info_c = False, str(e)[:160]
    okc = (okc and conv in ("ambient", "observed")
           and subs["saturated_ambient"].get("convention", {})
           .get("alpha") == alpha
           and subs["saturated_observed"].get("convention", {})
           .get("alpha") == alpha)
    rep.add("meter convention fields (declared_convention in {ambient, "
            "observed}; alpha an integer inside the lane's ceiling, consistent with both Bayesian "
            "sub-certificates)", "pass" if okc else "fail",
            None if okc else (info_c or {"declared_convention": conv,
                                         "alpha": _int_view(alpha)}), kind="value")
    # the compound's OWN top-level prior block (the per-model labels a
    # reader of cert.prior sees) is bound to the legs it summarizes: the
    # 'model' entry equals the model sub-certificate's prior, the
    # 'saturated' entry equals the ambient reference's prior string AND the
    # string the verifier recomputes from meter.alpha and the ambient K
    # the reference itself records -- a compound re-emitted at another
    # alpha with the top-level block left behind fails here by name (the
    # topology-sum compound binds its prior the same way)
    pr = cert.get("prior")
    pr = pr if isinstance(pr, dict) else {}
    amb = subs["saturated_ambient"]
    amb_conv = amb.get("convention") if isinstance(amb.get("convention"), dict) else {}
    try:
        want_sat = (f"Dirichlet(alpha={_cert_int(alpha)}) symmetric on the (K-1)-simplex, "
                    f"K={_cert_int(amb_conv.get('K_used'))}") if okc else None
    except (TypeError, ValueError):
        want_sat = None
    okp = (set(pr) == {"model", "saturated"} and pr.get("model") == cm.get("prior")
           and want_sat is not None and pr.get("saturated") == amb.get("prior") == want_sat)
    rep.add("compound prior block bound to the legs: prior.model == the model sub-certificate's prior and "
            "prior.saturated == the ambient reference's prior == the Dirichlet string recomputed from "
            "meter.alpha and the ambient K (a compound re-emitted at another alpha with its top-level "
            "block left behind, or a relabelled prior.model, fails here by name)",
            "pass" if okp else "fail",
            None if okp else {"prior": {k: str(v)[:70] for k, v in pr.items()} if pr else pr,
                              "model_leg_prior": str(cm.get("prior"))[:70],
                              "ambient_leg_prior": str(amb.get("prior"))[:70],
                              "recomputed_saturated": want_sat}, kind="value")

    # ---- the prior normalisation: the model leg's pinned prior MASS resolved
    # by the leg's LANE IDENTITY (_leg_prior_volume: the verifier's exact-label
    # resolvers off the sha-resolved engine identity, through the shared table
    # bound.lane_prior_volume -- never a free-text lookup), the meter's
    # block held to it (the exact mass byte for byte, its log view under law
    # F3), and the RESOLVED mass -- never the block's copy -- divided out of
    # the model side of every gap below
    from .evidence import GRADE_NORMALISATION_LAW as _GNL, _lnfrac as _lnv
    pn = meter.get("prior_normalisation") if isinstance(meter.get("prior_normalisation"), dict) else None
    vol_g, info_n = None, None
    try:
        vol_want = _leg_prior_volume(cm)
        okn = (pn is not None and set(pn) == {"model_prior_volume", "ln_model_prior_volume", "law"}
               and _frac(pn["model_prior_volume"]) == vol_want
               and pn["model_prior_volume"] == {"num": str(vol_want.numerator), "den": str(vol_want.denominator)}
               and _fx_compare("ln_model_prior_volume", pn.get("ln_model_prior_volume"), _lnv(vol_want),
                               (0.0 if vol_want == 1 else _E_log(vol_want)))[0]
               and pn.get("law") == _GNL)
        if okn:
            vol_g = vol_want
        else:
            info_n = {"block": (_bounded_view({k: (v if k != "law" else str(v)[:40]) for k, v in pn.items()}) if pn else None),
                      "resolved_mass": f"{vol_want.numerator}/{vol_want.denominator}",
                      "why": ("meter.prior_normalisation absent: a grade whose gaps carry the model's UNNORMALISED prior "
                              "mass (the form this release no longer writes) -- re-grade the report" if pn is None else
                              "the block's mass / log view / law text is not the one the model leg's lane resolves to")}
    except Exception as _exc:
        if _is_resource_exhaustion(_exc):
            raise          # the verifier's own exhaustion: named at the top level, never a value failure
        okn, info_n = False, f"{type(_exc).__name__}: {_exc}"[:140]
    rep.add("prior normalisation bound: meter.prior_normalisation.model_prior_volume == the total mass of the model "
            "leg's pinned prior BY THE LEG'S LANE IDENTITY (the verifier's exact-label resolvers off the sha-resolved "
            "engine identity, through the ONE volume rule bound.lane_prior_volume: K2P D-mech (2/3)^5, K3ST "
            "D-phys (1/4)^5, every other lane 1 -- never a free-text lookup), its log view under law F3, the law text "
            "the producer's one statement; every gap below divides the RESOLVED mass out of the model's evidence, so "
            "the headline is a proper-prior misspecification gap (a grade without the block carried the unnormalised "
            "mass and is refused by name)", "pass" if okn else "fail", info_n, kind="value")

    for name, tag, _ in _GRADE_GAPS:
        _verify_gap(name, gaps[name], cm, subs[tag], rep, leg_enclosure=_leg_enc, vol=vol_g)

    # the SIGN of the theorem-grade HEADLINE: Z_M <= prod_k (n_k/N)^{n_k} for
    # EVERY i.i.d.-site model and prior on one row set, so the sup gap
    # ln Z_sup - ln Z_M is >= 0 -- exactly (the recomputed ratio Z_sup/Z_M
    # >= 1) when both legs are exact, and on the bound float gap otherwise
    # (an R2 leg's midpoint or an R3 estimate above the ceiling contradicts
    # the headline's own theorem-grade label: refused, not printed)
    _gs = gaps["sup"]
    _ratio = _gs.get("exact_ratio_sat_over_model")
    try:
        if isinstance(_ratio, dict):
            _oksign = _frac(_ratio) >= 1
            _sign_info = {"exact_ratio_sat_over_model_ge_1": _oksign}
        else:
            _gv = _cert_float_view("gap_nats", _gs.get("gap_nats"))
            _oksign = _gv >= 0.0
            _sign_info = {"gap_nats": _gv}
    except (TypeError, ValueError) as _exc:
        _oksign, _sign_info = False, {"why": str(_exc)[:120]}
    rep.add("theorem-grade HEADLINE sign: the sup ceiling gap ln Z_sup - ln Z_M >= 0 (Z_M <= prod_k (n_k/N)^n_k "
            "holds for every i.i.d.-site model on ONE row set; the exact ratio Z_sup/Z_M >= 1 when both legs are "
            "exact, the bound float gap otherwise) -- a NEGATIVE headline is refused by name, never certified",
            "pass" if _oksign else "fail", None if _oksign else _sign_info, kind="value")

    ok_claim = cert.get("register") == gaps["sup"].get("register")
    rep.add("compound claim register equals the sup (HEADLINE) gap "
            "register (no upgrades)", "pass" if ok_claim else "fail",
            None if ok_claim else {"claim": _text_view(cert.get("register"), 24),
                                   "sup_gap": _text_view(gaps["sup"].get("register"), 24)}, kind="value")

    okh = (meter.get("gap_sup_nats_per_site_HEADLINE")
           == gaps["sup"].get("gap_nats_per_site")
           and meter.get("gap_bayes_ambient_nats_per_site")
           == gaps["ambient"].get("gap_nats_per_site")
           and meter.get("gap_bayes_observed_nats_per_site")
           == gaps["observed"].get("gap_nats_per_site"))
    rep.add("meter summary floats mirror the gap certificates (HEADLINE "
            "+ both conventions)", "pass" if okh else "fail", kind="value")


# ------------------------------------------------ J5 adequacy kinds ----
#
# px.check_adequacy and px.prior_predictive embed evidence DIGESTS
# (register, exact value, logZ view, denominator bound, engine id), not
# full certificates.  A digest is verified by binding every field it
# carries to the register and engine it names -- the exact value parses
# and is positive, the logZ is its float view, the engine sha256 is the
# pinned R1 engine's (the pin authority on this install) in the mode the
# model family names, and the denominator bound is rechecked from first
# principles on the digest's own num/den at its own site count -- and,
# when the certificate names a dataset that is given (or defines its own
# one-site data, as the prior predictive does), by RECOMPUTING the
# summarized evidence through a fresh engine call, byte-identical.

# Auto-recompute ceilings for the exact adequacy route (1 + n_classes
# fresh engine calls): the JC fold15 route costs 16 gate-mode evidences
# whose cost grows with the mixed-site count m; the K2P d4-orbit36 route
# costs 37 pair-mode evidences whose cost grows with N.  The ceilings are
# declared constants (the walls behind them are recorded in the validation
# report of gate V31, not here); above them the recompute is skipped BY
# NAME unless recompute=True forces it.
RECOMPUTE_ADEQUACY_JC_M_MAX = 4
RECOMPUTE_ADEQUACY_K2P_N_MAX = 4
# the labeled R3 adequacy route (one importance-sampling pass from the
# declared prior, re-run up to this budget by default): ONE reproduction
# ceiling for both R3 reproductions -- the same number as the R3 point's
# (RECOMPUTE_BUDGET_MAX, named in GUIDE), so every budget the adequacy note's
# own remedy ('raise the budget') leads to reproduces under the default mode up
# to it; above it the by-design failure by name the R3 point has (recompute=True
# reproduces at full cost)
RECOMPUTE_ADEQUACY_BUDGET_MAX = RECOMPUTE_BUDGET_MAX

_ADEQ_SYSTEM_OF_FAMILY = {"JC": "fold15", "K2P": "d4-orbit36"}


def _adequacy_system(family):
    from .lanes import adequacy as lad
    return lad._jc_class_system() if family == "JC" else lad._k2p_class_system()


def _digest_battery(digests, family, domain, n_of, rep, tag):
    """Bind every evidence digest to the register and engine it names.
    ``n_of(key)`` is the site count the digest's bound is rechecked at.
    Three aggregated checks; returns ({key: Fraction} for the digests
    that parsed, all_ok)."""
    from .lanes import adequacy as lad
    from .lanes import r1 as l1
    from .lanes._pins import pin_sha256
    bad_reg, bad_val, bad_eng, bad_bound, values = [], [], [], [], {}
    refused, superseded_d = {}, {}
    try:
        pinned = pin_sha256("r1_engine")
    except Exception as _exc:                                   # pragma: no cover
        if _is_resource_exhaustion(_exc):
            raise          # the verifier's own exhaustion: named at the top level, never a value failure
        pinned = None
    seen = {}
    for key, dg in digests.items():
        if not isinstance(dg, dict) or dg.get("register") != "R1":
            bad_reg.append(key)
            continue
        try:
            Z = _frac(dg["value"])
            # law F3: the digest's logZ the log view of its exact value under E(Z)
            # (the type law inside: a JSON real, never a string)
            want = lad.log_fraction(Z) if Z > 0 else None
            okv_ = want is not None and _fx_compare(f"{key}.logZ", dg.get("logZ"), want, _E_log(Z))[0]
        except Exception as _exc:
            if _is_resource_exhaustion(_exc):
                raise          # the verifier's own exhaustion: named at the top level, never a value failure
            bad_val.append(key)
            continue
        if not okv_:
            bad_val.append(key)
            continue
        values[key] = Z
        eng = dg.get("engine")
        eng = eng if isinstance(eng, dict) else {}
        mode = str(eng.get("mode", ""))
        if family == "JC":
            mode_ok = "gate" in mode and "JC69 evaluator" in mode
        else:
            mode_ok = "pair" in mode and f"domain {domain}" in mode
        k = (eng.get("path"), eng.get("sha256"))
        if k not in seen:
            # the digest's recorded engine sha is the pinned R1 engine's current
            # authority or an accepted prior pin of it (PIN_HISTORY); the local
            # pinned file is held to the CURRENT authority (pinned)
            ok_sha, sup_d = _pin_sha_ok("r1_engine", eng.get("sha256"))
            local = _local_path(eng.get("path"), pinned)
            seen[k] = (bool(local) and os.path.isfile(local)
                       and pinned is not None and file_sha256(local) == pinned
                       and ok_sha
                       and str(eng.get("lane", "")).endswith("engine.py"))
            if sup_d:
                superseded_d[key] = sup_d
        if not (mode_ok and seen[k]):
            bad_eng.append(key)
        n_site = int(n_of(key))
        lane_b = "gate" if family == "JC" else "pair"
        ok_env, why_env = _r1_bound_envelope(lane_b, n_site, domain=(domain if family == "K2P" else None))
        if not ok_env:
            # the digest's own site count lies outside the lane's ONE
            # front-door ceiling: no shipped route emitted it, and the bound
            # is NOT built at a site count the certificate sets
            bad_bound.append(key)
            refused[key] = why_env[:120]
            continue
        desc, okb = l1.bound_check(Z, n_site, lane_b,
                                   domain=(domain if family == "K2P" else None))
        db = dg.get("denominator_bound")
        db = db if isinstance(db, dict) else {}
        if not (okb and db.get("divides") is True and db.get("bound") == desc):
            bad_bound.append(key)
    rep.add(f"{tag}: every evidence digest is an R1 digest whose exact value parses, is "
            f"positive, and whose logZ is its float view",
            "pass" if not (bad_reg or bad_val) else "fail",
            None if not (bad_reg or bad_val) else {"register": bad_reg[:3], "value": bad_val[:3]}, kind="value")
    rep.add(f"{tag}: every digest's engine is the pinned R1 engine (sha256 == the pin authority "
            f"on this install or an accepted prior pin of it) in the mode the model family names (JC -> gate / JC69 "
            f"evaluator; K2P -> pair in that domain)",
            "pass" if not bad_eng else "fail",
            (bad_eng[:3] or None) if bad_eng else (next(iter(superseded_d.values())) if superseded_d else None), kind="value")
    rep.add(f"{tag}: denominator-bound recheck from first principles on every digest's own "
            f"num/den at its own site count -- built only inside the lane's ONE front-door ceiling "
            f"(router.JC_CPU_N_MAX for the gate lane, router.K2P_PAIR_N_MAX for the pair lane; a digest "
            f"whose site count lies beyond it is refused by name, the bound never built at a site count the "
            f"certificate sets); the displayed bound string bound to it",
            "pass" if not bad_bound else "fail",
            None if not bad_bound else {"digests": bad_bound[:3], "refused_by_ceiling": dict(list(refused.items())[:3]) or None}, kind="value")
    return values, not (bad_reg or bad_val or bad_eng or bad_bound)


def _real_number(x):
    """A real number in the certificate sense: int, float, Fraction or a
    numpy scalar -- never a bool (True == 1.0 in Python), never a string
    (float('inf') would parse it), never None."""
    import numbers
    return isinstance(x, numbers.Real) and not isinstance(x, bool)


def _is_inf_view(x):
    """An INFINITE error view exactly: the string 'inf' the producers write
    (certs.INF_POS -- the one certificate spelling of +infinity) or a legacy
    real +infinity; a finite number, 1e308, -inf, a bool, None or any other
    string is not."""
    if isinstance(x, str):
        return x in ("inf", "+inf")
    return _real_number(x) and float(x) == float("inf")


def _same_float(a, b):
    """EXACT agreement of two real numbers as floats (tolerance 0): the
    comparison of a bit-deterministic re-run -- the R3 point, the R3
    adequacy pass's predictives / MC errors / ESS -- with the recorded
    value.  A non-number (bool, str, None, a mapping) never agrees; nan
    never agrees; inf agrees with inf."""
    if not (_real_number(a) and _real_number(b)):
        return False
    return float(a) == float(b)


# ---- the ONE float law (SPEC 'The float law').  Three classes of float a
# certificate carries, ONE comparison each, and NO branch anywhere keyed on
# a field the certificate carries about itself (its capability snapshot,
# its suite label, its notes): the verifier decides from what IT holds --
# the dataset, the pin table, its own recomputation, its own build.
#
# (F1) SEEDED REPRODUCTIONS (the R3 point, the R3-adequacy importance pass,
#      the GM replicates): recomputed on THIS build from (dataset, budget,
#      seed, mode) and held to |cert - recomputed| <= B, B the DERIVED
#      floating-point reproduction bound of the estimator's reductions:
#          B(N, k, n) = 2 * s * u * (c0 * k * N + d(n)),   u = 2**-53,
#          d(n) = ceil(log2 n) + c1
#      N the site count and k the state count (times the rate classes) the
#      verifier reads off the dataset and the model, n the number of summed
#      importance terms it derives from the budget; c0 = 10 the per-state
#      operation depth of one site log-likelihood and of the per-draw
#      proposal transforms (first-order rounding analysis: the pruning
#      products, the k-term node and root sums and the logarithm give <= 4.5
#      roundings per state, the draw's inverse-CDF / log-density chain moves
#      the evaluation point by <= 5 ulps per state of log-likelihood slope),
#      the n term the DEPTH of the n-term weight reduction the estimators
#      actually perform -- a PAIRWISE summation (numpy's: unrolled blocks of
#      128 terms in 8 lanes of <= 16 sequential additions, then a binary
#      tree), whose relative error on a sum of positive terms is at most
#      (ceil(log2 n) + c1) u with c1 = 16 covering the lanes, their
#      combination, the max-shift and the final exp / log1p: d(n) =
#      ceil(log2 n) + 16, so B grows with log n, never with n (the R3
#      point's log-sum-exp and the adequacy pass's weight and column sums are
#      1-D pairwise sums by construction: scipy's logsumexp over numpy's sum,
#      lanes.adequacy's per-column sums); s = 8 the stated SAFETY FACTOR over
#      the analysis (platform libm ulps, LAPACK eigenvector paths), the
#      factor 2 because producer and verifier each deviate from exact
#      arithmetic.  The bound is absolute on a log-evidence; a ratio of two
#      weight sums (a predictive, the ESS) inherits it as the relative bound
#      2B (4B for the ESS, a ratio of squared sums), an MC standard error as
#      the ABSOLUTE bound 2B(se + p) (relative 2B(1 + p/se): se is a root of
#      a weighted sum of squares about the predictive p, so p's own
#      deviation enters it).  At the served envelope's corner (budget =
#      router.R3_BUDGET_MAX = 1e7, N = 1, k = 4) B = 1.4e-13 nats; at N =
#      1000, k = 16 it is 2.8e-10 nats on a log-evidence of thousands of
#      nats (relative 7e-14).  Validated, not fitted: on the cross-build
#      matrix (four numerical builds, every pair, budgets from the floors to
#      R3_BUDGET_MAX, N from 1 to 1000) the worst observed difference sits
#      below B on every cell, and a 3e-10 (and a 1e-9) relative nudge of any
#      such float fails on every cell, the producing build included.  The
#      recorded capability snapshot is INFORMATIONAL: printed in the row,
#      never read by the comparison (deleting or editing it changes nothing).
# (F2) DETERMINISTIC FUNCTIONS OF BOUND FLOATS (a compound's log-sum-exp of
#      its legs' points, the float-route posteriors, a per-site view logZ /
#      N, a log Bayes factor as the difference of two leg views): recomputed
#      by the verifier with the producer's ONE formula from the leg values it
#      bound; IEEE arithmetic on the same inputs is identical everywhere, so
#      the comparison is EXACT up to the libm calls in the formula, whose
#      derived envelope (one ulp per exp / log, u per operation on the
#      stated magnitudes) is the bound -- of order 1e-13, never a band.
#      Posteriors are compared in LOG space under that envelope (a 1e-106
#      posterior rewritten as 9e-10 is off by 220 in log), held to 0 <= p <=
#      1 exactly and to the sum law.
# (F3) VIEWS OF EXACT OBJECTS (the float of a certified rational, the log
#      view of an exact evidence or of an enclosure endpoint): recomputed
#      from the certified exact object with the package's one rounding
#      function.  A rational's float (correctly rounded integer division,
#      identical on every platform) and a directed-rounded arb view are
#      compared EXACTLY; a logarithmic view ln p - ln q through libm is
#      compared under that formula's derived rounding envelope
#          E(p/q) = 8 u (|ln p| + |ln q| + 2)
#      (each logarithm correctly rounded to an ulp on either platform, one
#      subtraction) -- a function of the certified value, of order 1e-12.
# Every certificate float in a value row passes the type law first
# (_cert_float_view: a JSON real, never a string, a bool or an integer
# literal), and every row's info names the law that ran.
U_FLOAT = 2.0 ** -53            # unit roundoff of IEEE binary64
REPRO_C0 = 10                   # per-state operation depth (derived, see F1)
REPRO_C1 = 16                   # the pairwise reduction's lane / shift / exp-log constant (derived, see F1)
REPRO_SAFETY = 8                # the stated safety factor over the first-order analysis
F1_LAW = ("F1 seeded reproduction: |cert - recomputed| <= B, B = 2*s*u*(c0*k*N + d(n)) derived, d(n) = ceil(log2 n) + c1 "
          "the pairwise reduction depth (u = 2^-53, c0 = 10, c1 = 16, s = 8)")

# the GM point's refusal text (the ONE sentence the verifier's GM branch, gate
# V17 and SPEC 'The float law' share)
GM_POINT_REFUSAL = ("REFUSED BY NAME -- the GM (collapsed annealed-SMC) point has no derivable cross-build reproduction "
                    "bound: a resampling particle estimator branches on float comparisons (systematic-resampling thresholds, "
                    "the adaptive temperature step), so a one-ulp libm difference between builds can change a resampling "
                    "index and move the estimate by its Monte-Carlo scale, not by ulps; law F1's bound (the rounding "
                    "envelope of a fixed pairwise reduction) does not apply, no count the record reports may stand in for "
                    "it, and no GM calibration pin ships. The GM point is NOT VERIFIED in this release (strict refuses the "
                    "certificate; the front door does not emit GM R3 certificates)")


def _repro_depth(n_terms):
    """d(n) of law F1: the rounding depth of a PAIRWISE reduction of n
    positive terms, ceil(log2 n) + REPRO_C1 -- logarithmic in the budget,
    never linear (the estimators' weight sums are 1-D pairwise sums)."""
    n = max(int(n_terms), 1)
    return (n - 1).bit_length() + REPRO_C1
F2_LAW = "F2 deterministic function of bound floats: the producer's one formula on the same inputs, libm envelope"
F3_LAW = "F3 view of an exact object: the one rounding function (rational float / arb view exact; log view ln p - ln q under E = 8u(|ln p| + |ln q| + 2))"


def _repro_bound(n_sites, k_states, n_terms):
    """B(N, k, n) of law F1 (the derivation is in the block comment above
    and in SPEC 'The float law'): absolute, in nats, on a seeded
    log-evidence reproduced on another numerical build."""
    return 2.0 * REPRO_SAFETY * U_FLOAT * (REPRO_C0 * int(k_states) * int(n_sites) + _repro_depth(n_terms))


def _repro_k_states(base_model):
    """The state count times the rate-class count law F1 reads off the
    MODEL (4 nucleotide states; four discrete-Gamma classes multiply the
    per-site operation depth by 4)."""
    b = str(base_model or "")
    return 16 if ("Gamma" in b or "+G" in b or "GTRG4" in b.upper().replace("+", "")) else 4


def _build_note(cert):
    """The producer's recorded build (INFORMATIONAL: printed, never read by
    any comparison) and this verifier's build, bounded text."""
    from .capability import build_desc, linalg_build
    snap = cert.get("capability_snapshot") if isinstance(cert, dict) else None
    rec = snap.get("build") if isinstance(snap, dict) else None
    return {"producer_build_as_recorded": build_desc(rec) if isinstance(rec, dict) else "not recorded",
            "verifier_build": build_desc(linalg_build())}


def _f1_compare(cert, name, recorded, rerun, bound, formula):
    """(ok, info) of law F1 on one seeded float: the certificate value
    through the type law, |cert - recomputed| <= bound.  nan never agrees;
    an infinity agrees only with the same infinity."""
    try:
        a = _cert_float_view(name, recorded)
    except ValueError as e:
        return False, {"law": F1_LAW, "refused": str(e)[:160]}
    b = float(rerun)
    if math.isinf(a) or math.isinf(b) or math.isnan(b):
        ok = a == b
    else:
        ok = abs(a - b) <= bound
    info = {"law": F1_LAW, "difference": (abs(a - b) if (math.isfinite(a) and math.isfinite(b)) else None),
            "bound": bound, "derived": formula, **_build_note(cert)}
    if not ok:
        info.update(cert=_float_view(a), recomputed=_float_view(b),
                    verdict="the certified float is not the re-run's within the derived reproduction bound")
    return ok, info


def _E_log(fr):
    """Law F3's derived rounding envelope of the package's one log-view
    formula (log_fraction: ln p - ln q through libm) on a positive
    rational p/q."""
    fr = Fraction(fr)
    if fr <= 0:
        return 0.0
    from .lanes.saturated import log_int
    return 8.0 * U_FLOAT * (abs(log_int(fr.numerator)) + abs(log_int(fr.denominator)) + 2.0)


def _E_ops(*magnitudes, ops=4):
    """Law F2's envelope of `ops` float operations / libm calls on values of
    the given magnitudes: ops * u * (sum |x| + 1)."""
    return float(ops) * U_FLOAT * (sum(abs(float(m)) for m in magnitudes) + 1.0)


def _fx_compare(name, recorded, want, env, law=F3_LAW):
    """(ok, info) of laws F2 / F3 on one float: the certificate value through
    the type law; EXACT when env == 0, else |cert - want| <= env; an
    infinity agrees only with the same infinity."""
    try:
        a = _cert_float_view(name, recorded)
    except ValueError as e:
        return False, {"law": law, "refused": str(e)[:160]}
    w = float(want)
    if math.isinf(a) or math.isinf(w) or math.isnan(w):
        ok = a == w
    else:
        ok = (a == w) if env == 0 else abs(a - w) <= env
    if ok:
        return True, {"law": law, "envelope": env}
    return False, {"law": law, "field": str(name)[:60], "cert": _float_view(a), "recomputed": _float_view(w),
                   "difference": (abs(a - w) if (math.isfinite(a) and math.isfinite(w)) else None), "envelope": env,
                   "verdict": ("not equal (compared exactly)" if env == 0 else "outside the derived rounding envelope")}


def _fx_all(pairs, law=F3_LAW):
    """Law F2 / F3 over several (name, recorded, want, env) tuples: (ok,
    info) with the first failing field named."""
    for name, rec, want, env in pairs:
        ok, info = _fx_compare(name, rec, want, env, law)
        if not ok:
            info["field"] = name
            return False, info
    return True, {"law": law}


def _log_view(fr):
    """The package's ONE log-view FORMULA of a positive rational, ln p - ln q
    through libm: the producers write math.log(p) - math.log(q), this is
    lanes.saturated.log_fraction -- the same formula (log_int is math.log for
    every integer below 2^900 and splits off a power of two only above, to
    keep math.log in range), compared under law F3's envelope E(p/q), which
    covers either spelling's rounding; never an exact float comparison."""
    from .lanes.saturated import log_fraction
    return log_fraction(Fraction(fr))



def _disc_exact_envs(rows, N, want):
    """Law F3's envelopes of the exact adequacy route's three per-site views
    (lanes.adequacy._discrepancy_exact): D = log_fraction(ratio) / N, the
    saturated log-loss -log_fraction(prod (n_k/N)^n_k) / N, their sum."""
    ratio = _frac(want["exact_backing_exp_N_D"])
    sat = Fraction(1)
    for r in rows:
        if r["n"]:
            sat *= Fraction(r["n"], N) ** r["n"]
    D, S, P = (float(want["D_nats_per_site"]), float(want["saturated_logloss_per_site"]),
               float(want["predictive_logloss_per_site"]))
    envD = _E_log(ratio) / N + _E_ops(D, ops=1)
    envS = _E_log(sat) / N + _E_ops(S, ops=1)
    return envD, envS, envD + envS + _E_ops(P, ops=1)


def _disc_float_envs(rows, N, want):
    """Law F2's envelopes of the float adequacy route's three per-site views
    (lanes.adequacy._discrepancy_float: n_k-weighted libm logarithms of the
    bound predictives and of n_k / N, summed in row order, divided by N)."""
    LD = LS = 0.0
    for r in rows:
        n = r["n"]
        if n:
            f = n / N
            LD += n * (abs(math.log(f)) + abs(math.log(max(r["predictive"]["float"], 5e-324))) + 1.0)
            LS += n * (abs(math.log(f)) + 1.0)
    D, S, P = (float(want["D_nats_per_site"]), float(want["saturated_logloss_per_site"]),
               float(want["predictive_logloss_per_site"]))
    envD = 8.0 * U_FLOAT * LD / N + _E_ops(D, ops=2)
    envS = 8.0 * U_FLOAT * LS / N + _E_ops(S, ops=2)
    return envD, envS, envD + envS + _E_ops(P, ops=1)


_LN_MIN_SUBNORMAL = math.log(2.0 ** -1074)      # ln of the smallest positive double


def _float_route_posteriors_ok(per, summ, lz, pri, topos, lenv):
    """Law F2 on the float route's posteriors (SPEC 'The float law'): each
    P(T) recomputed by the verifier from ITS leg logs as ln P(T) = ln pri_T
    + (lz_T - m) - ln S and compared IN LOG SPACE under the derived envelope
    (a 1e-106 posterior rewritten as 9e-10 is off by 220 in log); 0 <= P(T)
    <= 1 held EXACTLY (a posterior above 1 refused by name); P(T) == 0
    accepted only where the recomputed log posterior lies in the double
    underflow region (or the prior weight is 0); a subnormal posterior's
    coarse spacing added to its envelope; posterior_sum_float == the float
    sum of the certificate's own posteriors (exact) and that sum 1 within
    the derived envelope.  Returns (ok, info).

    The envelopes are DERIVED FOR BOTH ARITHMETICS this package has shipped
    and are their maximum, so a certificate of either format verifies
    without the verifier reading which version wrote it: the current route
    (evidence.float_route_sum: P(T) = w_T / S, the quotient of a term by a
    float sum that contains it -- never above 1, the sum 1 within T ulps)
    and the format-0.2.0 route (P(T) = pri_T * exp(lz_T - ln Z_total) with ln
    Z_total = m + ln S: the rounding of ln Z_total, |ln Z_total| ulps, enters
    every posterior through the exponent, so each posterior carries a
    relative error of order |ln Z_total| u, their sum differs from 1 by the
    same order, and a dominant posterior can exceed 1 by it -- a sum of
    0.9999999999999962 and a posterior of 1.0000000000000544 are that
    arithmetic's honest output).  The terms: u = U_FLOAT; per posterior
    8u(|lz_T - m| + |ln S| + |ln P(T)| + |ln Z_total| + |lz_T - ln Z_total| +
    T + 3) plus the legs' own log-view envelopes; the sum 4(T+1)u +
    8u(|ln Z_total| + max_T |lz_T - ln Z_total| + |ln S| + T + 3); a
    posterior above 1 by at most 8u(|ln Z_total| + |ln S| + T + 3) is the
    format-0.2.0 arithmetic's reach and admitted, above that refused by name.  At
    |ln Z_total| ~ 100 these are ~1e-13: a posterior moved in its twelfth
    digit still fails."""
    T = len(topos)
    # the producer's one arithmetic (evidence.float_route_sum) up to the sum S;
    # ln S taken directly (recovering it from ln Z_total - m loses |m| ulps)
    m = max(lz[t] for t in topos)
    S = 0.0
    for t in topos:
        S += float(pri[t]) * math.exp(lz[t] - m)
    lnS = math.log(S)
    ln_total = m + lnS
    reach_020 = abs(ln_total) + abs(lnS) + T + 3          # the format-0.2.0 exponent's rounding reach, in ulps
    env_over = 8.0 * U_FLOAT * reach_020
    got = {}
    for t in topos:
        try:
            p = _cert_float_view(f"per_topology[{t}].posterior", per[t].get("posterior"))
        except ValueError as e:
            return False, {"law": F2_LAW, "refused": str(e)[:160]}
        if not (0.0 <= p <= 1.0 + env_over):
            return False, {"law": F2_LAW, "topology": t, "posterior": _float_view(p), "envelope_above_one": env_over,
                           "verdict": "a posterior outside [0, 1] beyond the derived rounding reach of either shipped "
                                      "arithmetic is refused by name"}
        got[t] = p
    for t in topos:
        p = got[t]
        if pri[t] <= 0:
            if p != 0.0:
                return False, {"law": F2_LAW, "topology": t, "posterior": _float_view(p),
                               "verdict": "a topology of prior weight 0 has posterior 0 exactly"}
            continue
        x = math.log(float(pri[t])) + (lz[t] - m) - lnS           # the verifier's ln P(T), never underflows
        env = sum(lenv.values()) + 8.0 * U_FLOAT * (abs(lz[t] - m) + abs(lnS) + abs(x) + T + 2
                                                    + abs(ln_total) + abs(lz[t] - ln_total) + 1)
        if p == 0.0:
            if x < _LN_MIN_SUBNORMAL + 1.0:
                continue                                          # exp underflows to 0: the exact class
            return False, {"law": F2_LAW, "topology": t, "posterior": "0.0", "recomputed_ln_posterior": x,
                           "verdict": "a zero posterior where the recomputed posterior does not underflow"}
        slack = (2.0 ** -1075) / p if p < 2.0 ** -1022 else 0.0    # a subnormal's coarse spacing, in log
        d = abs(math.log(p) - x)
        if d > env + slack:
            return False, {"law": F2_LAW, "topology": t, "posterior": _float_view(p), "recomputed_ln_posterior": x,
                           "ln_difference": d, "envelope": env + slack,
                           "verdict": "the posterior is not the verifier's own exp(lnZ_T - ln Z_total) (compared in log space "
                                      "under the derived envelope)"}
    # the producer's own sum() of the posteriors (the interpreter's float sum:
    # compensated from CPython 3.12, sequential before -- so the recorded sum
    # is held to the verifier's within the (T+1)-term envelope, not to the bit)
    s_cert = sum(got[t] for t in topos)
    env_s = 4.0 * (T + 1) * U_FLOAT
    env_one = env_s + 8.0 * U_FLOAT * (reach_020 + max(abs(lz[t] - ln_total) for t in topos))
    try:
        ps = _cert_float_view("posterior_sum_float", summ.get("posterior_sum_float"))
    except ValueError as e:
        return False, {"law": F2_LAW, "refused": str(e)[:160]}
    if abs(ps - s_cert) > env_s:
        return False, {"law": F2_LAW, "posterior_sum_float": _float_view(ps), "sum_of_posteriors": _float_view(s_cert), "envelope": env_s,
                       "verdict": "posterior_sum_float is not the float sum of the certificate's own posteriors"}
    if abs(s_cert - 1.0) > env_one:
        return False, {"law": F2_LAW, "sum_of_posteriors": _float_view(s_cert), "envelope": env_one,
                       "verdict": "the posteriors do not sum to 1 within the derived envelope of either shipped arithmetic"}
    return True, {"law": F2_LAW, "envelope_sum": env_one}


def _r3_leg_ungraded(leg, dataset=None):
    """True iff an R3 leg's budget lies BELOW the first graded budget of the
    SHIPPED calibration table of its lane (the leg is UNGRADED: no error
    bound) -- decided on the NUMBERS (the guarded-integer budget against the
    shipped table's run_abs_dev keys, read through the pin layer:
    _live_r3_tolerance is None), never on the notes or the tolerance copy a
    certificate chooses to carry.  A leg whose lane ships no table (the GM
    lane) is not 'ungraded' by this test (its own record rules apply)."""
    if not isinstance(leg, dict) or str(leg.get("register")) not in ("R3",):
        return False
    # decided on the SHIPPED table of the leg's lane (the lane from the exact
    # model label, the table opened through the pin layer: _shipped_calibration),
    # never on the tolerance copy the certificate carries -- a copy with a
    # planted low-budget row once turned an ungraded leg into a graded one
    lane_info = _r3_lane_from_label(leg)
    if lane_info is None:
        return False
    from .lanes._pins import PinIntegrityError
    try:
        _key, live = _current_calibration(lane_info[0], _cert_mode(leg))
        if live is None:
            return False                # the lane ships no table (GM): not 'ungraded' by this test (its own record rules)
        return _live_r3_tolerance(leg, dataset) is None
    except PinIntegrityError:
        # the shipped table's bytes fail their pin: the leg's own calibration
        # row refuses by name (PinIntegrityError); no graded / ungraded verdict
        # is read off a table the pin layer refuses
        return False


def _norm_claim(text):
    """A certificate claim normalised for matching: case folded, hyphens and
    underscores read as spaces, whitespace collapsed, surrounding space
    stripped (an earlier package's hyphenated route note, 'error-bound',
    ' GRADED ' all land on their plain words)."""
    return " ".join(str(text).lower().replace("-", " ").replace("_", " ").split())


# statements the lanes emit about the calibration TABLE (its anchors, its
# graded N range, the position of its first / smallest graded budget), not
# about THIS point's grading: verifier constants, excised whole (normalised)
# before a note's claim family is read
CLAIM_TABLE_CLAUSES = (r"the shipped calibration was graded on [a-z0-9 ]{1,40}?anchors(; re grade against r2 enclosure anchors before leaning on plug in error bars)?",
                       r"calibration key [a-z0-9 ]{1,44}? \(graded through [^)]{1,80}\)",
                       r"(lies |ran )?below the (calibration table s )?(first|smallest) graded budget( of (their|its) calibration table)?( [0-9]+)?",
                       r"below the calibration table s first graded budget",
                       r"the (first|smallest) graded budget",
                       # the REGIME clauses (lanes.r3.table_regime / regime_verdict texts): statements about the
                       # record's graded cases, not about this point's grading
                       r"the calibration record s graded cases", r"exceeds the record s largest graded case( [nm] = [0-9]+)?",
                       r"than any graded anchor", r"the record grades [^;)]{1,60}? only", r"the estimator is not graded under",
                       r"served and graded inside the calibration regime",
                       # the SEED-SWEEP record clauses (lanes.r3.grading_state / regime_verdict texts): statements about the
                       # record's rungs and swept cases -- a dropped rung's measured numbers, the first graded rung, the
                       # swept prior -- not about this point's grading
                       r"its measured tolerance [0-9.e+-]+ nats \(3 x max ?\|?dev\|? [0-9.e+-]+\) exceeds the usefulness bar",
                       r"the first graded rung( is)? [0-9]+", r"\(first graded rung [0-9]+\)", r"no rung of this mode is graded",
                       r"exceeds the record s largest swept case( [nm] = [0-9]+)?", r"than any swept anchor",
                       r"the record sweeps [^;)]{1,60}? only", r"no measured tolerance exists under this prior",
                       r"served, never graded", r"before quoting a bound", r"before quoting a figure",
                       # the REPLICATES clause of an UNGRADED label / note (lanes.r3.grading_state kind 'replicates'):
                       # a statement that the run's replicates disagree by more than the class tolerance
                       r"disagree by [0-9.e+-]+ nats,? more than the class tolerance [0-9.e+-]+ nats( at rung [0-9]+)?",
                       r"no error figure is claimed( for this number)?")
# the NEGATED grading forms: an assertion that this point / quantity is NOT
# graded or carries NO error bound
CLAIM_NEGATED_FORMS = (r"\bnot ungraded\b", r"\bungraded\b", r"\bnot graded\b", r"\bno error bounds?\b", r"\bno error bars?\b",
                       r"\bnot calibrated\b", r"\buncalibrated\b")
# the grading VOCABULARY: any survivor after the negated forms are excised
# is a claim that this point IS graded / carries an error bound
CLAIM_GRADED_FORMS = (r"\bgraded\b", r"\berror bounds?\b", r"\berror bars?\b", r"\bcalibrated\b", r"\baccurate to\b",
                      r"\btolerance [0-9]", r"\bwithin [0-9.e+-]+ nats\b",
                      # the graded LABEL's own clause (lanes.r3.estimate_label): 'measured max|dev| x3 = 0.05 nats on the
                      # swept class' and its error figure 'error nats = ... = 0.05'
                      r"measured max ?\|?dev\|? x3 = [0-9.e+-]+ nats", r"\berror nats = [^;]{0,80}= [0-9.e+-]+",
                      # 'error-bounded at 0.03', 'uncertainty 0.03 nats', '+/- 0.03 nats', 'accuracy 0.03 nats': a
                      # number attached to the quantity's error in any of these shapes is a grading claim
                      r"\berror bounded\b", r"\buncertainty( of| at|:)? ?[0-9.e+-]+( nats?)?\b", r"(\+ ?/|\u00b1) ?[0-9.e+-]+ ?nats?\b",      # '+/- 0.03 nats' (the hyphen folds to a space), '\u00b1 0.03 nats'
                     
                      r"\baccuracy( of| at|:)? ?[0-9.e+-]+ ?nats?\b", r"\bprecision( of| at|:)? ?[0-9.e+-]+ ?nats?\b")


_ROUTE_NOTE_PATS = None


def _route_note_patterns():
    """The router's route-note templates as normalised regular expressions
    (router.route_note_patterns), built once."""
    global _ROUTE_NOTE_PATS
    if _ROUTE_NOTE_PATS is None:
        from .router import route_note_patterns
        _ROUTE_NOTE_PATS = tuple(route_note_patterns())
    return _ROUTE_NOTE_PATS


def _claim_family(note):
    """The claim FAMILY a certificate note belongs to, decided on its
    normalised text (case, hyphens, underscores, apostrophes, spacing folded;
    the lanes' TABLE clauses CLAIM_TABLE_CLAUSES excised): the NEGATED forms
    (CLAIM_NEGATED_FORMS: 'ungraded', 'not graded', 'no error bound', ...)
    are excised first; if ANY grading vocabulary then survives
    (CLAIM_GRADED_FORMS: 'graded', 'error bound', 'error bar', 'calibrated',
    'accurate to', 'tolerance <digit>') the note is a 'graded' claim -- so a
    co-occurrence ('graded (not ungraded)', 'no longer ungraded: error bound
    0.003') is a grading claim, never masked by the negation beside it;
    'ungraded' only when a negated form was present and no grading vocabulary
    survived; None otherwise (no grading claim)."""
    n = _norm_claim(note).replace("'", " ")
    n = " ".join(n.split())
    # the router's ROUTE NOTES (router.ROUTE_NOTES / R3_ROUTE_NOTE: the ONE
    # vocabulary table shared with the producer) name the route a request
    # took, never the grade of the number: excised whole by their own templates
    for pat in _route_note_patterns():
        n = re.sub(pat, " ", n)
    n = " ".join(n.split())
    for pat in CLAIM_TABLE_CLAUSES:
        n = re.sub(pat, " ", n)
    n = " ".join(n.split())
    negated = False
    for pat in CLAIM_NEGATED_FORMS:
        n, k = re.subn(pat, " ", n)
        negated = negated or k > 0
    n = " ".join(n.split())
    if any(re.search(pat, n) for pat in CLAIM_GRADED_FORMS):
        return "graded"
    return "ungraded" if negated else None


def _low_ess_claim(note):
    """True for a note of the low-ESS claim family (normalised as above): the
    lane's 'low effective sample size: ...' flag in any case / spacing /
    hyphenation, or ANY co-occurrence of the ESS vocabulary ('ess',
    'effective sample size', 'effective draws') with a lowness word ('low',
    'below', 'floor', 'few', 'insufficient', 'small', 'poor')."""
    n = _norm_claim(note)
    try:                                    # the estimator's GENERIC warning string (lanes.adequacy.R3_ESTIMATOR_WARNING:
        from .lanes.adequacy import R3_ESTIMATOR_WARNING as _W   # 'prior-IS ESS can be poor at large N') is about the
        n = " ".join(n.replace(_norm_claim(_W), " ").split())    # method, not this table: excised whole before matching
    except ImportError:
        pass
    has_ess = bool(re.search(r"\bess\b", n)) or "effective sample size" in n or "effective draws" in n or "effective sample" in n
    low = bool(re.search(r"\b(low|below|floor|few|insufficient|small|poor|degenerate)\b", n))
    return has_ess and low


def _r3_grading_fact(leg, dataset=None):
    """The verifier's OWN grading fact for an R3 leg (SPEC 'Verifier-stated
    disclosures'): (ungraded: bool, info: dict) -- the guarded-integer budget
    against the rungs of the tolerances block the verifier DERIVES from the
    pin-held seed-sweep record for the leg's lane and mode, and the regime
    verdict it recomputes, through the ONE reader (lanes.r3.grading_state);
    never the notes, the suite label, the recorded engine sha or the
    tolerance copy the certificate carries.  A lane that ships no table (GM)
    is 'not graded by a table' with first_graded_budget None."""
    from .lanes.r3 import grading_state
    ung = _r3_leg_ungraded(leg, dataset)
    regime_inside, regime_why, _rt, _rd = _r3_regime_verdict(leg, dataset)
    st, live = None, None
    try:
        lane_info = _r3_lane_from_label(leg)
        if lane_info is not None:
            _key, live = _current_calibration(lane_info[0], _cert_mode(leg))
    except Exception as e:          # the calibration rows refuse a bad table by name
        if _is_resource_exhaustion(e):
            raise
    try:
        b = _cert_int(leg.get("budget"))
    except (TypeError, ValueError):
        b = None
    spread = _recorded_spread(leg)
    if live is not None:
        st = grading_state(live.get("tolerances"), b, regime_inside, regime_why, spread)
    first = st["first_graded_budget"] if st else None
    kind = st["kind"] if st else "no_table"
    fact = ("no graded table ships for this lane (its own record rules apply)" if st is None or kind == "no_table" else
            f"GRADED ESTIMATE: {st['reason']} -- the error figure {st['tolerance']:g} nats is indicative accuracy measured on "
            "the calibration class (max(class tolerance, 3 x replicate spread)), not a bound" if st["graded"] else
            f"UNGRADED ESTIMATE ({kind}): {st['reason']} -- the point carries NO error figure")
    # the ONE label the pin-held record licenses for this point (lanes.r3.estimate_label
    # on the verifier's own tolerances block, grading state and the replicates block)
    label = None
    if st is not None and kind != "no_table":
        from .lanes.r3 import estimate_label
        label = estimate_label(live.get("tolerances"), st, leg.get("replicates") if isinstance(leg.get("replicates"), dict) else None)
    return ung, {"budget": b, "first_graded_budget": first, "rung": (st or {}).get("rung"), "grading_kind": kind,
                 "error_nats": (st or {}).get("tolerance"), "class_tolerance_nats": (st or {}).get("class_tolerance"),
                 "replicate_spread_nats": spread, "regime_inside": regime_inside, "regime_reasons": regime_why[:4],
                 "record": ((live or {}).get("tolerances") or {}).get("record_id"), "mode": ((live or {}).get("tolerances") or {}).get("mode"),
                 "fact": fact, "label": label}


def _r3_grading_rows(leg, rep, tag="", dataset=None):
    """State the verifier's grading fact as its own row and refuse a
    CONTRADICTING certificate claim by name (SPEC 'Verifier-stated
    disclosures').  Returns ungraded (bool).  With the dataset the
    calibration regime's mixed-site axis is decided from the data itself;
    without it that axis is decided from a recorded regime block or left
    undetermined."""
    ung, info = _r3_grading_fact(leg, dataset)
    pre = f"leg {tag}: " if tag else ""
    rep.add(pre + "the verifier's grading fact (the budget against the SHIPPED calibration table's first graded budget, "
            "read through the pin layer; stated by the verifier on every R3 certificate, never read off the notes, "
            "the suite label or the recorded engine sha)", "pass", info, kind="info", informational=True)
    # the claims matched by FAMILY on their normalised text (_claim_family:
    # case, spacing and phrasing do not exempt a claim -- an earlier package's
    # graded-route note in any case or spacing, 'graded: ... error bound 0.03
    # nats' are all graded claims), never by two exact prefixes
    notes = [n for n in (leg.get("notes") or []) if isinstance(n, str)]
    fams = [(n, _claim_family(n)) for n in notes]
    graded_claims = [n for n, f in fams if f == "graded"]
    ungraded_claims = [n for n, f in fams if f == "ungraded"]
    contra = None
    if ung and graded_claims:
        contra = {"claim": _text_view(graded_claims[0], 120), "family": "graded", "fact": info["fact"],
                  "budget": info["budget"], "first_graded_budget": info["first_graded_budget"],
                  "migration": "certificates of format 0.2.0 wrote the graded-route note below the first graded "
                               "budget; such a certificate is re-emitted at a graded budget (or read for its point only: "
                               "the verifier's grading row above states the fact)"}
    elif (not ung) and ungraded_claims and info["first_graded_budget"] is not None:
        contra = {"claim": _text_view(ungraded_claims[0], 120), "family": "ungraded", "fact": info["fact"],
                  "budget": info["budget"], "first_graded_budget": info["first_graded_budget"]}
    rep.add(pre + "no certificate claim contradicts the verifier's grading fact (matched by claim FAMILY on the "
            "normalised text -- any graded / error-bound claim on an UNGRADED budget, or any 'ungraded' claim on a "
            "graded one, fails by name whatever its case, spacing or phrasing; an absent claim is not a failure -- the "
            "verifier's own row states the fact)", "pass" if contra is None else "fail", contra, kind="value")
    # the LABEL law: an R3 number is an ESTIMATE and its first note is the ONE
    # label the pin-held record licenses (lanes.r3.estimate_label: 'R3 estimate
    # (float Monte Carlo), calibration class ...: measured max|dev| x3 = <tol> on
    # the swept class ...' or '..., UNGRADED (<kind>): ...') -- rebuilt here from
    # the record, the verifier's regime verdict and the replicates block and
    # compared: with the dataset (every regime axis decided) for EQUALITY; without
    # it for its head and its graded / UNGRADED kind.  An estimate is never
    # relabelled upward; a certificate with no label (an earlier format) is named
    _lab_title = (pre + "the R3 label (the certificate's first note) is the ONE label the pin-held record licenses for "
                  "this point -- 'R3 estimate (float Monte Carlo)' with its calibration class and measured tolerance, its "
                  "replicate spread and error figure, or UNGRADED with its cause -- rebuilt by the verifier (equality with "
                  "the dataset; head and grade kind without it); never the exact registers' vocabulary, never relabelled upward")
    want = info.get("label")
    first_note = notes[0] if notes else None
    from .lanes.r3 import ESTIMATE_HEAD as _EH
    if want is None:
        rep.add(_lab_title, "skipped", "no label is licensed here (the lane ships no swept record: its own rows apply)",
                kind="skip", informational=True)
    elif not isinstance(first_note, str) or not first_note.startswith(_EH):
        rep.add(_lab_title, "fail", {"first_note": _text_view(first_note, 100), "want_head": _EH,
                                     "why": "the certificate's first note is not the R3 estimate label"}, kind="structure")
    elif dataset is not None and info.get("regime_inside") is not None:
        okl = first_note == want
        rep.add(_lab_title, "pass" if okl else "fail", None if okl else {"label": _text_view(first_note, 200), "licensed": want},
                kind="value")
    else:
        graded_lab = ", UNGRADED (" not in first_note
        okl = graded_lab == (info.get("grading_kind") == "graded") or info.get("regime_inside") is None
        rep.add(_lab_title, "pass" if okl else "fail",
                ({"checked": "head and grade kind (without the dataset the regime's mixed-site axis may be undecided)"} if okl else
                 {"label": _text_view(first_note, 200), "licensed": want}), kind="structure")
    return ung


def _error_bound_disclosure(rep, legs, note, what, pre="", notes=None, dataset=None):
    """SPEC 'Verifier-stated disclosures': the verifier's OWN error-bound
    fact for a compound -- which of its legs are UNGRADED R3 legs (budget
    below the SHIPPED calibration table's first graded budget, read through
    the pin layer: _r3_leg_ungraded), so the between-leg quantity carries NO
    error bound -- stated as its own row on every compound; a certificate
    error_note that CONTRADICTS it (claims 'ungraded:' when no leg is) fails
    by name; an absent note is not a failure; a note of a shape no lane emits
    is refused as structure.  Returns the list of ungraded tags."""
    ungraded = [t for t, c in legs.items() if _r3_leg_ungraded(c, dataset)]
    _whys = {t: _r3_grading_fact(legs[t], dataset)[1].get("fact") for t in ungraded}
    rep.add(f"{pre}the verifier's error-bound fact for {what} (which legs are UNGRADED R3 legs -- a lane or estimator "
            "mode the pin-held seed-sweep record does not sweep, a budget below its first swept rung, a dropped rung, or a "
            "request outside the record's regime (taxon count / N / m / a caller prior), each decided by the verifier "
            "through the one reader -- so the quantity carries NO error bound; stated by the verifier on every compound, "
            "never read off the error_note, the suite label or a recorded engine sha)", "pass",
            {"ungraded_legs": ungraded, "why": _whys,
             "fact": (f"NO error bound: legs {ungraded} are ungraded" if ungraded else
                      "no ungraded R3 leg (R1 legs are exact, R2 legs carry enclosure widths, graded R3 legs the "
                      "record's measured tolerance)")},
            kind="info", informational=True)
    contra = None
    fam = _claim_family(note) if isinstance(note, str) else None
    if note is not None and fam != "ungraded":
        contra = {"claim": _text_view(note, 100), "family": fam,
                  "why": "an error_note that is not an 'ungraded' claim (None, or an ungraded-family note, is the only shape a lane emits)"
                         + ("; a GRADED / error-bound claim in the error_note contradicts its purpose" if fam == "graded" else "")}
    elif isinstance(note, str) and not ungraded:
        contra = {"claim": _text_view(note, 100), "family": "ungraded", "fact": "no leg of this compound is ungraded"}
    if contra is None:
        # the compound's general NOTES list is read too (the one-field law: a lane-shaped 'ungraded: leg(s) ...'
        # claim moved from error_note into notes, or a graded / error-bounded claim there, contradicts the fact the
        # same way): an 'ungraded' claim when no leg is ungraded, or a 'graded' claim when a leg IS ungraded
        for nt in (notes if isinstance(notes, list) else []):
            if not isinstance(nt, str):
                continue
            famn = _claim_family(nt)
            if famn == "ungraded" and not ungraded:
                contra = {"claim": _text_view(nt, 100), "family": "ungraded", "field": "notes", "fact": "no leg of this compound is ungraded"}
            elif famn == "graded" and ungraded:
                contra = {"claim": _text_view(nt, 100), "family": "graded", "field": "notes", "fact": f"legs {ungraded} are UNGRADED"}
            if contra:
                break
    rep.add(f"{pre}no certificate claim contradicts the verifier's error-bound fact (an 'ungraded:' error_note on a "
            "compound none of whose legs is ungraded fails by name; an absent note is not a failure -- the verifier's own "
            "row states the fact)", "pass" if contra is None else "fail", contra, kind="value")
    return ungraded


def _strict_refuse_ungraded(rep, legs, strict, what, dataset=None):
    """The ONE ungraded law for compounds: a between-model / between-topology
    quantity read off an UNGRADED R3 leg (budget below its calibration
    table's first graded budget: no error bound) cannot support a strict
    claim -- under strict=True the compound is REFUSED by name; the legs
    are decided on their numbers (_r3_leg_ungraded).  ``legs`` maps a leg
    tag to its certificate.  Returns the list of ungraded tags."""
    # a leg outside its own format window is refused by name on its window
    # row; its grading is not readable here (its record changed since) and is
    # not what refuses the compound
    _old = set(_legs_outside_window(legs))
    ungraded = [t for t, c in legs.items() if t not in _old and _r3_leg_ungraded(c, dataset)]
    if ungraded and strict:
        _whys = {t: _r3_grading_fact(legs[t], dataset)[1].get("fact") for t in ungraded}
        rep.add(f"strict mode (strict=True): {what} read off an UNGRADED R3 leg is refused -- an ungraded float carries "
                "no error bound, so it cannot support a strict claim.  Why each leg is ungraded is the verifier's own "
                "reading of the pin-held seed-sweep record (info.why): a budget below the first swept rung or on a dropped "
                "rung is cured by re-running the leg at a graded rung; a lane / mode the record does not sweep, or a "
                "request outside its regime (taxon count, N, mixed-site count m, a caller prior), has NO graded budget -- "
                "use an exact register (R1 / R2) for a strict claim there",
                "fail", {"ungraded_legs": ungraded, "why": _whys}, kind="refusal")
    return ungraded


def _ar2_table_leg_datasets(lad, system, counts, topo, taxa):
    """The fold-count dataset every R2-adequacy enclosure leg is ABOUT, built
    from the compound's own (bound) class table: Z_data = the base class
    counts carried back to the input frame (the inverse of the topology
    permutation -- the frame lanes.adequacy._base_dataset reduces the
    caller's data to), Z_plus_class.<label> = that base plus the class's
    representative site (lanes.adequacy._ds_plus_class, the producer's own
    constructor).  These are byte-for-byte the datasets the producer hashed
    into each leg's dataset_sha256 and issued each leg for, and the ones the
    'every leg's dataset_sha256' row re-derives from the caller's data when a
    dataset is given; built from the table they exist in EVERY mode, so each
    leg's dataset block goes through the ONE binder (_bind_dataset_block)
    with or without the caller's data.  The construction is checked to
    round-trip (the class counts of the built base, read in the cherry
    frame, are the table's) or it raises."""
    perm = TOPO_PERM[topo]
    want = {c["label"]: counts.get(c["label"], 0) for c in system["classes"]}
    base_counts = {}
    for c in system["classes"]:
        n = want[c["label"]]
        if not n:
            continue
        rep_ = c["representative"]
        inp = [None] * 4
        for i in range(4):
            inp[perm[i]] = rep_[i]
        key = lad.fold_label("".join(inp)) if system["name"] == "fold15" else "".join(inp)
        base_counts[key] = base_counts.get(key, 0) + n
    base = Dataset.from_counts(base_counts, taxa=taxa)
    if lad._class_counts(base, topo, system) != want:
        raise ValueError("the table's class counts do not round-trip through the input frame")
    out = {"Z_data": base}
    for c in system["classes"]:
        out[c["label"]] = lad._ds_plus_class(base, topo, system, c)
    return out


TITLE_DB_NOT_BOUND = ("dataset block (kind, N_used, dropped_columns[, recoding]) NOT BOUND to any data: no dataset was "
                      "supplied -- the block's SHAPE is held (exactly these keys, typed; the recoding sub-block present iff "
                      "the model the verifier resolves is recoded, its scheme the model's, refused on a compound), but its "
                      "VALUES describe rows the verifier does not hold and are NOT verified here (pass the dataset)")


def _bind_dataset_block(cert, dataset, rep, model_free=False):
    """The certificate's dataset block (kind, N_used, dropped_columns) is the
    provided dataset's -- on the compounds, the R3 branch and the R0 branch
    as on the R1 branch (a block that named 999 sites once rode a verified
    compound).  ``model_free``: the R0 branch, whose label names no model
    (the verdict holds for every leaf-exchangeable model) -- there the
    recoding is a property of the rows the verdict is about, read off the
    block AND recomputed: the branch recodes the provided rows itself and
    recomputes every generator, class multiset and witness on them, so the
    block selects which rows, never a laxer reference.

    In EVERY mode the block's SHAPE is held (a missing, key-extended,
    mistyped block, or a recoding sub-block the resolved model does not
    call for, FAILS by name with or without the dataset); WITHOUT the
    dataset the values are then reported NOT BOUND by a named skip
    (TITLE_DB_NOT_BOUND) -- never silence -- and WITH it they are bound to
    the data (the recoded rows' sha included)."""
    blk = cert.get("dataset")
    TITLE_DB = "dataset block (kind, N_used, dropped_columns) is the provided dataset's"
    _allowed = {"kind", "N_used", "dropped_columns", "recoding", "alphabet"}
    if not isinstance(blk, dict) or not {"kind", "N_used", "dropped_columns"} <= set(blk) or not set(blk) <= _allowed:
        rep.add(TITLE_DB, "fail",
                {"why": "the dataset block is absent, not a mapping, or not EXACTLY {kind, N_used, dropped_columns[, alphabet][, recoding]}",
                 "block": (_bounded_view(sorted(map(str, blk))) if isinstance(blk, dict) else type(blk).__name__)}, kind="value")
        return False
    # the block's 'alphabet' (the reading the rows were counted under; a block
    # without it is an earlier producer's FORM -- the field set decides, never
    # a label): one of the two readings, and, with the dataset, the dataset's
    if "alphabet" in blk:
        from .dataset import ALPHABETS as _ALPH
        if blk.get("alphabet") not in _ALPH:
            rep.add(TITLE_DB, "fail", {"why": f"the dataset block's alphabet must be one of {list(_ALPH)}",
                                       "alphabet": _text_view(blk.get("alphabet"), 24)}, kind="value")
            return False
        if dataset is not None and getattr(dataset, "alphabet", None) != blk.get("alphabet"):
            rep.add("dataset block alphabet (the reading the rows were counted under) is the provided dataset's", "fail",
                    {"why": "the certificate records its rows read under one alphabet and the provided dataset was read under "
                            "the other: the same bytes are another dataset under another reading (another usable-site count); "
                            "rebuild the Dataset with alphabet= the recorded one (a path or a mapping handed to dataset= is read "
                            "under the recorded alphabet by the verifier itself), or the certificate misstates its reading",
                     "cert": blk.get("alphabet"), "dataset": getattr(dataset, "alphabet", None)}, kind="value")
            return False
    if not (isinstance(blk.get("kind"), str) and type(blk.get("N_used")) is int and type(blk.get("dropped_columns")) is int
            and blk["N_used"] >= 0 and blk["dropped_columns"] >= 0):
        rep.add(TITLE_DB, "fail",
                {"why": "the dataset block's kind is not a string or N_used / dropped_columns are not non-negative integers",
                 "block": _bounded_view({k: blk.get(k) for k in ("kind", "N_used", "dropped_columns")})}, kind="value")
        return False
    # a RECODED certificate: the recoding is decided on the model label the
    # VERIFIER resolved (router.parse_model on the label every branch binds
    # to its engine: JC-SR4 -> scheme SR4), never on the block's own
    # 'recoding' sub-block -- a sub-block under any other model is refused by
    # name (a recoding that never happened once selected the reference an R3
    # / compound block was compared against); under a recoded model the
    # sub-block is required, its scheme is the model's, the provided rows are
    # recoded the same way before the comparison and recoded_sha256 is BOUND
    # to the recoded rows' sha
    want_scheme = None
    # a register certificate's recoding follows the model its LABEL names; a
    # COMPOUND's (topology sum, model comparison, PAIL marginal / row) follows
    # the ONE recoding its legs' labels name -- a JC-SR4 compound's block
    # describes the RECODED rows ({kind, N_used, dropped_columns of the
    # recoded rows, recoding {scheme, recoded_sha256}}) exactly as its legs do,
    # and the sub-block is REQUIRED there; the model grade's block describes
    # the rows as supplied (its saturated references' rows; a recoded model
    # leg is refused by the one-row-set row)
    if cert.get("kind") is None:
        want_scheme = _label_recode(cert.get("model"))
    elif cert.get("kind") == "model-grade":
        want_scheme = None                  # the grade's block describes the rows AS SUPPLIED (its saturated references' rows)
    else:
        # a COMPOUND: the ONE recoding of its legs' model labels (topology sum, model comparison, PAIL marginal / row
        # over recoded legs describe the RECODED rows exactly as the legs do); None when no leg is recoded
        want_scheme = _compound_recode(cert)
    # a compound whose block is in the SUPPLIED-ROWS form (the bound-field
    # table's compound_block_form, read off the field sets: no 'recoding'
    # sub-block while a leg carries one -- an earlier format's compounds
    # over recoded legs): the block describes the rows AS SUPPLIED
    # under the nucleotide-letter reading; its column count was held to the
    # legs' by the one-row-set row; here N_used / dropped_columns are bound to
    # that reading of the provided rows (bound.supplied_rows_block)
    supplied_form = False
    if cert.get("kind") is not None and cert.get("kind") != "model-grade":
        from .bound import compound_block_form, supplied_rows_block
        supplied_form = compound_block_form(blk, [leg.get("dataset") for _n, leg in _compound_leg_certs(cert) if isinstance(leg, dict)]) == "supplied-rows"
    if supplied_form:
        if dataset is None:
            rep.add(TITLE_DB_NOT_BOUND, "skipped",
                    {"block": _bounded_view({k: blk.get(k) for k in ("kind", "N_used", "dropped_columns")}), "form": "supplied-rows",
                     "why": "an earlier format's compound block: the SUPPLIED rows' nucleotide-letter reading (its column count is "
                            "held to the legs' by the one-row-set row); needs the dataset to bind N_used / dropped_columns"}, kind="skip")
            return True
        try:
            want_blk = supplied_rows_block(dataset)
        except Exception as exc:
            if _is_resource_exhaustion(exc):
                raise
            rep.add(TITLE_DB, "fail", f"the supplied rows' nucleotide-letter reading failed: {type(exc).__name__}: {str(exc)[:100]}", kind="value")
            return False
        okdb = (blk.get("kind") == dataset.kind and blk.get("N_used") == want_blk["N_used"] and not isinstance(blk.get("N_used"), bool)
                and blk.get("dropped_columns") == want_blk["dropped_columns"])
        rep.add(TITLE_DB, "pass" if okdb else "fail",
                {"form": "supplied-rows (an earlier format's compound over recoded legs: the block is the supplied rows read as "
                         "nucleotide letters; each leg's block is its own model's reading, bound in the leg's report)",
                 **({} if okdb else {"cert": _bounded_view({k: blk.get(k) for k in ("kind", "N_used", "dropped_columns")}), "supplied_rows": want_blk})},
                kind="value")
        return okdb
    rec = blk.get("recoding", None)
    if model_free and isinstance(rec, dict) and rec.get("scheme") == "SR4":
        want_scheme = "SR4"                 # the R0 branch: see the docstring
    # ---- the SHAPE of the recoding sub-block, held in every mode
    if want_scheme is None:
        if "recoding" in blk:
            rep.add(TITLE_DB, "fail",
                    {"why": "a 'recoding' sub-block on a certificate whose model (as the verifier resolves its label) is not a "
                            "recoded model, or on a compound none of whose legs' labels names a recoding (or whose legs disagree), "
                            "or on a model grade (whose block describes the rows as supplied): refused by name -- the recoding is "
                            "decided on the resolved model label(s), never on the block",
                     "model": _text_view(cert.get("model"), 40), "recoding": _bounded_view(rec)}, kind="value")
            return False
    else:
        okrec = (isinstance(rec, dict) and rec.get("scheme") == want_scheme and set(rec) <= {"scheme", "recoded_sha256", "note"}
                 and isinstance(rec.get("recoded_sha256"), str))
        if not okrec:
            rep.add(TITLE_DB, "fail",
                    {"why": f"the resolved model is recoded ({want_scheme}): the block's 'recoding' sub-block must be "
                            "{scheme, recoded_sha256[, note]} with that scheme", "recoding": _bounded_view(rec)}, kind="value")
            return False
    # ---- WITHOUT the dataset: the values are NOT BOUND, and the report says so
    if dataset is None:
        rep.add(TITLE_DB_NOT_BOUND, "skipped",
                {"block": _bounded_view({k: blk.get(k) for k in ("kind", "N_used", "dropped_columns")}),
                 "recoding": (rec or {}).get("scheme") if isinstance(rec, dict) else None,
                 "why": "needs the dataset: kind / N_used / dropped_columns (and a recoded rows' sha) are claims about data not given"},
                kind="skip")
        return True
    # ---- WITH the dataset: the values bound to the data
    if want_scheme is not None:
        if getattr(dataset, "rows", None):
            try:
                from .lanes import r0 as _l0
                dataset = Dataset.from_rows(_l0.recode_rows(dataset.rows, want_scheme), taxa=dataset.taxa, alphabet="nucleotide")
            except Exception as exc:
                if _is_resource_exhaustion(exc):
                    raise
                rep.add(TITLE_DB, "fail", f"the {want_scheme} recoding of the provided rows failed: {type(exc).__name__}: {str(exc)[:100]}",
                        kind="value")
                return False
        if rec.get("recoded_sha256") != getattr(dataset, "sha256", None):
            rep.add(TITLE_DB, "fail",
                    {"why": f"recoding.recoded_sha256 is not the sha256 of the provided rows recoded {want_scheme}",
                     "recorded": _text_view(rec.get("recoded_sha256"), 20), "recoded": str(getattr(dataset, "sha256", None))[:20]},
                    kind="value")
            return False
    okdb = (blk.get("kind") == dataset.kind and blk.get("N_used") == dataset.N and not isinstance(blk.get("N_used"), bool)
            and blk.get("dropped_columns") == dataset.dropped)
    rep.add(TITLE_DB, "pass" if okdb else "fail",
            None if okdb else {"cert": _bounded_view({k: blk.get(k) for k in ("kind", "N_used", "dropped_columns")}),
                                 "dataset": {"kind": dataset.kind, "N_used": dataset.N, "dropped_columns": dataset.dropped}},
            kind="value")
    return okdb


def _rel_diff(a, b):
    try:
        a, b = float(a), float(b)
        m = max(abs(a), abs(b))
        return 0.0 if m == 0 else abs(a - b) / m
    except (TypeError, ValueError, OverflowError):
        return None


def _float_view(v):
    """A float's shortest round-trip text for a report row (repr), or the
    bounded text of a non-number."""
    return repr(float(v)) if _real_number(v) else _text_view(v)


def _module_version_gap(cert, lad):
    """The named reason for an adequacy module-version mismatch: an older
    lane version is a version gap (re-emit), anything else a foreign id."""
    mv = _text_view(cert.get("module_version"), 40)
    if cert.get("module_version") in lad.REGISTER_LAW_TEXTS:
        return (f"certificate module_version {mv} is admitted but its register_law text is not that version's verbatim "
                "statement (lanes.adequacy.REGISTER_LAW_TEXTS)")
    if isinstance(cert.get("module_version"), str) and mv.startswith("'jill-adequacy/v") and cert.get("module_version") != lad.MODULE_VERSION:
        return (f"certificate module_version {mv} predates this verifier's "
                f"admitted versions {sorted(lad.REGISTER_LAW_TEXTS)} (the register-law text changed with it): "
                f"re-emit the certificate with the current package")
    return f"module_version {mv!r} is not the adequacy lane's {lad.MODULE_VERSION}"


def _verify_adequacy(cert, dataset, recompute, rep, strict=False):
    """Compound (kind='adequacy-check') certificates (px.check_adequacy,
    the J5 posterior-predictive check).  Both routes: the model label
    parses and its family is bound to the class system and the declared
    prior; the register-law and module-version strings are the lane's;
    the per-class table is recomputed row by row; the sum identity and
    the discrepancy D (with its backing ratio, per-site log-losses and
    D >= 0) are recomputed from the table; with the dataset the class
    counts are recomputed from it.  Exact route ('R1-adequacy'): every
    evidence digest bound to the pinned R1 engine and rechecked
    (_digest_battery); p_k == w_k Z(n+e_k) / Z(n) in Fraction arithmetic
    from the digests; sum_k p_k == 1 exactly; and, inside the measured
    ceilings (or recompute=True), every summarized evidence recomputed
    through a fresh engine call byte-identically.  Float route
    ('R3-adequacy'): the site-pattern table, the unseen row, the
    fold-class view and the estimator block bound to the table; with the
    dataset and budget <= RECOMPUTE_ADEQUACY_BUDGET_MAX the whole
    importance-sampling pass re-run from the recorded budget and seed.
    Declared limits (module docstring): a consistent same-multiplicity
    digest swap on the exact route and a consistently re-derived float
    table above the budget ceiling are detectable only by the live
    recompute.  Gated (incl. the tamper battery) in validate.py V31."""
    from .lanes import adequacy as lad
    from .router import parse_model
    reg = cert.get("register")
    okr = reg in ("R1-adequacy", "R3-adequacy")
    rep.add("adequacy register is 'R1-adequacy' or 'R3-adequacy'", "pass" if okr else "fail", _text_view(reg, 24), kind="value")
    if not okr:
        return
    oks = (cert.get("module_version") in lad.REGISTER_LAW_TEXTS
           and cert.get("register_law") == lad.REGISTER_LAW_TEXTS.get(cert.get("module_version")))
    rep.add("register-law statement and module version are the adequacy lane's (the statement verbatim for the "
            "certificate's module version: lanes.adequacy.REGISTER_LAW_TEXTS, verifier constants)",
            "pass" if oks else "fail", None if oks else _module_version_gap(cert, lad), kind="value")
    try:
        ms = parse_model(cert.get("model"))
    except Exception as exc:
        if _is_resource_exhaustion(exc):
            raise          # the verifier's own exhaustion: named at the top level, never a value failure
        rep.add("model label parses", "fail", f"{type(exc).__name__}: {exc}"[:120], kind="structure")
        return
    topo = cert.get("topology")
    okt = topo in TOPO_PERM
    rep.add("topology is a quartet key", "pass" if okt else "fail", _text_view(topo, 24), kind="value")
    table = cert.get("table")
    cs = cert.get("class_system") or {}
    ok_struct = (isinstance(table, list) and bool(table) and isinstance(cs, dict)
                 and isinstance(cert.get("discrepancy"), dict)
                 and isinstance(cert.get("predictive_sum_identity"), dict)
                 and isinstance(cert.get("N"), int) and cert.get("n_classes") == len(table))
    rep.add("compound structure (class_system, table, predictive_sum_identity, discrepancy, "
            "N, n_classes == table length)", "pass" if ok_struct else "fail", kind="structure")
    if not (ok_struct and okt):
        return
    if reg == "R1-adequacy":
        _verify_adequacy_exact(cert, ms, dataset, recompute, rep)
    else:
        _verify_adequacy_float(cert, ms, dataset, recompute, rep, strict=strict)


def _verify_adequacy_exact(cert, ms, dataset, recompute, rep):
    from .lanes import adequacy as lad
    from .router import k2p_pair_feasible
    topo, table, N = cert["topology"], cert["table"], _cert_int(cert["N"])
    fam = ms.family
    why = lad.exact_route_refusal(ms)
    okf = (fam in _ADEQ_SYSTEM_OF_FAMILY and why is None
           and cert.get("prior") == lad._declared_prior(ms))
    rep.add("model label is EXACTLY one the exact route emits (an exact R1 family, never a "
            "recoded label or the K2P gate projection -- the lane refuses both by name) "
            "with the class system and the declared prior bound to it (JC -> fold15 + the "
            "JC prior; K2P -> d4-orbit36 + that domain's Lebesgue prior)",
            "pass" if okf else "fail",
            None if okf else {"model": str(cert.get("model"))[:40], "prior": str(cert.get("prior"))[:60],
                              "refusal": (why or "")[:100] or None}, kind="value")
    if not okf:
        return
    system = _adequacy_system(fam)
    cs = cert["class_system"]
    labels = [c["label"] for c in system["classes"]]
    okc = (all(isinstance(r, dict) for r in table)
           and all(cs.get(k) == system[k] for k in ("name", "compression", "sufficient_for"))
           and [r.get("class") for r in table] == labels
           and [r.get("multiplicity") for r in table] == [c["multiplicity"] for c in system["classes"]]
           and cert.get("n_classes") == len(labels))
    rep.add("class system (name, compression, sufficiency) and every table row's class label "
            "and multiplicity bound to the model's declared sufficient-statistic classes "
            "(15 fold classes / 36 D4 orbits, multiplicities summing to 256)",
            "pass" if okc else "fail", kind="value")
    if not okc:
        return
    subs = cert.get("evidence_subcerts")
    subs = subs if isinstance(subs, dict) else {}
    plus = subs.get("Z_plus_class")
    plus = plus if isinstance(plus, dict) else {}
    # the digests are KEYED by class label: exactly the family's labels as a
    # SET (a JSON object is unordered -- a sort_keys=True re-serialisation
    # is the same certificate); the class order below is the family's own
    okd = (isinstance(subs.get("Z_data"), dict) and set(plus) == set(labels)
           and all(isinstance(plus[k], dict) for k in labels))
    rep.add("evidence digests: Z_data plus one Z(n+e_k) digest per class, keyed by exactly the "
            "family's class labels (a set: key order is not read) (each a mapping)",
            "pass" if okd else "fail", kind="structure")
    if not okd:
        return
    digests = {"__data__": subs["Z_data"], **{k: plus[k] for k in labels}}
    values, okb = _digest_battery(digests, fam, ms.domain,
                                  lambda k: N if k == "__data__" else N + 1, rep, "digests")
    if not okb:
        return
    Z0 = values["__data__"]
    rows, bad = [], []
    tot_n = 0
    for r, c in zip(table, system["classes"]):
        try:
            n = _cert_int_field("table row n", r["n"])       # the guarded integer parser: 3.9 refuses by name
            tot_n += n
            p = c["multiplicity"] * values[c["label"]] / Z0
            obs = Fraction(n, N)
            # law F3: each float view the correctly rounded float of its exact
            # rational (the lane's _frac_field: float(Fraction)) -- EXACT
            good = (n >= 0 and _frac(r["predictive"]) == p
                    and _frac(r["observed_freq"]) == obs
                    and _frac(r["residual_pred_minus_obs"]) == p - obs
                    and _fx_all([("predictive.float", r["predictive"].get("float"), float(p), 0.0),
                                 ("observed_freq.float", r["observed_freq"].get("float"), float(obs), 0.0),
                                 ("residual_pred_minus_obs.float", r["residual_pred_minus_obs"].get("float"), float(p - obs), 0.0)])[0])
        except Exception as _exc:
            if _is_resource_exhaustion(_exc):
                raise          # the verifier's own exhaustion: named at the top level, never a value failure
            good = False
            n, p = 0, None
        if not good:
            bad.append(c["label"])
        rows.append({"n": n, "_p_frac": p, "class": c["label"]})
    okn = tot_n == N and N > 0 and (cert.get("dataset") or {}).get("N_used") == N
    rep.add("N == the table's site total == the dataset block's N_used (N > 0)",
            "pass" if okn else "fail", None if okn else {"N": _int_view(N), "table": _int_view(tot_n)}, kind="value")
    # the dataset block bound like every other kind's (EXACTLY {kind, N_used,
    # dropped_columns}, no recoding sub-block on a compound, == the provided
    # dataset's): the ONE binder -- a planted recoding / extra key / wrong kind
    # once rode this kind alone
    _bind_dataset_block(cert, dataset, rep)
    rep.add("every table row recomputed from the digests: p_k == w_k Z(n+e_k) / Z(n), "
            "observed n_k/N and the residual in Fraction arithmetic, float views consistent",
            "pass" if not bad else "fail", bad[:3] or None, kind="value")
    if bad or not okn:
        return
    total = sum((r["_p_frac"] for r in rows), Fraction(0))
    psi = cert["predictive_sum_identity"]
    try:
        oksum = (total == 1 and psi.get("holds") is True and isinstance(psi.get("sum"), dict)
                 and _frac(psi["sum"]) == 1 and _fx_compare("sum.float", psi["sum"].get("float"), 1.0, 0.0)[0])
    except _STRUCTURAL_ERRORS:
        oksum = False
    rep.add("sum identity sum_k p_k == 1 recomputed as an exact Fraction identity; the "
            "displayed identity block bound to it", "pass" if oksum else "fail",
            None if oksum else str(total)[:40], kind="value")
    want = lad._discrepancy_exact(rows, N)
    disc = cert["discrepancy"]
    try:
        # law F3: the three per-site views are log views of exact rationals
        # (the backing ratio, the saturated product) divided by N -- each under
        # its derived envelope (_disc_exact_envs)
        envD, envS, envP = _disc_exact_envs(rows, N, want)
        okD = (disc.get("name") == lad.DISCREPANCY_NAME
               and _frac(disc["exact_backing_exp_N_D"]) == _frac(want["exact_backing_exp_N_D"])
               and disc["exact_backing_exp_N_D"] == want["exact_backing_exp_N_D"]
               and _fx_all([("D_nats_per_site", disc.get("D_nats_per_site"), want["D_nats_per_site"], envD),
                            ("saturated_logloss_per_site", disc.get("saturated_logloss_per_site"), want["saturated_logloss_per_site"], envS),
                            ("predictive_logloss_per_site", disc.get("predictive_logloss_per_site"), want["predictive_logloss_per_site"], envP)])[0]
               and float(disc["D_nats_per_site"]) >= 0.0
               and _frac(want["exact_backing_exp_N_D"]) >= 1)
    except Exception as _exc:
        if _is_resource_exhaustion(_exc):
            raise          # the verifier's own exhaustion: named at the top level, never a value failure
        okD = False
    rep.add("discrepancy D recomputed from the table: the exact backing ratio exp(N D) "
            "byte-identical, D = ln(ratio)/N, the per-site saturated and predictive "
            "log-losses, D >= 0 (Gibbs)", "pass" if okD else "fail", kind="value")
    if dataset is None:
        rep.add("class counts recomputed from the dataset", "skipped", "needs the dataset", kind="skip")
        rep.add("full exact recomputation of every summarized evidence", "skipped",
                "needs the dataset (and recompute enabled)", kind="skip")
        return
    if str(cert.get("model", "")).startswith("JC-SR4"):
        rep.add("class counts recomputed from the dataset", "fail",
                "the adequacy lane runs on the 4-state alphabet; a JC-SR4 label cannot "
                "have produced this table", kind="refusal")
        return
    if fam == "K2P" and not dataset.raw_available:
        rep.add("class counts recomputed from the dataset", "fail",
                "K2P adequacy needs raw pattern counts; a folded dataset cannot have produced "
                "the 36-class table", kind="refusal")
        return
    try:
        base = lad._base_dataset(dataset, system)
        counts = lad._class_counts(base, topo, system)
        okcnt = ([counts[c["label"]] for c in system["classes"]] == [r["n"] for r in rows]
                 and base.N == N)
    except Exception as exc:
        if _is_resource_exhaustion(exc):
            raise          # the verifier's own exhaustion: named at the top level, never a value failure
        okcnt, counts = False, f"{type(exc).__name__}: {exc}"[:100]
    rep.add("class counts n_k and N recomputed from the dataset in the certificate's topology "
            "frame", "pass" if okcnt else "fail", None if okcnt else counts, kind="value")
    if not okcnt or recompute is False:
        rep.add("full exact recomputation of every summarized evidence", "skipped",
                "needs matching class counts and recompute enabled", kind="skip")
        return
    m_stat = base.stats(topo).m
    if fam == "JC":
        feasible = N <= RECOMPUTE_N_MAX and (m_stat is None or m_stat <= RECOMPUTE_ADEQUACY_JC_M_MAX)
        why = (f"N={N}, m={m_stat}: above the auto ceiling (N <= {RECOMPUTE_N_MAX}, "
               f"m <= {RECOMPUTE_ADEQUACY_JC_M_MAX}) for 16 gate-mode evidences")
    else:
        feasible = N <= RECOMPUTE_ADEQUACY_K2P_N_MAX and k2p_pair_feasible(N, m_stat)[0]
        why = (f"N={N}: above the auto ceiling (N <= {RECOMPUTE_ADEQUACY_K2P_N_MAX}) for 37 "
               f"pair-mode evidences, or outside the pair envelope")
    if not (feasible or recompute is True):
        rep.add("full exact recomputation of every summarized evidence", "skipped",
                why + "; verification rests on the digest battery (engine id + bounds) and "
                      "the table identities; recompute=True forces it", kind="skip")
        return
    from .evidence import evidence
    mism = []
    try:
        r0 = evidence(base, topo, model=ms.name, register="R1")
        if (str(r0.value.numerator), str(r0.value.denominator)) != (
                digests["__data__"]["value"]["num"], digests["__data__"]["value"]["den"]):
            mism.append("Z_data")
        for c in system["classes"]:
            ds_k = lad._ds_plus_class(base, topo, system, c)
            rk = evidence(ds_k, topo, model=ms.name, register="R1")
            dg = digests[c["label"]]
            if (str(rk.value.numerator), str(rk.value.denominator)) != (dg["value"]["num"], dg["value"]["den"]):
                mism.append(c["label"])
    except Exception as exc:
        if _is_resource_exhaustion(exc):
            raise          # the verifier's own exhaustion: named at the top level, never a value failure
        mism.append(f"{type(exc).__name__}: {exc}"[:100])
    rep.add("full exact recomputation: Z(n) and every Z(n+e_k) recomputed through a fresh "
            "engine call, byte-identical to the digests", "pass" if not mism else "fail",
            mism[:3] or None, kind="value")


# the labeled R3 adequacy route's DISPLAYED engine texts (the pinned lanes/adequacy.py writes exactly these beside
# its sha-bound identity; the verifier's copy, exercised on every honest adequacy certificate the gates build)
R3_ADEQUACY_ENGINE_LANE_TEXT = "phyloexact.lanes.adequacy (labeled R3 route: self-normalized importance sampling)"
R3_ADEQUACY_ENGINE_MODE = "r3-adequacy"


def _verify_adequacy_float(cert, ms, dataset, recompute, rep, strict=False):
    from .lanes import adequacy as lad
    from .dataset import fold_label
    topo, table, N = cert["topology"], cert["table"], _cert_int(cert["N"])
    fam = ms.family
    okf = (fam in lad._R3_DIMS and lad.exact_route_refusal(ms) is None
           and cert.get("prior") == lad._declared_prior(ms)
           and cert.get("float_class") is True)
    rep.add("model family has a declared cube prior on the labeled route (HKY85, "
            "GTR+Gamma4-Yang, JC69; never a recoded label or the gate projection) with the "
            "declared prior bound to it; float_class flagged",
            "pass" if okf else "fail",
            None if okf else {"model": str(cert.get("model"))[:40], "prior": str(cert.get("prior"))[:60]}, kind="value")
    # the labeled route is package code: ONE sha-bound engine identity, the
    # adequacy lane's own module pin, resolved from the shipped pin table
    ident = _engine_identity(cert, rep)
    oki = ident == "adequacy_lane"
    rep.add("engine identity is the adequacy lane's own module pin (phyloexact/lanes/"
            "adequacy.py, sha == its pin): the importance-sampling pass ran in this package",
            "pass" if oki else "fail", None if oki else {"identity": ident}, kind="value")
    # the DISPLAYED engine.lane / engine.mode texts are the labeled route's own constants (lanes.adequacy), byte for
    # byte, and the engine block carries exactly the identity keys plus those two
    _eng_a = cert.get("engine") if isinstance(cert.get("engine"), dict) else {}
    okem = (_eng_a.get("lane") == R3_ADEQUACY_ENGINE_LANE_TEXT and _eng_a.get("mode") == R3_ADEQUACY_ENGINE_MODE
            and set(_eng_a) == {"pin", "path", "sha256", "lane", "mode"})
    rep.add("adequacy engine block's displayed texts BOUND: engine.lane and engine.mode are EXACTLY the labeled R3 "
            "route's own texts (verify.R3_ADEQUACY_ENGINE_LANE_TEXT / R3_ADEQUACY_ENGINE_MODE, the pinned lane's engine "
            "block) and the block is exactly {pin, path, sha256, lane, mode}", "pass" if okem else "fail",
            None if okem else {"lane": _text_view(_eng_a.get("lane"), 60), "mode": _text_view(_eng_a.get("mode"), 30),
                               "keys": sorted(str(k)[:20] for k in _eng_a)[:8]}, kind="value")
    cs = cert["class_system"]
    okc = isinstance(cs, dict) and cs.get("name") == "site-pattern" and cs.get("compression") == "site-pattern"
    rep.add("class system is the site-pattern statistic", "pass" if okc else "fail", kind="value")
    est = cert.get("estimator")
    est = est if isinstance(est, dict) else {}
    info_e = None
    try:
        # the budget and the seed through the ONE guarded integer parser
        # (_cert_int: a float, a float string or exponent notation refused
        # by name -- int() once read 2000.9 as 2000 and reproduced at it)
        budget, seed = _cert_int(est["budget"]), _cert_int(est["seed"])
        # the ESS through the ONE float type law (_cert_float_view: a JSON
        # real -- a bool, an integer literal, a string or NaN refused by name)
        ess = _cert_float_view("estimator.ess", est.get("ess"))
        oke = (budget > 0 and 0 < ess <= budget and est.get("method") == lad.R3_ESTIMATOR_METHOD
               and est.get("warning") == lad.R3_ESTIMATOR_WARNING)
        if not oke:
            info_e = {"budget": budget, "seed": seed, "ess": ess}
    except _STRUCTURAL_ERRORS as exc:
        oke, budget, seed = False, None, None
        info_e = f"{type(exc).__name__}: {exc}"[:160]
    rep.add("estimator block: the lane's importance-sampling method and warning strings "
            "verbatim, with budget and seed through the guarded integer parser (a float / float "
            "string refused by name) and 0 < ESS <= budget", "pass" if oke else "fail", info_e, kind="value")
    if not (okf and oki and okc and oke and all(isinstance(r, dict) for r in table)):
        if not all(isinstance(r, dict) for r in table):
            rep.add("table rows are mappings", "fail", kind="structure")
        return
    pats = [r.get("class") for r in table[:-1]]
    unseen = table[-1]
    tot_n = 0
    bad = []
    for r in table[:-1]:
        try:
            n = _cert_int_field("table row n", r["n"]); tot_n += n     # the guarded integer parser
            # the float views held to the JSON real type (a padded string once
            # passed through float()): _cert_float_view refuses by name
            p = _cert_float_view("predictive.float", r["predictive"]["float"])
            se = _cert_float_view("predictive.mc_se", r["predictive"]["mc_se"])
            _cert_float_view("observed_freq.float", r["observed_freq"]["float"])
            _cert_float_view("residual_pred_minus_obs.float", r["residual_pred_minus_obs"]["float"])
            good = (isinstance(r["class"], str) and len(r["class"]) == 4 and set(r["class"]) <= set("ACGT")
                    and r.get("multiplicity") == 1 and n >= 1 and se >= 0 and 0 <= p <= 1
                    # law F2: observed n / N and the residual p - n / N in the
                    # lane's own arithmetic -- EXACT
                    and _fx_all([("observed_freq.float", r["observed_freq"]["float"], n / N, 0.0),
                                 ("residual_pred_minus_obs.float", r["residual_pred_minus_obs"]["float"], p - n / N, 0.0)], F2_LAW)[0])
        except Exception as _exc:
            if _is_resource_exhaustion(_exc):
                raise          # the verifier's own exhaustion: named at the top level, never a value failure
            good = False
        if not good:
            bad.append(r.get("class"))
    try:
        oku = (str(unseen["class"]).startswith("(unseen") and _cert_int_field("unseen row n", unseen["n"]) == 0
               and unseen["multiplicity"] == 256 - len(pats)
               and _cert_float_view("unseen observed_freq.float", unseen["observed_freq"]["float"]) == 0.0
               and (_cert_float_view("unseen residual.float", unseen["residual_pred_minus_obs"]["float"])
                    == _cert_float_view("unseen predictive.float", unseen["predictive"]["float"]))
               and _cert_float_view("unseen predictive.mc_se", unseen["predictive"]["mc_se"]) >= 0)
    except Exception as _exc:
        if _is_resource_exhaustion(_exc):
            raise          # the verifier's own exhaustion: named at the top level, never a value failure
        oku = False
    okn = tot_n == N and N > 0 and (cert.get("dataset") or {}).get("N_used") == N
    okp = pats == sorted(pats) and len(set(pats)) == len(pats)
    rep.add("table: every observed row a distinct raw ACGT pattern in sorted order with "
            "multiplicity 1, observed n/N and residual consistent; the last row the unseen "
            "aggregate (256 - observed patterns, n = 0); N == the site total == N_used",
            "pass" if not bad and oku and okn and okp else "fail",
            None if not bad and oku and okn and okp else {"bad_rows": bad[:3], "unseen": oku, "N": okn, "order": okp}, kind="value")
    if bad or not (oku and okn and okp):
        return
    # law F2: the rows' bound predictives sum to 1 within the derived envelope
    # of a (P+1)-term float sum whose last term is 1 - (the others' sum) --
    # 4 (P + 2) u -- and the identity block's float is that sum under the same
    # envelope (the lane sums with numpy, the verifier in row order)
    psum = 0.0
    for r in table:
        psum += _cert_float_view("predictive.float", r["predictive"]["float"])
    psi = cert["predictive_sum_identity"]
    env_sum = 4.0 * (len(table) + 2) * U_FLOAT
    oksum = (abs(psum - 1.0) <= env_sum and psi.get("holds") is True
             and _fx_compare("sum.float", psi.get("sum", {}).get("float") if isinstance(psi.get("sum"), dict) else None, psum, env_sum, F2_LAW)[0])
    rep.add("table rows plus the unseen row sum to 1 within float rounding; the identity block "
            "bound to it", "pass" if oksum else "fail", None if oksum else psum, kind="value")
    fv = cert.get("fold_class_view")
    fv = fv if isinstance(fv, dict) else {}
    view = {}
    for r in table[:-1]:
        lab = fold_label(r["class"])
        v = view.setdefault(lab, {"n": 0, "predictive_float": 0.0})
        v["n"] += _cert_int_field("table row n", r["n"]); v["predictive_float"] += _cert_float_view("predictive.float", r["predictive"]["float"])
    rows_v = fv.get("rows")
    rows_v = rows_v if isinstance(rows_v, dict) else {}
    try:
        # the view's counts through the guarded integer parser (3.0, True and
        # '1e30000000' once compared equal to an int or ran unbounded)
        okv = (set(rows_v) == set(view)
               and all(isinstance(rows_v[k], dict)
                       and _cert_int_field("fold_class_view row n", rows_v[k].get("n")) == view[k]["n"]
                       and _fx_compare("predictive_float", rows_v[k].get("predictive_float"), view[k]["predictive_float"], 0.0, F2_LAW)[0]
                       for k in view)
               and _fx_compare("unseen_mass_float", fv.get("unseen_mass_float"),
                               _cert_float_view("unseen predictive.float", unseen["predictive"]["float"]), 0.0, F2_LAW)[0])
        info_v = None
    except (TypeError, ValueError) as _exc:
        okv, info_v = False, f"{type(_exc).__name__}: {_exc}"[:160]
    rep.add("fold-class view recomputed from the site-pattern rows (n and predictive mass per "
            "fold label, the counts through the guarded integer parser; unseen mass == the unseen row)",
            "pass" if okv else "fail", info_v, kind="value")
    rows = [{"class": r["class"], "n": _cert_int_field("table row n", r["n"]),
             "predictive": {"float": _cert_float_view("predictive.float", r["predictive"]["float"])}} for r in table]
    want = lad._discrepancy_float(rows, N)
    # the labeled route sums its float discrepancy in the CANONICAL frame's row
    # order (lanes.r3.adequacy_r3_canonical: record-order invariance), which the
    # verifier derives from the certificate's taxa names and topology key alone
    # (adequacy_rows_canonical_order); a table summed in its own row order (the
    # arithmetic of a certificate written before the frame law) is the other
    # order.  BOTH recomputations always run and the block verifies when it is
    # either one under the derived envelope -- the two orders differ by float
    # re-association only, and nothing the certificate says selects which
    want_c = None
    try:
        _tx = cert.get("taxa")
        if isinstance(_tx, list) and len(_tx) == 4 and all(isinstance(t, str) for t in _tx) and topo in TOPO_PERM:
            from .lanes.r3 import adequacy_rows_canonical_order as _arco
            _rows_c = _arco(_tx, topo, rows[:-1]) + [rows[-1]]
            if [r["class"] for r in _rows_c] != [r["class"] for r in rows]:
                want_c = lad._discrepancy_float(_rows_c, N)
    except Exception as _exc:          # a frame that cannot be derived: the row-order recomputation stands alone
        if _is_resource_exhaustion(_exc):
            raise
        want_c = None
    disc = cert["discrepancy"]
    # law F2: the lane's own float formula on the bound predictives, under the
    # derived libm envelope of its n_k-weighted logarithms (_disc_float_envs)
    envD, envS, envP = _disc_float_envs(rows, N, want)
    # the float route's discrepancy is over RAW SITE-PATTERN classes and says so
    # by NAME: its three per-site views carry the site-pattern field names
    # (certs.SITE_PATTERN_DISCREPANCY_FIELDS), never the fold-class names of
    # the exact routes -- a block under the fold-class names fails this row
    _SPF = _cx.SITE_PATTERN_DISCREPANCY_FIELDS
    # the block's FORM is read off the FIELD SET it carries, never off the
    # suite label (structural law: inside the window the label is
    # informational): the site-pattern names (this package) => the
    # site-pattern statistic's name and classes; the three views under the
    # fold-class field names with the shared statistic name (the form
    # format 0.2.0 wrote) => read under those names -- the values are
    # recomputed all the same, from the same table rows
    _legacy_form = (all(k in disc for k in _SPF) and not any(v_ in disc for v_ in _SPF.values()))
    if _legacy_form:
        _SPF = {k: k for k in _SPF}
        _want_name, _want_classes = lad.DISCREPANCY_NAME, disc.get("classes")
    else:
        _want_name, _want_classes = _cx.SITE_PATTERN_DISCREPANCY_NAME, "site-pattern"
    def _disc_views_ok(w_):
        return _fx_all([(_SPF["D_nats_per_site"], disc.get(_SPF["D_nats_per_site"]), w_["D_nats_per_site"], envD),
                        (_SPF["saturated_logloss_per_site"], disc.get(_SPF["saturated_logloss_per_site"]), w_["saturated_logloss_per_site"], envS),
                        (_SPF["predictive_logloss_per_site"], disc.get(_SPF["predictive_logloss_per_site"]), w_["predictive_logloss_per_site"], envP)],
                       F2_LAW)[0]

    try:
        okD = (disc.get("name") == _want_name and disc.get("classes") == _want_classes
               and (_legacy_form or not any(k in disc for k in _cx.SITE_PATTERN_DISCREPANCY_FIELDS))
               and disc.get("exact_backing_exp_N_D") is None
               and disc.get("float_class") is True
               and (_disc_views_ok(want) or (want_c is not None and _disc_views_ok(want_c)))
               and float(disc.get(_SPF["D_nats_per_site"])) >= 0.0)
    except (TypeError, ValueError):
        okD = False
    rep.add("discrepancy D recomputed from the table (float route: no exact backing claimed), "
            "the per-site log-losses, D >= 0; the block names the SITE-PATTERN statistic (its own "
            "field names, never the fold-class names of the exact routes)", "pass" if okD else "fail", kind="value")
    # the two budget ceilings need NO reproduction: read off the certificate
    # alone and refused BY NAME in every mode, with or without the dataset,
    # BEFORE any return that would turn the row into a skip (the dataset-None
    # and recompute=False returns must never pre-empt them; the R3 point's
    # ceiling row is ordered the same way)
    # the adequacy route's FLOOR (router.R3_BUDGET_MIN['adequacy'], the ONE
    # table the front door and the lane read): a budget below the floor is
    # refused by name for every suite version (an MC standard error from a
    # handful of draws is not one).  The EFFECTIVE-DRAW fact (the ESS against
    # router.R3_ADEQUACY_ESS_MIN) is the verifier's own row below
    # (_ess_disclosure), never a law keyed on the lane's note.
    from .router import R3_BUDGET_MIN as _R3MIN_A, R3_ADEQUACY_ESS_MIN as _ESSMIN
    okfl = budget >= _R3MIN_A["adequacy"]
    rep.add("estimator budget at or above the adequacy route's floor (router.R3_BUDGET_MIN['adequacy']; refused by "
            "name below it for every suite version)", "pass" if okfl else "fail",
            None if okfl else {"budget": budget, "floor": _R3MIN_A["adequacy"]}, kind="refusal")
    _notes_a = [n for n in (cert.get("notes") or []) if isinstance(n, str)]
    _flag = any(_low_ess_claim(n) for n in _notes_a)      # the low-ESS claim FAMILY (normalised), never one exact prefix

    _ess_rerun = []          # the re-run's ESS when the pass was reproduced below
    _adequacy_float_reproduce(cert, ms, dataset, recompute, rep, budget, seed, ess, topo, table, pats, N, lad, _ess_rerun)
    if _ess_rerun:
        _adequacy_ess_disclosure(rep, _ess_rerun[0], "the verifier's own re-run", _flag, strict, _ESSMIN)
    else:
        _adequacy_ess_disclosure(rep, ess, "the certificate's record, UNVERIFIED in this run (the pass was not re-run here: see the re-run row)",
                                 _flag, strict, _ESSMIN, reproduced=False)


def _adequacy_ess_disclosure(rep, ess_fact, source, flag, strict, essmin, reproduced=True):
    """SPEC 'Verifier-stated disclosures': the effective-draw FACT is the
    verifier's own -- its re-run's ESS when the pass was reproduced here,
    else the record (bound to the re-run by law F1 wherever it is
    reproduced) -- stated as its own row on EVERY R3 adequacy table; a
    contradicting certificate claim (``flag``: the lane's low-ESS note
    present) fails by name; an absent flag is not a failure (the row states
    the fact); under strict=True a low-ESS table is refused on the fact.
    Nothing reads the notes for the verdict, the suite label or the recorded
    engine sha."""
    low = float(ess_fact) < float(essmin)
    if reproduced:
        fact = ("LOW ESS: the table's MC standard errors are NOT converged (raise the budget)" if low
                else "the ESS is at or above the floor")
    else:
        # nothing binds the recorded ESS in a run that did not reproduce the
        # pass: no definite fact is stated from an unverified number
        fact = (f"ESS NOT DETERMINED here (the re-run was skipped or refused: see the re-run row); the certificate "
                f"RECORDS ess = {_float_view(ess_fact)} ({'below' if low else 'at or above'} the floor AS RECORDED, unverified)")
    rep.add("the verifier's effective-draw fact (the estimator ESS against router.R3_ADEQUACY_ESS_MIN; stated by "
            "the verifier on every R3 adequacy table from its own re-run when the pass was reproduced here -- else "
            "NOT DETERMINED, the recorded value quoted as unverified; never read off the notes, the suite label or the "
            "recorded engine sha)",
            "pass", {"ess": _float_view(ess_fact), "floor": essmin, "source": source, "reproduced_here": bool(reproduced),
                     "fact": fact}, kind="info", informational=True)
    if not reproduced:
        # the ESS is NOT DETERMINED here, so NOTHING is decided on the recorded
        # number: the contradiction row is not decided either (a named skip),
        # and strict's refusal below is the not-reproduced refusal of the re-run
        # row, never a verdict read off an unverified ESS
        rep.add("no certificate claim contradicts the verifier's effective-draw fact (a 'low effective sample size' "
                "claim on a table whose ESS is at or above the floor fails by name; an absent flag on a low-ESS table is "
                "not a failure -- the verifier's own row states the fact)", "skipped",
                {"why": "NOT DECIDED: the effective-draw fact is not determined in this run (the pass was not re-run here), so a "
                        "claim cannot be held against it; nothing is read off the recorded ESS",
                 "claim_present": bool(flag), "recorded_ess_unverified": _float_view(ess_fact), "floor": essmin}, kind="skip")
        return
    contra = flag and not low
    rep.add("no certificate claim contradicts the verifier's effective-draw fact (a 'low effective sample size' "
            "claim on a table whose ESS is at or above the floor fails by name; an absent flag on a low-ESS table is "
            "not a failure -- the verifier's own row states the fact)", "fail" if contra else "pass",
            {"claim": "low effective sample size", "ess": _float_view(ess_fact), "floor": essmin} if contra else None,
            kind="value")
    if low and strict:
        rep.add("strict mode: an R3 adequacy table whose estimator ESS lies below router.R3_ADEQUACY_ESS_MIN is "
                "refused (its MC standard errors are not converged; decided on the verifier's fact, never on the "
                "notes) -- raise the budget and re-emit", "fail",
                {"ess": _float_view(ess_fact), "floor": essmin, "source": source}, kind="refusal")


def _adequacy_float_reproduce(cert, ms, dataset, recompute, rep, budget, seed, ess, topo, table, pats, N, lad, _ess_rerun):
    """The R3 adequacy table's ceilings, dataset binding and seeded re-run
    (law F1); appends the re-run's ESS to ``_ess_rerun`` when the pass was
    reproduced."""
    IS_ROW = "importance-sampling pass re-run from budget + seed"
    _bind_dataset_block(cert, dataset, rep)
    if budget > RECOMPUTE_BUDGET_FORCE_MAX:
        rep.add(IS_ROW, "fail",
                f"estimator budget {budget} is above the shared R3 budget ceiling "
                f"RECOMPUTE_BUDGET_FORCE_MAX = router.R3_BUDGET_MAX = {RECOMPUTE_BUDGET_FORCE_MAX} (the front "
                f"door refuses such a request by name, so no shipped route emitted this certificate): "
                f"the re-run is refused by name in every recompute mode, with or without the dataset", kind="refusal")
        return
    if budget > RECOMPUTE_ADEQUACY_BUDGET_MAX and recompute is not True:
        # an unreproduced budget would leave every predictive, its MC standard
        # error and the ESS unverified; that is a failure by name, never a skip
        # a certificate field selects (the R3 point rule, RECOMPUTE_BUDGET_MAX) --
        # recompute=True reproduces it at full cost
        rep.add(IS_ROW, "fail",
                f"estimator budget {budget} is above the adequacy re-run ceiling "
                f"RECOMPUTE_ADEQUACY_BUDGET_MAX = {RECOMPUTE_ADEQUACY_BUDGET_MAX}: every predictive, "
                f"its MC standard error and the ESS are unreproduced (a failure by name under recompute='auto' "
                f"and recompute=False alike, with or without the dataset); pass recompute=True to "
                f"reproduce at full cost", kind="refusal")
        return
    if dataset is None:
        rep.add("site-pattern counts recomputed from the dataset", "skipped", "needs the dataset", kind="skip")
        rep.add(IS_ROW, "skipped", "needs the dataset (and recompute enabled)", kind="skip")
        return
    if not dataset.raw_available:
        rep.add("site-pattern counts recomputed from the dataset", "fail",
                "the labeled route needs raw pattern counts; a folded dataset cannot have "
                "produced a site-pattern table", kind="refusal")
        return
    obs = dict(sorted(dataset.raw_pattern_counts(TOPO_PERM[topo]).items()))
    okcnt = (list(obs) == pats and [obs[p] for p in pats] == [_cert_int_field("table row n", r["n"]) for r in table[:-1]]
             and dataset.N == N)
    rep.add("site-pattern counts recomputed from the dataset in the certificate's topology "
            "frame", "pass" if okcnt else "fail", kind="value")
    if not okcnt:
        # the counts recomputed from the dataset (a verifier computation) do
        # not match: the mismatch failed by name above; no re-run on them
        rep.add("importance-sampling pass re-run from budget + seed", "skipped",
                "the site-pattern counts recomputed from the dataset do not match the "
                "table (failed by name above): no re-run on mismatched counts", kind="skip")
        return
    if recompute is False:
        rep.add(IS_ROW, "skipped",
                "recompute=False (the caller disabled every recompute; the dataset was given)", kind="skip")
        return
    try:
        # the pass re-run through the ONE function the producer calls
        # (lanes.r3.adequacy_r3_canonical: the canonical frame, the table
        # expressed back in the certificate's frame) -- record-order invariant.
        # A certificate an EARLIER package wrote ran the pass in the caller's
        # record-order frame (the lane's own route on the dataset as given):
        # when the canonical re-run does not reproduce the table, that frame is
        # re-run too and the row says WHICH frame reproduced it -- both are the
        # same seeded computation on the same rows, differing only in the taxon
        # order the draws were laid against; an honest table of either frame
        # verifies, a table of neither fails by name
        from .lanes.r3 import adequacy_r3_canonical as _adequacy_r3_canonical
        blk = _adequacy_r3_canonical(dataset, topo, ms, budget, seed, [])
        frame_used = "the canonical frame (lanes.r3.adequacy_r3_canonical)"

        def _table_matches(blk_):
            if len(blk_["table"]) != len(table):
                return False
            B_ = _repro_bound(N, _repro_k_states(ms.name), budget)
            for a_, b_ in zip(blk_["table"], table):
                if a_["class"] != b_["class"]:
                    return False
                unseen_ = str(a_["class"]).startswith("(unseen")
                pa_, pb_ = float(a_["predictive"]["float"]), b_["predictive"].get("float")
                sc_ = 1.0 if unseen_ else max(abs(pa_), abs(float(pb_)) if _real_number(pb_) else abs(pa_))
                if not _f1_compare(cert, "predictive.float", pb_, pa_, 2.0 * B_ * sc_, "")[0]:
                    return False
            return True
        if not _table_matches(blk):
            try:
                blk_rec = lad._r3_route(dataset, topo, ms, budget, seed, [])
            except Exception as _exc_f:
                if _is_resource_exhaustion(_exc_f):
                    raise
                blk_rec = None
            if blk_rec is not None and _table_matches(blk_rec):
                blk = blk_rec
                frame_used = ("the certificate's own record-order frame (lanes.adequacy._r3_route on the rows as given: the "
                              "arithmetic of a certificate written before the canonical frame; the canonical re-run did not "
                              "reproduce it and this one does)")
        # law F1 (SPEC 'The float law'): the pass is a SEEDED REPRODUCTION.
        # Its log-weights are per-site log-likelihood sums, so B(N, k, budget)
        # bounds them; a predictive is a ratio of two weight sums (relative
        # bound 2B), an MC standard error moves by at most 2B(se + p), the ESS
        # (a ratio of squared sums) by 4B relative.  On the producing build
        # the difference is 0; the recorded snapshot is printed, never read.
        B_a = _repro_bound(N, _repro_k_states(ms.name), budget)
        formula = (f"B = 2*{REPRO_SAFETY}*2^-53*({REPRO_C0}*k*N + d(n)) with N = {N}, k = {_repro_k_states(ms.name)}, n = {budget}, "
                   f"d(n) = ceil(log2 n) + {REPRO_C1} = {_repro_depth(budget)} (pairwise reduction depth); "
                   "predictive 2B relative, mc_se 2B(se + p) absolute, ess 4B relative")

        def _row_ok(a, b):
            # an observed row's predictive: relative 2B; the unseen row's (one
            # minus the observed mass): absolute 2B; an MC standard error: 2B(se + p)
            unseen_row = str(a["class"]).startswith("(unseen")
            pa, sa = float(a["predictive"]["float"]), float(a["predictive"]["mc_se"])
            pb, sb = b["predictive"].get("float"), b["predictive"].get("mc_se")
            scale_p = 1.0 if unseen_row else max(abs(pa), abs(float(pb)) if _real_number(pb) else abs(pa))
            okp_ = _f1_compare(cert, "predictive.float", pb, pa, 2.0 * B_a * scale_p, formula)[0]
            oks_ = _f1_compare(cert, "predictive.mc_se", sb, sa, 2.0 * B_a * (abs(sa) + scale_p), formula)[0]
            return okp_, oks_

        diffs = []
        for a, b in zip(blk["table"], table):
            okp_, oks_ = _row_ok(a, b)
            if not (a["class"] == b["class"] and okp_ and oks_):
                diffs.append((a["class"], {"predictive": (_float_view(b["predictive"]["float"]), _float_view(a["predictive"]["float"])),
                                           "mc_se": (_float_view(b["predictive"]["mc_se"]), _float_view(a["predictive"]["mc_se"])),
                                           "outside": [f_ for f_, ok_ in (("predictive", okp_), ("mc_se", oks_), ("class", a["class"] == b["class"])) if not ok_]}))
        ess_v = float(blk["estimator"]["ess"])
        _ess_rerun.append(ess_v)
        okess_, how_ess = _f1_compare(cert, "estimator.ess", ess, ess_v, 4.0 * B_a * max(abs(ess_v), 1.0), formula)
        okre = len(blk["table"]) == len(table) and not diffs and okess_
        # the largest relative difference over the table and the ESS (0 on the
        # producing build; ulps across builds), reported beside the bound
        try:
            _rd = [_rel_diff(b["predictive"]["float"], a["predictive"]["float"]) for a, b in zip(blk["table"], table)]
            _rd += [_rel_diff(b["predictive"]["mc_se"], a["predictive"]["mc_se"]) for a, b in zip(blk["table"], table)]
            _rd.append(_rel_diff(ess, ess_v))
            worst_rel = max(x for x in _rd if isinstance(x, (int, float)))
        except (TypeError, ValueError, KeyError):
            worst_rel = None
        info = ({"law": F1_LAW, "bound": B_a, "difference": worst_rel, "difference_kind": "largest relative difference over the "
                 "predictives, MC standard errors and the ESS (relative bound 2B / 4B)", "frame": frame_used, "derived": formula,
                 **_build_note(cert)} if okre else
                {"law": F1_LAW, "rows_differing": len(diffs), "first": diffs[:2], "ess": (_float_view(ess), _float_view(ess_v)),
                 "bound": B_a, "derived": formula, "frame": "neither the canonical frame nor the record-order frame reproduces the table",
                 **_build_note(cert),
                 "verdict": "a value of the table is not the re-run's within the derived reproduction bound"})
    except Exception as exc:
        if _is_resource_exhaustion(exc):
            raise          # the verifier's own exhaustion: named at the top level, never a value failure
        okre, info = False, f"{type(exc).__name__}: {exc}"[:120]
    rep.add("importance-sampling pass re-run from the recorded budget + seed reproduces every "
            "predictive, its MC standard error and the ESS (in the canonical frame, or -- for a certificate an earlier "
            "package wrote in the caller's record order -- in that frame: the row's info names which)",
            "pass" if okre else "fail", info, kind="value")


def _verify_prior_predictive(cert, recompute, rep):
    """Certificates of kind 'prior-predictive' (px.prior_predictive): the
    zero-site limit of the predictive chain, pi_k = w_k Z({rep_k: 1}) /
    vol.  The model is an exact family with the class system, the
    declared prior and the prior's total mass vol bound to it; the
    certificate names no dataset; every one-site evidence digest is
    bound to the pinned engine and rechecked (_digest_battery); every
    probability is recomputed from its digest in Fraction arithmetic and
    the sum identity as an exact identity; and -- unless recompute is
    False -- every one-site evidence is recomputed through a fresh
    engine call on the class representative the certificate itself
    defines (always seconds-scale: one site per class).  Gated in
    validate.py V31."""
    from .evidence import _prior_volume, evidence
    from .lanes import adequacy as lad
    from .router import parse_model
    okr = cert.get("register") == "R1-adequacy"
    rep.add("register is 'R1-adequacy' (the exact prior predictive)", "pass" if okr else "fail",
            cert.get("register"), kind="value")
    try:
        ms = parse_model(cert.get("model"))
    except Exception as exc:
        if _is_resource_exhaustion(exc):
            raise          # the verifier's own exhaustion: named at the top level, never a value failure
        rep.add("model label parses", "fail", f"{type(exc).__name__}: {exc}"[:120], kind="structure")
        return
    fam = ms.family
    why = lad.exact_route_refusal(ms)
    okf = (fam in _ADEQ_SYSTEM_OF_FAMILY and why is None
           and cert.get("prior") == lad._declared_prior(ms))
    rep.add("model label is EXACTLY one the prior predictive emits (an exact R1 family, never "
            "a recoded label or the K2P gate projection) with the declared prior bound to it",
            "pass" if okf else "fail",
            None if okf else {"model": str(cert.get("model"))[:40], "refusal": (why or "")[:100] or None}, kind="value")
    okd = (cert.get("dataset_sha256") is None and cert.get("taxa") is None
           and (cert.get("dataset") or {}).get("N_used") == 0)
    rep.add("the certificate names no dataset (zero conditioning sites: dataset_sha256 and taxa "
            "are None, N_used = 0)", "pass" if okd else "fail", kind="value")
    # the block EXACTLY the lane's zero-site constant (no dataset exists for
    # the kind, so no binder against data: the shape itself is the law --
    # no extra key, no other kind or dropped_columns, no recoding sub-block;
    # the note optional and, when present, the lane's sentence verbatim)
    blk_pp = cert.get("dataset")
    want_pp = lad.PRIOR_PREDICTIVE_DATASET_BLOCK
    okdb = (isinstance(blk_pp, dict) and set(blk_pp) | {"note"} == set(want_pp)
            and all(type(blk_pp.get(k)) is type(want_pp[k]) and blk_pp.get(k) == want_pp[k]
                    for k in blk_pp))
    rep.add("the dataset block is EXACTLY the lane's zero-site block {kind: 'none', N_used: 0, "
            "dropped_columns: 0[, note: the lane's sentence]} (lanes.adequacy.PRIOR_PREDICTIVE_DATASET_BLOCK) "
            "-- no extra key, no other kind or dropped_columns, no recoding sub-block",
            "pass" if okdb else "fail", None if okdb else {"block": _bounded_view(blk_pp)}, kind="value")
    # the module versions the lane admits (lanes.adequacy.REGISTER_LAW_TEXTS:
    # v2 -- format 0.2.0's -- and v3): the prior predictive carries NO
    # register_law field (its arithmetic and format are unchanged across the
    # two), so its version is admitted by membership, never held to the
    # current one alone
    oks = cert.get("module_version") in lad.REGISTER_LAW_TEXTS
    rep.add("module version is the adequacy lane's", "pass" if oks else "fail",
            None if oks else _module_version_gap(cert, lad), kind="value")
    topo = cert.get("topology")
    okt = topo in TOPO_PERM
    rep.add("topology is a quartet key", "pass" if okt else "fail", _text_view(topo, 24), kind="value")
    if not (okr and okf and okt):
        return
    system = _adequacy_system(fam)
    labels = [c["label"] for c in system["classes"]]
    probs = cert.get("probs") or {}
    digests = cert.get("evidence_subcerts") or {}
    # probs / digests are KEYED by class label: exactly the family's labels
    # as a SET (a JSON object is unordered -- a sort_keys=True
    # re-serialisation is the same certificate); every per-class check
    # below walks the family's own class order
    okc = (cert.get("class_system") == system["name"] and isinstance(probs, dict) and isinstance(digests, dict)
           and set(probs) == set(labels) and set(digests) == set(labels))
    rep.add("class system bound to the family; probs and digests carry exactly the class labels "
            "(a set: key order is not read)", "pass" if okc else "fail", kind="value")
    if not okc:
        return
    vol = _prior_volume(ms)
    try:
        # law F3: the float view the correctly rounded float of the exact volume (exact)
        okv = (_frac(cert["prior_volume_total"]) == vol
               and _fx_compare("prior_volume_total.float", cert["prior_volume_total"].get("float"), float(vol), 0.0)[0])
    except Exception as _exc:
        if _is_resource_exhaustion(_exc):
            raise          # the verifier's own exhaustion: named at the top level, never a value failure
        okv = False
    rep.add("prior_volume_total == the pinned prior's total mass ((2/3)^5 for the unnormalized "
            "K2P D-mech Lebesgue prior, 1 for a proper prior), bound to the model",
            "pass" if okv else "fail", kind="value")
    values, okb = _digest_battery(digests, fam, ms.domain, lambda k: 1, rep, "one-site digests")
    if not (okb and okv):
        return
    bad = []
    tot = Fraction(0)
    for c in system["classes"]:
        try:
            p = c["multiplicity"] * values[c["label"]] / vol
            tot += p
            # law F3: the class probability's float view exact
            if not (_frac(probs[c["label"]]) == p and _fx_compare("prob.float", probs[c["label"]].get("float"), float(p), 0.0)[0]):
                bad.append(c["label"])
        except Exception as _exc:
            if _is_resource_exhaustion(_exc):
                raise          # the verifier's own exhaustion: named at the top level, never a value failure
            bad.append(c["label"])
    rep.add("every probability recomputed from its digest: pi_k == w_k Z({rep_k: 1}) / vol in "
            "Fraction arithmetic, float view consistent", "pass" if not bad else "fail", bad[:3] or None, kind="value")
    si = cert.get("sum_identity") or {}
    try:
        oksum = (tot == 1 and si.get("holds") is True and _frac(si["sum"]) == 1
                 and _fx_compare("sum.float", si["sum"].get("float"), 1.0, 0.0)[0])
    except Exception as _exc:
        if _is_resource_exhaustion(_exc):
            raise          # the verifier's own exhaustion: named at the top level, never a value failure
        oksum = False
    rep.add("sum identity sum_k pi_k == 1 recomputed as an exact Fraction identity; the identity "
            "block bound to it", "pass" if oksum else "fail", None if oksum else str(tot)[:40], kind="value")
    if recompute is False:
        rep.add("full exact recomputation of every one-site evidence", "skipped", "recompute disabled", kind="skip")
        return
    perm = TOPO_PERM[topo]
    mism = []
    try:
        for c in system["classes"]:
            inp = [None] * 4
            for i in range(4):
                inp[perm[i]] = c["representative"][i]
            r = evidence(Dataset.from_counts({"".join(inp): 1}), topology=topo, model=ms.name, register="R1")
            dg = digests[c["label"]]
            if (str(r.value.numerator), str(r.value.denominator)) != (dg["value"]["num"], dg["value"]["den"]):
                mism.append(c["label"])
    except Exception as exc:
        if _is_resource_exhaustion(exc):
            raise          # the verifier's own exhaustion: named at the top level, never a value failure
        mism.append(f"{type(exc).__name__}: {exc}"[:100])
    rep.add("full exact recomputation: every one-site evidence recomputed through a fresh engine "
            "call on the class representative, byte-identical to its digest",
            "pass" if not mism else "fail", mism[:3] or None, kind="value")


# ------------------------------------------------------- PAIL kinds ----

_PAIL_TOPOS = ("12|34", "13|24", "14|23")
_PAIL_TOPO_PRIOR = "uniform 1/3 over {12|34, 13|24, 14|23}"
_PAIL_TOPOLOGY_LABEL = "Zbar(12|34,13|24,14|23; uniform 1/3)"


def _pail_family(model_desc):
    """The model family a leg's model label names (the label is the
    certificate's own description string, e.g. 'K2P (mech domain)')."""
    s = str(model_desc)
    for prefix, fam in (("JC+R", "JCR"), ("JC", "JC"), ("K2P", "K2P"), ("K3ST", "K3ST"),
                        ("GTR+Gamma4-Yang", "GTRG4"), ("GTR", "GTR"),
                        ("HKY", "HKY"), ("GM", "GM"), ("plugin:", "PLUGIN")):
        if s.startswith(prefix):
            return fam
    return None


def _model_identity(desc):
    """The model IDENTITY a leg's model description names, parsed from the
    EXACT labels the lanes emit: (family, head name, domain, projection,
    rate classes).  Two lanes' display strings of ONE model share one
    identity -- the exact K2P pair lane's 'K2P (mech domain)' and the R3
    rung's 'K2P (mech domain; first-class R3 estimator rung, ...)' are both
    ('K2P', 'K2P', 'mech', 'full', None) -- while a different family, head
    name (JC69 / JC-SR4; HKY85 / HKY85-free-kappa-...; GTR+Gamma4 /
    GTR+Gamma4-Yang), domain, projection or rate count is a different
    identity.  None when the description names no family the package knows
    (the caller then compares the strings themselves)."""
    s = str(desc)
    fam = _pail_family(s)
    if fam is None:
        return None
    head = s.split(" (", 1)[0].split(" ", 1)[0]
    domain = "mech" if "(mech domain" in s else ("rect" if "(rect domain" in s else ("phys" if "(phys domain" in s else None))
    projection = "gate" if "GATE-PROJECTION" in s else ("full" if fam == "K2P" else None)
    mr = re.search(r"\(r=(\d+) ", s)
    rates = int(mr.group(1)) if (fam == "JCR" and mr) else None
    return (fam, head, domain, projection, rates)


def _same_model(descs):
    """True iff every description in `descs` names ONE model identity
    (_model_identity); descriptions that name no known family must be
    byte-equal strings."""
    descs = list(descs)
    if not descs:
        return False
    ids = [_model_identity(d) for d in descs]
    if any(i is None for i in ids):
        return all(d == descs[0] for d in descs) and descs[0] is not None
    return all(i == ids[0] for i in ids)


def _pail_label_names_model(lab, fam, desc):
    """A colliding-family row label names ITS model: it parses to the
    family and the leg's model description carries that model's own
    domain / projection / recoding (the description is the lane's exact
    label: 'K2P (mech domain)', the K2P-gate GATE-PROJECTION label,
    'K3ST (rect domain; ...)', 'JC69', 'JC-SR4', 'JC+R (r=R ...)')."""
    from .router import parse_model
    try:
        ms = parse_model(lab)
    except Exception as _exc:
        if _is_resource_exhaustion(_exc):
            raise          # the verifier's own exhaustion: named at the top level, never a value failure
        return False
    # the label names a model OF THIS FAMILY under any spelling the parser
    # accepts ('k2p', 'K3ST-phys', 'K2P-gate', ...: an earlier producer wrote
    # the caller's own spelling, this one the canonical name -- both parse to
    # the same ModelSpec); the family, domain and projection it parses to are
    # what the leg's description must carry (never a string equality between
    # the label and one canonical spelling)
    if ms.family != fam:
        return False
    desc = str(desc)
    if fam == "JC":
        return desc == ms.name or desc.startswith(ms.name + " ")
    if fam == "K2P":
        if ms.projection == "gate":
            return "GATE-PROJECTION" in desc
        return "GATE-PROJECTION" not in desc and f"({ms.domain} domain" in desc
    if fam == "K3ST":
        return f"({ms.domain} domain" in desc
    if fam == "JCR":
        return f"(r={ms.rates} " in desc
    return desc.startswith(ms.name)


def _pail_prior_volume(legs, topos):
    """Total prior mass of a PAIL marginal: its legs' (one model, three
    topologies) by the LEG'S LANE through _leg_prior_volume -- the
    bound-field table's ONE rule (bound.lane_prior_volume), the rule the
    producer applied (evidence._prior_volume) and the comparison / grade
    compounds are held to; never a lookup of the prior STRING (a caller's
    Beta prior on the K2P lane keeps the mech domain's (2/3)^5).  Raises
    ValueError by name when a leg's lane does not resolve."""
    try:
        vols = {t: _leg_prior_volume(legs[t]) for t in topos}
    except ValueError:
        # a leg whose lane does not resolve here (an earlier format's R3 leg,
        # refused on its own version-window row): the volume by the SAME rule
        # from the model IDENTITY the legs' exact labels name (family / domain /
        # projection parsed by _model_identity, the resolver the label-binding
        # row uses) -- never a lookup of the prior string
        ids = {_model_identity(legs[t].get("model")) for t in topos}
        if len(ids) != 1 or None in ids:
            raise
        fam, _head, dom, proj = list(ids)[0][:4]
        from .bound import lane_prior_volume
        reg = legs[topos[0]].get("register")
        return lane_prior_volume(reg, fam, dom, None if proj in (None, "full") else proj)
    if len(set(vols.values())) != 1:
        raise ValueError(f"the legs' lanes resolve to different prior volumes {sorted(set(map(str, vols.values())))}")
    return next(iter(vols.values()))


def _pail_marginal_core(mg, legs, model, prior_params, dataset_sha, taxa, rep, tag,
                        dataset, recompute, strict=False, dataset_block=None, notes=None):
    """One model's PAIL marginal block against its three per-topology
    evidence legs.  Returns the recomputed headline values (register,
    ln_Zbar_normalized, winner, forced tie, exact Zbar, volume, error)
    or None when the structure does not admit them."""
    from .pail import _PROTOCOL, _TIE_EPS
    topos = _PAIL_TOPOS
    pre = f"{tag}: " if tag else ""
    ok_struct = (isinstance(mg, dict) and isinstance(legs, dict) and set(legs) == set(topos)
                 and all(isinstance(legs[t], dict) for t in topos)
                 and isinstance(mg.get("topologies"), list) and list(mg["topologies"]) == list(topos)
                 and isinstance(mg.get("per_topology"), dict)
                 and set(mg["per_topology"]) == set(topos)
                 and all(isinstance(mg["per_topology"][t], dict) for t in topos))
    rep.add(f"{pre}structure (one evidence leg per unrooted quartet topology, each a mapping; "
            f"marginal block with a per_topology mapping per topology; topology set complete)",
            "pass" if ok_struct else "fail", kind="structure")
    if not ok_struct:
        return None
    nested = [t for t in topos if "kind" in legs[t] or "sub_certificates" in legs[t]]
    rep.add(f"{pre}legs are register certificates, never compounds (no nesting)",
            "pass" if not nested else "fail", nested or None, kind="structure")
    if nested:
        return None
    leg_reps = {}
    for t in topos:
        leg_reps[t] = _leg_report(rep, f"{pre}leg {t} ({legs[t].get('register')})", legs[t],
                                  dataset, recompute, strict)
    okd = all(legs[t].get("dataset_sha256") == dataset_sha for t in topos) and dataset_sha is not None
    rep.add(f"{pre}dataset_sha256 identical across the compound and every leg", "pass" if okd else "fail", kind="value")
    okt = all(legs[t].get("topology") == t for t in topos)
    rep.add(f"{pre}each leg carries its own topology exactly once", "pass" if okt else "fail", kind="value")
    okx = isinstance(taxa, list) and all(legs[t].get("taxa") == taxa for t in topos)
    rep.add(f"{pre}taxa identical (same order) across the compound and every leg",
            "pass" if okx else "fail", None if okx else {"compound": taxa, "legs": [legs[t].get("taxa") for t in topos]}, kind="value")
    _bind_one_rowset(rep, {"taxa": taxa, "dataset_sha256": dataset_sha, "dataset": dataset_block}, [(t, legs[t]) for t in topos], tag=tag)
    # model IDENTITY, never the display string (two lanes of one model under 'auto')
    okm = model is not None and _same_model([legs[t].get("model") for t in topos] + [model])
    rep.add(f"{pre}model identical across the legs and the compound", "pass" if okm else "fail",
            None if okm else {"legs": [str(legs[t].get("model"))[:60] for t in topos], "compound": str(model)[:60]}, kind="value")
    okp = prior_params is not None and all(legs[t].get("prior") == prior_params for t in topos)
    rep.add(f"{pre}parameter prior identical across the legs and the compound", "pass" if okp else "fail", kind="value")
    from .pail import TOPOLOGY_PRIOR_LABEL as _PAIL_TP
    okpt = mg.get("topology_prior") == _PAIL_TP and mg.get("protocol") == _PROTOCOL
    rep.add(f"{pre}topology prior is the protocol's uniform 1/3 (label bound EXACTLY to the lane's one "
            f"string, never a prefix); protocol string verbatim",
            "pass" if okpt else "fail",
            None if okpt else {"topology_prior": str(mg.get("topology_prior"))[:90], "want": _PAIL_TP,
                               "protocol_bound": mg.get("protocol") == _PROTOCOL}, kind="value")
    per = mg["per_topology"]
    regs = {t: legs[t].get("register") for t in topos}
    okr = all(per[t].get("register") == regs[t] for t in topos)
    rep.add(f"{pre}per_topology register labels bound to the legs", "pass" if okr else "fail", kind="value")
    known = all(r in _REG_ORDER for r in regs.values())
    weakest = _weakest_register(*regs.values()) if known else None
    rep.add(f"{pre}every leg register known to the register ladder", "pass" if known else "fail",
            None if known else regs, kind="value")
    try:
        vol = _pail_prior_volume(legs, topos)
        okv = _frac(mg["prior_volume_total"]) == vol
    except Exception as _exc:
        if _is_resource_exhaustion(_exc):
            raise          # the verifier's own exhaustion: named at the top level, never a value failure
        okv = False
    rep.add(f"{pre}prior_volume_total bound to the parameter prior through the shared volume "
            f"table ((2/3)^5 for the unnormalized K2P D-mech prior, (1/4)^5 for the "
            f"unnormalized K3ST D-phys prior, 1 for every proper pinned prior)",
            "pass" if okv else "fail", kind="value")
    if not (okd and okt and okx and okm and okp and okr and known and okv):
        return None
    exact = all(regs[t] == "R1" for t in topos)
    out = {"register": weakest, "vol": vol, "zbar": None}
    try:
        if exact:
            z = {t: _frac(legs[t]["value"]) for t in topos}
            okz = all(z[t] > 0 for t in topos)
            rep.add(f"{pre}every leg's exact evidence is positive (the marginal is a probability "
                    f"normalizer; ln views defined)", "pass" if okz else "fail",
                    None if okz else {t: str(z[t])[:30] for t in topos if z[t] <= 0}, kind="value")
            if not okz:
                return None
            lzv = {t: _log_view(z[t]) for t in topos}
            lenv = {t: _E_log(z[t]) for t in topos}            # law F3: each log view under E(Z_T)
            okpv = all(per[t].get("value") == legs[t]["value"] and "point" not in per[t] for t in topos)
            okpv3, info_pv = _fx_all([(f"per_topology[{t}].logZ", per[t].get("logZ"), lzv[t], lenv[t]) for t in topos])
            okpv = okpv and okpv3
            rep.add(f"{pre}per_topology value / logZ bound to the legs' num/den", "pass" if okpv else "fail",
                    None if okpv else info_pv, kind="value")
            zbar = sum(z.values(), Fraction(0)) / 3
            zbar_n = zbar / vol
            ln_zbar = _log_view(zbar)
            ln_norm = _log_view(zbar_n)
            okb = (_frac(mg["Zbar"]) == zbar and _frac(mg["Zbar_normalized"]) == zbar_n)
            # law F3: the two ln views under E(Zbar), E(Zbar_normalized)
            okb3, info_b = _fx_all([("ln_Zbar", mg.get("ln_Zbar"), ln_zbar, _E_log(zbar)),
                                    ("ln_Zbar_normalized", mg.get("ln_Zbar_normalized"), ln_norm, _E_log(zbar_n))])
            okb = okb and okb3
            rep.add(f"{pre}Zbar == (1/3) sum_T Z_T and Zbar_normalized == Zbar / vol as exact Fractions "
                    f"from the legs' num/den; ln views consistent", "pass" if okb else "fail", None if okb else info_b, kind="value")
            winner = max(topos, key=lambda t: z[t])
            tied = (z["12|34"] == z["13|24"] == z["14|23"])
            okw = (mg.get("winner") == winner and mg.get("forced_tie_all3") is tied
                   and str(mg.get("tie_criterion", "")).startswith("exact equality"))
            rep.add(f"{pre}winner == the exact argmax (first of equals); forced_tie_all3 == exact "
                    f"equality of the three fractions; tie criterion labeled exact",
                    "pass" if okw else "fail", None if okw else {"winner": mg.get("winner"), "recomputed": winner}, kind="value")
            out.update(zbar=zbar, ln_norm=ln_norm, winner=winner, tied=tied, ln_norm_env=_E_log(zbar_n))
            okall = okpv and okb and okw
        else:
            # every leg's log view by the producer's ONE rule from the leg's own
            # BOUND fields (the type law inside): the verifier's own leg logs
            lz, lenv = {}, {}
            for t in topos:
                if regs[t] == "R1" and _frac(legs[t]["value"]) <= 0:
                    raise ValueError(f"leg {t} has non-positive exact evidence")
                lz[t] = _leg_log_view(legs[t]); lenv[t] = _leg_log_view_env(legs[t])
            # law F2: point / logZ are COPIES of the leg views (exact; an R1 leg's
            # log view under its envelope)
            okpv = all("value" not in per[t] for t in topos)
            okpv2, info_pv = _fx_all([(f"per_topology[{t}].{f}", per[t].get(f), lz[t], lenv[t])
                                      for t in topos for f in ("point", "logZ")], F2_LAW)
            okpv = okpv and okpv2
            rep.add(f"{pre}per_topology point / logZ bound to each leg's own view (R3 point; R2 "
                    f"midpoint or upper endpoint when one-sided; ln Z for an R1 leg)",
                    "pass" if okpv else "fail", None if okpv else info_pv, kind="value")
            # law F2: the protocol's log-mean-exp in the producer's own arithmetic
            # on the verifier's leg logs, under the derived libm envelope
            m = max(lz.values())
            ln_zbar = m + math.log(sum(math.exp(v - m) for v in lz.values()) / 3.0)
            ln_norm = ln_zbar if vol == 1 else ln_zbar - (math.log(vol.numerator) - math.log(vol.denominator))
            env_zbar = sum(lenv.values()) + 8.0 * U_FLOAT * (abs(ln_zbar) + abs(ln_zbar - m) + len(topos) + 2)
            env_norm = env_zbar + (0.0 if vol == 1 else _E_log(vol) + _E_ops(ln_norm, ops=1))
            okb = (mg.get("Zbar") is None and mg.get("Zbar_normalized") is None)
            okb2, info_b = _fx_all([("ln_Zbar", mg.get("ln_Zbar"), ln_zbar, env_zbar),
                                    ("ln_Zbar_normalized", mg.get("ln_Zbar_normalized"), ln_norm, env_norm)], F2_LAW)
            okb = okb and okb2
            rep.add(f"{pre}ln Zbar == the protocol's log-mean-exp of the leg logs; ln Zbar_normalized "
                    f"== ln Zbar - ln vol; no exact Zbar claimed on the float route",
                    "pass" if okb else "fail", None if okb else info_b, kind="value")
            winner = max(topos, key=lambda t: lz[t])
            tied = max(lz.values()) - min(lz.values()) < _TIE_EPS
            okw = (mg.get("winner") == winner and mg.get("forced_tie_all3") is tied
                   and str(mg.get("tie_criterion", "")).startswith("ln-spread"))
            rep.add(f"{pre}winner == the float argmax (first of equals); forced_tie_all3 == the "
                    f"protocol's ln-spread criterion; tie criterion labeled float",
                    "pass" if okw else "fail", None if okw else {"winner": mg.get("winner"), "recomputed": winner}, kind="value")
            lzv = lz
            out.update(ln_norm=ln_norm, winner=winner, tied=tied, ln_norm_env=env_norm)
            okall = okpv and okb and okw
        margins = sorted((lzv[t] for t in topos), reverse=True)
        top_margin = margins[0] - margins[1]
        # law F2: the margin is the difference of two leg logs (exact when both
        # are bound floats; an R1 leg's log view carries its envelope)
        env_tm = (0.0 if not any(lenv.values()) else 2.0 * max(lenv.values()) + _E_ops(top_margin, ops=1))
        # the seed-replicate SD is admitted ONLY from a leg whose sha-bound
        # engine identity is the GM lane's module pin (the one lane that
        # reports one); a gm_csmc block on any other identity is planted
        from .lanes._pins import pin_sha256
        gm_sha = pin_sha256("gm_lane")
        sd, planted = {}, []
        for t in topos:
            eng = legs[t].get("engine")
            eng = eng if isinstance(eng, dict) else {}
            gc = eng.get("gm_csmc")
            if gc is None:
                continue
            if eng.get("sha256") != gm_sha or not isinstance(gc, dict):
                planted.append(t)
                continue
            try:
                sd[t] = _cert_float_view("gm_csmc.seed_replicate_sd", gc.get("seed_replicate_sd"))   # the type law
            except ValueError:
                planted.append(t)
        rep.add(f"{pre}seed-replicate SD blocks appear only on legs whose engine identity resolves "
                f"to the GM lane pin (a gm_csmc block on any other engine identity is refused)",
                "pass" if not planted else "fail", planted or None, kind="value")
        sd_max = max(sd.values()) if sd else None
        resolved = None if sd_max is None else top_margin > 2 * math.sqrt(2) * sd_max
        got_sd = mg.get("seed_replicate_sd")
        # law F2: top_margin under env_tm; the SD copies and their max EXACT
        # (copies of the legs' bound records); the resolution re-derived --
        # the row's info is the FIRST failing comparison's (law, field,
        # difference, bound), never null
        _cmps = [_fx_compare("top_margin", mg.get("top_margin"), top_margin, env_tm, F2_LAW)]
        if got_sd is None and not sd:
            pass
        elif isinstance(got_sd, dict) and set(got_sd) == set(sd):
            _cmps += [_fx_compare(f"seed_replicate_sd[{t}]", got_sd[t], sd[t], 0.0, F2_LAW) for t in sd]
        else:
            _cmps.append((False, {"law": F2_LAW, "field": "seed_replicate_sd", "recorded_keys": sorted(map(str, got_sd)) if isinstance(got_sd, dict) else _text_view(got_sd, 40),
                                  "expected_keys": sorted(sd), "verdict": "the SD block's keys are not the GM-identity legs'"}))
        if mg.get("seed_sd_max") is None and sd_max is None:
            pass
        elif mg.get("seed_sd_max") is not None and sd_max is not None:
            _cmps.append(_fx_compare("seed_sd_max", mg["seed_sd_max"], sd_max, 0.0, F2_LAW))
        else:
            _cmps.append((False, {"law": F2_LAW, "field": "seed_sd_max", "recorded": _text_view(mg.get("seed_sd_max"), 40), "recomputed": sd_max}))
        if mg.get("margin_resolved") is not resolved:
            _cmps.append((False, {"law": F2_LAW, "field": "margin_resolved", "recorded": _text_view(mg.get("margin_resolved"), 12), "re-derived": resolved}))
        if (mg.get("margin_criterion") is None) != (not sd):
            _cmps.append((False, {"law": F2_LAW, "field": "margin_criterion", "verdict": "present exactly when a GM-identity leg records an SD"}))
        oksd = all(ok_ for ok_, _i in _cmps)
        _first_bad = next((i_ for ok_, i_ in _cmps if not ok_), None)
        rep.add(f"{pre}top margin (recomputed from the leg logs), the seed-replicate SD diagnostics and "
                f"the resolution criterion re-derived from the SD each GM-identity leg RECORDS (the SD is "
                f"the leg's record and is UNVERIFIED: the GM point route is refused by name in this release "
                f"(verify.GM_POINT_REFUSAL), so no re-run binds it -- the named skip beside this row; strict refuses)",
                "pass" if (oksd and not planted) else "fail",
                None if (oksd and not planted) else (_first_bad or {"planted_sd_blocks": planted}), kind="value")
        # the SD a resolution rests on is a leg's RECORD, and the GM point
        # route is refused by name in this release (no re-run is performed in
        # any leg): the resolution rests on a recorded number -- a NAMED skip,
        # strict refuses
        unbound = [t for t in sd
                   if not any(c.get("check") == "point bit-reproduction from budget+seed" and c.get("status") == "pass"
                              for c in (leg_reps.get(t) or {}).get("checks", []))]
        if unbound:
            rep.add(f"{pre}seed-replicate SD unverified: the margin resolution "
                    f"(margin_resolved / seed_sd_max) rests on the SD the GM leg(s) {unbound} RECORD, and "
                    f"the GM point route is refused by name in this release (verify.GM_POINT_REFUSAL: no re-run is "
                    f"performed inside those legs, so nothing binds a recorded SD; strict refuses the certificate)",
                    "skipped", {"legs": unbound, "recorded_sd": {t: sd[t] for t in unbound}}, kind="skip")
        _old_legs = _legs_outside_window({t: legs[t] for t in topos})
        if _old_legs:
            # the legs' grading is not this package's to read (see the sum's law)
            _window_informational_row(rep, _old_legs, f"{pre}per-leg and propagated error bounds and the error-bound disclosure")
            out["err"] = None
            out["err_unreadable"] = True      # a row over this marginal does not compare its recorded error either
            return out if (okall and oksd) else None
        errs, errs_h = _leg_errors_both({t: legs[t] for t in topos}, dataset)
        pte = mg.get("per_topology_error_nats") or {}

        def same(a, b):
            # law F2: a copy / the max of the legs' own bounds -- EXACT
            return _same_fig(a, b)
        oke = (isinstance(pte, dict) and set(pte) == set(topos) and all(same(pte[t], errs[t]) for t in topos))
        if (not oke) and errs_h is not None and isinstance(pte, dict) and set(pte) == set(topos) and all(same(pte[t], errs_h[t]) for t in topos):
            # the earlier producers' half-width convention, recognised by VALUE
            oke, errs = True, errs_h
            rep.add(f"{pre}per-leg error bounds convention", "skipped", {"why": _HALF_WIDTH_NOTE}, kind="skip", informational=True)
        want_err = None if any(e is None for e in errs.values()) else max(errs.values())
        oke &= same(mg.get("error_nats"), want_err)
        rep.add(f"{pre}per-leg error bounds == each leg's own bound from the SHIPPED calibration file "
                f"(R3: largest graded budget <= run budget; R2: interval width, an earlier producer's half width recognised by value; R1: 0); the propagated "
                f"error == their max (None exactly when a leg is ungraded: the verifier's error-bound row states which)",
                "pass" if oke else "fail", None if oke else {"stored": pte, "live": errs, "error_nats": mg.get("error_nats")}, kind="value")
        _error_bound_disclosure(rep, {t: legs[t] for t in topos}, mg.get("error_note"), "the PAIL marginal / top margin", pre, notes=notes, dataset=dataset)
        unbounded = [t for t in topos if errs[t] == float("inf")]
        if unbounded:
            # a leg whose certified lower endpoint is unbounded (a one-sided R2
            # leg) propagates an INFINITE error: the certificate's error field
            # must be exactly that value -- a real number equal to inf -- and
            # a finite, negative, huge, boolean or string stand-in fails here
            # by name (with or without the dataset, with recompute=False and
            # after a JSON round trip, where Infinity survives as inf)
            got = mg.get("error_nats")
            okinf = _is_inf_view(got) and all(_is_inf_view(pte.get(t)) for t in unbounded)
            rep.add(f"{pre}unbounded legs {unbounded} (one-sided R2: lower endpoint -inf) propagate an "
                    f"INFINITE error: error_nats and their per_topology entries are exactly inf (the string "
                    f"'inf' the producers write -- RFC 8259 JSON has no infinity literal -- or a legacy real "
                    f"infinity; a finite, negative, 1e308, boolean or any other string value is refused)",
                    "pass" if okinf else "fail",
                    None if okinf else {"error_nats": repr(got), "per_topology": {t: repr(pte.get(t)) for t in unbounded}}, kind="value")
            oke &= okinf
        out["err"] = want_err
        return out if (okall and oksd and oke) else None
    except Exception as exc:
        if _is_resource_exhaustion(exc):
            raise          # the verifier's own exhaustion: named at the top level, never a value failure
        rep.add(f"{pre}marginal arithmetic", "fail", f"{type(exc).__name__}: {exc}"[:120], kind="structure")
        return None


def _verify_pail_marginal(cert, dataset, recompute, rep, strict=False):
    """Compound (kind='pail-marginal') certificates (px.pail_evidence):
    every claim recomputed FROM THE EMBEDDED LEGS.  Each per-topology
    evidence leg is re-verified (a compound leg is refused by name); the
    legs share the compound's dataset sha, taxa (in order), model and
    parameter prior and each carries its own topology; the topology
    prior is the protocol's uniform 1/3; the claim register is the
    weakest leg; the prior volume is bound to the prior string; then the
    arithmetic by route -- exact (all legs R1): Zbar and its normalized
    form as Fractions from the legs' num/den, winner, forced tie; float
    (any R2/R3 leg): the log-mean-exp of the legs' own points, the
    normalized view, winner and the float tie criterion -- plus the
    margin / seed-SD diagnostics and the propagated error from the
    SHIPPED calibration files.  Gated (incl. the tamper battery) in
    validate.py V31."""
    mg = cert.get("marginal")
    subs = cert.get("sub_certificates")
    pr = cert.get("prior") if isinstance(cert.get("prior"), dict) else {}
    okl = (cert.get("topology") == _PAIL_TOPOLOGY_LABEL and pr.get("topology") == _PAIL_TOPO_PRIOR
           and "parameters" in pr)
    rep.add("compound topology label and topology-prior label are the protocol's",
            "pass" if okl else "fail", kind="value")
    _bind_dataset_block(cert, dataset, rep)
    if isinstance(subs, dict):
        _strict_refuse_ungraded(rep, {t: c_ for t, c_ in subs.items() if isinstance(c_, dict)}, strict,
                                "a PAIL marginal (a between-topology quantity)", dataset=dataset)
    out = _pail_marginal_core(mg, subs, cert.get("model"), pr.get("parameters"),
                              cert.get("dataset_sha256"), cert.get("taxa"), rep, "",
                              dataset, recompute, strict=strict, dataset_block=cert.get("dataset"), notes=cert.get("notes"))
    if out is None:
        return
    okc = cert.get("register") == out["register"]
    rep.add("claim register == the weakest leg register (no upgrades)", "pass" if okc else "fail",
            None if okc else {"claim": cert.get("register"), "weakest": out["register"]}, kind="value")


def _verify_pail_row(cert, dataset, recompute, rep, strict=False):
    """Compound (kind='pail-row') certificates (px.pail_row): every model's
    marginal block re-verified against ITS embedded per-topology evidence
    legs (_pail_marginal_core; the legs are evidence certificates, never
    compounds); the models share one dataset sha and taxa order; labels
    bound to the model families (the row label law); each model's
    displayed register / ln Zbar / winner / tie / volume / error bound to
    its recomputed marginal; the claim register the weakest across the
    models with the mixed flag and the MIXED-REGISTER note consistent;
    every Delta recomputed -- ln from the normalized marginals, its
    register the weaker of its pair, the exact ratio in Fraction
    arithmetic when both sides are R1 (withheld otherwise), the
    propagated error the sum of the two.  Gated (incl. the tamper
    battery) in validate.py V31."""
    from .pail import _PROTOCOL
    from .router import parse_model
    row = cert.get("row") if isinstance(cert.get("row"), dict) else {}
    models = row.get("models")
    subs = cert.get("sub_certificates")
    deltas = row.get("deltas")
    pr = cert.get("prior") if isinstance(cert.get("prior"), dict) else {}
    ok_struct = (isinstance(models, dict) and len(models) >= 2 and isinstance(subs, dict)
                 and set(subs) == set(models) and isinstance(deltas, dict)
                 and all(isinstance(models[k], dict) and isinstance(subs[k], dict) for k in models)
                 and set(pr) == set(models))
    rep.add("compound structure (>= 2 models; per-model marginal blocks, priors and evidence "
            "legs keyed by the same label SET -- a JSON object is unordered, key order is not read; "
            "deltas block)", "pass" if ok_struct else "fail", kind="structure")
    if not ok_struct:
        return
    # the row ORDER is read off the one order-stable field that carries it,
    # cert.model ('<name A> vs <name B> ... (PAIL row)', bound to the blocks'
    # model names below), never off a JSON object's key order; when the
    # names do not resolve one-to-one the sorted labels stand in and the
    # row-labels row below fails by name
    _mtxt = str(cert.get("model", ""))
    _names = _mtxt[:-len(" (PAIL row)")].split(" vs ") if _mtxt.endswith(" (PAIL row)") else []
    _by_name = {}
    for _k in models:
        _by_name.setdefault(str(models[_k].get("model")), []).append(_k)
    if (len(_names) == len(models) and len(set(_names)) == len(_names)
            and all(len(_by_name.get(_n, [])) == 1 for _n in _names)):
        labels = [_by_name[_n][0] for _n in _names]
    else:
        labels = sorted(map(str, models))
    # the Deltas are KEYED '<A>_minus_<B>': the key names the direction, so
    # the pairs are READ OFF the keys (each key must split into two distinct
    # model labels of the row) and must cover every UNORDERED pair of models
    # exactly once -- in either direction, never both; the recomputation
    # below runs in the direction each key names.  Nothing reads the
    # mapping's key order (a sort_keys=True re-serialisation is the same
    # certificate).
    delta_pairs, bad_keys = [], []
    for k in deltas:
        hits = [(a, b) for a in labels for b in labels if a != b and k == f"{a}_minus_{b}"]
        if len(hits) == 1:
            delta_pairs.append(hits[0])
        else:
            bad_keys.append(str(k)[:60])
    want_pairs = {frozenset((labels[i], labels[j])) for i in range(len(labels)) for j in range(i + 1, len(labels))}
    got_pairs = [frozenset(p) for p in delta_pairs]
    okp = (not bad_keys and len(got_pairs) == len(set(got_pairs)) and set(got_pairs) == want_pairs
           and all(isinstance(deltas[f"{a}_minus_{b}"], dict) for a, b in delta_pairs))
    rep.add("deltas cover every unordered pair of models exactly once, each keyed '<A>_minus_<B>' naming "
            "its direction (two model labels of the row; one direction per pair, never both; key order "
            "not read)", "pass" if okp else "fail",
            None if okp else {"stored": sorted(str(k)[:60] for k in deltas)[:12], "unparsable_keys": bad_keys[:6],
                              "models": labels[:12]}, kind="value")
    okl = (cert.get("topology") == _PAIL_TOPOLOGY_LABEL
           and all(isinstance(pr[k], dict) and pr[k].get("topology") == _PAIL_TOPO_PRIOR
                   and pr[k] == models[k].get("prior") for k in labels)
           and row.get("protocol") == _PROTOCOL
           and str(row.get("prior_note", "")).startswith("Deltas compare PROPER-PRIOR"))
    rep.add("topology label, per-model prior blocks (bound to the compound prior) and the "
            "protocol / proper-prior notes are the protocol's", "pass" if okl else "fail", kind="value")
    _bind_dataset_block(cert, dataset, rep)
    # the per-model legs are per-topology evidence certificates: every R3
    # leg of every model decides the ungraded law for the row's deltas
    _legs_row = {}
    for lab in labels:
        if isinstance(subs.get(lab), dict):
            for t_, c_ in subs[lab].items():
                if isinstance(c_, dict):
                    _legs_row[f"{lab}/{t_}"] = c_
    _strict_refuse_ungraded(rep, _legs_row, strict, "a PAIL row's between-model delta", dataset=dataset)
    out = {}
    for lab in labels:
        md = models[lab]
        out[lab] = _pail_marginal_core(md.get("marginal"), subs[lab], md.get("model"),
                                       (md.get("prior") or {}).get("parameters") if isinstance(md.get("prior"), dict) else None,
                                       cert.get("dataset_sha256"), cert.get("taxa"), rep, f"model {lab}",
                                       dataset, recompute, strict=strict, dataset_block=cert.get("dataset"),
                                       notes=list(cert.get("notes") or []) + list(md.get("notes") or []) if isinstance(md.get("notes"), list) else cert.get("notes"))
    # ONE row set across EVERY leg of EVERY model of the row: a JC-SR4
    # model's legs (the recoded rows) beside a JC69 model's (the rows as
    # supplied) would make a delta between two datasets -- refused by name
    _bind_one_rowset(rep, cert, [(f"{lab}/{t_}", c_) for lab in labels for t_, c_ in subs[lab].items() if isinstance(c_, dict)],
                     tag="across the row's models")
    if any(out[lab] is None for lab in labels) or not okp:
        return
    fams = [_pail_family(models[k].get("model")) for k in labels]
    bad = []
    for lab, fam in zip(labels, fams):
        if fam is None:
            bad.append(lab); continue
        if fams.count(fam) == 1:
            okn = lab == fam
        else:
            # two models of one family: the producer labels each by its full
            # model name (pail._label), which may equal the family name
            # ('K2P' beside 'K2P-rect'); the name must parse to that family
            # and describe the leg's own model (domain / projection / recode)
            okn = _pail_label_names_model(lab, fam, models[lab].get("model"))
        if not okn:
            bad.append(lab)
    okm = cert.get("model") == " vs ".join(models[k].get("model") for k in labels) + " (PAIL row)"
    rep.add("row labels bound to the model families (the family name, or -- when two models "
            "share a family -- each model's full name, parsing to that family and naming the "
            "leg's own domain / projection / recoding); the compound model label lists the models",
            "pass" if not bad and okm else "fail", None if not bad and okm else {"labels": bad, "model": okm}, kind="value")
    bad = []
    for lab in labels:
        md, o = models[lab], out[lab]
        try:
            # law F2: the model block's ln Zbar_normalized is a COPY of its marginal
            # block's (bound above to the recomputation): exact
            okd = (md.get("register") == o["register"]
                   and _fx_compare("ln_Zbar_normalized", md.get("ln_Zbar_normalized"),
                                   _cert_float_view("marginal.ln_Zbar_normalized", (md.get("marginal") or {}).get("ln_Zbar_normalized")), 0.0, F2_LAW)[0]
                   and md.get("winner") == o["winner"] and md.get("forced_tie_all3") is o["tied"]
                   and _frac(md["prior_volume_total"]) == o["vol"]
                   and (o.get("err_unreadable")          # legs outside their window: the recorded error is not compared
                        or (md.get("error_nats") is None and o["err"] is None)
                        or (md.get("error_nats") is not None and o["err"] is not None
                            and _fx_compare("model.error_nats", md["error_nats"], o["err"], 0.0, F2_LAW)[0])))   # law F2: EXACT
        except Exception as _exc:
            if _is_resource_exhaustion(_exc):
                raise          # the verifier's own exhaustion: named at the top level, never a value failure
            okd = False
        if not okd:
            bad.append(lab)
    rep.add("every model's displayed register, ln Zbar_normalized, winner, forced tie, prior "
            "volume and error bound == its recomputed marginal", "pass" if not bad else "fail", bad or None, kind="value")
    unb = [lab for lab in labels if out[lab]["err"] == float("inf")]
    if unb:
        # a model whose marginal rests on an unbounded (one-sided R2) leg
        # displays an INFINITE error: exactly inf, as a real number, in the
        # model block and in its marginal copy; any stand-in fails by name
        badu = [lab for lab in unb
                if not all(_is_inf_view(blk.get("error_nats"))
                           for blk in (models[lab], models[lab].get("marginal") or {}))]
        rep.add(f"models {unb} rest on unbounded legs (one-sided R2): their displayed error_nats and "
                f"the marginal copy are exactly inf (the string 'inf' the producers write, or a legacy real "
                f"infinity; a finite, negative, 1e308, boolean or any other string value is refused)",
                "pass" if not badu else "fail",
                None if not badu else {lab: {"model": repr(models[lab].get("error_nats")),
                                             "marginal": repr((models[lab].get("marginal") or {}).get("error_nats"))}
                                       for lab in badu}, kind="value")
    regs = {lab: out[lab]["register"] for lab in labels}
    weakest = _weakest_register(*regs.values())
    mixed = len(set(regs.values())) > 1
    notes = cert.get("notes") or []
    okc = (cert.get("register") == weakest and row.get("claim_register") == weakest
           and bool(row.get("mixed_registers")) is mixed
           and any("MIXED REGISTERS" in str(n) for n in notes) is mixed)
    rep.add("claim-register law (claim == weakest model register; mixed flag and the "
            "MIXED-REGISTER note present iff the registers differ)", "pass" if okc else "fail",
            None if okc else {"claim": cert.get("register"), "models": regs}, kind="value")
    bad, bad_inf = [], []
    for a, b in (delta_pairs if okp else []):
        if True:
            dd = deltas.get(f"{a}_minus_{b}") or {}
            oa, ob = out[a], out[b]
            try:
                # law F2: Delta.ln is the DIFFERENCE of the two model blocks' own
                # bound ln Zbar_normalized floats (IEEE subtraction: exact)
                ln = (_cert_float_view("ln_Zbar_normalized", models[a].get("ln_Zbar_normalized"))
                      - _cert_float_view("ln_Zbar_normalized", models[b].get("ln_Zbar_normalized")))
                pair_reg = _weakest_register(regs[a], regs[b])
                okd = (_fx_compare("delta.ln", dd.get("ln"), ln, 0.0, F2_LAW)[0] and dd.get("register") == pair_reg
                       and dd.get("mixed") is (regs[a] != regs[b]))
                if regs[a] == regs[b] == "R1":
                    ex = (oa["zbar"] / oa["vol"]) / (ob["zbar"] / ob["vol"])
                    # law F3: the difference of two log views against the exact
                    # ratio's log view, under the three envelopes
                    okd &= (_frac(dd["exact"]) == ex
                            and _fx_compare("delta.ln", dd.get("ln"), _log_view(ex),
                                            _E_log(ex) + oa["ln_norm_env"] + ob["ln_norm_env"] + _E_ops(ln, ops=1))[0])
                else:
                    okd &= dd.get("exact") is None
                ea, eb = oa["err"], ob["err"]
                want = None if ea is None or eb is None else ea + eb
                okd &= (bool(oa.get("err_unreadable") or ob.get("err_unreadable"))   # legs outside their window: not compared
                        or (dd.get("error_nats") is None and want is None)
                        or (dd.get("error_nats") is not None and want is not None
                            and _fx_compare("delta.error_nats", dd["error_nats"], want, 0.0, F2_LAW)[0]))   # law F2: err_A + err_B, ONE add on the same floats -- EXACT
                if want == float("inf"):
                    # a Delta over an unbounded marginal carries an INFINITE
                    # error: exactly inf, as a real number (a stand-in fails)
                    got = dd.get("error_nats")
                    if not _is_inf_view(got):
                        bad_inf.append(f"{a}_minus_{b}: error_nats {got!r} (propagated inf)")
            except Exception as _exc:
                if _is_resource_exhaustion(_exc):
                    raise          # the verifier's own exhaustion: named at the top level, never a value failure
                okd = False
            if not okd:
                bad.append(f"{a}_minus_{b}")
    rep.add("every Delta recomputed from the marginals: ln == ln Zbar_A/vol_A - ln Zbar_B/vol_B, "
            "register == the weaker of the pair, the exact ratio in Fraction arithmetic iff "
            "both sides are R1 (withheld otherwise), error == err_A + err_B",
            "pass" if not bad else "fail", bad or None, kind="value")
    if any(out[lab]["err"] == float("inf") for lab in labels):
        rep.add("every Delta over an unbounded marginal (one-sided R2 legs) carries error_nats exactly "
                "inf (the string 'inf' the producers write, or a legacy real infinity; a finite, negative, "
                "1e308, boolean or any other string value is refused)", "pass" if not bad_inf else "fail",
                bad_inf or None, kind="value")


# ---------------------------------------------------------------- R0 ----

_R0_REGS = ("raw", "folded_k2p", "folded")


def _verify_r0(cert, dataset, rep):
    """R0 certificates (px.decidability / px.compare forced ties, any
    n_taxa >= 4), from ONE sha-bound engine identity: the general-n
    stabilizer lane is package code, so its identity is its own module's
    pin (r0_general_lane), with the pinned S_4 / S_5 decidability engine's
    identity recorded beside it as the cross-check engine (bound to its
    pin).  The exact-label law: the model and prior labels, the action
    convention, every register's base group, register statement and
    invariant description, the order identity, the elements note, the
    full-set refusal, the requested-orbit refusals and the tie statements
    equal the lane's constants and text builders byte for byte (a
    relabelled certificate fails by name).  Recomputed from the
    certificate's own fields: every listed permutation is a permutation
    of 0..n-1; the chain orbit sizes equal an independent Schreier-Sims
    chain of the generators (base 0..n-1) and their product the order;
    the listed elements (order <= ELEMENT_LIST_MAX) are exactly the
    closure of the generators; the subgroup chain raw <= folded_k2p <=
    folded (every generator of the finer register lies in the coarser
    group; the certificate's chain fields equal the recomputation); every
    generator maps each invariant class onto itself; every listed orbit
    is exactly the closure of its first member under the generators (an
    orbit that is not an orbit fails here), the orbits are disjoint and
    cover the (2n-5)!! topologies (n <= 7); the orbit-stabilizer identity
    |orbit| * |Stab_G(T)| = |G| is CHECKED AS ARITHMETIC on every row and
    |Stab_G(T)| RECOUNTED over the group enumerated from the generators
    (up to GROUP_ENUM_MAX; a named skip stating the limit beyond it,
    where the quotient is checked instead); the forced pairs (n <= 5)
    are exactly the within-orbit pairs; the requested topology's orbit is
    re-closed, and a refused request's proven lower bound |G| / |Aut(T)|
    is recomputed (or the closure re-run past the cap); a forced-tie
    witness is a permutation of the register's group carrying A to B
    under a register the compared model admits (the class fence).  With
    the dataset: every generator and the witness are re-checked to fix
    the register's pattern-class multiset by an independent recount, the
    invariant classes are recomputed; n <= 6: the stabilizer is
    recomputed by brute force over S_n and compared element by element;
    n >= 7: by a fresh search with the orders agreeing; n = 4, 5: the
    pinned brute-force engine is re-run and must agree.  Fields that are
    summaries of the run and not claims (search_nodes, wall_seconds, the
    label) are named unverified."""
    # integers beyond 2^53 (the topology count from n = 18 on, a large
    # stabilizer's order) travel as DECIMAL STRINGS (certs.wide_ints_as_strings)
    # and are read back as integers here -- either spelling verifies, so a
    # JavaScript / jq round trip of an honest certificate changes no verdict
    cert = _cx.wide_ints_from_strings(cert)
    from .lanes import r0_general as G
    from .lanes._pins import pin_sha256
    ident = _engine_identity(cert, rep)
    if ident is None:
        return
    oki = ident == "r0_general_lane"
    rep.add("engine identity is the R0 general-n stabilizer lane (phyloexact/lanes/"
            "r0_general.py, sha == its pin)", "pass" if oki else "fail",
            None if oki else {"identity": ident}, kind="value")
    if not oki:
        return
    okdb = _bind_dataset_block(cert, dataset, rep, model_free=True)
    _rec0 = (cert.get("dataset") or {}).get("recoding") if isinstance(cert.get("dataset"), dict) else None
    if dataset is not None and isinstance(_rec0, dict) and _rec0.get("scheme") == "SR4":
        # a RECODED R0 certificate (evidence(..., 'JC-SR4', register='R0')):
        # the verdict is about the SR4-recoded rows of the supplied dataset --
        # recoded HERE by the verifier (recoded_sha256 bound above), and every
        # generator, class multiset and witness below recomputed on them
        _T_R0REC = ("the R0 verdict binds the SR4-RECODED rows of the provided dataset (recoded by the verifier; "
                    "recoded_sha256 bound; every generator, class multiset and witness below is recomputed on the recoded rows)")
        if not okdb or not getattr(dataset, "rows", None):
            rep.add(_T_R0REC, "fail",
                    "the dataset block / recoded sha did not bind (named above), or the provided dataset carries no rows "
                    "to recode", kind="value")
            return
        from .lanes import r0 as _l0r
        dataset = Dataset.from_rows(_l0r.recode_rows(dataset.rows, "SR4"), taxa=dataset.taxa, alphabet="nucleotide")
        rep.add(_T_R0REC, "pass", {"recoded_sha256": dataset.sha256[:16], "N_recoded": dataset.N}, kind="value")
    pcc = (cert.get("engine") or {}).get("pinned_cross_check")
    pcc = pcc if isinstance(pcc, dict) else {}
    okx = (pcc.get("pin") == "r0_decidability"
           and pcc.get("sha256") == pin_sha256("r0_decidability"))
    rep.add("the pinned S_4 / S_5 decidability engine's identity recorded beside the lane "
            "as the cross-check engine (pin 'r0_decidability', sha == its pin)",
            "pass" if okx else "fail",
            None if okx else {"pin": pcc.get("pin"), "sha256": str(pcc.get("sha256"))[:16]}, kind="value")
    # ---- the exact-label law (certificate level) ----
    okl = (cert.get("model") == G.R0_MODEL_LABEL
           and cert.get("prior") == G.R0_PRIOR_LABEL)
    rep.add("model and prior labels are EXACTLY the R0 lane's (R0_MODEL_LABEL / "
            "R0_PRIOR_LABEL: the class fence is the label; a relabel to GM or to a "
            "rooting-dependent prior fails)", "pass" if okl else "fail",
            None if okl else {"model": str(cert.get("model"))[:60],
                              "prior": str(cert.get("prior"))[:60]}, kind="value")
    oka = cert.get("action_convention") == G.ACTION_CONVENTION
    rep.add("action convention is EXACTLY the lane's ACTION_CONVENTION",
            "pass" if oka else "fail", kind="value")
    stab = cert.get("stabilizer", {}) or {}
    n = cert.get("n_taxa")
    taxa = cert.get("taxa")
    if stab.get("folded") is None or not isinstance(n, int) or n < 4 \
            or not isinstance(taxa, list) or len(taxa) != n:
        rep.add("folded stabilizer present; n_taxa >= 4 with n taxa named",
                "fail", kind="structure")
        return
    blocks = {r: stab.get(r) for r in _R0_REGS if stab.get(r) is not None}
    # ---- the verifier's ONE cost ceiling, applied BEFORE any recomputation is
    # paid: every group computation below (the Schreier-Sims chains, the
    # closure orders, the subgroup chain, the element and orbit closures)
    # runs on the certificate's OWN generators at the certificate's OWN n --
    # bounded here by the R0 lane's taxon ceiling (router.R0_N_TAXA_MAX ==
    # verify.R0_N_TAXA_MAX, the front door's own refusal) and the lane's own
    # generator count (one DFS witness per (level, candidate) pair: at most
    # n(n-1)/2 per register); outside it the certificate is refused BY NAME
    # in every mode
    gmax = n * (n - 1) // 2
    gen_counts = {r: (len(b.get("generators")) if isinstance(b.get("generators"), list) else None)
                  for r, b in blocks.items()}
    okcl = (n <= R0_N_TAXA_MAX and all(c is not None and c <= gmax for c in gen_counts.values()))
    rep.add(f"R0 cost ceiling BEFORE any recomputation: n_taxa at most the lane's ONE taxon ceiling "
            f"(router.R0_N_TAXA_MAX == verify.R0_N_TAXA_MAX = {R0_N_TAXA_MAX}, the front door's own refusal) and every "
            f"register's generator list at most n(n-1)/2 entries (the lane emits at most one DFS witness "
            f"per (level, candidate) pair) -- the Schreier-Sims chains, closure orders, subgroup chain and "
            f"orbit closures are recomputed only inside it; a certificate outside it is refused BY NAME "
            f"here, never a cost paid at a taxon count or a generator list the certificate sets",
            "pass" if okcl else "fail",
            None if okcl else {"n_taxa": n, "R0_N_TAXA_MAX": R0_N_TAXA_MAX, "generators": gen_counts,
                               "generators_max": gmax}, kind="refusal")
    if not okcl:
        return
    # ---- the REGISTER SET bound to what the verifier holds (a self-carried
    # set once let a folded_k2p block ride a fold-count certificate and certify
    # a tie the held data cannot support): WITH the dataset, the set of
    # stabilizer blocks must be EXACTLY the registers lanes.r0 emits for that
    # dataset kind (dataset_patterns: raw / folded_k2p / folded for raw-pattern
    # data, folded alone for fold counts) -- a block for a register the lane
    # refuses for this kind fails by name, a supported register's block that
    # was dropped fails by name; WITHOUT it, the certificate's own dataset kind
    # still refuses a raw / folded_k2p block on fold counts, and the recount
    # below is the named skip strict refuses
    from .lanes import r0 as _l0set
    if dataset is not None:
        regs_held = tuple(_l0set.dataset_patterns(dataset)[2])
        extra_r = [r for r in blocks if r not in regs_held]
        missing_r = [r for r in regs_held if r not in blocks]
        okset = not extra_r and not missing_r
        rep.add("the register SET is the one the HELD dataset supports (lanes.r0.dataset_patterns: raw, folded_k2p and folded "
                "for raw-pattern data; folded alone for fold counts): a stabilizer block for a register the lane refuses for "
                "this dataset kind FAILS by name (no shipped route emits it), and every supported register's block is PRESENT "
                "(a dropped block fails by name)", "pass" if okset else "fail",
                None if okset else {"dataset_kind": dataset.kind, "registers_supported": list(regs_held),
                                    "blocks_not_supported": extra_r or None, "blocks_missing": missing_r or None}, kind="value")
    else:
        # WITHOUT the dataset the set is held BOTH WAYS against the kind the
        # certificate's own dataset block names (the registers lanes.r0 emits
        # for that kind: G.REGISTERS for sequences / raw pattern counts, the
        # folded register alone for fold counts): a block for a register the
        # lane refuses for the kind fails by name AND a supported register's
        # block that was dropped fails by name -- the binding of that kind to
        # real data is the named skip below (it says so: the register set is
        # NOT bound to any held dataset there)
        kind_c = (cert.get("dataset") or {}).get("kind") if isinstance(cert.get("dataset"), dict) else None
        regs_kind = (("folded",) if kind_c == "counts_fold" else tuple(G.REGISTERS) if kind_c in ("sequences", "counts_raw") else None)
        extra_r = [r for r in blocks if regs_kind is not None and r not in regs_kind]
        missing_r = [r for r in (regs_kind or ()) if r not in blocks]
        okset = regs_kind is not None and not extra_r and not missing_r
        rep.add("the register set against the certificate's OWN dataset kind, BOTH WAYS (without the dataset: exactly the "
                "registers lanes.r0 emits for the kind the dataset block names -- raw / folded_k2p / folded for sequences and raw "
                "pattern counts, folded alone for fold counts; an extra block and a MISSING block both fail by name; the "
                "binding of that kind to a held dataset is the named skip below)",
                "pass" if okset else "fail",
                None if okset else {"dataset_kind": kind_c, "registers_for_kind": list(regs_kind) if regs_kind else None,
                                    "blocks_not_supported": extra_r or None, "blocks_missing": missing_r or None}, kind="value")
    e = G.identity(n)
    groups = {}
    for r, b in blocks.items():
        gens = [tuple(g) for g in b.get("generators", [])]
        okp = all(sorted(g) == list(range(n)) and g != e for g in gens)
        rep.add(f"{r}: generators are non-identity permutations of 0..{n - 1}",
                "pass" if okp else "fail", kind="value")
        if not okp:
            continue
        # the claimed order and chain through the guarded integer parser
        # (the digit ceiling named first); the chain COMPARED to the
        # independent Schreier-Sims chain before any product is built from it
        try:
            order = _cert_int_field(f"{r}.order", b.get("order"))
            chain = [_cert_int_field(f"{r}.chain_orbit_sizes", m) for m in (b.get("chain_orbit_sizes") or [])]
            info_ch = None
        except ValueError as _exc:
            order, chain, info_ch = None, None, str(_exc)[:160]
        fresh_chain = G.chain_orbit_sizes(gens, n)
        closure_order = 1
        for m in fresh_chain:
            closure_order *= m
        okch = chain is not None and chain == fresh_chain
        rep.add(f"{r}: chain orbit sizes == an independent Schreier-Sims chain of the "
                f"generators (base 0..{n - 1}; the sizes through the guarded integer parser)",
                "pass" if okch else "fail",
                None if okch else {"claimed": ([_int_view(m) for m in chain] if chain is not None else info_ch),
                                   "recomputed": fresh_chain}, kind="value")
        # the product is built from the RECOMPUTED chain only (the claimed one
        # equals it here or the row above failed): never from a certificate
        # list whose product the verifier would otherwise build regardless
        okc = okch and order is not None and closure_order == order == _prod_int(fresh_chain)
        rep.add(f"{r}: group closure of the generators has the claimed order == the "
                f"product of the chain orbit sizes (independent Schreier-Sims; the order through "
                f"the guarded integer parser, the product built from the recomputed chain)",
                "pass" if okc else "fail",
                None if okc else {"claimed": (_int_view(order) if order is not None else info_ch),
                                  "closure": closure_order, "chain_matched": okch}, kind="value")
        okoi = okc and b.get("order_identity") == G.order_identity_text(fresh_chain, order)
        rep.add(f"{r}: order identity text is EXACTLY the lane's for this chain and order",
                "pass" if okoi else "fail",
                None if okoi else str(b.get("order_identity"))[:80], kind="value")
        if not okc:
            continue
        # elements: listed iff order <= ELEMENT_LIST_MAX; the note exact
        listed_flag = order <= G.ELEMENT_LIST_MAX
        okf = (b.get("elements_listed") is listed_flag
               and (b.get("nontrivial") is None) is (not listed_flag)
               and b.get("elements_note") == (None if listed_flag
                                              else G.elements_note_text(order)))
        rep.add(f"{r}: elements listed iff order <= ELEMENT_LIST_MAX = {G.ELEMENT_LIST_MAX}; "
                f"the elements note EXACTLY the lane's", "pass" if okf else "fail", kind="value")
        elems = None
        if listed_flag:
            elems = G.enumerate_group(gens, n, cap=G.ELEMENT_LIST_MAX)
            listed = {tuple(x) for x in (b.get("nontrivial") or [])} | {e}
            oke = (elems is not None and set(elems) == listed
                   and len(listed) == order)
            rep.add(f"{r}: listed elements == the closure of the generators "
                    f"(count == order)", "pass" if oke else "fail", kind="value")
        # the group enumerated for the stabilizer recounts (up to GROUP_ENUM_MAX)
        grp = elems if elems is not None else (
            G.enumerate_group(gens, n, cap=G.GROUP_ENUM_MAX)
            if order <= G.GROUP_ENUM_MAX else None)
        # the register's labels
        inv = b.get("invariant") or {}
        okb = (b.get("base_group") == G.BASE_GROUP_DESC[r]
               and b.get("register_statement") == G.REGISTER_STATEMENT[r]
               and inv.get("description") == G.INVARIANT_DESC[r])
        rep.add(f"{r}: base group, register statement and invariant description are "
                f"EXACTLY the lane's for this register (BASE_GROUP_DESC / "
                f"REGISTER_STATEMENT / INVARIANT_DESC)", "pass" if okb else "fail",
                None if okb else {"base_group": str(b.get("base_group"))[:50],
                                  "statement": str(b.get("register_statement"))[:50]}, kind="value")
        classes = inv.get("classes")
        okcl = (isinstance(classes, list) and classes
                and sorted(t for c in classes for t in c) == sorted(taxa)
                and len([t for c in classes for t in c]) == n)
        if okcl:
            idx = {t: i for i, t in enumerate(taxa)}
            sets = [frozenset(idx[t] for t in c) for c in classes]
            okcl = all(frozenset(g[i] for i in c) == c for g in gens for c in sets)
        rep.add(f"{r}: invariant classes partition the taxa and every generator maps "
                f"each class onto itself", "pass" if okcl else "fail", kind="value")
        groups[r] = (gens, order, elems, grp)
    # ---- subgroup chain (recomputed, then bound to the certificate's fields) ----
    present = [r for r in _R0_REGS if r in groups]
    holds = True
    for fine, coarse in zip(present, present[1:]):
        gf, of, _, _ = groups[fine]
        gc, oc, ec, _ = groups[coarse]
        if ec is not None:
            oks = all(g in ec for g in gf)
        else:
            oks = all(G.group_order(gc + [g], n) == oc for g in gf)
        oks = oks and oc % of == 0
        holds &= oks
        rep.add(f"subgroup chain: {fine} generators lie in the {coarse} group "
                f"(order divides)", "pass" if oks else "fail", kind="value")
    oksc = (cert.get("subgroup_chain_orders") == [groups[r][1] for r in present]
            and cert.get("subgroup_chain_holds") is True and holds
            and len(present) == len(blocks))
    rep.add("subgroup_chain_orders == the verified orders (raw <= folded_k2p <= folded, "
            "the registers present) and subgroup_chain_holds == the recomputed verdict "
            "(True)", "pass" if oksc else "fail",
            None if oksc else {"orders": cert.get("subgroup_chain_orders"),
                               "holds": cert.get("subgroup_chain_holds")}, kind="value")
    # ---- topologies / orbits ----
    n_top = G.double_factorial_odd(n)
    okt = cert.get("n_topologies") == n_top
    rep.add(f"n_topologies == (2n-5)!! = {n_top}", "pass" if okt else "fail", kind="value")

    def parse(k):
        return G.parse_topology(k, n, taxa)

    def identity_row(row, orbit_size, T, gens, order, grp):
        """(arithmetic ok, recount ok-or-None): the orbit-stabilizer row
        checked as arithmetic unconditionally; |Stab_G(T)| recounted over
        the enumerated group when there is one."""
        if not isinstance(row, dict):
            return False, None
        tso = row.get("topology_stabilizer_order")
        arith = (row.get("orbit_size") == orbit_size
                 and isinstance(tso, int) and tso >= 1
                 and orbit_size * tso == order
                 and row.get("product") == order
                 and row.get("holds") is True)
        if grp is None:
            return arith, None
        st = sum(1 for g in grp if G.act(g, T) == T)
        return arith, st == tso

    for r, b in blocks.items():
        if r not in groups:
            continue
        gens, order, elems, grp = groups[r]
        orbits = b.get("orbits")
        if n <= G.FULL_ENUMERATION_N_MAX:
            if not isinstance(orbits, list):
                rep.add(f"{r}: orbits listed explicitly (n <= "
                        f"{G.FULL_ENUMERATION_N_MAX})", "fail", kind="structure")
                continue
            try:
                seen = set()
                ok_orb = True
                bad = None
                ident = b.get("orbit_stabilizer_identity") or []
                ok_ar = len(ident) == len(orbits)
                ok_rc = True
                for i, o in enumerate(orbits):
                    Ts = [parse(k) for k in o]
                    if len(set(Ts)) != len(Ts) or seen & set(Ts):
                        ok_orb, bad = False, f"orbit {i}: repeated topology"
                        break
                    seen |= set(Ts)
                    closure = G.orbit_of(Ts[0], gens, cap=n_top + 1)
                    if closure is None or closure != set(Ts):
                        ok_orb, bad = False, (f"orbit {i} ({o[0]}) is not the "
                                              f"closure of its first member "
                                              f"under the generators")
                        break
                    if i < len(ident):
                        # every row: the arithmetic and the recount are
                        # INDEPENDENT verdicts (a row failing one is still
                        # judged by the other)
                        a_ok, r_ok = identity_row(ident[i], len(Ts), Ts[0],
                                                  gens, order, grp)
                        ok_ar &= a_ok
                        if r_ok is False:
                            ok_rc = False
                rep.add(f"{r}: every listed orbit is exactly the closure of its "
                        f"first member under the generators; orbits disjoint",
                        "pass" if ok_orb else "fail", bad, kind="value")
                okcov = (ok_orb and len(seen) == n_top
                         and b.get("n_orbits") == len(orbits)
                         and b.get("orbit_sizes_sum_to_total") is True)
                rep.add(f"{r}: orbits cover all {n_top} topologies exactly once; "
                        f"n_orbits and orbit_sizes_sum_to_total match", "pass" if okcov else "fail", kind="value")
                rep.add(f"{r}: orbit-stabilizer identity per orbit checked as ARITHMETIC "
                        f"(|orbit| * |Stab_G(T)| == product == |G|, holds True) on every row",
                        "pass" if ok_ar else "fail", kind="value")
                if grp is None:
                    rep.add(f"{r}: |Stab_G(T)| recounted over the enumerated group per orbit",
                            "skipped", f"|G| = {order} > GROUP_ENUM_MAX = {G.GROUP_ENUM_MAX}: "
                            f"the group is not enumerated; the quotient identity above is "
                            f"the check", kind="skip")
                else:
                    rep.add(f"{r}: |Stab_G(T)| RECOUNTED over the group enumerated from the "
                            f"generators ({order} elements) on every orbit row == the row's "
                            f"topology_stabilizer_order (the recount's own verdict, independent "
                            f"of the arithmetic leg; one row per listed orbit)",
                            "pass" if (ok_rc and len(ident) == len(orbits)) else "fail", kind="value")
                if n <= 5:
                    pairs = set()
                    for o in orbits:
                        for a, c in combinations(o, 2):
                            pairs.add(tuple(sorted((a, c))))
                    got = {tuple(p) for p in (b.get("forced_ties") or [])}
                    okf = got == pairs
                    rep.add(f"{r}: forced pairs == exactly the within-orbit pairs "
                            f"(a pair across orbits, or a missing pair, fails)",
                            "pass" if okf else "fail",
                            None if okf else {"extra": sorted(got - pairs)[:3],
                                              "missing": sorted(pairs - got)[:3]}, kind="value")
                else:
                    okfn = (b.get("forced_ties") is None
                            and b.get("forced_ties_note") == G.FORCED_TIES_NOTE)
                    rep.add(f"{r}: forced pairs not listed beyond five taxa; the note "
                            f"EXACTLY the lane's", "pass" if okfn else "fail", kind="value")
            except ValueError as exc:
                rep.add(f"{r}: orbit keys parse as topologies of the taxa",
                        "fail", str(exc)[:120], kind="structure")
        else:
            okr = (orbits is None and b.get("forced_ties") is None
                   and b.get("orbit_enumeration") == G.full_set_refusal_text(n))
            rep.add(f"{r}: full topology set refused by name beyond n = "
                    f"{G.FULL_ENUMERATION_N_MAX} with EXACTLY the lane's refusal text",
                    "pass" if okr else "fail", kind="value")
        req = b.get("requested")
        if req is not None:
            try:
                T = parse(req["topology"])
                key = G.topology_key(T, n, taxa)
                if req.get("orbit") is None:
                    aut = G.tree_automorphism_order(T, n)
                    at_least = -(-order // aut)
                    if "orbit_size_at_least" in req:
                        okq = (req["topology"] == key
                               and req.get("orbit_size_at_least") == at_least
                               and at_least > G.ORBIT_MAX
                               and req.get("orbit_size") is None
                               and req.get("refused")
                               == G.orbit_bound_refusal_text(key, order, aut, at_least))
                        rep.add(f"{r}: requested orbit refused by name with the proven lower "
                                f"bound |G| / |Aut(T)| = {order} / {aut} = {at_least} > "
                                f"ORBIT_MAX recomputed and the refusal text EXACTLY the lane's",
                                "pass" if okq else "fail",
                                None if okq else {"claimed": req.get("orbit_size_at_least"),
                                                  "recomputed": at_least}, kind="value")
                    else:
                        over = G.orbit_of(T, gens, cap=G.ORBIT_MAX) is None
                        okq = (req["topology"] == key and over
                               and at_least <= G.ORBIT_MAX
                               and req.get("refused") == G.orbit_cap_refusal_text(key, order))
                        rep.add(f"{r}: requested orbit refused by name past ORBIT_MAX: the "
                                f"closure re-run exceeds the cap; the refusal text EXACTLY "
                                f"the lane's", "pass" if okq else "fail", kind="value")
                else:
                    closure = G.orbit_of(T, gens, cap=G.ORBIT_MAX)
                    Ts = {parse(k) for k in req["orbit"]}
                    okq = (req["topology"] == key and closure is not None
                           and closure == Ts and req.get("orbit_size") == len(Ts)
                           and sorted(req["orbit"]) == list(req["orbit"]))
                    rep.add(f"{r}: requested topology's orbit == its closure "
                            f"under the generators (sorted keys, size)",
                            "pass" if okq else "fail", kind="value")
                    idn = req.get("orbit_stabilizer_identity") or {}
                    a_ok, r_ok = identity_row(idn, len(Ts), T, gens, order, grp)
                    counted = order <= G.GROUP_ENUM_MAX
                    a_ok = (a_ok and idn.get("counted") is counted
                            and (counted or idn.get("note")
                                 == G.stabilizer_not_counted_text(order)))
                    rep.add(f"{r}: requested orbit's orbit-stabilizer identity checked as "
                            f"ARITHMETIC (|orbit| * |Stab_G(T)| == product == |G|); counted "
                            f"iff |G| <= GROUP_ENUM_MAX with the note EXACTLY the lane's",
                            "pass" if a_ok else "fail", kind="value")
                    if grp is None:
                        rep.add(f"{r}: requested orbit's |Stab_G(T)| recounted over the "
                                f"enumerated group", "skipped",
                                f"|G| = {order} > GROUP_ENUM_MAX = {G.GROUP_ENUM_MAX}: "
                                f"the quotient identity above is the check", kind="skip")
                    else:
                        rep.add(f"{r}: requested orbit's |Stab_G(T)| RECOUNTED over the group "
                                f"enumerated from the generators ({order} elements) == the "
                                f"row's topology_stabilizer_order (the recount's own verdict, "
                                f"independent of the arithmetic leg)",
                                "pass" if r_ok else "fail", kind="value")
            except (ValueError, KeyError) as exc:
                rep.add(f"{r}: requested topology parses", "fail",
                        str(exc)[:120], kind="structure")
    # ---- the forced-tie block (px.compare): the witness IS in the certificate ----
    tie = cert.get("forced_tie")
    tie_ok = None
    if tie is not None:
        from .evidence import _applicable_registers
        from .router import parse_model
        tie_ok = False
        try:
            rt = tie.get("register")
            kA, kB = tie.get("topologies") or (None, None)
            A, B = parse(kA), parse(kB)
            w = tuple(tie.get("witness") or ())
            okw = (rt in groups and sorted(w) == list(range(n)) and A != B
                   and kA == G.topology_key(A, n, taxa)
                   and kB == G.topology_key(B, n, taxa))
            if okw:
                gens, order, elems, grp = groups[rt]
                member = (w in grp) if grp is not None else (
                    G.group_order(gens + [w], n) == order)
                okw = member and G.act(w, A) == B
            rep.add("forced tie: the witness is a permutation IN the tie register's group "
                    "(membership by enumeration or by closure order) carrying topology A "
                    "to topology B under the action convention", "pass" if okw else "fail",
                    None if okw else {"register": rt, "witness": list(w)[:12]}, kind="value")
            okts = (tie.get("statement") == G.REGISTER_STATEMENT.get(rt)
                    and tie.get("witness_statement")
                    == G.witness_statement_text(rt, w, kA, kB))
            rep.add("forced tie: the register statement and the witness statement are "
                    "EXACTLY the lane's for this register, witness and pair",
                    "pass" if okts else "fail", kind="value")
            try:
                adm = _applicable_registers(parse_model(tie.get("model_compared")))
            except Exception as exc:     # a model the router does not parse
                if _is_resource_exhaustion(exc):
                    raise          # the verifier's own exhaustion: named at the top level, never a value failure
                adm = None
                rep.add("forced tie: model_compared parses", "fail", str(exc)[:100], kind="structure")
            okfence = adm is not None and rt in adm
            rep.add("forced tie: the tie register is one the compared model admits (the "
                    "class fence: JC all three, K2P raw + folded_k2p, GTR / HKY / zoo raw, "
                    "GM none)", "pass" if okfence else "fail",
                    None if okfence else {"model": str(tie.get("model_compared"))[:40],
                                          "register": rt, "admits": adm}, kind="value")
            tie_ok = okw and okts and okfence
        except ValueError as exc:
            rep.add("forced tie: topologies parse as topologies of the taxa", "fail",
                    str(exc)[:120], kind="structure")
    # ---- the REQUESTED topology bound: the certificate's top-level topology
    # (the request a reader sees) is null exactly when no register block
    # carries a 'requested' verdict; non-null, EVERY present block carries one
    # and its topology is the parsed key of the certificate's (a Newick or a
    # key alike) -- a relabelled top-level topology, or a dropped per-register
    # verdict, fails by name
    topo_c = cert.get("topology")
    if topo_c is None:
        bad_q = [r for r, b in blocks.items() if isinstance(b, dict) and b.get("requested") is not None]
        okq_all, iq_all = (not bad_q), ({"topology": None, "blocks_with_requested": bad_q} if bad_q else None)
    else:
        try:
            key_c = G.topology_key(parse(topo_c), n, taxa) if isinstance(topo_c, str) and len(topo_c) <= 4096 else None
        except (ValueError, TypeError, KeyError, IndexError):
            key_c = None
        bad_q = [r for r, b in blocks.items()
                 if not (isinstance(b, dict) and isinstance(b.get("requested"), dict) and key_c is not None
                         and b["requested"].get("topology") == key_c)]
        okq_all = key_c is not None and not bad_q
        iq_all = None if okq_all else {"topology": _text_view(topo_c, 60), "parsed_key": key_c,
                                        "blocks_without_a_matching_requested_verdict": bad_q}
    rep.add("the requested topology bound: the certificate's topology is null exactly when no register block carries a "
            "'requested' verdict; non-null, it parses as a topology of the taxa and EVERY register block carries "
            "'requested' with requested.topology == its parsed key (a relabelled topology or a dropped per-register verdict "
            "fails by name)", "pass" if okq_all else "fail", iq_all, kind="value")
    # ---- fields that are summaries, not claims: named, never trusted ----
    rep.add("unverified summaries (named, not claims): search_nodes per register, "
            "wall_seconds, label, the cross_check engine text -- informational (summaries the certificate "
            "carries beside its claims; no claim rests on them; strict does not refuse it)", "skipped",
            {r: (b.get("search_nodes")) for r, b in blocks.items()}, kind="skip", informational=True)
    cross = cert.get("cross_check")
    if n in (4, 5):
        okc0 = (isinstance(cross, dict) and cross.get("agrees") is True
                and cross.get("differences") == []
                and sorted(cross.get("registers_compared") or []) == ["folded", "raw"])
    else:
        okc0 = cross is None
    rep.add("cross_check: at n = 4, 5 the pinned engine's agreement is recorded (agrees True, "
            "no differences, raw + folded compared); absent otherwise",
            "pass" if okc0 else "fail", kind="value")
    if dataset is None:
        rep.add("stabilizer recomputation from the data (generator recount, brute force / "
                "fresh search, invariant classes, the witness recount, the pinned engine "
                "re-run)", "skipped",
                "needs the dataset: NOT BOUND here -- the register SET (held above only against the kind the certificate's "
                "own block names), every stabilizer, class multiset, forced tie and witness are claims about rows the "
                "verifier does not hold; pass the dataset", kind="skip")
        return
    from .lanes import r0 as l0
    pats, cnts, regs = l0.dataset_patterns(dataset)
    for r, b in blocks.items():
        if r not in regs:
            # the register-set row above failed it by name; the recount cannot
            # run on data that carries no such patterns -- said here per block,
            # never a silent skip
            rep.add(f"{r}: stabilizer recomputation from the data", "fail",
                    f"the held {dataset.kind} dataset carries no {r} patterns: the lane refuses this register for it and no "
                    "recount is possible -- the block is refused (see the register-set row)", kind="value")
            continue
        if r not in groups:
            continue                     # the block's generators failed to parse: named above
        gens, order, elems, grp = groups[r]
        canon = G.CANON[r]
        okg = all(G.fixes_counts(g, pats, cnts, canon) for g in gens)
        rep.add(f"{r}: every generator fixes the pattern-class multiset "
                f"(independent recount)", "pass" if okg else "fail", kind="value")
        fresh_inv = G.invariant_classes(G.row_invariants(pats, cnts, n, r), taxa)
        okiv = (b.get("invariant") or {}).get("classes") == fresh_inv
        rep.add(f"{r}: invariant classes == the recomputed row invariants' partition",
                "pass" if okiv else "fail", kind="value")
        if n <= 6:
            bf = G.brute_force_stabilizer(pats, cnts, n, r)
            okb = (len(bf) == order and elems is not None
                   and set(bf) == set(elems))
            rep.add(f"{r}: brute-force stabilizer over S_{n} ({len(bf)} "
                    f"elements) == the certificate's group element by element",
                    "pass" if okb else "fail",
                    None if okb else {"brute_force": len(bf), "cert": order}, kind="value")
        else:
            try:
                fresh = G.stabilizer(pats, cnts, n, r)
            except G.SearchBudgetExceeded as exc:
                rep.add(f"{r}: fresh stabilizer search agrees in order", "skipped",
                        f"the fresh search exceeded the node budget: {exc}", kind="skip")
                continue
            okb = fresh["order"] == order and all(
                G.fixes_counts(g, pats, cnts, canon)
                for g in fresh["generators"])
            rep.add(f"{r}: fresh stabilizer search agrees in order "
                    f"({fresh['order']}); with every generator fixing the "
                    f"counts and the closure order equal, the groups coincide",
                    "pass" if okb else "fail", kind="value")
    if tie is not None:
        rt = tie.get("register")
        w = tuple(tie.get("witness") or ())
        okwd = (tie_ok is True and rt in regs and len(w) == n
                and G.fixes_counts(w, pats, cnts, G.CANON[rt]))
        rep.add("forced tie: the witness fixes the tie register's pattern-class multiset "
                "(independent recount on the data)", "pass" if okwd else "fail", kind="value")
    if n in (4, 5):
        pinned = l0.certificate(dataset)
        from .evidence import _cross_check_pinned
        gen_like = {"registers": {r: blocks.get(r) for r in ("raw", "folded")}}
        fresh_cross = _cross_check_pinned(gen_like, pinned)
        okx = okc0 and fresh_cross["agrees"]
        rep.add("pinned brute-force engine (S_4 / S_5) re-run: agrees with "
                "the certificate's raw and folded registers",
                "pass" if okx else "fail",
                None if okx else fresh_cross.get("differences"), kind="value")


def _prod_int(xs):
    out = 1
    for m in xs:
        out *= int(m)
    return out
