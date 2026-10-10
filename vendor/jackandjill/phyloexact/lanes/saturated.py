"""SATURATED-CEILING — exact evidence of the saturated (multinomial) model
over site patterns, and the misspecification meter (Jill component J3).

px-adjacent module: wraps nothing, modifies nothing in phyloexact core;
stdlib-only so the Jill integration can absorb it verbatim (target:
``px.grade_model``, see README.md).

Mathematics (derived, then verified by the battery: gate V20 (a) of phyloexact.validate brute-forces the two-integer lemma)
---------------------------------------------------------
Data: site-pattern counts n = (n_1..n_K), N = sum n_k, over K categories.
Saturated model: sites i.i.d. categorical(p), p on the (K-1)-simplex, with a
symmetric Dirichlet(alpha) prior, integer alpha >= 1.

Evidence for the ORDERED site sequence (product over sites; NO multinomial
coefficient — matching the convention of every phylo evidence in this
program, which is a product of per-site pattern probabilities):

    Z_sat = INT_simplex prod_k p_k^{n_k} Dir(p|alpha) dp
          = B(alpha+n)/B(alpha),     B(a) = prod Gamma(a_k) / Gamma(sum a_k)
          = prod_k rising(alpha, n_k) / rising(K*alpha, N)

with rising(a, m) = a(a+1)...(a+m-1).  For integer alpha this is an EXACT
positive RATIONAL; for alpha=1:  Z_sat = (prod_k n_k!) * (K-1)! / (K-1+N)!.

Convention (DECLARED; the choice changes the ceiling):
  * 'ambient'  (default): K = 4^n_taxa raw patterns (256 for a quartet),
    Dirichlet alpha=1 on the full ambient pattern simplex.  Zero-count
    categories contribute rising(alpha,0)=1, so only the normalizer
    rising(K*alpha, N) depends on K.
  * 'observed': K = number of distinct observed patterns.  NOT a coherent
    prior (K is chosen after seeing the data); documented reference value.

CEILING STATUS (derived here, verified exactly by gate (b) — do not assume):
  The Dirichlet-saturated evidence is NOT a theorem-grade upper bound on
  other models' evidence.  Any i.i.d.-site model M with prior pi has
  Z_M = INT prod_k q_theta(k)^{n_k} dpi(theta): both Z_M and Z_sat are
  averages of the SAME function L(p) = prod p_k^{n_k} against different
  probability measures on the simplex, and neither average dominates the
  other in general.  At small N and large ambient K the Dirichlet(1) average
  is dominated by near-uniform p (L ~ K^-N), so a fitted low-dimensional
  model can EXCEED the ambient saturated evidence (it does, on trnaq).
  The theorem-grade nonparametric ceiling is the SUP:

      Z_M  <=  sup_{p in simplex} prod_k p_k^{n_k}  =  prod_k (n_k/N)^{n_k}

  (exact rational prod n_k^{n_k} / N^N; convention-independent), valid for
  EVERY i.i.d.-site model and EVERY prior.  Provided as
  ``sup_saturated_ceiling``; gate (b) checks it against banked JC exactly.

Register: 'R1-saturated' — exact rational, zero error, but the register law
still applies to the METER: the gap certificate carries the WEAKER of the
two input registers (R1 > R2 > R2-one-sided > R3; floats are R3-class).
"""
import hashlib
import json
import sys
import time

from .. import bigint as _big
from fractions import Fraction
from math import log

MODULE_VERSION = "jill-saturated/v1.1"   # v1.1: n_taxa>4 ambient (quintets);
                                          # values for all v1 inputs unchanged
DEFAULT_ALPHA = 1
# the ONE ceiling on the declared Dirichlet concentration, shared by this
# front door and the verifier (verify.SATURATED_ALPHA_MAX reads it): an
# integer alpha above it is refused BY NAME before any rising product -- the
# closed form's cost grows with the digit count of alpha (rising(K*alpha, N)
# multiplies N factors of that size), so alpha is a bounded model parameter,
# never a cost a certificate integer sets
ALPHA_MIN = 1
ALPHA_MAX = 10 ** 9
DEFAULT_CONVENTION = "ambient"
DEFAULT_N_TAXA = 4
CONVENTIONS = ("ambient", "observed")
_DNA_ALPHABET = frozenset("ACGTU")

# register strength for the weaker-of-two law (higher = stronger)
_STRENGTH = {"R1": 3, "R1-saturated": 3, "R1-saturated-sup": 3,
             "R2": 2, "R2-one-sided": 1, "R3": 0}


# ---------------------------------------------------------------- utilities

def rising(a, m):
    """Rising factorial a(a+1)...(a+m-1) as an exact int (a int, m>=0)."""
    r = 1
    for j in range(m):
        r *= a + j
    return r


def log_int(n):
    """log of an arbitrarily large positive int, overflow-safe."""
    if n <= 0:
        raise ValueError("log_int needs a positive integer")
    b = n.bit_length()
    if b <= 900:                      # fits comfortably in a float
        return log(n)
    s = b - 900
    return log(n >> s) + s * log(2.0)


def log_fraction(fr):
    """Float view of log of a positive Fraction, overflow-safe."""
    return log_int(fr.numerator) - log_int(fr.denominator)


def counts_vector(counts):
    """Normalize counts input -> (labels_or_None, list-of-positive-ints).
    Accepts a mapping label->count or an iterable of ints.  Zero counts are
    dropped (they contribute factor 1 to both Z_sat and the sup ceiling)."""
    if hasattr(counts, "items"):
        items = [(str(k), int(v)) for k, v in counts.items() if int(v) != 0]
        if any(v < 0 for _, v in items):
            raise ValueError("counts must be nonnegative")
        items.sort()
        return [k for k, _ in items], [v for _, v in items]
    ns = [int(v) for v in counts if int(v) != 0]
    if any(v < 0 for v in ns):
        raise ValueError("counts must be nonnegative")
    return None, ns


def counts_sha256(counts):
    """Canonical dataset hash, byte-identical to phyloexact's Dataset.sha256
    for count datasets (spec: dataset.py 'phyloexact/counts/v1')."""
    labels, ns = counts_vector(counts)
    if labels is None:
        raise ValueError("counts_sha256 needs labeled counts (a mapping)")
    body = "\n".join(f"{k}\t{v}" for k, v in sorted(zip(labels, ns)))
    return hashlib.sha256(("phyloexact/counts/v1\n" + body).encode()).hexdigest()


def infer_n_taxa(labels):
    """Number of taxa from raw-pattern labels: all labels the same length
    over the DNA alphabet (ACGTU) -> that length; otherwise None (caller
    decides; no silent guess)."""
    if not labels:
        return None
    lens = {len(lab) for lab in labels}
    if len(lens) != 1:
        return None
    if all(set(lab) <= _DNA_ALPHABET for lab in labels):
        return lens.pop()
    return None


# ------------------------------------------------------- saturated evidence

def int_str(x):
    """Decimal string of an exact integer of ANY size, in sub-quadratic time
    and independent of the interpreter's int-to-str digit limit: the
    package's ONE implementation (phyloexact/bigint.py, shared with the
    large-scale rung)."""
    return _big.int_str(x)


LEGENDRE_HI_MAX = 1 << 22       # rising factorials up to this top factor are reduced by prime exponents (a sieve to it);
#                                 above (a huge declared alpha) the closed form takes the gcd path


def saturated_fraction(ns, alpha, K):
    """prod_k rising(alpha, n_k) / rising(K alpha, N) in lowest terms.  For
    the shipped domain (integer alpha, K alpha + N within LEGENDRE_HI_MAX) the
    prime exponents of every rising factorial come from Legendre's formula and
    cancel before any big integer is formed (no million-digit gcd); beyond it
    the products are formed and Fraction() reduces them."""
    N = sum(ns)
    if K * alpha + N - 1 <= LEGENDRE_HI_MAX:
        acc = {}
        for n in ns:
            _big.rising_factorial_exponents(acc, alpha, n, +1)
        _big.rising_factorial_exponents(acc, K * alpha, N, -1)
        return _big.fraction_from_exponents(acc)
    num = 1
    for n in ns:
        num *= rising(alpha, n)
    return Fraction(num, rising(K * alpha, N))


def sup_fraction(ns):
    """prod_k (n_k / N)^{n_k} in lowest terms, coprime by construction
    (bigint.reduced_power_ratio: prime exponents cancelled first)."""
    N = sum(ns)
    return _big.reduced_power_ratio([(n, n) for n in ns if n], [(N, N)])


def exact_saturated_evidence(counts, alpha=DEFAULT_ALPHA, ambient_K=None,
                             convention=DEFAULT_CONVENTION, n_taxa=None,
                             dataset_sha=None):
    """Exact Bayesian evidence of the saturated multinomial model.

    counts     : mapping pattern->count (preferred; enables the canonical
                 dataset sha) or iterable of ints.
    alpha      : symmetric Dirichlet concentration, integer >= 1.
    ambient_K  : ambient category count; default 4**n_taxa (256 for a
                 quartet, 1024 for a quintet).
    convention : 'ambient' (default) or 'observed' (K = #observed patterns).
    n_taxa     : taxon count for the ambient simplex.  Default None =
                 inferred from the pattern-label length when labels are
                 DNA-alphabet strings of one common length (v1.1: this is
                 how quintets get K=1024), else 4.  An explicit n_taxa that
                 CONTRADICTS the labels raises (register law: no silent
                 fallback).
    dataset_sha: override the dataset hash (e.g. the sequences-kind hash of
                 the source alignment); default = canonical counts hash.

    Returns (Z, cert): Z an exact Fraction; cert the SPEC-schema dict with
    register 'R1-saturated', declared-convention block, and float log views.
    """
    t0 = time.time()
    if isinstance(alpha, bool) or int(alpha) != alpha or alpha < ALPHA_MIN:
        raise ValueError(f"alpha must be an integer >= {ALPHA_MIN} (exactness domain)")
    alpha = int(alpha)
    if alpha > ALPHA_MAX:
        raise ValueError(f"alpha above the lane's ceiling ALPHA_MAX = {ALPHA_MAX} (lanes.saturated.ALPHA_MAX, "
                         f"the one ceiling the verifier shares): refused by name before any rising product")
    if convention not in CONVENTIONS:
        raise ValueError(f"convention must be one of {CONVENTIONS}")
    labels, ns = counts_vector(counts)
    N = sum(ns)
    K_observed = len(ns)
    inferred = infer_n_taxa(labels)
    if n_taxa is None:
        n_taxa_used = inferred if inferred is not None else DEFAULT_N_TAXA
        n_taxa_was_inferred = inferred is not None
    else:
        n_taxa_used = int(n_taxa)
        n_taxa_was_inferred = False
        if inferred is not None and inferred != n_taxa_used:
            raise ValueError(
                f"n_taxa={n_taxa_used} contradicts pattern labels of length "
                f"{inferred}; no silent fallback (register law)")
    K_ambient = int(ambient_K) if ambient_K is not None else 4 ** n_taxa_used
    if K_ambient < K_observed:
        raise ValueError(f"ambient_K={K_ambient} < observed support "
                         f"{K_observed}")
    K = K_ambient if convention == "ambient" else K_observed

    Z = saturated_fraction(ns, alpha, K)

    logZ = log_fraction(Z)
    if dataset_sha is None and labels is not None:
        dataset_sha = counts_sha256(dict(zip(labels, ns)))
    cert = {
        "register": "R1-saturated",
        "model": "saturated-multinomial",
        "prior": f"Dirichlet(alpha={alpha}) symmetric on the "
                 f"(K-1)-simplex, K={K}",
        "dataset_sha256": dataset_sha,
        "dataset": {"kind": "counts_raw" if labels else "counts_anonymous",
                    "N_used": N, "K_observed": K_observed},
        "convention": {
            "name": convention,
            "K_used": K,
            "K_ambient": K_ambient,
            "K_observed": K_observed,
            "n_taxa": n_taxa_used,
            "n_taxa_inferred_from_labels": bool(n_taxa_was_inferred),
            "alpha": alpha,
            "likelihood": "ordered-data product over sites; "
                          "NO multinomial coefficient",
            "closed_form": "Z = B(alpha+n)/B(alpha) = "
                           "prod_k rising(alpha,n_k) / rising(K*alpha,N)",
        },
        "value": {"num": int_str(Z.numerator), "den": int_str(Z.denominator)},
        "logZ": logZ,
        "logZ_per_site": logZ / N if N else 0.0,
        "notes": [
            "Bayesian saturated evidence is a declared REFERENCE, not a "
            "proven upper bound on other models' evidence; the theorem-grade "
            "ceiling is sup_saturated_ceiling (see module docstring).",
            "'observed' convention conditions K on the data (not a coherent "
            "prior); quoted for convention-sensitivity only." if
            convention == "observed" else
            "'ambient' convention: alpha=1 uniform prior over the full "
            "4^n_taxa pattern simplex.",
        ],
        "suite_version": MODULE_VERSION,
        "wall_seconds": round(time.time() - t0, 6),
    }
    return Z, cert


def sup_saturated_ceiling(counts, dataset_sha=None):
    """THE theorem-grade nonparametric ceiling: sup over the pattern simplex
    of the ordered-data likelihood, = prod_k (n_k/N)^{n_k} = an exact
    Fraction prod n_k^{n_k} / N^N.  Upper-bounds Z_M for EVERY i.i.d.-site
    model M and EVERY prior (evidence = prior-average of L(p) <= sup L).
    Convention-independent (zero counts contribute 1)."""
    t0 = time.time()
    labels, ns = counts_vector(counts)
    N = sum(ns)
    Z = sup_fraction(ns)
    logZ = log_fraction(Z)
    if dataset_sha is None and labels is not None:
        dataset_sha = counts_sha256(dict(zip(labels, ns)))
    cert = {
        "register": "R1-saturated-sup",
        "model": "saturated-multinomial-sup (plug-in MLE ceiling)",
        "prior": None,
        "dataset_sha256": dataset_sha,
        "dataset": {"kind": "counts_raw" if labels else "counts_anonymous",
                    "N_used": N, "K_observed": len(ns)},
        "convention": {"name": "sup", "likelihood":
                       "ordered-data product over sites; NO multinomial "
                       "coefficient", "closed_form":
                       "sup_p prod p_k^{n_k} = prod (n_k/N)^{n_k}"},
        "value": {"num": int_str(Z.numerator), "den": int_str(Z.denominator)},
        "logZ": logZ,
        "logZ_per_site": logZ / N if N else 0.0,
        "notes": ["Theorem: Z_M <= sup_p L(p) for every i.i.d.-site model "
                  "and prior; gate (b) verifies this exactly against banked "
                  "JC."],
        "suite_version": MODULE_VERSION,
        "wall_seconds": round(time.time() - t0, 6),
    }
    return Z, cert


# --------------------------------------------------------------- the METER

def _normalize_register(reg):
    if reg not in _STRENGTH:
        raise ValueError(f"unknown register {reg!r}; known: "
                         f"{sorted(_STRENGTH)}")
    return reg


def _weaker(reg_a, reg_b):
    """The weaker of two register labels through the package's ONE helper
    (registers.weakest_register), the labels normalised first."""
    from ..registers import weakest_register
    return weakest_register(_normalize_register(reg_a), _normalize_register(reg_b))


def misspec_gap(model, saturated, N=None, model_register=None,
                saturated_register=None, model_name="model"):
    """The misspecification meter:  gap = logZ_saturated - logZ_model.

    model, saturated: each EITHER an exact Fraction Z (register defaults to
      'R1'), OR a float logZ (float-class: register defaults to 'R3'), OR a
      (Z, cert) pair as returned by exact_saturated_evidence /
      sup_saturated_ceiling (register + N read from the cert).
    N: site count for the per-site view (required unless a cert supplies it).

    Sign: positive gap = the model falls short of the ceiling by that many
    nats.  Register bookkeeping (register law): the gap carries the WEAKER
    of the two input registers; if both inputs are exact Fractions the gap
    is backed by the exact rational ratio Z_sat/Z_model (num/den in the
    certificate) and the float is a VIEW of that exact number.
    """
    t0 = time.time()

    def _unpack(x, default_reg, reg_override):
        cert = None
        if isinstance(x, tuple) and len(x) == 2 and isinstance(x[1], dict):
            x, cert = x
        if isinstance(x, Fraction):
            reg = reg_override or (cert or {}).get("register") or default_reg
            return x, log_fraction(x), reg, cert
        if isinstance(x, (int, float)):
            reg = reg_override or (cert or {}).get("register") or "R3"
            return None, float(x), reg, cert
        raise TypeError(f"expected Fraction, float logZ, or (Z, cert); "
                        f"got {type(x)}")

    Zm, logZm, reg_m, cert_m = _unpack(model, "R1", model_register)
    Zs, logZs, reg_s, cert_s = _unpack(saturated, "R1-saturated",
                                       saturated_register)
    if N is None:
        for c in (cert_s, cert_m):
            if c and c.get("dataset", {}).get("N_used"):
                N = c["dataset"]["N_used"]
                break
    if not N:
        raise ValueError("N (site count) required for the per-site view")

    gap = logZs - logZm
    exact_ratio = None
    if Zm is not None and Zs is not None:
        ratio = Zs / Zm
        exact_ratio = {"num": int_str(ratio.numerator),
                       "den": int_str(ratio.denominator)}
        gap = log_fraction(ratio)          # float VIEW of the exact ratio

    reg_gap = _weaker(reg_m, reg_s)
    out = {
        "kind": "misspec-gap",
        "register": reg_gap,
        "register_law": "gap register = weaker(model, saturated); exact "
                        "ratio present iff both inputs exact",
        "inputs": {
            model_name: {"register": reg_m, "logZ": logZm,
                         "exact": Zm is not None},
            "saturated": {"register": reg_s, "logZ": logZs,
                          "exact": Zs is not None,
                          "convention": (cert_s or {}).get(
                              "convention", {}).get("name")},
        },
        "N": int(N),
        "gap_nats": gap,
        "gap_nats_per_site": gap / N,
        "sign_convention": "gap = logZ_saturated - logZ_model; positive = "
                           "model below ceiling",
        "exact_ratio_sat_over_model": exact_ratio,
        "dataset_sha256": ((cert_s or {}).get("dataset_sha256")
                           or (cert_m or {}).get("dataset_sha256")),
        "suite_version": MODULE_VERSION,
        "wall_seconds": round(time.time() - t0, 6),
    }
    return out


# ---------------------------------------------------------------- __main__

if __name__ == "__main__":
    demo = {"AAAA": 3, "CCCC": 2, "ACGT": 1}
    for conv in CONVENTIONS:
        Z, cert = exact_saturated_evidence(demo, convention=conv)
        print(f"{conv:9s} K={cert['convention']['K_used']:3d}  Z = "
              f"{Z}  logZ = {cert['logZ']:.6f}")
    Zsup, csup = sup_saturated_ceiling(demo)
    print(f"sup ceiling Z = {Zsup}  logZ = {csup['logZ']:.6f}")
    print(json.dumps(misspec_gap(Fraction(1, 10 ** 6),
                                 exact_saturated_evidence(demo)), indent=1))
