"""Independent direct-integration JC reference + JC simulator (gates only).

This module is the gates' INDEPENDENT cross-check of adequacy.py: it never
touches the K2P/J-ladder engine or phyloexact's evidence lanes.  JC quartet
evidence is computed by brute polynomial expansion over the 5 edge
parameters and monomial integration on [0,1]^5:

    Z = INT_[0,1]^5 prod_sites P(pattern | x) dx
    T_e(i,j) = (1+3x_e)/4 if i==j else (1-x_e)/4     (x_e ~ U(0,1) iid,
    the alpha=1 x-parameterization; same declared JC prior as the R1 lane)

Tree 12|34: leaves 1,2 -> node u; leaves 3,4 -> node v; edge 5 = u-v; root
marginal 1/4 (unrooted JC is root-invariant).  Pure fractions.Fraction.
Feasible for N up to ~8 (monomial count <= (N+1)^5).

Also provides the exact fold-class distribution at a FIXED rational branch
point x* and a seeded multinomial simulator (gate (b) synthetic nulls).
"""
import random
from fractions import Fraction
from itertools import product

_FOLD_CHARS = "xyzw"


def fold_label(pattern_ints):
    """First-occurrence fold of 4 ints -> 'xxyz'-style label (same
    convention as phyloexact.dataset.fold_label)."""
    m, out = {}, []
    for c in pattern_ints:
        if c not in m:
            m[c] = _FOLD_CHARS[len(m)]
        out.append(m[c])
    return "".join(out)


def fold_to_ints(label):
    return tuple({"x": 0, "y": 1, "z": 2, "w": 3}[c] for c in label)


def _poly_mul(P, Q):
    out = {}
    for ea, ca in P.items():
        for eb, cb in Q.items():
            e = tuple(a + b for a, b in zip(ea, eb))
            out[e] = out.get(e, Fraction(0)) + ca * cb
    return out


def _edge_factor(e, same):
    z = tuple([0] * 5)
    o = [0] * 5
    o[e] = 1
    o = tuple(o)
    if same:
        return {z: Fraction(1, 4), o: Fraction(3, 4)}
    return {z: Fraction(1, 4), o: Fraction(-1, 4)}


def site_poly(pattern_ints):
    """P(pattern | x) as a 5-variable polynomial (dict exp-tuple ->
    Fraction)."""
    l1, l2, l3, l4 = pattern_ints
    out = {}
    for a, b in product(range(4), repeat=2):
        term = {tuple([0] * 5): Fraction(1, 4)}
        for e, same in ((0, a == l1), (1, a == l2), (2, b == l3),
                        (3, b == l4), (4, a == b)):
            term = _poly_mul(term, _edge_factor(e, same))
        for ex, c in term.items():
            out[ex] = out.get(ex, Fraction(0)) + c
    return {ex: c for ex, c in out.items() if c}


def integrate_01(P):
    """INT over [0,1]^5: monomial x^a -> prod_e 1/(a_e+1)."""
    Z = Fraction(0)
    for ex, c in P.items():
        d = 1
        for a in ex:
            d *= a + 1
        Z += c / d
    return Z


def direct_evidence(fold_counts):
    """Exact JC 12|34 evidence of fold-class counts (small N only)."""
    P = {tuple([0] * 5): Fraction(1)}
    for lab, n in fold_counts.items():
        sp = site_poly(fold_to_ints(lab))
        for _ in range(int(n)):
            P = _poly_mul(P, sp)
    return integrate_01(P)


def pattern_prob_at(pattern_ints, xs):
    """P(pattern | x) at exact rational xs (5 Fractions)."""
    tot = Fraction(0)
    for a, b in product(range(4), repeat=2):
        t = Fraction(1, 4)
        for e, same in ((0, a == pattern_ints[0]), (1, a == pattern_ints[1]),
                        (2, b == pattern_ints[2]), (3, b == pattern_ints[3]),
                        (4, a == b)):
            t *= (1 + 3 * xs[e]) / 4 if same else (1 - xs[e]) / 4
        tot += t
    return tot


def fold_class_probs_at(xs):
    """Exact fold-class distribution {label: Fraction} at branch point xs
    (12|34 frame).  Sums to exactly 1."""
    probs = {}
    for pat in product(range(4), repeat=4):
        lab = fold_label(pat)
        probs[lab] = probs.get(lab, Fraction(0)) + pattern_prob_at(pat, xs)
    assert sum(probs.values()) == 1
    return probs


def simulate_fold_counts(xs, N, seed):
    """Seeded multinomial draw of N sites from the EXACT fold-class
    distribution at xs.  Returns {label: count} with zeros dropped."""
    probs = sorted(fold_class_probs_at(xs).items())
    rng = random.Random(seed)
    counts = {}
    for _ in range(int(N)):
        u = rng.random()
        acc = Fraction(0)
        for lab, p in probs:
            acc += p
            if u < acc:
                counts[lab] = counts.get(lab, 0) + 1
                break
        else:                                     # float edge: last class
            counts[probs[-1][0]] = counts.get(probs[-1][0], 0) + 1
    return counts
