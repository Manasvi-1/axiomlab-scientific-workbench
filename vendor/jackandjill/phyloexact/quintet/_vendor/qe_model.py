"""qe_model.py -- JC69 site-pattern polynomials, pattern-class collapsing, and
alignment handling for the quintet engine.

Model conventions (see ENGINE.md):
  * JC69.  Per edge, substitution-unit length t is reparameterized
    x = exp(-(4/3) t), x in [0,1].  Transition probabilities:
    P(same) = (1+3x)/4, P(i->j, i!=j) = (1-x)/4.
  * Root at OG's attachment node, uniform stationary distribution 1/4.
  * Felsenstein pruning with SYMBOLIC edge variables x0..x6.  Every edge is
    traversed exactly once and each transition entry is affine in that edge's
    x, so P(pattern | T, x) is MULTILINEAR in the seven x's.  This is enforced
    by construction: polynomials are dicts {7-bit mask -> int coefficient}
    (mask bit i <=> variable x_i present, degree <= 1 per variable is inherent
    to the representation) and every product asserts disjoint variable support.
  * Integer scaling: the 1/4 factors (7 edges + root prior = 4^8 = 2^16) are
    kept out of the coefficients; the stored integer polynomial p satisfies
    P(pattern) = p(x) / 2^16.  All coefficients are exact ints.
  * JC69 is label-symmetric: site patterns collapse to state-partition classes.
    Pure (fully resolved) columns canonicalize to a restricted-growth string
    over {0..3}; there are exactly 51 such classes on 5 taxa.  Columns with
    gaps/ambiguity canonicalize by minimizing over all 24 state permutations.
    Gap policy: '-', 'N', '?', 'X', '.' marginalize the taxon over all 4
    states; partial IUPAC codes marginalize over their state sets.
"""

from collections import Counter
from itertools import permutations

from qe_trees import TOPOLOGIES, OG_INDEX

NVAR = 7
SCALE_BITS = 16          # P = p_int / 2**SCALE_BITS
NPATTERN = 1 << NVAR     # 128 multilinear coefficients

IUPAC = {
    "A": frozenset((0,)), "C": frozenset((1,)), "G": frozenset((2,)),
    "T": frozenset((3,)), "U": frozenset((3,)),
    "R": frozenset((0, 2)), "Y": frozenset((1, 3)), "S": frozenset((1, 2)),
    "W": frozenset((0, 3)), "K": frozenset((2, 3)), "M": frozenset((0, 1)),
    "B": frozenset((1, 2, 3)), "D": frozenset((0, 2, 3)),
    "H": frozenset((0, 1, 3)), "V": frozenset((0, 1, 2)),
    "N": frozenset((0, 1, 2, 3)), "-": frozenset((0, 1, 2, 3)),
    "?": frozenset((0, 1, 2, 3)), "X": frozenset((0, 1, 2, 3)),
    ".": frozenset((0, 1, 2, 3)),
}

_STATE_PERMS = list(permutations(range(4)))


# ----------------------------------------------------------------------------
# symbolic multilinear polynomials: dict {mask:int -> coeff:int}
# ----------------------------------------------------------------------------

def _poly_mul(p, q):
    """Product of two multilinear integer polynomials with DISJOINT variable
    supports (asserted -- this is the multilinearity-by-construction guarantee)."""
    r = {}
    for m1, c1 in p.items():
        for m2, c2 in q.items():
            assert not (m1 & m2), "edge variable met twice -- multilinearity violated"
            k = m1 | m2
            v = r.get(k)
            r[k] = c1 * c2 if v is None else v + c1 * c2
    return {k: v for k, v in r.items() if v}


def _message(Lvec, edge_bit):
    """Push a partial-likelihood vector through one edge (variable bit edge_bit).

    With S = sum_t L[t], the JC69 edge transition gives (up to the deferred 1/4):
        M[s] = S + x_e * (4 L[s] - S).
    Multiplying by x_e adds edge_bit to term masks; edge_bit must be absent
    from all operand masks (asserted)."""
    S = {}
    for L in Lvec:
        for m, c in L.items():
            S[m] = S.get(m, 0) + c
    S = {m: c for m, c in S.items() if c}
    out = []
    for s in range(4):
        Ls = Lvec[s]
        d = dict(S)
        for m in set(S) | set(Ls):
            assert not (m & edge_bit), "edge variable reused -- multilinearity violated"
            c = 4 * Ls.get(m, 0) - S.get(m, 0)
            if c:
                d[m | edge_bit] = c
        out.append(d)
    return out


def class_poly_dense(topo, col):
    """Dense 128-vector of integer coefficients of P(column | topo) * 2^16.

    col: tuple of 5 frozensets of states (index = taxon index); a leaf's
    partial likelihood is the indicator of its state set (marginalizes gaps).
    Root = OG's attachment node; P = sum_s (1/4) ML[s] MR[s] MOG[s]."""

    def msg(node):
        if isinstance(node, int):
            Lvec = [({0: 1} if t in col[node] else {}) for t in range(4)]
            ebit = 1 << node               # pendant edge index = taxon index
        else:
            from qe_trees import _leafset  # local import to avoid cycle at module load
            ma = msg(node[0])
            mb = msg(node[1])
            Lvec = [_poly_mul(ma[s], mb[s]) for s in range(4)]
            ebit = 1 << topo.edge_of_clade[_leafset(node)]
        return _message(Lvec, ebit)

    left, right = topo.tree
    ML = msg(left)
    MR = msg(right)
    MO = msg(OG_INDEX)
    P = {}
    for s in range(4):
        t = _poly_mul(_poly_mul(ML[s], MR[s]), MO[s])
        for m, c in t.items():
            P[m] = P.get(m, 0) + c
    dense = [0] * NPATTERN
    for m, c in P.items():
        dense[m] = c
    return tuple(dense)


# ----------------------------------------------------------------------------
# pattern-class canonicalization
# ----------------------------------------------------------------------------

def canon_column(col):
    """Canonical key of a column (tuple of 5 frozensets).
    Pure columns: relabel states by first appearance -> ('p', digits).
    Columns with any non-singleton set: minimize a sorted-tuple image over all
    24 state permutations -> ('a', image).  All-gap columns land in 'a'."""
    if all(len(fs) == 1 for fs in col):
        lab = {}
        digs = []
        for fs in col:
            (s,) = fs
            if s not in lab:
                lab[s] = len(lab)
            digs.append(lab[s])
        return ("p", tuple(digs))
    best = min(
        tuple(tuple(sorted(perm[s] for s in fs)) for fs in col)
        for perm in _STATE_PERMS
    )
    return ("a", best)


def rep_column(key):
    """A representative column (tuple of 5 frozensets) for a canonical key."""
    kind, body = key
    if kind == "p":
        return tuple(frozenset((d,)) for d in body)
    return tuple(frozenset(t) for t in body)


def pure_class_keys():
    """The 51 pure classes: restricted growth strings of length 5, labels <= 3."""
    keys = []

    def grow(prefix, mx):
        if len(prefix) == 5:
            keys.append(("p", tuple(prefix)))
            return
        for v in range(min(mx + 1, 3) + 1):
            grow(prefix + [v], max(mx, v))

    grow([0], 0)
    assert len(keys) == 51, len(keys)
    return keys


def class_multiplicity(key):
    """Number of raw 4-state site patterns in a pure class: 4!/(4-k)! for k blocks."""
    kind, body = key
    assert kind == "p"
    k = len(set(body))
    mult = 1
    for i in range(k):
        mult *= 4 - i
    return mult


# ----------------------------------------------------------------------------
# tables (built at import of quintet_engine via build_tables())
# ----------------------------------------------------------------------------

_CACHE = {}          # (topo.index, key) -> dense tuple
_TABLES_BUILT = False


def build_tables():
    """Compute the 15 x 51 pure-class polynomial tables and run the built-in
    exactness checks:
      * sum over classes of multiplicity * P_class == 1 identically (all x);
      * at x = (1,...,1) the constant class evaluates to 1/4 and non-constant
        classes to 0."""
    global _TABLES_BUILT
    if _TABLES_BUILT:
        return
    keys = pure_class_keys()
    const_key = ("p", (0, 0, 0, 0, 0))
    for topo in TOPOLOGIES:
        total = [0] * NPATTERN
        for key in keys:
            dense = class_poly_dense(topo, rep_column(key))
            _CACHE[(topo.index, key)] = dense
            mult = class_multiplicity(key)
            for m in range(NPATTERN):
                total[m] += mult * dense[m]
            # value at all-ones x = sum of all coefficients
            at_one = sum(dense)
            if key == const_key:
                assert at_one == (1 << SCALE_BITS) // 4, at_one
            else:
                assert at_one == 0, (topo.tid, key, at_one)
        assert total[0] == (1 << SCALE_BITS) and all(c == 0 for c in total[1:]), \
            f"{topo.tid}: class polynomials do not sum to 1"
    _TABLES_BUILT = True


def get_dense(topo, key):
    """Class polynomial for (topology, canonical key), cached.  Pure classes
    are prefilled by build_tables(); gap/ambiguity classes computed on demand."""
    d = _CACHE.get((topo.index, key))
    if d is None:
        d = class_poly_dense(topo, rep_column(key))
        _CACHE[(topo.index, key)] = d
    return d


# ----------------------------------------------------------------------------
# alignments
# ----------------------------------------------------------------------------

def parse_fasta(path):
    seqs = {}
    name = None
    parts = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(parts)
                name = line[1:].split()[0]
                parts = []
            else:
                parts.append(line)
    if name is not None:
        seqs[name] = "".join(parts)
    return seqs


def load_alignment(fasta_path, name_map):
    """name_map: dict taxon label ('H','OT','CO','RN','OG') -> fasta record name.
    Returns (seq_list ordered by taxon index, L)."""
    seqs = parse_fasta(fasta_path)
    ordered = []
    L = None
    from qe_trees import TAXA
    for tx in TAXA:
        nm = name_map[tx]
        if nm not in seqs:
            raise SystemExit(f"taxon {tx}: record '{nm}' not found in {fasta_path} "
                             f"(records: {sorted(seqs)})")
        s = seqs[nm].upper()
        if L is None:
            L = len(s)
        elif len(s) != L:
            raise SystemExit(f"unequal sequence lengths in {fasta_path}")
        ordered.append(s)
    return ordered, (L or 0)


def column_counter(seq_list, L):
    """Counter of canonical class keys over the alignment columns."""
    cnt = Counter()
    for j in range(L):
        col = []
        for s in seq_list:
            ch = s[j]
            fs = IUPAC.get(ch)
            if fs is None:
                raise SystemExit(f"unrecognized character {ch!r} at column {j+1}")
            col.append(fs)
        cnt[canon_column(tuple(col))] += 1
    return cnt
