"""qe_exact.py -- selftest support: exact tiny-L marginal likelihoods by full
monomial expansion, and a hand-built JC69 sequence simulator.

exact_integral: I_T = int_{[0,1]^7} prod_sites P_site(x) dx computed EXACTLY
as a Fraction.  Each site polynomial is multilinear (128 coefficients, scale
2^16); the product over L sites has per-variable degree <= L.  Terms are keyed
by degree tuples packed base-8 into a single int (valid for L <= 7), so the
expansion is pure integer arithmetic; the final integral applies
int x^d = 1/(d+1) with the common denominator lcm(1..8)^7 = 840^7.

Feasible only at tiny L (cost ~ (L+1)^7 terms); used by selftest (a)/(b).
"""

import random
from fractions import Fraction
from math import lcm

from qe_model import NVAR, SCALE_BITS, NPATTERN

_D0 = lcm(*range(1, 9))          # 840; any degree+1 <= 8 divides it
_D = _D0 ** NVAR

# packed-degree increment for each monomial mask (3 bits per variable)
_INC = [sum(1 << (3 * i) for i in range(NVAR) if m >> i & 1) for m in range(NPATTERN)]


def exact_integral(dense_list):
    """Exact I = int prod_s (dense_s(x)/2^16) dx over [0,1]^7 as a Fraction.
    dense_list: one dense 128-coefficient tuple per site (repeats allowed)."""
    L = len(dense_list)
    assert L <= 7, "packed base-8 degrees require L <= 7"
    cur = {0: 1}
    for dense in dense_list:
        terms = [(_INC[m], c) for m, c in enumerate(dense) if c]
        new = {}
        g = new.get
        for k, c in cur.items():
            for inc, cs in terms:
                k2 = k + inc
                v = g(k2)
                new[k2] = c * cs if v is None else v + c * cs
        cur = new
    total = 0
    for k, c in cur.items():
        w = 1
        kk = k
        for _ in range(NVAR):
            w *= (kk & 7) + 1
            kk >>= 3
        total += c * (_D // w)
    return Fraction(total, _D << (SCALE_BITS * L))


# ----------------------------------------------------------------------------
# JC69 simulator (fixed-seed, hand-built; independent of seq-gen)
# ----------------------------------------------------------------------------

def simulate_jc(tree, edge_x, L, seed):
    """Simulate a 5-taxon JC69 alignment.

    tree: rooted nested-tuple tree on taxon indices 0..3 (root = OG attachment);
          OG (index 4) hangs off the root.
    edge_x: dict edge_index -> x value (float in [0,1]), edge indexing as in
            qe_trees (pendants 0..4 = taxon index; internal edges 5,6 by clade).
    Returns dict taxon_index -> sequence string of length L.
    """
    from qe_trees import _leafset
    rng = random.Random(seed)
    seqs = {i: [] for i in range(5)}
    bases = "ACGT"

    def edge_index(node, topo_edges):
        if isinstance(node, int):
            return node
        return topo_edges[_leafset(node)]

    def evolve(state, x):
        # P(stay) = (1+3x)/4 = 1/4 + 3x/4; else uniform among the other 3
        if rng.random() < 0.25 + 0.75 * x:
            return state
        return (state + 1 + rng.randrange(3)) % 4

    # need clade->edge map consistent with qe_trees for the given tree
    clades = []

    def walk(node, is_root):
        if isinstance(node, int):
            return
        if not is_root:
            clades.append(tuple(sorted(_leafset(node))))
        walk(node[0], False)
        walk(node[1], False)

    walk(tree, True)
    clades.sort()
    topo_edges = {frozenset(c): 5 + i for i, c in enumerate(clades)}

    def drop(node, state):
        if isinstance(node, int):
            seqs[node].append(bases[state])
            return
        for child in node:
            e = edge_index(child, topo_edges)
            drop(child, evolve(state, edge_x[e]))

    for _ in range(L):
        root_state = rng.randrange(4)
        drop(tree[0], evolve(root_state, edge_x[edge_index(tree[0], topo_edges)]))
        drop(tree[1], evolve(root_state, edge_x[edge_index(tree[1], topo_edges)]))
        seqs[4].append(bases[evolve(root_state, edge_x[4])])

    return {i: "".join(seqs[i]) for i in range(5)}


def write_fasta(path, seq_by_taxon_index):
    from qe_trees import TAXA
    with open(path, "w") as fh:
        for i, tx in enumerate(TAXA):
            fh.write(f">{tx}\n{seq_by_taxon_index[i]}\n")
