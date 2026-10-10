"""qe_trees.py -- enumeration of the 15 five-lineage topologies for the quintet engine.

Conventions (see ENGINE.md):
  * Taxa and their fixed indices: H=0, OT=1, CO=2, RN=3, OG=4.
  * Each of the 15 unrooted binary trees on {H,OT,CO,RN,OG} is reported as the
    rooted binary tree on {H,OT,CO,RN} obtained by rooting on OG's pendant edge;
    the root is OG's attachment node.  This map is a bijection (checked here).
  * A rooted tree is stored as nested tuples over taxon indices; leaves are ints.
    Canonical form: each internal node's two children ordered by their minimum
    taxon index.  Canonical newick uses taxon names, no branch lengths, e.g.
    "((H,OT),(CO,RN));".
  * Edge variable indexing (7 edges per unrooted topology):
      0..3  pendant edges of H, OT, CO, RN (index = taxon index)
      4     pendant edge of OG
      5, 6  the two internal edges, i.e. the parent edges of the two non-root
            internal nodes of the rooted tree; ordered by the sorted tuple of
            taxon indices of their clades (lexicographically smaller clade -> 5).
"""

from itertools import combinations

TAXA = ("H", "OT", "CO", "RN", "OG")
INGROUP = (0, 1, 2, 3)
OG_INDEX = 4
N_EDGES = 7


def _leafset(node):
    if isinstance(node, int):
        return frozenset((node,))
    return _leafset(node[0]) | _leafset(node[1])


def _canon(node):
    """Canonical nested-tuple form: children sorted by min taxon index."""
    if isinstance(node, int):
        return node
    a = _canon(node[0])
    b = _canon(node[1])
    if min(_leafset(a)) > min(_leafset(b)):
        a, b = b, a
    return (a, b)


def _newick(node):
    if isinstance(node, int):
        return TAXA[node]
    return "(" + _newick(node[0]) + "," + _newick(node[1]) + ")"


def _rooted_trees(leaves):
    """All rooted binary tree shapes on the tuple of leaf indices `leaves`.
    A rooted tree is an unordered pair of rooted trees on a bipartition;
    duplicates avoided by forcing leaves[0] into the first block."""
    if len(leaves) == 1:
        return [leaves[0]]
    first, rest = leaves[0], leaves[1:]
    out = []
    for k in range(0, len(rest)):
        for extra in combinations(rest, k):
            block1 = (first,) + extra
            block2 = tuple(x for x in rest if x not in extra)
            if not block2:
                continue
            for t1 in _rooted_trees(block1):
                for t2 in _rooted_trees(block2):
                    out.append((t1, t2))
    return out


class Topology:
    __slots__ = ("index", "tid", "tree", "newick", "edge_of_clade", "splits")

    def __init__(self, index, tid, tree):
        self.index = index
        self.tid = tid
        self.tree = tree                      # canonical rooted tree on {0,1,2,3}
        self.newick = _newick(tree) + ";"
        # internal (non-root) nodes of the rooted tree = both children of the
        # root that are internal, plus any internal grandchildren: collect all
        # internal nodes below the root.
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
        assert len(clades) == 2, clades
        self.edge_of_clade = {frozenset(c): 5 + i for i, c in enumerate(clades)}
        # Unrooted splits (on all 5 taxa): each internal edge separates its clade
        # (a subset of the ingroup) from the rest incl. OG.
        self.splits = frozenset(frozenset(c) for c in clades)

    def relabeled_newick(self, perm):
        """Canonical newick after applying taxon permutation `perm`
        (dict old_index -> new_index over the ingroup; OG must map to OG)."""
        assert perm.get(OG_INDEX, OG_INDEX) == OG_INDEX

        def rel(node):
            if isinstance(node, int):
                return perm[node]
            return (rel(node[0]), rel(node[1]))

        return _newick(_canon(rel(self.tree))) + ";"


def enumerate_topologies():
    """The 15 topologies, sorted by canonical newick, ids T01..T15.
    Programmatic verification: exactly 15, pairwise distinct as rooted newicks
    AND as unrooted split-sets (the bijection claim)."""
    trees = [_canon(t) for t in _rooted_trees(INGROUP)]
    newicks = sorted(set(_newick(t) + ";" for t in trees))
    assert len(trees) == 15, f"enumerated {len(trees)} rooted trees, expected 15"
    assert len(newicks) == 15, "rooted newicks not pairwise distinct"
    by_newick = {}
    for t in trees:
        by_newick[_newick(t) + ";"] = t
    topos = [Topology(i, f"T{i+1:02d}", by_newick[nw]) for i, nw in enumerate(newicks)]
    assert len(set(tp.splits for tp in topos)) == 15, \
        "unrooted split-sets not pairwise distinct -- bijection broken"
    return topos


TOPOLOGIES = enumerate_topologies()
NEWICK_TO_TID = {tp.newick: tp.tid for tp in TOPOLOGIES}
