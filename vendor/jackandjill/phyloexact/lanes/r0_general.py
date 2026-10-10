"""R0 for any taxon count: the stabilizer of the site-pattern multiset and
the forced-tie theorem it carries, for n >= 4 taxa.  Exact integer
combinatorics throughout (no floats anywhere in this module).

THE THEOREM (one register per base-symmetry group B <= S_4)
-----------------------------------------------------------
Let u be the multiset of site patterns of an n-taxon alignment and let
sigma in S_n act on a pattern by row relabelling, (p^sigma)[i] = p[sigma[i]]
(row i of the relabelled data is row sigma[i]).  Let B be a subgroup of the
base relabellings S_4 (acting per site) and [p]_B the B-orbit of a column.
The B-register stabilizer is

    Stab_B(u) = { sigma in S_n : multiset{ [p^sigma]_B } = multiset{ [p]_B } }.

For every model whose site likelihood is invariant under B (per site) and
that satisfies the leaf-exchangeability hypotheses H0-H3 (root-irrelevance;
one transition family on every branch; branch parameters iid under the
prior; sigma fixes the counts), every sigma in Stab_B(u) forces

    Z(T) = Z(sigma . T)      for every unrooted topology T,

where sigma . T relabels leaf l as sigma[l].  Two topologies in one orbit of
Stab_B(u) therefore have IDENTICAL evidence under every such model and every
such prior -- a theorem, no arithmetic.  The three registers shipped:

    raw          B = {e}    any leaf-exchangeable model (GTR, CAT, mixtures
                            included; NOT general Markov -- see the pinned
                            decidability module's class fence)
    folded_k2p   B = D4     the ts/tv-preserving base relabellings (order 8):
                            K2P-class models (one transition rate, one
                            transversion rate), and JC69 as a special case.
                            K3ST is NOT in this class at fixed rates: the D4
                            element (A G) carries its beta pair {A,C} to its
                            gamma pair {G,C}, so its site likelihood is D4-
                            invariant only when beta = gamma; K3ST is served
                            by the raw register alone (the model fence in
                            evidence._applicable_registers)
    folded       B = S_4    all 24 base relabellings: base-symmetric models
                            (JC69 / Neyman-k)

and Stab_raw <= Stab_k2p <= Stab_folded (a coarser column class can only
merge orbits).

THE ALGORITHM (stabilizer chain by invariant refinement + partition
backtracking; S_n is never enumerated)
------------------------------------------------------------------
Columns are compressed to K distinct patterns with counts.  With the base
points 0, 1, ..., n-1 in order, the group is computed as its stabilizer
chain G = G_0 >= G_1 >= ... >= G_n = {e}, G_k = the pointwise stabilizer of
0..k-1 in G.  For each level k the ORBIT of the point k under G_k is found:
a point j >= k lies in it iff some sigma in G with sigma[i] = i for i < k
and sigma[k] = j exists, and that is decided by a depth-first search over
the remaining rows.  The search assigns sigma[d] for d = k+1, k+2, ... and
prunes with two exact tests:

  (I)  invariant classes: sigma[d] must share row d's invariant.  The
       invariant of a row is a function of the B-orbit multiset restricted
       to that row and its pairs with every other row (raw: the row's state
       composition and the multiset of its 16-cell joint compositions with
       the other rows; k2p: the multiset of its (same, transition,
       transversion) pair profiles; folded: the multiset of its agreement
       counts).  Any stabilizing sigma maps each class onto itself.
  (II) prefix projection: the multiset of B-canonical patterns restricted
       to rows (sigma[0], ..., sigma[d]) must equal the multiset restricted
       to rows (0, ..., d).  The canonical forms are prefix-compatible
       (first-occurrence fold and lexicographic-minimum forms both commute
       with taking a prefix), so this is exactly the projection of the
       defining identity.

COMPLETENESS.  Both tests are NECESSARY conditions on every prefix of every
element of Stab_B(u): (I) because the invariants are functions of the
B-orbit multiset, which sigma preserves; (II) because a projection of an
equality of multisets is an equality of the projected multisets.  Hence no
element of the stabilizer is ever pruned.  At depth n test (II) IS the
defining identity, so every leaf the search accepts is an element of the
stabilizer.  The search over a level therefore returns exactly the orbit
of k under G_k together with one witness element per orbit point, and the
orbit-stabilizer theorem gives |G| = prod_k |orbit_k| exactly.  The union
of the witnesses over all levels is a strong generating set (every g in G
factors through the transversals of the chain: sift g level by level).
The search node count is bounded by NODE_BUDGET; exceeding it raises
SearchBudgetExceeded by name (the certificate is then not issued -- never
a partial or degraded group).

TOPOLOGIES.  Unrooted binary topologies are split sets (n-3 nontrivial
bipartitions); there are (2n-5)!! of them.  For n <= 7 (945 topologies)
the orbits under each register's group are listed explicitly (union-find
over the generators) and each orbit carries the orbit-stabilizer identity
|orbit| * |Stab_G(T)| = |G| with Stab_G(T) counted over the enumerated group
(|G| <= 5040 there).  For n >= 8 the full set is refused by name (the
ceiling is stated) and the orbit of a REQUESTED topology is enumerated by
closure under the generators up to ORBIT_MAX, with the same identity.  A
forced tie between two named topologies A, B is decided for any n by a
witness search (a sigma in Stab_B(u) with sigma . A = B, found by the same
backtracking with the induced-quartet constraint added); px.compare embeds
the witness, the two topology keys and the compared model in the R0
certificate it returns (the 'forced_tie' block, built by forced_tie_block)
and px.verify_certificate recounts it: a permutation, in the register's
group, carrying A to B, fixing the pattern-class multiset (with the data).

EXACT LABELS.  Every claim text an R0 certificate carries -- the model and
prior labels (R0_MODEL_LABEL / R0_PRIOR_LABEL), each register's base group
(BASE_GROUP_DESC), register statement (REGISTER_STATEMENT) and invariant
description (INVARIANT_DESC), the action convention (ACTION_CONVENTION),
the order identity, the elements note, the full-set refusal and the
requested-orbit refusals (the *_text builders below) -- is emitted from
the constants and builders of this module, and the verifier binds each
one by exact equality (the label-by-measurement law; a relabelled R0
certificate fails by name).
"""
from collections import Counter
from itertools import combinations, permutations

STATES = "ACGT"
_S2I = {c: i for i, c in enumerate(STATES)}

NODE_BUDGET = 400_000          # search nodes per stabilizer / witness search
                               # (read at CALL time by every search: raising
                               # the module constant after import is the
                               # unlock the refusals name)
ELEMENT_LIST_MAX = 720          # groups up to this order are listed in full
GROUP_ENUM_MAX = 40_320         # 8!: groups enumerated for Stab_G(T) counts
ORBIT_MAX = 20_000              # requested-topology orbit enumeration cap
FULL_ENUMERATION_N_MAX = 7      # (2n-5)!! = 945 topologies at n = 7

REGISTERS = ("raw", "folded_k2p", "folded")
BASE_GROUP_DESC = {
    "raw": "trivial (no base relabelling)",
    "folded_k2p": "D4: the ts/tv-preserving base relabellings "
                  "(stabilizer of the partition {A,G}|{C,T} in S_4, order 8)",
    "folded": "S_4: all 24 base relabellings (per site)",
}
REGISTER_STATEMENT = {
    "raw": ("forced ties hold under ANY leaf-exchangeable model (identical "
            "branch transition family, iid branch priors): GTR, CAT, "
            "mixtures included"),
    "folded_k2p": ("forced ties hold under models whose site likelihood is "
                   "invariant under the ts/tv-preserving base relabellings "
                   "D4 (K2P-class; JC69 included) with iid branch priors"),
    "folded": ("forced ties hold under base-symmetric models (JC / "
               "Neyman-k) with iid branch priors"),
}
ACTION_CONVENTION = (
    "a permutation is the tuple sigma with sigma[i] the row that becomes row "
    "i of the relabelled data ((p^sigma)[i] = p[sigma[i]]); it acts on a "
    "topology by relabelling leaf l as sigma[l]; every element listed fixes "
    "the register's pattern-class multiset")
INVARIANT_DESC = {
    "raw": "row state composition + multiset of 16-cell joint "
           "compositions with every other row",
    "folded_k2p": "multiset of (same, transition, transversion) "
                  "pair profiles with every other row",
    "folded": "multiset of agreement counts with every other row",
}
# the certificate-level labels (px.decidability emits these verbatim; the
# verifier binds them by exact equality)
R0_MODEL_LABEL = ("raw register: ANY leaf-exchangeable model (GTR, CAT, "
                  "mixtures); folded_k2p register: ts/tv-symmetric models "
                  "(K2P class, JC69 included); folded register: base-symmetric "
                  "(JC/Neyman)")
R0_PRIOR_LABEL = "any iid branch prior"


def order_identity_text(chain, order):
    return (f"|G| = prod(chain orbit sizes) = "
            f"{' * '.join(str(m) for m in chain)} = {order}")


def elements_note_text(order):
    return (f"order {order} > ELEMENT_LIST_MAX = {ELEMENT_LIST_MAX}: the "
            f"group is carried by its generators and order, not listed")


def full_set_refusal_text(n):
    return (f"refused by name: the full topology set of {n} taxa has "
            f"(2n-5)!! = {double_factorial_odd(n)} members, beyond the "
            f"explicit-listing ceiling n <= {FULL_ENUMERATION_N_MAX} "
            f"({double_factorial_odd(FULL_ENUMERATION_N_MAX)} topologies); "
            f"pass topology= for the orbit of one topology")


FORCED_TIES_NOTE = ("the forced ties are the within-orbit pairs of 'orbits' "
                    "(listed as orbits, not as pairs, beyond five taxa)")


def orbit_bound_refusal_text(key, order, aut, at_least):
    return (f"the orbit of {key} under the stabilizer (order {order}) has "
            f"at least |G| / |Aut(T)| = {order} / {aut} = {at_least} members "
            f"(|Stab_G(T)| <= |Aut(T)|), above ORBIT_MAX = {ORBIT_MAX}; not "
            f"enumerated")


def orbit_cap_refusal_text(key, order):
    return (f"the orbit of {key} under the stabilizer (order {order}) "
            f"exceeds ORBIT_MAX = {ORBIT_MAX} topologies; not enumerated")


def stabilizer_not_counted_text(order):
    return (f"|G| = {order} > GROUP_ENUM_MAX = {GROUP_ENUM_MAX}: the "
            f"topology stabilizer order is the quotient |G| / |orbit| by "
            f"the orbit-stabilizer theorem, not counted")


def witness_statement_text(register, sigma, keyA, keyB):
    return (f"sigma = {list(sigma)} fixes the {register} pattern-class "
            f"multiset and carries {keyA} to {keyB} (leaf l -> sigma[l]); "
            f"hence Z({keyA}) = Z({keyB}) for every model and prior in the "
            f"register's class")


class SearchBudgetExceeded(RuntimeError):
    """The backtracking search exceeded NODE_BUDGET nodes.  Raised by name;
    the caller never receives a partial group."""


# ---------------------------------------------------------------- perms --

def compose(g, h):
    """(g o h)[x] = g[h[x]]."""
    return tuple(g[x] for x in h)


def inverse(g):
    inv = [0] * len(g)
    for i, x in enumerate(g):
        inv[x] = i
    return tuple(inv)


def identity(n):
    return tuple(range(n))


# ------------------------------------------------------ base groups --

def _closure_base(gens):
    elems = {tuple(range(4))}
    frontier = list(elems)
    while frontier:
        nxt = []
        for a in frontier:
            for g in gens:
                c = compose(g, a)
                if c not in elems:
                    elems.add(c)
                    nxt.append(c)
        frontier = nxt
    return sorted(elems)


# states A=0 C=1 G=2 T=3; transitions A<->G (0<->2), C<->T (1<->3)
_D4 = _closure_base([(2, 1, 0, 3), (0, 3, 2, 1), (1, 0, 3, 2)])
assert len(_D4) == 8


def canon_raw(p):
    return p


def canon_k2p(p):
    """Lexicographic minimum over the D4 images (prefix-compatible)."""
    return min(tuple(g[s] for s in p) for g in _D4)


def canon_fold(p):
    """First-occurrence relabelling 0,1,2,3 (prefix-compatible)."""
    m, out = {}, []
    for s in p:
        if s not in m:
            m[s] = len(m)
        out.append(m[s])
    return tuple(out)


CANON = {"raw": canon_raw, "folded_k2p": canon_k2p, "folded": canon_fold}


# --------------------------------------------------------- patterns --

def patterns_from_rows(rows):
    """rows: list of equal-length ACGT strings (non-ACGT columns dropped).
    Returns (patterns, counts): parallel lists, patterns as int tuples."""
    cnt = Counter()
    L = len(rows[0])
    for j in range(L):
        col = tuple(r[j] for r in rows)
        if all(c in _S2I for c in col):
            cnt[tuple(_S2I[c] for c in col)] += 1
    items = sorted(cnt.items())
    return [p for p, _ in items], [c for _, c in items]


def patterns_from_raw_counts(counts):
    """{'ACGT'-string: count} -> (patterns, counts)."""
    cnt = Counter()
    for k, v in counts.items():
        if v:
            cnt[tuple(_S2I[c] for c in k)] += int(v)
    items = sorted(cnt.items())
    return [p for p, _ in items], [c for _, c in items]


def patterns_from_fold_counts(counts):
    """{'xxyz'-style label: count} -> (patterns, counts) as a representative
    raw lift (x->A, y->C, z->G, w->T).  Only the folded register may be
    computed from these (any lift with the right fold gives the same
    folded classes)."""
    lift = {"x": 0, "y": 1, "z": 2, "w": 3}
    cnt = Counter()
    for k, v in counts.items():
        if v:
            cnt[tuple(lift[c] for c in k)] += int(v)
    items = sorted(cnt.items())
    return [p for p, _ in items], [c for _, c in items]


def class_multiset(patterns, counts, canon, perm=None):
    """Counter of B-canonical patterns after the row relabelling perm."""
    out = Counter()
    if perm is None:
        for p, c in zip(patterns, counts):
            out[canon(p)] += c
    else:
        for p, c in zip(patterns, counts):
            out[canon(tuple(p[i] for i in perm))] += c
    return out


def fixes_counts(perm, patterns, counts, canon):
    """Independent membership test: does perm fix the class multiset?"""
    return (class_multiset(patterns, counts, canon, perm)
            == class_multiset(patterns, counts, canon))


# ------------------------------------------------------- invariants --

def row_invariants(patterns, counts, n, register):
    """Per-row invariant (hashable) under the register's group; any
    stabilizing sigma satisfies inv[sigma[i]] == inv[i]."""
    inv = []
    for i in range(n):
        pair_profiles = []
        for k in range(n):
            if k == i:
                continue
            if register == "raw":
                joint = [0] * 16
                for p, c in zip(patterns, counts):
                    joint[4 * p[i] + p[k]] += c
                pair_profiles.append(tuple(joint))
            elif register == "folded_k2p":
                same = ts = tv = 0
                for p, c in zip(patterns, counts):
                    a, b = p[i], p[k]
                    if a == b:
                        same += c
                    elif (a + b) % 2 == 0:      # A<->G (0,2), C<->T (1,3)
                        ts += c
                    else:
                        tv += c
                pair_profiles.append((same, ts, tv))
            else:
                same = 0
                for p, c in zip(patterns, counts):
                    if p[i] == p[k]:
                        same += c
                pair_profiles.append(same)
        if register == "raw":
            comp = [0] * 4
            for p, c in zip(patterns, counts):
                comp[p[i]] += c
            inv.append((tuple(comp), tuple(sorted(pair_profiles))))
        else:
            inv.append(tuple(sorted(pair_profiles)))
    return inv


def invariant_classes(inv, taxa):
    """The taxon partition induced by the row invariants (lists of names,
    in first-occurrence order)."""
    seen, classes = {}, []
    for i, v in enumerate(inv):
        if v not in seen:
            seen[v] = len(classes)
            classes.append([])
        classes[seen[v]].append(taxa[i])
    return classes


# --------------------------------------------------- the search core --

class _Search:
    def __init__(self, patterns, counts, n, register, budget=None):
        self.patterns, self.counts, self.n = patterns, counts, n
        self.canon = CANON[register]
        self.register = register
        self.inv = row_invariants(patterns, counts, n, register)
        # budget=None -> the module constant AT CALL TIME (the named unlock)
        self.budget = NODE_BUDGET if budget is None else int(budget)
        self.nodes = 0
        # target prefix multisets for depth d = 1..n (identity prefix)
        self.target = [None] + [
            Counter() for _ in range(n)]
        for p, c in zip(patterns, counts):
            for d in range(1, n + 1):
                self.target[d][self.canon(p[:d])] += c

    def _prefix_ok(self, prefix):
        d = len(prefix)
        self.nodes += 1
        if self.nodes > self.budget:
            raise SearchBudgetExceeded(
                f"R0 stabilizer search ({self.register} register) exceeded "
                f"NODE_BUDGET = {self.budget} nodes at n_taxa = {self.n}; "
                f"unlock: a smaller taxon set, or raise "
                f"phyloexact.lanes.r0_general.NODE_BUDGET (read at call "
                f"time)")
        got = Counter()
        tgt = self.target[d]
        for p, c in zip(self.patterns, self.counts):
            key = self.canon(tuple(p[i] for i in prefix))
            got[key] += c
            if got[key] > tgt.get(key, 0):
                return False
        return got == tgt

    def complete(self, prefix, extra=None):
        """One completion of prefix to a full stabilizing permutation, or
        None (exhaustive).  extra(prefix) -> bool adds a prune (must be a
        necessary condition on prefixes of the sought elements)."""
        n = self.n
        used = set(prefix)
        if len(prefix) == n:
            return tuple(prefix)
        d = len(prefix)
        for j in range(n):
            if j in used or self.inv[j] != self.inv[d]:
                continue
            nxt = prefix + [j]
            if not self._prefix_ok(nxt):
                continue
            if extra is not None and not extra(nxt):
                continue
            got = self.complete(nxt, extra)
            if got is not None:
                return got
        return None


def _orbit_closure(point, gens, n):
    """{point image: witness perm} under <gens> (perm maps point -> image)."""
    trans = {point: identity(n)}
    queue = [point]
    while queue:
        x = queue.pop()
        for g in gens:
            y = g[x]
            if y not in trans:
                trans[y] = compose(g, trans[x])
                queue.append(y)
    return trans


def stabilizer(patterns, counts, n, register, budget=None):
    """The stabilizer chain of Stab_B(u): returns dict(order, generators,
    chain_orbit_sizes, nodes, invariants).  Generators are the DFS
    witnesses (identity excluded).  budget=None reads NODE_BUDGET at call
    time."""
    S = _Search(patterns, counts, n, register, budget)
    gens_all = []
    chain = []
    for k in range(n):
        level_gens = []
        prefix = list(range(k))
        # candidates: unused rows sharing row k's invariant
        cands = [j for j in range(k + 1, n) if S.inv[j] == S.inv[k]]
        known = _orbit_closure(k, level_gens, n)
        for j in cands:
            if j in known:
                continue
            if not S._prefix_ok(prefix + [j]):
                continue
            sigma = S.complete(prefix + [j])
            if sigma is not None:
                level_gens.append(sigma)
                gens_all.append(sigma)
                known = _orbit_closure(k, level_gens, n)
        chain.append(len(known))
    order = 1
    for m in chain:
        order *= m
    return {"order": order, "generators": gens_all,
            "chain_orbit_sizes": chain, "nodes": S.nodes,
            "invariants": S.inv}


def enumerate_group(gens, n, cap=GROUP_ENUM_MAX):
    """All elements of <gens> (sorted) or None when the closure exceeds cap."""
    e = identity(n)
    elems = {e}
    frontier = [e]
    gens = [tuple(g) for g in gens]
    while frontier:
        nxt = []
        for a in frontier:
            for g in gens:
                c = compose(g, a)
                if c not in elems:
                    elems.add(c)
                    if len(elems) > cap:
                        return None
                    nxt.append(c)
        frontier = nxt
    return sorted(elems)


def group_order(gens, n):
    """|<gens>| by a deterministic Schreier-Sims with base 0..n-1 (an
    independent closure computation: no data, no search)."""
    order = 1
    for m in chain_orbit_sizes(gens, n):
        order *= m
    return order


def chain_orbit_sizes(gens, n):
    """[|orbit of k under the pointwise stabilizer of 0..k-1 in <gens>|
    for k = 0..n-1]: the stabilizer chain's transversal sizes with the
    base 0..n-1, by Schreier-Sims (the same base the search uses, so a
    certificate's chain_orbit_sizes is recomputable from its generators
    alone)."""
    e = identity(n)
    gens = [tuple(g) for g in gens if tuple(g) != e]
    if not gens:
        return [1] * n
    strong = [[] for _ in range(n)]      # level k: fixes 0..k-1 pointwise
    trans = [dict() for _ in range(n)]

    def level_gens(k):
        out = []
        for m in range(k, n):
            out.extend(strong[m])
        return out

    def rebuild(k):
        trans[k] = _orbit_closure(k, level_gens(k), n)

    def sift(p, start=0):
        for k in range(start, n):
            y = p[k]
            if y not in trans[k]:
                return p, k
            p = compose(inverse(trans[k][y]), p)
        return None, n

    for k in range(n):
        trans[k] = {k: e}
    for g in gens:
        h, k = sift(g)
        if h is not None:
            strong[k].append(h)
            for m in range(k + 1):
                rebuild(m)
    changed = True
    while changed:
        changed = False
        for k in range(n):
            lg = level_gens(k)
            for y, t in list(trans[k].items()):
                for s in lg:
                    st = compose(s, t)
                    sg = compose(inverse(trans[k][st[k]]), st)
                    h, m = sift(sg, k + 1)
                    if h is not None:
                        strong[m].append(h)
                        for q in range(m + 1):
                            rebuild(q)
                        changed = True
                        break
                if changed:
                    break
            if changed:
                break
    return [len(trans[k]) for k in range(n)]


def brute_force_stabilizer(patterns, counts, n, register):
    """Every element of S_n tested directly (n <= 7: at most 5040
    elements).  An implementation independent of the search (no
    invariants, no prefixes); the verifier uses it for n <= 6."""
    if n > 7:
        raise ValueError("brute force is n <= 7 only (5040 elements)")
    canon = CANON[register]
    base = class_multiset(patterns, counts, canon)
    return [s for s in permutations(range(n))
            if class_multiset(patterns, counts, canon, s) == base]


# --------------------------------------------------------- topologies --

def double_factorial_odd(n):
    """(2n-5)!! -- the number of unrooted binary topologies on n >= 3 taxa."""
    out = 1
    for k in range(1, 2 * n - 4, 2):
        out *= k
    return out


def _rooted_trees(leaves):
    """All rooted binary trees on the leaf list (nested frozensets)."""
    trees = [leaves[0]]
    for leaf in leaves[1:]:
        nxt = []
        for t in trees:
            nxt.extend(_insert(t, leaf))
        trees = nxt
    return trees


def _insert(t, leaf):
    out = [frozenset({t, leaf})]
    if isinstance(t, frozenset):
        a, b = tuple(t)
        for a2 in _insert(a, leaf):
            out.append(frozenset({a2, b}))
        for b2 in _insert(b, leaf):
            out.append(frozenset({a, b2}))
    return out


def _leafset(t):
    if isinstance(t, frozenset):
        s = set()
        for c in t:
            s |= _leafset(c)
        return s
    return {t}


def _clades(t, acc):
    if isinstance(t, frozenset):
        s = set()
        for c in t:
            s |= _clades(c, acc)
        acc.append(frozenset(s))
        return s
    return {t}


def split(side, n):
    """A bipartition as a frozenset of its two sides."""
    a = frozenset(side)
    return frozenset({a, frozenset(range(n)) - a})


def all_topologies(n):
    """Every unrooted binary topology on 0..n-1 as a frozenset of n-3
    nontrivial splits; refused beyond FULL_ENUMERATION_N_MAX."""
    if n < 4:
        raise ValueError("no unrooted topology to enumerate below 4 taxa")
    if n > FULL_ENUMERATION_N_MAX:
        raise ValueError(
            f"full topology enumeration is refused by name beyond n = "
            f"{FULL_ENUMERATION_N_MAX} ({double_factorial_odd(FULL_ENUMERATION_N_MAX)} "
            f"topologies): n = {n} has (2n-5)!! = {double_factorial_odd(n)}")
    topos = set()
    for t in _rooted_trees(list(range(1, n))):
        acc = []
        _clades(t, acc)
        sp = frozenset(split(c, n) for c in acc if 2 <= len(c) <= n - 2)
        topos.add(sp)
    assert len(topos) == double_factorial_odd(n)
    return sorted(topos, key=lambda T: topology_sort_key(T, n))


def act(sigma, T):
    """sigma . T: relabel leaf l as sigma[l] in every split."""
    return frozenset(frozenset(frozenset(sigma[l] for l in side)
                               for side in sp) for sp in T)


def topology_sort_key(T, n):
    return tuple(sorted(tuple(sorted(tuple(sorted(side)) for side in sp))
                        for sp in T))


def is_binary_topology(T, n):
    """n-3 pairwise-compatible nontrivial splits."""
    if len(T) != n - 3:
        return False
    full = frozenset(range(n))
    sides = []
    for sp in T:
        if len(sp) != 2:
            return False
        a, b = tuple(sp)
        if a | b != full or a & b or len(a) < 2 or len(b) < 2:
            return False
        sides.append(a)
    for a, b in combinations(sides, 2):
        if a & b and a - b and b - a and (full - a) & (full - b):
            return False
    return True


def quartet_pairing(T, q):
    """The induced pairing of a 4-set q under topology T: a frozenset of
    two 2-frozensets (None when unresolved)."""
    q = frozenset(q)
    for sp in T:
        for side in sp:
            inter = side & q
            if len(inter) == 2:
                return frozenset({inter, q - inter})
    return None


def _rooted_shape(T, n, leaf):
    """(canonical unlabelled shape string, |Aut|) of the rooted binary tree
    obtained by hanging T from the neighbour of ``leaf``."""
    clades = sorted((frozenset(side) for sp in T for side in sp
                     if leaf not in side), key=len)
    rest = frozenset(range(n)) - {leaf}

    def rec(cl):
        if len(cl) == 1:
            return "L", 1
        kids = [c for c in clades if c < cl]
        maximal = [c for c in kids if not any(c < d for d in kids)]
        covered = set()
        for c in maximal:
            covered |= c
        parts = [rec(c) for c in maximal] + [
            rec(frozenset({l})) for l in cl - covered]
        assert len(parts) == 2
        (fa, aa), (fb, ab) = sorted(parts)
        return "(" + fa + fb + ")", aa * ab * (2 if fa == fb else 1)

    return rec(rest)


def tree_automorphism_order(T, n):
    """|Aut(T)|: the number of leaf permutations fixing the (labelled)
    topology T = |Aut(R_0)| x #{l : R_l is isomorphic to R_0}, where R_l is
    T rooted at leaf l's neighbour (an automorphism sending leaf 0 to l is
    an isomorphism R_0 -> R_l, and there are |Aut(R_0)| of those or none).
    Exact; O(n^2) shape strings."""
    f0, a0 = _rooted_shape(T, n, 0)
    same = sum(1 for l in range(n) if _rooted_shape(T, n, l)[0] == f0)
    return a0 * same


# --------------------------------------------------- topology keys --

def _quote(name):
    bad = set(" ,();:'[]\t\n")
    if any(c in bad for c in name):
        return "'" + name.replace("'", "''") + "'"
    return name


def canonical_newick(T, n, taxa):
    """Canonical Newick: the tree hung from taxon 0's neighbour, every
    internal node's two children ordered by their own string."""
    clades = sorted((frozenset(side) for sp in T for side in sp
                     if 0 not in side), key=len)

    def rep(cl):
        if len(cl) == 1:
            return _quote(taxa[next(iter(cl))])
        kids = [c for c in clades if c < cl]
        maximal = [c for c in kids if not any(c < d for d in kids)]
        covered = set()
        for c in maximal:
            covered |= c
        parts = [rep(c) for c in maximal] + [
            rep(frozenset({l})) for l in cl - covered]
        return "(" + ",".join(sorted(parts)) + ")"

    rest = frozenset(range(1, n))
    top = [c for c in clades if not any(c < d for d in clades)]
    covered = set()
    for c in top:
        covered |= c
    parts = [rep(c) for c in top] + [rep(frozenset({l})) for l in
                                     rest - covered]
    return "(" + _quote(taxa[0]) + "," + ",".join(sorted(parts)) + ");"


def _tokenize(s):
    toks, i, L = [], 0, len(s)
    while i < L:
        c = s[i]
        if c.isspace():
            i += 1
        elif c in "(),;:":
            toks.append(c)
            i += 1
        elif c == "[":
            j = s.find("]", i)
            if j < 0:
                raise ValueError("unterminated comment in newick")
            i = j + 1
        elif c == "'":
            j = i + 1
            buf = []
            while j < L:
                if s[j] == "'":
                    if j + 1 < L and s[j + 1] == "'":
                        buf.append("'")
                        j += 2
                        continue
                    break
                buf.append(s[j])
                j += 1
            toks.append(("label", "".join(buf)))
            i = j + 1
        else:
            j = i
            while j < L and s[j] not in "(),;:[]'" and not s[j].isspace():
                j += 1
            toks.append(("label", s[i:j]))
            i = j
    return toks


def parse_newick(s, taxa):
    """Newick -> split set on the taxa indices.  Leaf labels must be exactly
    the taxa names (each once); branch lengths, internal labels and
    comments are ignored; refuses by name on any defect."""
    idx = {t: i for i, t in enumerate(taxa)}
    n = len(taxa)
    toks = _tokenize(s)
    pos = [0]
    seen = set()
    clades = []

    def peek():
        return toks[pos[0]] if pos[0] < len(toks) else None

    def take():
        t = peek()
        pos[0] += 1
        return t

    def node():
        t = peek()
        if t == "(":
            take()
            kids = [node()]
            while peek() == ",":
                take()
                kids.append(node())
            if take() != ")":
                raise ValueError("newick: expected ')'")
            if isinstance(peek(), tuple):     # internal label
                take()
            if peek() == ":":
                take()
                take()
            s = set()
            for k in kids:
                s |= k
            clades.append(frozenset(s))
            return s
        if isinstance(t, tuple):
            take()
            name = t[1]
            if name not in idx:
                raise ValueError(f"newick leaf {name!r} is not a taxon of "
                                 f"the dataset ({list(taxa)})")
            if name in seen:
                raise ValueError(f"newick leaf {name!r} appears twice")
            seen.add(name)
            if peek() == ":":
                take()
                take()
            return {idx[name]}
        raise ValueError(f"newick: unexpected token {t!r}")

    node()
    if peek() == ";":
        take()
    if peek() is not None:
        raise ValueError("newick: trailing characters")
    missing = [t for t in taxa if t not in seen]
    if missing:
        raise ValueError(f"newick omits taxa {missing}")
    T = frozenset(split(c, n) for c in clades if 2 <= len(c) <= n - 2)
    if not is_binary_topology(T, n):
        raise ValueError(
            f"topology is not a fully resolved unrooted binary tree on the "
            f"{n} taxa: {len(T)} distinct nontrivial splits, {n - 3} needed")
    return T


def topology_key(T, n, taxa):
    """The certificate key of a topology: quartet keys '12|34' at n = 4, the
    quintet keys 'ab|cd|m' at n = 5 (both 1-based, the shipped
    conventions), canonical Newick with the taxa names beyond."""
    if n == 4:
        sp = next(iter(T))
        a = next(side for side in sp if 0 in side)
        b = next(side for side in sp if 0 not in side)
        return ("".join(str(i + 1) for i in sorted(a)) + "|"
                + "".join(str(i + 1) for i in sorted(b)))
    if n == 5:
        pairs = sorted(sorted(side) for sp in T for side in sp
                       if len(side) == 2)
        m = next(i for i in range(5) if not any(i in p for p in pairs))
        (a, b), (c, d) = pairs
        return f"{a + 1}{b + 1}|{c + 1}{d + 1}|{m + 1}"
    return canonical_newick(T, n, taxa)


def parse_topology(key, n, taxa):
    """Inverse of topology_key; Newick accepted for every n."""
    s = str(key).strip()
    if "(" in s:
        return parse_newick(s, taxa)
    if n == 4 and s.count("|") == 1:
        a, b = s.split("|")
        if sorted(a + b) == list("1234") and len(a) == 2:
            return frozenset({split([int(c) - 1 for c in a], 4)})
    if n == 5 and s.count("|") == 2:
        a, b, m = s.split("|")
        if sorted(a + b + m) == list("12345") and len(a) == len(b) == 2:
            return frozenset({split([int(c) - 1 for c in a], 5),
                              split([int(c) - 1 for c in b], 5)})
    raise ValueError(
        f"unrecognized topology {key!r} for {n} taxa: use "
        + ("a quartet key '12|34' / '13|24' / '14|23' or " if n == 4 else
           "a quintet key 'ab|cd|m' (1-based) or " if n == 5 else "")
        + "a Newick string over the dataset's taxa names")


# ------------------------------------------------------------- orbits --

def orbits_full(gens, n, taxa, group_elements):
    """All orbits of the (2n-5)!! topologies under <gens> (n <= 7), each
    with the orbit-stabilizer identity counted over the enumerated group.
    Returns (orbits: list of sorted key lists, identity rows, n_topologies)."""
    topos = all_topologies(n)
    index = {T: i for i, T in enumerate(topos)}
    parent = list(range(len(topos)))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for i, T in enumerate(topos):
        for g in gens:
            j = index[act(g, T)]
            ri, rj = find(i), find(j)
            if ri != rj:
                parent[max(ri, rj)] = min(ri, rj)
    groups = {}
    for i in range(len(topos)):
        groups.setdefault(find(i), []).append(i)
    order = len(group_elements)
    orbits, ident = [], []
    for root in sorted(groups):
        members = groups[root]
        rep = topos[members[0]]
        stab = sum(1 for g in group_elements if act(g, rep) == rep)
        keys = sorted(topology_key(topos[i], n, taxa) for i in members)
        orbits.append(keys)
        ident.append({"orbit_size": len(members),
                      "topology_stabilizer_order": stab,
                      "product": len(members) * stab,
                      "holds": len(members) * stab == order})
    return orbits, ident, len(topos)


def orbit_of(T, gens, cap=ORBIT_MAX):
    """Closure of T under <gens>; None when it exceeds cap."""
    seen = {T}
    frontier = [T]
    while frontier:
        nxt = []
        for X in frontier:
            for g in gens:
                Y = act(g, X)
                if Y not in seen:
                    seen.add(Y)
                    if len(seen) > cap:
                        return None
                    nxt.append(Y)
        frontier = nxt
    return seen


def tie_witness(patterns, counts, n, register, A, B, budget=None):
    """A sigma in Stab_B(u) with sigma . A = B, or None (exhaustive within
    the budget; SearchBudgetExceeded by name beyond it; budget=None reads
    NODE_BUDGET at call time).  Prunes with the induced-quartet constraint
    (a necessary condition on every prefix)."""
    if A == B:
        return identity(n)
    S = _Search(patterns, counts, n, register, budget)
    qa, qb = {}, {}
    for q in combinations(range(n), 4):
        qa[q] = quartet_pairing(A, q)
        qb[q] = quartet_pairing(B, q)

    def extra(prefix):
        d = len(prefix)
        if d < 4:
            return True
        new = d - 1
        for trip in combinations(range(new), 3):
            q = trip + (new,)
            pa = qa[q]
            img = tuple(sorted(prefix[i] for i in q))
            pb = qb[img]
            mapped = frozenset(frozenset(prefix[i] for i in side)
                               for side in pa)
            if mapped != pb:
                return False
        return True

    sigma = S.complete([], extra)
    if sigma is not None:
        assert act(sigma, A) == B
    return sigma


# ------------------------------------------------- the certificate --

def _register_block(patterns, counts, n, taxa, register, topology=None):
    st = stabilizer(patterns, counts, n, register)
    gens = [tuple(g) for g in st["generators"]]
    order = st["order"]
    elems = (enumerate_group(gens, n, cap=ELEMENT_LIST_MAX)
             if order <= ELEMENT_LIST_MAX else None)
    if elems is not None:
        assert len(elems) == order, (len(elems), order)
    e = identity(n)
    block = {
        "order": order,
        "generators": [list(g) for g in gens],
        "chain_orbit_sizes": st["chain_orbit_sizes"],
        "order_identity": order_identity_text(st["chain_orbit_sizes"], order),
        "nontrivial": ([list(g) for g in elems if g != e]
                       if elems is not None else None),
        "elements_listed": elems is not None,
        "elements_note": (None if elems is not None else
                          elements_note_text(order)),
        "search_nodes": st["nodes"],
        "base_group": BASE_GROUP_DESC[register],
        "invariant": {
            "description": INVARIANT_DESC[register],
            "classes": invariant_classes(st["invariants"], taxa),
        },
        "register_statement": REGISTER_STATEMENT[register],
    }
    # ---- topologies ----
    n_top = double_factorial_odd(n)
    if n <= FULL_ENUMERATION_N_MAX:
        group_elements = elems if elems is not None else enumerate_group(
            gens, n, cap=GROUP_ENUM_MAX)
        orbits, ident, _ = orbits_full(gens, n, taxa, group_elements)
        block["orbits"] = orbits
        block["n_orbits"] = len(orbits)
        block["orbit_stabilizer_identity"] = ident
        block["orbit_sizes_sum_to_total"] = (
            sum(len(o) for o in orbits) == n_top)
        if n <= 5:
            pairs = set()
            for o in orbits:
                for a, b in combinations(o, 2):
                    pairs.add(tuple(sorted((a, b))))
            block["forced_ties"] = sorted(pairs)
        else:
            block["forced_ties"] = None
            block["forced_ties_note"] = FORCED_TIES_NOTE
    else:
        block["orbits"] = None
        block["forced_ties"] = None
        block["orbit_enumeration"] = full_set_refusal_text(n)
    if topology is not None:
        block["requested"] = _requested_block(gens, order, elems, n, taxa,
                                              topology)
    return block


def _requested_block(gens, order, elems, n, taxa, T):
    key = topology_key(T, n, taxa)
    out = {"topology": key}
    # a-priori lower bound on the orbit: |Stab_G(T)| <= |Aut(T)|, so
    # |orbit| = |G| / |Stab_G(T)| >= |G| / |Aut(T)|; an orbit provably
    # larger than the cap is refused before any enumeration
    aut = tree_automorphism_order(T, n)
    at_least = -(-order // aut)
    if at_least > ORBIT_MAX:
        out.update({
            "orbit": None, "orbit_size": None,
            "orbit_size_at_least": at_least,
            "refused": orbit_bound_refusal_text(key, order, aut, at_least)})
        return out
    orb = orbit_of(T, gens, cap=ORBIT_MAX)
    if orb is None:
        out.update({
            "orbit": None, "orbit_size": None,
            "refused": orbit_cap_refusal_text(key, order)})
        return out
    keys = sorted(topology_key(X, n, taxa) for X in orb)
    grp = elems if elems is not None else enumerate_group(
        gens, n, cap=GROUP_ENUM_MAX)
    if grp is not None:
        stab = sum(1 for g in grp if act(g, T) == T)
        ident = {"orbit_size": len(orb), "topology_stabilizer_order": stab,
                 "product": len(orb) * stab, "holds": len(orb) * stab == order,
                 "counted": True}
    else:
        ident = {"orbit_size": len(orb),
                 "topology_stabilizer_order": (order // len(orb)
                                               if order % len(orb) == 0
                                               else None),
                 "product": order, "holds": order % len(orb) == 0,
                 "counted": False,
                 "note": stabilizer_not_counted_text(order)}
    out.update({"orbit": keys, "orbit_size": len(orb),
                "orbit_stabilizer_identity": ident})
    return out


def certificate(patterns, counts, n, taxa, registers=REGISTERS,
                topology=None):
    """The full general-n R0 certificate body: one block per register (raw
    needs raw patterns; the caller decides which registers are honest for
    its data), the action convention, and the requested-topology orbits."""
    if n < 4:
        raise ValueError(f"R0 needs at least 4 taxa (n_taxa = {n}): a tree "
                         f"on fewer taxa has no unrooted topology to tie")
    T = None
    if topology is not None:
        T = parse_topology(topology, n, taxa)
    out = {"n_taxa": n, "taxa": list(taxa), "N": sum(counts),
           "n_patterns": len(patterns),
           "n_topologies": double_factorial_odd(n),
           "action_convention": ACTION_CONVENTION,
           "registers": {}}
    for r in REGISTERS:
        out["registers"][r] = (_register_block(patterns, counts, n, taxa, r,
                                               T) if r in registers else None)
    # subgroup chain raw <= k2p <= folded (a certificate-level identity)
    orders = {r: (out["registers"][r] or {}).get("order") for r in REGISTERS}
    chain = [orders[r] for r in REGISTERS if orders[r] is not None]
    out["subgroup_chain_orders"] = chain
    out["subgroup_chain_holds"] = all(chain[i] <= chain[i + 1]
                                      and chain[i + 1] % chain[i] == 0
                                      for i in range(len(chain) - 1))
    return out


def forced_tie_block(register, sigma, keyA, keyB, model):
    """The 'forced_tie' block px.compare embeds in the R0 certificate it
    returns: the tie register, the two topology keys, the witness and its
    statement, and the model the comparison was requested under (the
    register must be one that model admits -- the class fence -- which the
    verifier re-derives).  Checkable in O(nK): sigma is a permutation in
    the register's group, sigma . A = B, and sigma fixes the register's
    pattern-class multiset (with the data)."""
    return {"register": register, "topologies": [keyA, keyB],
            "witness": list(sigma),
            "witness_statement": witness_statement_text(register, sigma,
                                                        keyA, keyB),
            "model_compared": str(model),
            "statement": REGISTER_STATEMENT[register]}
