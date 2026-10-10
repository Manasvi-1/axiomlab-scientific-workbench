#!/usr/bin/env python3
"""Decidability certificates (tie/stabilizer theorem), two registers:

RAW form  — sigma in S_n stabilizes the RAW pattern-count vector (no base
  relabeling). Forces Z_T = Z_{sigma T} for every model satisfying the
  explicit hypothesis list (no 'anything' clause):
    (H0) root-irrelevance — the likelihood of an unrooted topology does not
         depend on the rooting/orientation used to compute it (automatic
         for reversible models run from the stationary root: JC/Neyman,
         K2P/K3ST, GTR, CAT and their mixtures);
    (H1) identical transition family on every branch;
    (H2) branch parameters iid across branches under the prior;
    (H3) sigma fixes the raw pattern counts (sigma.u = u).
  For rooting-dependent models (general Markov) H0 fails and the tie
  instead requires the equivariance conditions of the STRONG upgrade below.
FOLDED form — counts folded by first-occurrence base relabeling (valid for
  base-symmetric models: JC / Neyman-k). Weaker hypothesis class, more hits.
Raw-stabilizer ⊆ folded-stabilizer always (folding only merges orbits).

Certificate JSON: group elements, forced tie pairs (quartet topologies or
n=5 quintet keys), register statement. Gate in __main__: reproduces the
certified Phe stabilizer (folded {e,(13)}, 6 pairs) and checks raw ⊆ folded.

R0 class fence: forced ties are proven for leaf-exchangeable models
(identical per-branch transition family, iid branch priors; JC/Neyman,
K2P/K3ST, GTR, CAT and their mixtures). They do NOT extend to general-Markov
evidences computed under a non-equivariant rooting convention or branch
prior: an explicit GM counterexample is on record. 'Any
model / no prior' sentences are scoped to the proven class.

R0GM-STRONG upgrade (verified by three independent
routes): raw-register ties extend to the general
Markov class — for any prior on (root distribution, branch matrices) that
is exchangeable across branches and attached by a leaf-relabeling-
equivariant (sigma-equivariant) rooting convention, Z_GM(T) = Z_GM(sigma T)
exactly. The 'no method, no prior' sentence covers GM under label-symmetric
priors, where 'label-symmetric' is pinned to mean LEAF-label exchangeability
of the branch-matrix prior + equivariant rooting,
not state-label symmetry. Any future GM evidence lane must NAME its rooting
convention in the certificate.
"""
import json
import sys
from collections import Counter
from itertools import permutations


def fold(col):
    m, out = {}, []
    for c in col:
        if c not in m:
            m[c] = 'xyzw'[len(m)]
        out.append(m[c])
    return ''.join(out)


def counts_from_rows(rows, folded=True):
    """rows: list of n equal-length sequences (ACGT...); non-ACGT cols dropped."""
    n = len(rows)
    cnt = Counter()
    for i in range(len(rows[0])):
        col = tuple(r[i] for r in rows)
        if all(c in 'ACGT' for c in col):
            cnt[fold(col) if folded else ''.join(col)] += 1
    return dict(cnt)


def _act(sig, u, folded):
    out = Counter()
    for lab, c in u.items():
        p = ''.join(lab[sig[i]] for i in range(len(sig)))
        out[fold(p) if folded else p] += c
    return dict(out)


def stabilizer(u, n, folded):
    return [s for s in permutations(range(n)) if _act(s, u, folded) == dict(u)]


def _quartet_pairs(stab):
    TOPO = {'12|34': frozenset({frozenset({1, 2}), frozenset({3, 4})}),
            '13|24': frozenset({frozenset({1, 3}), frozenset({2, 4})}),
            '14|23': frozenset({frozenset({1, 4}), frozenset({2, 3})})}
    pairs = set()
    for sig in stab:
        tau = {l: 1 + sig.index(l - 1) for l in range(1, 5)}
        for tn, key in TOPO.items():
            img = frozenset(frozenset(tau[x] for x in ch) for ch in key)
            im = next(nm for nm, k in TOPO.items() if k == img)
            if im != tn:
                pairs.add(frozenset({tn, im}))
    return sorted(tuple(sorted(p)) for p in pairs)


def _quintet_pairs(stab):
    out = {}
    for m in range(1, 6):
        rest = sorted(set(range(1, 6)) - {m})
        for i in (1, 2, 3):
            a, b = rest[0], rest[i]
            c, d = [x for x in rest[1:] if x != b]
            out[(frozenset({frozenset({a, b}), frozenset({c, d})}), m)] = \
                f"{a}{b}|{c}{d}|{m}"
    pairs = set()
    for sig in stab:
        tau = {l: 1 + sig.index(l - 1) for l in range(1, 6)}
        for key, nm in out.items():
            cher, mm = key
            img = (frozenset(frozenset(tau[x] for x in ch) for ch in cher),
                   tau[mm])
            im = out[img]
            if im != nm:
                pairs.add(frozenset({nm, im}))
    return sorted(tuple(sorted(p)) for p in pairs)


def certificate(rows=None, counts_raw=None, counts_folded=None, n=None,
                label=''):
    """Build the full two-register certificate."""
    if rows is not None:
        n = len(rows)
        counts_raw = counts_from_rows(rows, folded=False)
        counts_folded = counts_from_rows(rows, folded=True)
    sr = stabilizer(counts_raw, n, folded=False) if counts_raw else None
    sf = stabilizer(counts_folded, n, folded=True)
    pairs = _quartet_pairs if n == 4 else _quintet_pairs
    ident = tuple(range(n))
    cert = dict(
        label=label, n_taxa=n,
        raw=dict(order=len(sr), nontrivial=[s for s in sr if s != ident],
                 forced_ties=pairs(sr),
                 register=('forced ties hold under ANY leaf-exchangeable '
                           'model (identical branch transition family, iid '
                           'branch priors): GTR, CAT, mixtures included'))
        if sr is not None else None,
        folded=dict(order=len(sf), nontrivial=[s for s in sf if s != ident],
                    forced_ties=pairs(sf),
                    register=('forced ties hold under base-symmetric models '
                              '(JC / Neyman-k) with iid branch priors')),
    )
    if sr is not None:
        assert set(map(tuple, sr)) <= set(map(tuple, sf)), \
            "raw stabilizer must be a subset of folded"
    return cert


if __name__ == '__main__':
    # GATE: certified Phe quintet (folded {e,(13)}, 6 tie pairs) + raw check
    import os
    # quintet case bank: env override, else the sibling directories of
    # this tree; absent -> refuse loudly, naming the override.
    _here = os.path.dirname(os.path.abspath(__file__))
    _base = os.path.dirname(_here)
    QR = os.environ.get('PHYLOEXACT_QUINTET_CASES')
    if not QR:
        for _c in (os.path.join(_base, 'phylo_quintet_real', 'cases'),
                   os.path.join(_base, 'phylo_quintet_real', 'data',
                                'cases')):
            if os.path.isdir(_c):
                QR = _c
                break
    if not QR:
        raise SystemExit(
            'decidability gate: quintet case bank not found (no '
            'phylo_quintet_real/cases beside this tree); set '
            'PHYLOEXACT_QUINTET_CASES to the directory containing '
            'hominoid5-mt-trnaphe.fasta.')
    seqs = {}
    name = None
    for ln in open(f'{QR}/hominoid5-mt-trnaphe.fasta'):
        if ln.startswith('>'):
            name = ln[1:].split()[0]
            seqs[name] = []
        else:
            seqs[name].append(ln.strip())
    rows = [''.join(seqs[k]).upper().replace('U', 'T') for k in
            ['human', 'chimp', 'gorilla', 'orangutan', 'gibbon']]
    cert = certificate(rows=rows, label='hominoid5-mt-trnaphe')
    f = cert['folded']
    ok = (f['order'] == 2 and f['nontrivial'] == [(2, 1, 0, 3, 4)]
          and len(f['forced_ties']) == 6)
    print(f"GATE folded: order {f['order']}, nontrivial {f['nontrivial']}, "
          f"{len(f['forced_ties'])} tie pairs -> {'PASS' if ok else 'FAIL'}")
    r = cert['raw']
    print(f"RAW register: order {r['order']}, nontrivial {r['nontrivial']}, "
          f"{len(r['forced_ties'])} tie pairs")
    if r['order'] > 1:
        print(">>> Phe tie certificate is MODEL-UNIVERSAL (raw symmetry holds):")
        for p in r['forced_ties']:
            print("   ", p)
    json.dump(cert, open('phe_certificate.json', 'w'), indent=1, default=str)
    sys.exit(0 if ok else 1)
