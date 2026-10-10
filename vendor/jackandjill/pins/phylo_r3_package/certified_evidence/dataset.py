"""Dataset: aligned sequences (fasta / nexus / raw rows) or fold-count vectors.

Two kinds:
  * ``sequences``  — named, aligned ACGT rows.  Columns containing any
    non-ACGT symbol (gaps, ambiguity codes) are dropped at construction and
    counted in ``.dropped`` (the graded engine's convention).
  * ``fold_counts`` — a 15-vector of quartet fold-class counts (the
    lockstep-survey representation).  Valid ONLY for base-symmetric models
    (JC / Neyman-k): the fold class is a sufficient statistic exactly when
    the substitution process and root are symmetric under base relabeling.
"""
from collections import OrderedDict

import numpy as np

_ACGT = set('ACGT')


def _fold(col):
    m, out = {}, []
    for c in col:
        if c not in m:
            m[c] = len(m)
        out.append(m[c])
    return tuple(out)


def quartet_fold_classes():
    """The 15 quartet fold classes, in canonical (sorted) order."""
    from itertools import product
    return sorted({_fold(c) for c in product(range(4), repeat=4)})


CLASSES = quartet_fold_classes()
CIDX = {c: i for i, c in enumerate(CLASSES)}
NC = len(CLASSES)                                            # 15


class Dataset:
    """Immutable container; construct via the ``from_*`` classmethods."""

    def __init__(self, kind, rows=None, fold=None, taxa=None, dropped=0):
        self.kind = kind                     # 'sequences' | 'fold_counts'
        self.rows = rows                     # OrderedDict name -> ACGT string
        self.fold = fold                     # (15,) float array or None
        self.taxa = list(taxa) if taxa else (list(rows) if rows else None)
        self.dropped = dropped               # columns dropped (non-ACGT)

    # ---------- constructors ----------

    @classmethod
    def from_rows(cls, rows):
        """rows: mapping name -> sequence, or iterable of (name, seq)."""
        if hasattr(rows, 'items'):
            items = list(rows.items())
        else:
            items = list(rows)
        clean = OrderedDict()
        for name, seq in items:
            clean[str(name)] = str(seq).upper().replace(' ', '')
        lens = {len(s) for s in clean.values()}
        if len(clean) < 2:
            raise ValueError('need at least 2 sequences')
        if len(lens) != 1:
            raise ValueError(f'unequal sequence lengths: {sorted(lens)}')
        # drop columns with any non-ACGT symbol (gaps/ambiguity), count them
        names = list(clean)
        seqs = [clean[n] for n in names]
        keep_cols, dropped = [], 0
        for i in range(len(seqs[0])):
            if all(s[i] in _ACGT for s in seqs):
                keep_cols.append(i)
            else:
                dropped += 1
        filtered = OrderedDict(
            (n, ''.join(clean[n][i] for i in keep_cols)) for n in names)
        return cls('sequences', rows=filtered, dropped=dropped)

    @classmethod
    def from_fasta(cls, path_or_text):
        txt = _slurp(path_or_text, marker='>')
        rows, name, buf = OrderedDict(), None, []
        for ln in txt.splitlines():
            ln = ln.strip()
            if not ln:
                continue
            if ln.startswith('>'):
                if name is not None:
                    rows[name] = ''.join(buf)
                name, buf = ln[1:].split()[0], []
            else:
                buf.append(ln)
        if name is not None:
            rows[name] = ''.join(buf)
        if not rows:
            raise ValueError('no fasta records found')
        return cls.from_rows(rows)

    @classmethod
    def from_nexus(cls, path_or_text):
        """Parse the matrix block of a simple NEXUS data file (the graded
        engine's convention: one ``name sequence`` pair per line)."""
        txt = _slurp(path_or_text, marker='#NEXUS')
        rows, in_m = OrderedDict(), False
        for ln in txt.splitlines():
            t = ln.strip()
            if t.lower() == 'matrix':
                in_m = True
                continue
            if in_m:
                if t == ';':
                    break
                p = t.split()
                if len(p) == 2:
                    rows[p[0]] = p[1].upper()
        if not rows:
            raise ValueError('no matrix block found in nexus input')
        return cls.from_rows(rows)

    @classmethod
    def from_fold_counts(cls, counts, taxa=('t1', 't2', 't3', 't4')):
        """counts: length-15 vector of quartet fold-class counts, indexed by
        ``quartet_fold_classes()`` in the given taxa order.  Base-symmetric
        models only (enforced at the Model layer)."""
        W = np.asarray(counts, dtype=np.float64)
        if W.shape != (NC,):
            raise ValueError(f'fold-count vector must have shape ({NC},)')
        if (W < 0).any():
            raise ValueError('fold counts must be nonnegative')
        if len(taxa) != 4:
            raise ValueError('fold-count datasets are quartets (4 taxa)')
        return cls('fold_counts', fold=W, taxa=taxa)

    # ---------- views ----------

    @property
    def nsites(self):
        if self.kind == 'sequences':
            return len(next(iter(self.rows.values())))
        return int(self.fold.sum())

    @property
    def ntaxa(self):
        return len(self.taxa)

    def fold_counts(self, order=None):
        """Quartet fold-class 15-vector in the given taxa order (default:
        dataset order).  Sequences kind only needs 4 taxa selected."""
        if self.kind == 'fold_counts':
            if order is not None and list(order) != list(self.taxa):
                raise ValueError('reordering a fold-count dataset is not '
                                 'supported; rebuild with the desired order')
            return self.fold.copy()
        order = list(order) if order is not None else self.taxa
        if len(order) != 4:
            raise ValueError('fold_counts() is defined for quartets')
        seqs = [self.rows[t] for t in order]
        W = np.zeros(NC)
        B = {'A': 0, 'C': 1, 'G': 2, 'T': 3}
        for i in range(len(seqs[0])):
            W[CIDX[_fold(tuple(B[s[i]] for s in seqs))]] += 1
        return W

    def __repr__(self):
        if self.kind == 'sequences':
            return (f'Dataset(sequences, ntaxa={self.ntaxa}, '
                    f'nsites={self.nsites}, dropped={self.dropped})')
        return (f'Dataset(fold_counts, taxa={self.taxa}, '
                f'nsites={self.nsites})')


def _slurp(path_or_text, marker):
    """Accept a filesystem path or raw text (detected by the marker)."""
    s = str(path_or_text)
    if marker in s.upper()[:200] and '\n' in s:
        return s
    import os
    if os.path.exists(s):
        return open(s).read()
    return s
