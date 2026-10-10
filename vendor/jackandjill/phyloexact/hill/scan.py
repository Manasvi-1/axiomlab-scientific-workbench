#!/usr/bin/env python3
"""HILL H1 — production window-scan engine, the large-N rung (experimental; see README.md 'Experimental features').

Per window this engine emits one .jsonl row carrying:
  (1) R3 3-topology posterior (compiled-kernel lockstep survey; calibration-
      file reference + the L5 register wording 'measured-empirical
      off-anchor' VERBATIM in the certificate);
  (2) R0 tie/stabilizer certificate (decidability.py, imported — the census
      rows byte-match a standalone decidability.py run).  R0 class fence:
      forced ties are proven for leaf-exchangeable models (identical
      per-branch transition family, iid branch priors; JC/Neyman, K2P/K3ST,
      GTR, CAT and their mixtures). They do NOT extend to general-Markov
      evidences computed under a non-equivariant rooting convention or
      branch prior: explicit GM counterexample on record.
      'Any model / no prior' sentences are scoped to
      the proven class.  R0GM-STRONG upgrade:
      the stamps DO bind general Markov under a sigma-equivariant rooting
      convention + label-symmetric priors (branch-exchangeable matrix prior,
      any root prior);
  (3) sup-ceiling misfit gap (R1-saturated-sup on the ceiling side, exact
      Fraction; weaker-of-two register law on the gap);
  (4) m per topology + anchor flag (m <= ANCHOR_M_MAX on every topology ->
      eligible for an exact R1 anchor; eligible windows are QUEUED to
      anchors_queue.jsonl — the anchor runner is a separate arm, never run
      inline).

ASSEMBLED FROM VALIDATED PARTS (imported, not rewritten):
  * R3 survey    certified_evidence/survey.py (pins/phylo_r3_package;
                 compiled numba kernel fastlik.py — bit-identical to the
                 numpy path)
  * calibration  certified_evidence.calibration (the shipped table)
  * R0           decidability.py (pins/phylo_bio)
  * ceiling      saturated.py (pins/jill/saturated; exact Fraction)

Register law: R3 floats are estimates and never feed exact-register (R0/R1/R2) claims; every gap carries the
weaker of its two input registers; refusals are by name, never silent.

Output discipline: crash-safe append (one JSON line per window, fsync per
chunk); resume skips windows already present WHEN their recorded counts hash is this input's (an --out holding another input's rows is refused by name, or discarded with --force-rescan); MANIFEST.json carries shas of
inputs, reused sources, and outputs.

Usage (fold-counts mode):
  python3 scan.py --windows windows_W.npy|windows.json [--meta windows_meta.json]
      (.npy: (nw,15) counts, columns in px.FOLD_LABELS order; .json: a list of {fold label: count} mappings)
      [--slice I0:I1] --out OUTDIR [--budget 20000] [--seed 20260711]
      [--chunk 512] [--procs 1] [--anchor-m-max 7] [--label PREFIX]

Usage (rows mode — 4-taxon sequence windows, enables the RAW R0 register and
the raw-partition ceiling):
  python3 scan.py --rows windows.json --out OUTDIR [...]
  where windows.json = {"taxa": [4 names],
                        "windows": [{"id": ..., "rows": [4 strings]}, ...]}

Component paths resolve through phyloexact.lanes._pins (pin_dir), so
the module obeys pin-root -> bundle-local resolution like every other
pinned source; invocation is python -m phyloexact.hill.scan.
Gate V19 checks THIS module: refusal discipline, exact ceilings,
same-seed R3 determinism, L5 wording verbatim.
"""
import argparse
import hashlib
import json
import os
import sys
import time
from fractions import Fraction

import numpy as np

# exact-register law: the sup ceiling at N sites is a Fraction with ~N logN
# digits (N^N denominator); lift CPython's int->str guard so exact values
# serialize (2kb windows need ~7k digits; leave headroom for large loci).
# The guard exists from CPython 3.11 (and the 3.10.7 / 3.9.14 security
# releases); an interpreter without it has no limit to lift -- the same
# form certs.py, lanes/adequacy.py and hill/ceiling.py use (an unguarded
# call once failed the H1 window-scan gate on the declared 3.10 floor)
if hasattr(sys, "set_int_max_str_digits") and sys.get_int_max_str_digits() < 2_000_000:
    sys.set_int_max_str_digits(2_000_000)

# ---------------- validated-part import paths (read-only reuse) ----------
# g2 discipline: resolved through the package pin layer (pin-root ->
# bundle-local), not hard-coded absolute paths.
# Every reused part is imported THROUGH THE PIN LAYER (import_pinned /
# load_pinned: the bytes hashed against the pin table and executed from
# source under the bytecode law) and every sha a scan manifest records is
# the pin layer's own (pin_sha256 / read_pin_bytes) -- never a raw sys.path
# import and never a second read of a pinned path.
from ..lanes._pins import pin_dir as _pin_dir             # noqa: E402
from ..lanes._pins import import_pinned as _import_pinned  # noqa: E402
from ..lanes._pins import load_pinned as _load_pinned      # noqa: E402
from ..lanes._pins import pin_sha256 as _pin_sha256        # noqa: E402

R3PKG = _pin_dir('r3_pkg')
PHYLO_BIO = _pin_dir('phylo_bio_dir')
JILL_SAT = _pin_dir('jill_saturated_dir')

_survey_mod = _import_pinned('certified_evidence.survey', 'r3_pkg')
_dataset_mod = _import_pinned('certified_evidence.dataset', 'r3_pkg')
_cal = _import_pinned('certified_evidence.calibration', 'r3_pkg')
SurveyEngine, TOPOS = _survey_mod.SurveyEngine, _survey_mod.TOPOS
CLASSES, CIDX, NC = _dataset_mod.CLASSES, _dataset_mod.CIDX, _dataset_mod.NC
_dec = _load_pinned('r0_decidability')                     # the pinned S_4/S_5 decidability engine (the R0 lane's own load)
_sat = _load_pinned('jill_saturated', 'phyloexact_pin_jill_saturated')   # the pinned exact sup-ceiling / gap engine

SUITE_VERSION = 'hill-h1/v1'
TOPO_PERM = {'12|34': (0, 1, 2, 3), '13|24': (0, 2, 1, 3),
             '14|23': (0, 3, 1, 2)}          # phyloexact dataset.py values
DEFAULT_BUDGET = 20000                        # default survey budget
DEFAULT_SEED = 20260711
DEFAULT_ANCHOR_M_MAX = 7                      # 63 s/quartet posterior at m=7

# L5 register wording — VERBATIM, binding
L5_WORDING = 'measured-empirical off-anchor'
L5_SENTENCE = ('error bars are ' + L5_WORDING + ': measured on the R1-exact '
               'anchor set of the referenced calibration file, empirical off '
               'it (L5 calibration-transfer lemma open; no theorem transfers '
               'anchor-measured error to this window)')

# fold-class labels in decidability.py 'xyzw' alphabet: _CLASS_LABELS is the
# engines' INTERNAL order (dataset.CLASSES); FOLD_LABELS is the ONE public order
# (px.FOLD_LABELS == dataset.FOLD_LABELS == the keys of Dataset.fold_counts(),
# sorted: the bound-field table's fold_labels) -- the column order --windows
# reads; _PUBLIC_TO_INTERNAL maps a public-order 15-vector onto the internal one
_CLASS_LABELS = [''.join('xyzw'[v] for v in c) for c in CLASSES]
from ..dataset import FOLD_LABELS as _PX_FOLD_LABELS   # noqa: E402  the ONE public order (px.FOLD_LABELS)
FOLD_LABELS = list(_PX_FOLD_LABELS)
assert sorted(_CLASS_LABELS) == sorted(FOLD_LABELS) and len(FOLD_LABELS) == NC
_PUBLIC_TO_INTERNAL = [FOLD_LABELS.index(lab) for lab in _CLASS_LABELS]   # internal[i] = public[_PUBLIC_TO_INTERNAL[i]]


def internal_from_public(row15):
    """A 15-vector of fold-class counts in the PUBLIC order (px.FOLD_LABELS)
    re-indexed to the engines' internal class order."""
    return [row15[j] for j in _PUBLIC_TO_INTERNAL]


def internal_from_mapping(m, wid='?'):
    """A {fold label: count} mapping (any key order; labels checked BY NAME
    against px.FOLD_LABELS, unknown labels refused) as the internal 15-vector."""
    bad = [k for k in m if k not in FOLD_LABELS]
    if bad:
        raise CorruptWindow(wid, f'unknown fold-class label(s) {sorted(map(str, bad))[:4]}; the 15 labels are px.FOLD_LABELS {FOLD_LABELS}')
    return [m.get(lab, 0) for lab in _CLASS_LABELS]
_XXXX = {'12|34': None}  # built below
_CHERRY_CONST = {}
for _t, _perm in TOPO_PERM.items():
    idxs = []
    for _i, _c in enumerate(CLASSES):
        permuted = tuple(_c[_perm[_j]] for _j in range(4))
        m_, out_ = {}, []
        for _v in permuted:
            if _v not in m_:
                m_[_v] = len(m_)
            out_.append(m_[_v])
        if tuple(out_) in ((0, 0, 0, 0), (0, 0, 1, 1)):
            idxs.append(_i)
    _CHERRY_CONST[_t] = np.array(idxs, dtype=int)

# sequence-window alphabet law (rows mode): the rows pass through the
# package's ONE normalisation (dataset._norm_seq under the NUCLEOTIDE alphabet:
# whitespace out, upper-cased, uracil read as T -- the same reading
# Dataset.from_rows / from_fasta, px.hill.pattern_counts(_from_fasta) and the
# quintet rung give an RNA-spelled alignment), THEN the column law: A/C/G/T
# scored; a gap / missing / IUPAC-ambiguity code drops its column (counted in
# the row's 'dropped'); any other symbol is a refusal by name
from ..dataset import _norm_seq as _one_normalisation   # noqa: E402
from ..dataset import NUCLEOTIDE_LETTERS as _NUC_LETTERS, _GAP_LETTERS   # noqa: E402
_SCORE = set('ACGT')
# gap / missing / IUPAC ambiguity: dropped, counted, never scored -- EXACTLY the
# letters the Dataset door drops (dataset._GAP_LETTERS '-.?~*' and the IUPAC
# codes beyond ACGT; no 'U': uracil is T under the one normalisation and is
# SCORED), so a '~' terminal gap or a '*' drops its column here as at every
# other quartet door
_DROP_OK = set((set(_NUC_LETTERS) - set('ACGTU')) | set(_GAP_LETTERS))
_DROP_OK_TEXT = ''.join(sorted(_DROP_OK))
NORMALISATION_NOTE = ("rows normalised by the package's one nucleotide reading (dataset._norm_seq: upper-cased, whitespace "
                      "removed, U read as T) before the column law (ACGT scored; the gap / missing / IUPAC-ambiguity letters "
                      + _DROP_OK_TEXT + " -- the Dataset door's own drop set -- drop their column, counted)")


class CorruptWindow(Exception):
    """Refusal by name: the window cannot be scored and is NOT scored."""
    def __init__(self, wid, reason):
        self.wid, self.reason = wid, reason
        super().__init__(f'CorruptWindow[{wid}]: {reason}')


# ---------------------------------------------------------------- helpers

def _sha256_file(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for blk in iter(lambda: f.read(1 << 20), b''):
            h.update(blk)
    return h.hexdigest()


def _sha256_text(s):
    return hashlib.sha256(s.encode()).hexdigest()


_CALREF = None


def calibration_reference():
    """Compact reference to the shipped R3 calibration table (cached): the
    table opened THROUGH THE PIN LAYER ONLY (lanes.r3.calibration_table:
    read_pin_bytes, the bytes hashed on the read that parses them) and its
    sha the pin layer's own -- never a raw open() of the pinned path."""
    global _CALREF
    if _CALREF is None:
        from ..lanes import r3 as _l3
        tab = _l3.calibration_table()
        ref = tab.ref()
        from ..certs import bundle_relative as _brel
        _CALREF = {'version': ref.version, 'path': _brel(ref.path),     # bundle-relative: the sha beside it is the authority
                   'summary': ref.summary,
                   'sha256': _pin_sha256(_l3.calibration_pin())}
    return dict(_CALREF)


def fold_counts_dict(w15):
    """(15,) vector -> {'xyzw' fold label: int count}, zero classes dropped."""
    return {_CLASS_LABELS[i]: int(w15[i]) for i in range(NC) if w15[i]}


def m_by_topology(w15):
    """Mixed-site count m per topology (fold label not cherry-constant
    after the topology permutation) — the phyloexact m of dataset_stats."""
    N = int(w15.sum())
    return {t: N - int(w15[_CHERRY_CONST[t]].sum()) for t in TOPOS}


def validate_fold_window(wid, row):
    """Fold-counts window validation. Returns (15,) float array or raises
    CorruptWindow by name."""
    arr = np.asarray(row, dtype=object)
    if arr.shape != (NC,):
        raise CorruptWindow(wid, f'expected {NC} fold-class counts, '
                                 f'got shape {arr.shape}')
    try:
        vals = np.asarray(row, dtype=np.float64)
    except (TypeError, ValueError) as e:
        raise CorruptWindow(wid, f'non-numeric count: {e}')
    if not np.all(np.isfinite(vals)):
        raise CorruptWindow(wid, 'non-finite count (NaN/inf)')
    if np.any(vals < 0):
        raise CorruptWindow(wid, f'negative count at class index '
                                 f'{int(np.argmin(vals))}')
    if np.any(vals != np.round(vals)):
        j = int(np.argmax(vals != np.round(vals)))
        raise CorruptWindow(wid, f'non-integer count {vals[j]} at class '
                                 f'index {j}')
    if vals.sum() == 0:
        raise CorruptWindow(wid, 'empty window (zero usable sites)')
    return vals


def validate_rows_window(wid, rows):
    """Sequence window validation (4 taxa). Returns (w15, raw_counts,
    dropped) or raises CorruptWindow by name.  Alphabet law: ACGT scored;
    gap/missing/IUPAC-ambiguity columns dropped and counted; ANY other
    symbol is a refusal by name — never silently scored or dropped."""
    if len(rows) != 4:
        raise CorruptWindow(wid, f'need exactly 4 rows, got {len(rows)}')
    rows = [_one_normalisation(r, "nucleotide") for r in rows]      # the ONE reading: U == T (an RNA window is the DNA window)
    L = len(rows[0])
    if any(len(r) != L for r in rows):
        raise CorruptWindow(wid, f'unequal row lengths '
                                 f'{[len(r) for r in rows]}')
    bad = sorted({ch for r in rows for ch in set(r)
                  if ch not in _SCORE and ch not in _DROP_OK})
    if bad:
        raise CorruptWindow(wid, 'mangled bases: symbol(s) '
                            f'{bad} outside the declared alphabet '
                            '(ACGT scored, U read as T; the gap / missing / IUPAC-ambiguity letters ' + _DROP_OK_TEXT + ' dropped); '
                            'refusing to score this window')
    B = {'A': 0, 'C': 1, 'G': 2, 'T': 3}
    w15 = np.zeros(NC)
    raw = {}
    dropped = 0
    for i in range(L):
        col = tuple(r[i] for r in rows)
        if all(c in _SCORE for c in col):
            m_, out_ = {}, []
            for c in col:
                v = B[c]
                if v not in m_:
                    m_[v] = len(m_)
                out_.append(m_[v])
            w15[CIDX[tuple(out_)]] += 1
            pat = ''.join(col)
            raw[pat] = raw.get(pat, 0) + 1
        else:
            dropped += 1
    if w15.sum() == 0:
        raise CorruptWindow(wid, f'no usable columns (all {dropped} dropped)')
    return w15, raw, dropped


# ------------------------------------------------ the canonical (sorted) frame
#
# The survey estimate is a SEEDED float computation and once differed by 2.8
# nats (16x in weight) for the same labelled quartet listed in another taxa
# order.  A rows window is therefore surveyed in ONE frame -- its four rows
# sorted by taxon NAME -- and the three topology keys of that frame mapped
# back to the file's own frame when the row is written, so a resolution's
# weight is a function of {name: row} only.  (Fold-count windows carry no
# rows: their frame is the one they were folded in.)
_KEY_BY_PARTNER = {1: '12|34', 2: '13|24', 3: '14|23'}


def _key_partner(key):
    """The position (1..3) paired with position 0 by a quartet key."""
    a, _b = key.split('|')
    return int(a[1]) - 1 if a[0] == '1' else int(a[0]) - 1


def sorted_frame(taxa, rows):
    """(rows_sorted, keymap): the window's rows in sorted-name order and the
    map {key in the sorted frame: key in the file frame} for the three
    quartet keys (a key is fixed by which position is paired with position
    0: '12|34' pairs 0 with 1, '13|24' with 2, '14|23' with 3)."""
    order = sorted(range(4), key=lambda i: str(taxa[i]))       # order[r] = the FILE position at sorted rank r
    rows_s = [rows[i] for i in order]
    keymap = {}
    for ks in ('12|34', '13|24', '14|23'):
        pair = {order[0], order[_key_partner(ks)]}             # the sorted-frame cherry, as file positions
        side = pair if 0 in pair else {order[i] for i in range(4)} - pair
        keymap[ks] = _KEY_BY_PARTNER[(side - {0}).pop()]
    return rows_s, keymap


# --------------------------------------------------------------- ties

def window_tie_reason(r0, margin_nats, winner=None):
    """Why a window is PROVABLY TIED (-> status 'tied', no winner named), or
    None: its own R0 block lists all three topology pairs as forced ties
    under the folded (base-symmetric) convention -- the JC69 model the
    survey samples cannot prefer any topology on such counts (a conserved
    window, an xxxy-only window) -- or under the raw convention (any
    leaf-exchangeable model), or the estimate's top margin is exactly 0."""
    for conv in ('folded', 'raw'):
        blk = (r0 or {}).get(conv) or {}
        ties = blk.get('forced_ties') or []
        pairs = {tuple(sorted(p)) for p in ties if isinstance(p, (list, tuple)) and len(p) == 2}
        if len(pairs) >= 3:
            return (f"the window's R0 block ({conv} convention) lists all three topology pairs as FORCED TIES: no model of "
                    f"that class prefers a topology on these counts")
    # a TWO-way tie: the estimate's argmax lies inside a pair the window's own
    # R0 block proves tied (folded: the JC69 class the survey samples; raw: any
    # leaf-exchangeable model) -- the exact posterior gives that pair EQUAL
    # mass, so the argmax between them is sampling noise and no single winner
    # exists (the third topology may still be excluded: the pair is named)
    if winner is not None:
        for conv in ('folded', 'raw'):
            blk = (r0 or {}).get(conv) or {}
            for p in (blk.get('forced_ties') or []):
                if isinstance(p, (list, tuple)) and len(p) == 2 and winner in p:
                    other = p[0] if p[1] == winner else p[1]
                    return (f"the estimate's argmax {winner} lies inside the pair {{{p[0]}, {p[1]}}} the window's R0 block "
                            f"({conv} convention) lists as a FORCED TIE: the exact posterior gives {winner} and {other} equal "
                            f"mass, so no single winner exists (tied pair: {sorted(p)})")
    if margin_nats == 0.0:
        return "the estimate's top margin is exactly 0 nats: the two leading topologies are not separated"
    return None


# --------------------------------------------------------------- one chunk

def scan_chunk(wins, chunk_info, budget, anchor_m_max):
    """wins: list of dicts {id, w15, raw(optional), dropped(optional),
    meta(optional)}.  Runs the lockstep R3 survey over the WHOLE chunk (the
    lockstep estimator discipline: MH pilot + RQMC-IS advance all windows
    simultaneously; the chunk composition and seed are part of the row's
    reproducibility record), then per-window R0 / ceiling / m.
    Returns (rows, anchor_queue_rows)."""
    # the survey runs on each window's SORTED-FRAME fold vector (rows windows;
    # a fold-count window is its own frame) and its keys are mapped back
    W = np.stack([w.get('w15_survey', w['w15']) for w in wins])
    t0 = time.time()
    eng = SurveyEngine(seed=chunk_info['seed'])
    # IDENTICAL windows (the same sorted-frame fold vector: the same rows in
    # any record order or U/T/case spelling) are estimated ONCE and share the
    # estimate -- identical rows always give the identical posterior, winner
    # and status within a run (per-window sample streams once let two copies
    # of one window name different winners inside an exactly tied pair)
    W_u, inv = np.unique(W, axis=0, return_inverse=True)
    inv = np.asarray(inv).reshape(-1)
    lz_u = eng.run(W_u, budget=budget)                # {topo: (n_unique,) logZ}
    lz = {t: np.asarray(lz_u[t])[inv] for t in lz_u}  # {topo: (nw,) logZ}
    r3_wall = time.time() - t0
    calref = calibration_reference()

    rows, queue = [], []
    for k, w in enumerate(wins):
        wid = w['id']
        w15 = w['w15']
        N = int(w15.sum())
        kmap = w.get('survey_keymap') or {t: t for t in TOPOS}
        logz = {kmap[t]: float(lz[t][k]) for t in TOPOS}
        logz = {t: logz[t] for t in TOPOS}
        vals = np.array([logz[t] for t in TOPOS])
        mx = vals.max()
        post = np.exp(vals - mx)
        post /= post.sum()
        order = np.argsort(vals)[::-1]
        winner = TOPOS[order[0]]
        margin = float(vals[order[0]] - vals[order[1]])

        r3 = {
            'register': 'R3',
            'model': 'JC69 quartet (fold-class survey, budget-'
                     f'{budget} RQMC-IS)',
            'prior': 'per-edge x_e ~ U(0,1) (= Exp(4/3) branch prior); '
                     'uniform prior over the 3 topologies',
            'logZ': logz,
            'posterior': {t: float(post[i]) for i, t in enumerate(TOPOS)},
            'winner': winner, 'margin_nats': margin,
            'calibration_reference': calref,
            'error_bars': L5_WORDING,
            'register_statement': L5_SENTENCE,
            'engine': 'certified_evidence.survey.SurveyEngine (compiled '
                      'numba fold kernel, bit-identical to the numpy '
                      'reference path)',
        }

        folded = fold_counts_dict(w15)
        r0 = _dec.certificate(counts_raw=w.get('raw'),
                              counts_folded=folded, n=4,
                              label=str(wid))
        # a PROVABLY TIED window: its own R0 block ties all three topologies
        # under the folded (base-symmetric, JC) convention -- the model the
        # survey samples -- or the estimate's top margin is exactly 0: no
        # winner exists to name (an argsort tie-break once wrote the
        # taxon-order topology 14|23 at support 1/3 for every conserved
        # window); the row's status is 'tied', r3.winner null with the reason,
        # and the H3 emitters SKIP it by name (a tied window carries no
        # topological information for wASTRAL / wQFM)
        tie_reason = window_tie_reason(r0, margin, winner)
        if tie_reason is not None:
            r3['winner'] = None
            r3['tie'] = {'tied': True, 'reason': tie_reason,
                         'note': 'no winner is named on a provably tied window; the H3 weight emitters skip it by name'}
        else:
            r3['tie'] = {'tied': False}

        ceil_counts = w.get('raw') if w.get('raw') else folded
        partition = 'raw-256' if w.get('raw') else 'folded-15'
        Zc, ceil_cert = _sat.sup_saturated_ceiling(ceil_counts)
        gap_topo = winner            # the topology the gap reading is taken at (the argmax; on a tied window any of the three)
        gap = _sat.misspec_gap(logz[gap_topo], (Zc, ceil_cert), N=N,
                               model_register='R3',
                               model_name=(f'JC69-R3-winner({gap_topo})' if tie_reason is None else f'JC69-R3-tied({gap_topo})'))
        ceiling = {
            'register': 'R1-saturated-sup',
            'partition': partition,
            'value': {'num': str(Zc.numerator), 'den': str(Zc.denominator)},
            'logZ': ceil_cert['logZ'],
            'logZ_per_site': ceil_cert['logZ_per_site'],
            'note': ('sup ceiling on the folded 15-class partition: valid '
                     'upper bound for EVERY iid-site model (class '
                     'probabilities dominate pattern probabilities '
                     'columnwise), coarser (>=) than the raw-pattern '
                     'ceiling; gap readings on this partition include a '
                     'fold-class multiplicity component (sum n_c ln mult_c) '
                     'and are NOT comparable to raw-partition gaps'
                     if partition == 'folded-15' else
                     'sup ceiling on the raw 4^4 pattern partition '
                     '(the theorem-grade bound of saturated.py)'),
        }

        m = m_by_topology(w15)
        eligible = max(m.values()) <= anchor_m_max
        anchor = {'m': m, 'eligible': bool(eligible),
                  'rule': f'max over 3 topologies of m <= {anchor_m_max} '
                          '(exact R1 quartet-posterior envelope; anchor '
                          'RUNNER is a separate arm — queued, not run)'}
        row = {
            'id': wid, 'status': ('tied' if tie_reason is not None else 'scored'), 'suite': SUITE_VERSION,
            'N': N, 'dropped': w.get('dropped'),
            'counts_sha256': _sat.counts_sha256(ceil_counts),
            'meta': w.get('meta'),
            'm': m['12|34'], 'm_by_topology': m,
            'anchor': anchor,
            'r3': r3, 'r0': r0, 'ceiling': ceiling, 'gap': gap,
            'chunk': dict(chunk_info, r3_wall_seconds=round(r3_wall, 3),
                          index_in_chunk=k, budget=budget),
        }
        rows.append(row)
        if eligible:
            queue.append({'id': wid, 'm': m, 'N': N,
                          'counts_sha256': row['counts_sha256'],
                          'fold_counts': folded,
                          'raw_counts': w.get('raw'),
                          'queued_by': SUITE_VERSION,
                          'note': 'exact R1 anchor candidate; run via the '
                                  'anchor arm (px.evidence, register=R1)'})
    return rows, queue


def _worker(args):
    wins, chunk_info, budget, anchor_m_max = args
    return scan_chunk(wins, chunk_info, budget, anchor_m_max)


# ----------------------------------------------------------------- driver

def load_windows(ns):
    """Returns (windows list, source block for the manifest)."""
    wins, src = [], {}
    label = ns.label
    if ns.windows:
        # the fold-counts input: an (nw, 15) .npy array whose COLUMNS are in the
        # ONE public order px.FOLD_LABELS (== dataset.FOLD_LABELS == the keys
        # of Dataset.fold_counts(); stated in --help and GUIDE, recorded in the
        # MANIFEST), or a .json list of {fold label: count} mappings whose
        # labels are checked BY NAME (any key order); either is re-indexed to
        # the engines' internal class order here, once
        meta = None
        if ns.meta:
            meta = json.load(open(ns.meta))
        if str(ns.windows).endswith('.json'):
            try:
                blob = json.load(open(ns.windows, encoding='utf-8'))
            except (OSError, ValueError) as exc:
                raise SystemExit(f"REFUSED: the windows file {ns.windows!r} is not readable JSON ({type(exc).__name__}); nothing scanned")
            if not isinstance(blob, list) or not all(isinstance(m, dict) for m in blob):
                raise SystemExit(f"REFUSED: a .json --windows file is a list of {{fold label: count}} mappings (labels from px.FOLD_LABELS); nothing scanned")
            rows_in = []
            for i, m in enumerate(blob):
                try:
                    rows_in.append(internal_from_mapping(m, f'{label}{i}'))
                except CorruptWindow as e:
                    rows_in.append({'corrupt': e.reason})
            nw = len(rows_in)
            form = 'json list of {fold label: count} mappings (labels checked by name)'
        else:
            try:
                W = np.load(ns.windows)
            except (OSError, ValueError) as exc:
                raise SystemExit(f"REFUSED: the windows file {ns.windows!r} is not a readable .npy array ({type(exc).__name__}); nothing scanned")
            if W.ndim != 2 or W.shape[1] != NC:
                raise SystemExit(f"REFUSED: --windows must be an (nw, {NC}) array of fold-class counts, columns in px.FOLD_LABELS order; got shape {tuple(W.shape)}; nothing scanned")
            rows_in = [internal_from_public(list(W[i])) for i in range(W.shape[0])]
            nw = len(rows_in)
            form = f'(nw, {NC}) array, columns in px.FOLD_LABELS order'
        i0, i1 = 0, nw
        if ns.slice:
            i0, i1 = (int(x) for x in ns.slice.split(':'))
        from ..bound import fold_labels as _fold_labels        # the bound-field table's ONE public order
        src = {'kind': 'fold15', 'windows_file': os.path.abspath(ns.windows),
               'windows_sha256': _sha256_file(ns.windows), 'form': form,
               'column_order': list(_fold_labels()),
               'meta': os.path.abspath(ns.meta) if ns.meta else None,
               'slice': [i0, i1]}
        for i in range(i0, i1):
            r = rows_in[i]
            w = {'id': f'{label}{i}', 'index': i, 'meta': meta[i] if meta else None}
            if isinstance(r, dict) and 'corrupt' in r:
                w['corrupt'] = r['corrupt']; w['raw_row'] = None
            else:
                w['raw_row'] = r
            wins.append(w)
    else:
        try:
            blob = json.load(open(ns.rows, encoding='utf-8'))
        except (OSError, ValueError) as exc:
            raise SystemExit(f"REFUSED: the rows file {ns.rows!r} is not readable JSON ({type(exc).__name__}: "
                             f"{str(exc)[:120]}); nothing scanned")
        # the file's TOP-LEVEL shape, refused BY NAME (never a raw TypeError /
        # KeyError): an object {"taxa": [four names], "windows": [ ... ]}
        shape_why = None
        if not isinstance(blob, dict):
            shape_why = f"the top level is a {type(blob).__name__}, not an object"
        elif not isinstance(blob.get('taxa'), list) or len(blob['taxa']) != 4 or not all(isinstance(t, str) for t in blob['taxa']):
            shape_why = f"'taxa' must be a list of four record names; got {type(blob.get('taxa')).__name__} {str(blob.get('taxa'))[:60]}"
        elif len(set(blob['taxa'])) != 4:
            shape_why = f"'taxa' names a taxon twice: {blob['taxa']}"
        elif not isinstance(blob.get('windows'), list):
            shape_why = f"'windows' must be a list of window objects; got {type(blob.get('windows')).__name__}"
        if shape_why is not None:
            raise SystemExit('REFUSED: the rows file ' + repr(ns.rows) + ' must be {"taxa": [4 names], "windows": [{"id": ..., '
                             '"rows": [4 sequences] | {taxon: sequence}}, ...]}: ' + shape_why + '; nothing scanned')
        src = {'kind': 'rows', 'rows_json': os.path.abspath(ns.rows),
               'rows_sha256': _sha256_file(ns.rows),
               'taxa': blob['taxa'], 'normalisation': NORMALISATION_NOTE}
        taxa = list(blob['taxa'])
        for k, w in enumerate(blob['windows']):
            wid = str(w.get('id', f'{label}{k}')) if isinstance(w, dict) else f'{label}{k}'
            rows = w.get('rows') if isinstance(w, dict) else None
            # a window's rows: a LIST of four sequences in the taxa order, or a
            # {taxon: sequence} MAPPING (the shape Dataset.from_rows takes) read
            # in that order.  Any other shape is a PER-WINDOW refusal by name
            # (a CorruptWindow 'refused' row; the scan proceeds with the other
            # windows) -- never the loss of the whole scan (a mapping was once
            # iterated as its keys: four one-letter 'sequences'; a ragged
            # window at a contig end is a common slicer artefact)
            why = None
            if isinstance(rows, dict):
                missing = [t for t in taxa if t not in rows]
                if missing or len(rows) != len(taxa):
                    why = (f"rows given as a mapping must be keyed by exactly the declared taxa {taxa}; missing "
                           f"{missing}, keys {sorted(map(str, rows))[:6]}")
                else:
                    rows = [rows[t] for t in taxa]
            if why is None and not (isinstance(rows, (list, tuple)) and all(isinstance(r, str) for r in rows)):
                why = (f"rows must be {len(taxa)} sequence strings in the taxa order (or a taxon -> sequence "
                       f"mapping); got {type(rows).__name__}"
                       + (f" of {[type(r).__name__ for r in rows][:6]}" if isinstance(rows, (list, tuple)) else ""))
            if why is not None:
                wins.append({'id': wid, 'corrupt': why, 'meta': w.get('meta') if isinstance(w, dict) else None})
                continue
            # row COUNT and equal LENGTHS are validate_rows_window's named
            # refusals (need exactly 4 rows / unequal row lengths), per window
            wins.append({'id': wid, 'rows': list(rows),
                         'meta': w.get('meta')})
    return wins, src


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument('--windows', help='fold-class counts: an (nw,15) .npy array with COLUMNS IN px.FOLD_LABELS ORDER '
                    '(dataset.FOLD_LABELS, the keys of Dataset.fold_counts(): ' + ' '.join(FOLD_LABELS) + '), '
                    'or a .json list of {fold label: count} mappings (labels checked by name)')
    g.add_argument('--rows', help='rows-mode windows .json')
    ap.add_argument('--meta', help='windows_meta.json (fold mode)')
    ap.add_argument('--slice', help='I0:I1 window slice (fold mode)')
    ap.add_argument('--out', required=True, help='output directory')
    ap.add_argument('--budget', type=int, default=DEFAULT_BUDGET)
    ap.add_argument('--seed', type=int, default=DEFAULT_SEED,
                    help='base seed; chunk c uses seed base+c')
    ap.add_argument('--chunk', type=int, default=512)
    ap.add_argument('--procs', type=int, default=1)
    ap.add_argument('--anchor-m-max', type=int, default=DEFAULT_ANCHOR_M_MAX)
    ap.add_argument('--force-rescan', action='store_true', help='discard rows already in --out (default: a resumed row is kept '
                    'only if it is this input\'s: an --out holding another input\'s rows is refused by name)')
    ap.add_argument('--label', default='w', help='window id prefix '
                    '(fold mode); ids are LABEL+index')
    ns = ap.parse_args(argv)
    if ns.procs > 16:
        ap.error('--procs capped at 16 (32c grant shared with H2)')
    # the budget through the ONE R3 budget law (router.check_r3_budget with the
    # survey engine's floor): a budget below the survey pilot's floor or above
    # R3_BUDGET_MAX is refused BY NAME here, before any output is written --
    # never a traceback from inside the estimator with a half-written scan_out
    from ..router import check_r3_budget as _check_budget
    try:
        ns.budget = _check_budget(ns.budget, mode='survey')
    except ValueError as exc:
        raise SystemExit(f"REFUSED: --budget {ns.budget}: {exc}; nothing scanned")

    os.makedirs(ns.out, exist_ok=True)
    out_path = os.path.join(ns.out, 'scan_out.jsonl')
    queue_path = os.path.join(ns.out, 'anchors_queue.jsonl')
    man_path = os.path.join(ns.out, 'MANIFEST.json')

    wins_in, src = load_windows(ns)

    # duplicate ids would break the partition law (one row per window) and
    # the resume semantics — refuse the RUN by name (scope certificate)
    seen_ids = {}
    for w in wins_in:
        seen_ids[w['id']] = seen_ids.get(w['id'], 0) + 1
    dups = sorted(i for i, c in seen_ids.items() if c > 1)
    if dups:
        print('SCOPE CERTIFICATE: DuplicateWindowIds — input contains '
              f'duplicated window id(s) {dups[:20]}; ids are the partition '
              'keys of scan_out.jsonl (one row per window) and must be '
              'unique; refusing the run', file=sys.stderr)
        return 2

    # crash hygiene BEFORE resume/append: a kill mid-flush leaves a TORN
    # final line (rows exceed the stdio buffer, so partial flushes happen
    # mid-row); appending onto it would glue the next row to the fragment
    # and cost that window its parseable row (coverage hole). Truncate the
    # torn tail; its window id was never registered done, so it re-scans.
    for _p in (out_path, queue_path):
        if os.path.exists(_p):
            with open(_p, 'rb+') as fh:
                data = fh.read()
                if data and not data.endswith(b'\n'):
                    cut = data.rfind(b'\n') + 1
                    fh.truncate(cut)
                    print(f'RESUME: truncated torn tail line '
                          f'({len(data) - cut} bytes) left by a crash in '
                          f'{_p}', file=sys.stderr)

    # resume: skip ids already present (crash-safe append discipline) -- but
    # ONLY rows of THIS input: a present row is kept iff its recorded
    # counts_sha256 is the sha of the current input's window with that id; an
    # output directory holding rows from a DIFFERENT input (the same ids, other
    # counts) is refused BY NAME before anything is written, unless
    # --force-rescan discards the old rows (a MANIFEST naming the new input over
    # rows of the old one once passed verify_cert)
    done = {}
    if os.path.exists(out_path) and ns.force_rescan:
        open(out_path, 'w').close()
        print(f'RESCAN: --force-rescan given: the rows already in {out_path} were discarded', file=sys.stderr)
    if os.path.exists(out_path):
        for ln in open(out_path):
            try:
                _row = json.loads(ln)
                done[_row['id']] = _row.get('counts_sha256')
            except (json.JSONDecodeError, KeyError):
                pass  # malformed line: superseded by re-append
    stale = []
    for w in wins_in:
        if w['id'] not in done:
            continue
        try:
            if w.get('corrupt') or ('raw_row' in w and w['raw_row'] is None):
                cur = None
            elif 'raw_row' in w:
                cur = _sat.counts_sha256(fold_counts_dict(validate_fold_window(w['id'], w['raw_row'])))
            else:
                _w15, _raw, _dr = validate_rows_window(w['id'], w['rows'])
                cur = _sat.counts_sha256(_raw if _raw else fold_counts_dict(_w15))
        except CorruptWindow:
            cur = None
        if cur != done[w['id']]:
            stale.append((w['id'], done[w['id']], cur))
    if stale:
        raise SystemExit(f"REFUSED: the output directory {ns.out!r} holds rows from a DIFFERENT input ({len(stale)} window id(s) "
                         f"whose recorded counts_sha256 is not the current input's, first {stale[0][0]!r}: recorded "
                         f"{str(stale[0][1])[:16]}, current {str(stale[0][2])[:16]}) -- pass a fresh --out, or --force-rescan "
                         "to discard the old rows; nothing scanned, no MANIFEST written")

    # validate every window up front; refusals become named rows now
    refused_rows, valid = [], []
    for w in wins_in:
        if w['id'] in done:
            continue
        try:
            if 'corrupt' in w:
                raise CorruptWindow(w['id'], w['corrupt'])
            if 'raw_row' in w:
                w15 = validate_fold_window(w['id'], w['raw_row'])
                valid.append({'id': w['id'], 'w15': w15, 'meta': w['meta']})
            else:
                w15, raw, dropped = validate_rows_window(w['id'], w['rows'])
                # the survey's frame: the rows sorted by taxon name (record-
                # order invariance of the seeded estimate), keys mapped back
                rows_s, kmap = sorted_frame(src.get('taxa') or ['1', '2', '3', '4'], w['rows'])
                w15_s, _raw_s, _dr = validate_rows_window(w['id'], rows_s)
                valid.append({'id': w['id'], 'w15': w15, 'raw': raw,
                              'dropped': dropped, 'meta': w.get('meta'),
                              'w15_survey': w15_s, 'survey_keymap': kmap})
        except CorruptWindow as e:
            # scope-certificate vocabulary; machine IDs
            # (row status 'refused', refusal.name) unchanged
            print(f'SCOPE CERTIFICATE (window not scored): {e}',
                  file=sys.stderr)
            refused_rows.append({
                'id': e.wid, 'status': 'refused', 'suite': SUITE_VERSION,
                'refusal': {'name': 'CorruptWindow', 'reason': e.reason},
            })

    chunks = []
    for c, j in enumerate(range(0, len(valid), ns.chunk)):
        part = valid[j:j + ns.chunk]
        chunks.append((part, {'chunk_index': c, 'seed': ns.seed + c,
                              'size': len(part), 'base_seed': ns.seed,
                              'lockstep_note':
                                  'MH pilot + RQMC-IS advance all windows '
                                  'of the chunk in lockstep; reproduction '
                                  'requires this chunk composition + seed'},
                       ns.budget, ns.anchor_m_max))

    t0 = time.time()
    n_rows = n_q = n_tied = 0
    with open(out_path, 'a') as fo, open(queue_path, 'a') as fq:
        for r in refused_rows:
            fo.write(json.dumps(r, sort_keys=True, default=str) + '\n')
            n_rows += 1
        fo.flush(); os.fsync(fo.fileno())

        def emit(rows, queue):
            nonlocal n_rows, n_q, n_tied
            for r in rows:
                fo.write(json.dumps(r, sort_keys=True, default=str) + '\n')
                n_rows += 1
                if r.get('status') == 'tied':
                    n_tied += 1
            for q in queue:
                fq.write(json.dumps(q, sort_keys=True, default=str) + '\n')
                n_q += 1
            fo.flush(); os.fsync(fo.fileno())
            fq.flush(); os.fsync(fq.fileno())

        if ns.procs <= 1 or len(chunks) <= 1:
            for ch in chunks:
                emit(*_worker(ch))
        else:
            from concurrent.futures import ProcessPoolExecutor
            with ProcessPoolExecutor(max_workers=ns.procs) as ex:
                for rows, queue in ex.map(_worker, chunks):
                    emit(rows, queue)
    wall = time.time() - t0
    n_scanned = sum(len(c[0]) for c in chunks)

    try:
        # numba is OPTIONAL (the gm extra; never a hard dependency):
        # record its version when present, null when absent -- a
        # numba-less box must still get its MANIFEST.json.
        _numba_version = getattr(__import__('numba'), '__version__', None)
    except ImportError:
        _numba_version = None
    manifest = {
        'suite': SUITE_VERSION,
        'created_utc': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
        'source': src,
        'params': {'budget': ns.budget, 'base_seed': ns.seed,
                   'chunk': ns.chunk, 'procs': ns.procs,
                   'anchor_m_max': ns.anchor_m_max,
                   'chunk_seeds': [c[1]['seed'] for c in chunks]},
        # every reused part's sha is the PIN LAYER's (pin_sha256: the
        # resolved file hashed and held to its authority), never a raw re-read
        'reused_parts_sha256': {
            'certified_evidence/survey.py': _pin_sha256('r3_survey'),
            'certified_evidence/engine.py': _pin_sha256('r3_engine'),
            'certified_evidence/fastlik.py': _pin_sha256('r3_fastlik'),
            'calibration.json': calibration_reference()['sha256'],
            'decidability.py': _pin_sha256('r0_decidability'),
            'saturated.py': _pin_sha256('jill_saturated'),
            'scan.py': _sha256_file(os.path.abspath(__file__)),
        },
        'versions': {'numpy': np.__version__,
                     'scipy': __import__('scipy').__version__,
                     'numba': _numba_version,
                     'python': sys.version.split()[0]},
        'run': {'windows_requested': len(wins_in),
                'windows_already_done': len(done),
                'windows_scanned': n_scanned,
                'windows_tied': n_tied,
                'windows_refused': len(refused_rows),
                'rows_appended': n_rows,
                'anchors_queued': n_q,
                'wall_seconds': round(wall, 3),
                'windows_per_second': (round(n_scanned / wall, 4)
                                       if wall > 0 and n_scanned else None)},
        'outputs': {'scan_out_jsonl': out_path,
                    'scan_out_sha256': _sha256_file(out_path),
                    'anchors_queue_jsonl': queue_path,
                    'anchors_queue_sha256': _sha256_file(queue_path)},
        'register_notes': [
            L5_SENTENCE,
            'R0 census rows byte-match decidability.py standalone (gate b)',
            'ceiling rows reproduce saturated.py exactly, Fraction (gate c)',
            'no certified trees; no MSC claims from per-window products '
            '(binding fences)'],
    }
    json.dump(manifest, open(man_path, 'w'), indent=1, default=str)
    print(f'scan: {n_scanned} scored + {len(refused_rows)} refused '
          + (f'({n_tied} of the scored windows TIED: no winner named, status tied) ' if n_tied else '')
          + f'-> {out_path} ({wall:.1f}s'
          + (f', {n_scanned/wall:.2f} windows/s' if wall > 0 else '')
          + f'); anchors queued: {n_q}; manifest: {man_path}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
