"""Dataset container + canonical hashing + per-request statistics.

Kinds
-----
  sequences    named aligned rows (nucleotide ACGT/U or, for recoded input,
               whatever the recoder emitted).  Columns containing any
               non-ACGT symbol are DROPPED at counting time and reported.
  counts_raw   raw 4-taxon pattern counts, keys 'ACGT'-strings of length 4
               (sufficient for K2P/GTR-free exact work AND for JC).
  counts_fold  folded 15-class counts, keys 'xxxx'-style first-occurrence
               labels.  Sufficient ONLY for base-symmetric models (JC /
               Neyman-k); K2P and GTR requests on folded data are refused by
               the router (raw_available=False).

Canonical serialization (dataset_sha256)
----------------------------------------
The certificate field ``dataset_sha256`` is the SHA-256 of a canonical,
order-independent serialization:

  sequences:   b"phyloexact/rows/v1\n" + "\n".join(f"{name}\t{seq}") with the
               (name, seq) pairs sorted by name; sequences are the stored,
               normalized rows (whitespace removed, uppercased; U->T for the
               NUCLEOTIDE alphabet only), BEFORE any column dropping (so the
               hash covers exactly the data the user supplied, normalized).

Alphabet (sequences)
--------------------
A row set's alphabet is 'nucleotide' when every letter of every row, gaps
and whitespace apart, lies in the IUPAC nucleotide set (ACGTU + the
ambiguity codes NRYKMSWBDHV), else 'protein'; ``alphabet=`` on the
constructors declares it instead.  The ONE normalisation policy is keyed on
it: nucleotide rows are case-folded and U (RNA) is read as T; protein rows
are case-folded only -- U there is selenocysteine, never threonine -- and a
RECODED model (JC-SR4) recodes protein rows BEFORE any nucleotide reading
(a letter outside the scheme's twenty amino acids, U included, is missing
data and its column drops).
  counts_*:    b"phyloexact/counts/v1\n" + "\n".join(f"{label}\t{count}")
               over nonzero counts sorted by label (raw 'ACGT' labels or
               fold labels, as stored).

The taxa ORDER used for a given request is recorded separately in the
certificate (``taxa``); the hash is deliberately order-independent so the
same data always hashes the same way.
"""
import hashlib
import os
from collections import Counter, OrderedDict, namedtuple

from .fastaio import parse_fasta_records, decode_fasta_bytes, count_value   # noqa: F401  (count_value re-exported: the ONE count validator)  # noqa: F401  (the ONE FASTA parser; re-exported)

_ACGT = set("ACGT")
_FOLD_CHARS = "xyzw"

# quartet topology -> leaf permutation bringing it to cherry-first 12|34 form
TOPO_PERM = {"12|34": (0, 1, 2, 3), "13|24": (0, 2, 1, 3), "14|23": (0, 3, 1, 2)}

DatasetStats = namedtuple(
    "DatasetStats", ["n_taxa", "N", "m", "folded_available", "raw_available"])


def fold_label(pattern):
    """First-occurrence fold of a length-4 string/tuple -> 'xxyz'-style."""
    m, out = {}, []
    for c in pattern:
        if c not in m:
            m[c] = _FOLD_CHARS[len(m)]
        out.append(m[c])
    return "".join(out)


FOLD_LABELS = tuple(sorted({fold_label(f"{a}{b}{c}{d}")
                            for a in "ACGT" for b in "ACGT"
                            for c in "ACGT" for d in "ACGT"}))   # 15 classes
_COLLAPSED = ("xxxx", "xxyy")   # cherry-constant (aabb) classes under 12|34
_FOLD2ACGT = {"x": "A", "y": "G", "z": "C", "w": "T"}


# the IUPAC nucleotide letters (bases + ambiguity codes); a row set whose
# letters all lie here reads as a nucleotide alignment, any other letter
# (E, F, I, L, P, Q, J, O, Z, X, * ...) makes it a protein alignment
NUCLEOTIDE_LETTERS = frozenset("ACGTUNRYKMSWBDHV")
_GAP_LETTERS = frozenset("-.?~*")
ALPHABETS = ("nucleotide", "protein")

# the alphabet NAMES every door accepts (the Dataset doors and the hill doors
# alike: hill/ceiling.py restates this table for its stdlib-standalone module
# and gate V20 holds the two equal): the canonical name or an alias -> the
# canonical alphabet
ALPHABET_NAMES = {"nucleotide": "nucleotide", "dna": "nucleotide", "rna": "nucleotide", "acgt": "nucleotide",
                  "acgu": "nucleotide", "acgtu": "nucleotide",
                  "protein": "protein", "aa": "protein", "amino": "protein"}


def alphabet_name(alphabet):
    """A caller's alphabet= through the ONE name table: None (detect) passes;
    a canonical name or an alias (case-insensitive: 'nucleotide' / 'dna' /
    'rna' / 'ACGT' / 'ACGU'; 'protein' / 'aa' / 'amino') gives the canonical
    name; anything else is refused BY NAME."""
    if alphabet is None:
        return None
    if not isinstance(alphabet, str):
        raise ValueError(f"alphabet must be a name (one of {sorted(ALPHABET_NAMES)}) or None (detected); got {type(alphabet).__name__} {alphabet!r}")
    key = alphabet.strip().lower()
    if key not in ALPHABET_NAMES:
        raise ValueError(f"alphabet must be one of {ALPHABETS} (aliases {sorted(k for k in ALPHABET_NAMES if k not in ALPHABETS)}) or None (detected); got {alphabet!r}")
    return ALPHABET_NAMES[key]

_WS = str.maketrans("", "", " \t\r\n\v\f")


class AlphabetError(ValueError):
    """A dataset's alphabet does not fit the door it was handed to (a protein
    alignment where nucleotide site patterns are read, or the reverse)."""


PROTEIN_HAS_NO_NUCLEOTIDE_PATTERNS = (
    "this dataset's alphabet is 'protein' (a letter outside the IUPAC nucleotide set, or alphabet='protein' stated by the "
    "caller): its A, C, G, T letters are the amino acids Ala / Cys / Gly / Thr, not bases, so it HAS NO NUCLEOTIDE SITE "
    "PATTERNS and nothing nucleotide is computed on it -- use model='JC-SR4' (the four-state SR4 recoding of the amino acids: "
    "px.evidence / px.compare / px.decidability(model='JC-SR4') / px.recode_sr4), or, if the rows ARE nucleotides carrying a "
    "symbol outside the IUPAC set, declare it: Dataset.from_rows(rows, alphabet='nucleotide') / from_fasta(path, alphabet='nucleotide')")


def recode_sr4(data, taxa=None):
    """The public SR4 recoder: a PROTEIN alignment (a px.Dataset of protein
    sequences, or a {name: amino-acid sequence} mapping / (name, seq) list)
    recoded to the 4-state SR4 alphabet (AGNPST -> A, CHWY -> C, DEKQR -> G,
    FILMV -> T; any other letter -> '-') and returned as a NUCLEOTIDE
    px.Dataset -- exactly the rows every recoded-model door (model='JC-SR4')
    computes on.  Use it to run a door that serves no recoded label (the
    adequacy check, the model grade's saturated references) on the recoded
    rows under model='JC69', saying so yourself: the result is about the
    RECODED rows (their sha256 is the returned dataset's)."""
    from .lanes import r0 as l0
    if isinstance(data, Dataset):
        if data.kind != "sequences":
            raise AlphabetError("px.recode_sr4 needs protein SEQUENCE rows (a counts dataset has no residues to recode)")
        if data.alphabet != "protein":
            raise AlphabetError(f"px.recode_sr4 recodes PROTEIN rows; this dataset's alphabet is {data.alphabet!r} "
                                "(declare alphabet='protein' at construction if these are amino acids)")
        rows, order = data.rows, list(taxa) if taxa is not None else list(data.taxa)
    else:
        ds_p = Dataset.from_rows(data, taxa=taxa, alphabet="protein")
        rows, order = ds_p.rows, list(ds_p.taxa)
    return Dataset.from_rows(l0.recode_rows({k: rows[k] for k in order}, "SR4"), taxa=order, alphabet="nucleotide")


def alphabet_gate(ds, model=None, door="this door"):
    """The ONE alphabet law every public door passes through BEFORE it touches
    rows (px.evidence, px.compare, px.compare_models, px.decidability,
    px.check_adequacy, px.grade_model, px.pail_*, the large-scale rung's
    rows doors): returns (ds_run, note) -- the dataset the door computes on
    and the recoding disclosure -- or raises AlphabetError BY NAME.
      * a RECODED model (JC-SR4: ModelSpec.recode == 'SR4') needs PROTEIN
        rows: a protein dataset is SR4-recoded FIRST (before any site count,
        R0 statement or route) into a nucleotide dataset whose sha the
        certificate records; a nucleotide dataset is refused by name (its
        bases would be read as Ala / Cys / Gly / Thr);
      * every other model -- and a door with NO model (the R0 statement
        'under any leaf-exchangeable nucleotide model', a nucleotide pattern
        counter) -- needs NUCLEOTIDE rows: a protein dataset is refused by
        name (its accidental all-A/C/G/T columns are amino acids, never site
        patterns); counts datasets are nucleotide quartets by construction.
    ``model`` is a ModelSpec, a model string, or None."""
    spec = model
    if isinstance(model, str):
        from .router import parse_model
        spec = parse_model(model)
    recode = getattr(spec, "recode", None) if spec is not None else None
    name = getattr(spec, "name", None) if spec is not None else None
    alpha = getattr(ds, "alphabet", None) or "nucleotide"
    if recode == "SR4":
        if ds.kind != "sequences":
            raise AlphabetError(f"{name} needs amino-acid sequence rows (a count dataset carries nucleotide patterns, nothing to recode)")
        if alpha != "protein":
            raise AlphabetError(f"{name} needs amino-acid sequence rows: these rows read as a NUCLEOTIDE alignment (every letter lies "
                                "in the IUPAC nucleotide set) -- refused by name rather than recoded as if the bases were the amino "
                                "acids Ala / Cys / Gly / Thr; if they ARE protein sequences, declare it: Dataset.from_rows(rows, "
                                "alphabet='protein') / Dataset.from_fasta(path, alphabet='protein')")
        from .lanes import r0 as l0
        ds_run = Dataset.from_rows(l0.recode_rows(ds.rows, "SR4"), taxa=ds.taxa, alphabet="nucleotide")
        note = f"SR4-recoded on entry (AGNPST|CHWY|DEKQR|FILMV -> ACGT); recoded dataset sha256={ds_run.sha256}"
        return ds_run, note
    if alpha == "protein":
        who = f"model {name!r} reads NUCLEOTIDE rows" if name else f"{door} reads NUCLEOTIDE site patterns"
        raise AlphabetError(f"{who}; {PROTEIN_HAS_NO_NUCLEOTIDE_PATTERNS}")
    return ds, None


class MissingTaxaError(ValueError, KeyError):
    """taxa= names a record the rows do not carry (a ValueError like every
    other entry refusal; a KeyError too, for callers written against the
    earlier class)."""

    def __str__(self):
        return str(self.args[0]) if self.args else ""


def detect_alphabet(seqs):
    """'nucleotide' iff every letter (gaps and whitespace apart) of every row
    is an IUPAC nucleotide letter, else 'protein'."""
    letters = set()
    for s in seqs:
        letters |= set(_row_text(s).translate(_WS).upper())
    letters -= _GAP_LETTERS
    return "nucleotide" if letters <= NUCLEOTIDE_LETTERS else "protein"


def _row_text(s):
    """A row as TEXT: a str as given; bytes / bytearray (a binary read, a
    numpy 'S' array element) DECODED as ASCII -- never their repr (b'ACGT'
    once became the seven-character row "B'ACGT'"); anything else refused
    by name."""
    if isinstance(s, str):
        return s
    if isinstance(s, (bytes, bytearray, memoryview)):
        try:
            return bytes(s).decode("ascii")
        except UnicodeDecodeError:
            raise ValueError("a sequence row given as bytes must be ASCII text (decode it, or pass a str)") from None
    raise ValueError(f"a sequence row must be a str (or ASCII bytes); got {type(s).__name__}")


def _norm_seq(s, alphabet="nucleotide"):
    """The ONE normalisation policy, keyed on the alphabet: whitespace
    (spaces, tabs) removed, case folded; U read as T for NUCLEOTIDE rows
    only (RNA); never for protein rows (U is selenocysteine there).  A row
    handed as bytes is its ASCII text (_row_text)."""
    t = _row_text(s).translate(_WS).upper()
    return t.replace("U", "T") if alphabet == "nucleotide" else t


def dataset_from_mapping(items, taxa=None, alphabet=None, door="dataset="):
    """The ONE reading of a caller's MAPPING: a COUNTS table when the shared
    count validator (fastaio.count_value) admits every (key, value) -- ints,
    integral floats, the decimal-integer strings of a CSV reader -- else a
    {taxon: sequence} ROWS mapping when every value is a sequence string (or
    ASCII bytes); an EMPTY mapping a ValueError (no data: neither a row nor
    a count to read); anything else a TypeError naming both forms.  ``taxa``
    names / selects the taxa (the counts quartet's names; the rows selected
    and ordered BEFORE the equal-length law, as Dataset.from_rows(taxa=));
    ``alphabet`` the rows' reading (None: detected).  Used by
    verify_certificate(dataset=) and px.check_adequacy(data=) alike."""
    items = dict(items)
    if not items:
        raise ValueError(f"{door} is an empty mapping: no rows and no counts to read (a counts table needs at least one "
                         "site-pattern count, a rows mapping one sequence per taxon)")
    try:
        for k_, v_ in items.items():
            count_value(k_, v_)
        is_counts = True
    except ValueError:
        is_counts = False
    if is_counts:
        return Dataset.from_counts(items, taxa=taxa)
    if all(isinstance(v_, (str, bytes, bytearray)) for v_ in items.values()):
        return Dataset.from_rows(items, taxa=taxa, alphabet=alphabet)
    raise TypeError(f"{door} mapping is neither a counts table (every value a non-negative integer count, the decimal-integer "
                    "strings of a CSV reader included) nor a {taxon: sequence} mapping (every value a sequence string)")



# the ONE pattern-key normaliser lives beside the ONE count validator in the
# stdlib-only fastaio module (the hill ceiling loads it without the package):
# re-exported here for Dataset.from_counts
from .fastaio import merge_count_keys, FOLD_LABELS_15 as _FOLD_LABELS_15   # noqa: E402,F401
assert tuple(_FOLD_LABELS_15) == tuple(FOLD_LABELS), "fastaio's fold-label set must equal dataset.FOLD_LABELS"


class Dataset:
    """Immutable container; construct via the ``from_*`` classmethods."""

    def __init__(self, kind, rows=None, counts=None, taxa=None, alphabet=None):
        self.kind = kind
        self.rows = rows              # OrderedDict name -> normalized seq
        self.counts = counts          # dict label -> int (raw or fold keys)
        self.taxa = list(taxa) if taxa else (list(rows) if rows else None)
        # 'nucleotide' | 'protein' for sequence rows (detect_alphabet or the
        # caller's declaration); count datasets are nucleotide quartets
        self.alphabet = alphabet if alphabet else ("nucleotide" if kind != "sequences" else detect_alphabet(rows.values()))

    # ---------------- constructors ----------------

    @classmethod
    def from_rows(cls, rows, taxa=None, alphabet=None):
        """rows: mapping name -> sequence, or iterable of (name, seq).
        Duplicate taxon names raise (silent overwriting would certify data
        the caller did not knowingly supply).  ``alphabet``: 'nucleotide' |
        'protein' | None (detected: detect_alphabet); the normalisation is
        keyed on it (_norm_seq).  ``taxa`` selects and orders the rows; the
        equal-length law applies to the rows selected; a name the rows do
        not carry is a MissingTaxaError (a ValueError) by name."""
        items = list(rows.items()) if hasattr(rows, "items") else list(rows)
        names = [str(n) for n, _ in items]
        dups = sorted({n for n in names if names.count(n) > 1})
        if dups:
            raise ValueError(f"duplicate taxon name(s): {dups}")
        alphabet = alphabet_name(alphabet)
        raw = OrderedDict((str(n), s) for n, s in items)
        # taxa= is an ORDERED sequence (bound.ordered_names: list / tuple /
        # numpy array / dict keys; a set is refused BY NAME -- its order is the
        # interpreter's hash order, so the split key would name another tree)
        from .bound import ordered_names as _ordered_names
        taxa = _ordered_names(taxa, "taxa")
        if taxa is not None:
            taxa = [str(t) for t in taxa]
            missing = [t for t in taxa if t not in raw]
            if missing:
                raise MissingTaxaError(f"taxa not present: {missing} (records: {list(raw)[:12]})")
            if len(set(taxa)) != len(taxa):
                raise ValueError(f"taxa= names a taxon twice: {taxa}")
            raw = OrderedDict((t, raw[t]) for t in taxa)
        alpha = alphabet or detect_alphabet(raw.values())
        clean = OrderedDict((n, _norm_seq(s, alpha)) for n, s in raw.items())
        if len(clean) < 2:
            raise ValueError("need at least 2 sequences")
        lens = {n: len(s) for n, s in clean.items()}
        if len(set(lens.values())) != 1:
            first = next(iter(lens.values()))
            bad = [(n, L) for n, L in lens.items() if L != first]
            raise ValueError(f"unequal sequence lengths: {next(iter(lens))} has {first}, "
                             + ", ".join(f"{n} has {L}" for n, L in bad[:4]))
        return cls("sequences", rows=clean, alphabet=alpha)

    @classmethod
    def from_fasta(cls, path, taxa=None, alphabet=None):
        """Duplicate record names raise (see parse_fasta_records).  The file
        is read ONCE and parsed from those bytes (from_fasta_text); a UTF-8
        byte-order mark is a mark, not text (decode_fasta_bytes)."""
        with open(path, "rb") as fh:
            data = fh.read()
        return cls.from_fasta_text(decode_fasta_bytes(data), taxa=taxa, source=str(path), alphabet=alphabet)

    @classmethod
    def from_fasta_text(cls, text, taxa=None, source="<text>", alphabet=None):
        """FASTA records parsed from TEXT already held by the caller (the pin
        layer hands the sha-verified bytes: the rows parsed are the bytes
        that were hashed, never a second read of the path), through the ONE
        parser (parse_fasta_records: the BOM, a bare '>', text before the
        first header, a duplicate record name refused by name); unequal
        lengths, the alphabet and taxa= are from_rows' laws."""
        return cls.from_rows(parse_fasta_records(text, source), taxa=taxa, alphabet=alphabet)

    @classmethod
    def from_counts(cls, counts, taxa=None):
        """counts: dict.  Keys either raw 4-letter nucleotide patterns
        (ACGT, case-folded, U read as T) or 15-class fold labels ('xxxy'
        style, either case).  Values non-negative INTEGERS (an int, an
        integral float / Fraction, or a decimal-integer string as a CSV
        reader yields; a fractional or negative count is refused by name,
        never truncated -- dataset.count_value, the one validator).  taxa=
        naming a taxon twice is refused by name.  Keys that are the SAME pattern after the
        normalisation ('aaaa' and 'AAAA', 'AAAU' and 'AAAT') are one pattern
        and their counts ADD -- a later key never replaces an earlier one."""
        kind, items = merge_count_keys(counts)
        if kind == "generic":
            raise ValueError("count keys must be raw ACGT quadruples or fold labels; "
                             f"got {sorted(items)[:5]}...")
        from .bound import ordered_names as _ordered_names
        taxa = _ordered_names(taxa, "taxa")            # an ordered sequence or None (a numpy array read as a list; a set refused by name)
        taxa = [str(t) for t in taxa] if taxa is not None else ["t1", "t2", "t3", "t4"]
        if len(taxa) != 4:
            raise ValueError("count datasets are quartets (4 taxa)")
        if len(set(taxa)) != 4:
            # the same law from_rows applies: one organism cannot sit on both
            # sides of a split, and an R0 statement over a taxon named twice
            # is not one the verifier can hold to the data
            raise ValueError(f"taxa= names a taxon twice: {taxa}")
        return cls(kind, counts=dict(items), taxa=taxa)

    # ---------------- views ----------------

    @property
    def n_taxa(self):
        return len(self.taxa)

    @property
    def L(self):
        """Alignment length (columns) of a sequences dataset; N for counts."""
        if self.kind == "sequences":
            return len(next(iter(self.rows.values())))
        return sum(self.counts.values())

    @property
    def N(self):
        """Usable NUCLEOTIDE sites: all-ACGT columns (sequences) or total
        counts.  A protein dataset has no nucleotide sites of its own (its
        usable-site count is the SR4-recoded dataset's): 0 here, its length
        in L."""
        if self.kind == "sequences":
            if self.alphabet == "protein":
                return 0
            return sum(1 for col in zip(*self.rows.values())
                       if set(col) <= _ACGT)
        return sum(self.counts.values())

    @property
    def dropped(self):
        if self.kind != "sequences":
            return 0
        return len(next(iter(self.rows.values()))) - self.N

    @property
    def raw_available(self):
        return self.kind in ("sequences", "counts_raw")

    def _nucleotide_patterns_or_refuse(self, what):
        """The backstop of the alphabet law (alphabet_gate is the door-level
        choke point): a PROTEIN dataset yields no nucleotide site patterns
        through any accessor an engine reads them by."""
        if self.kind == "sequences" and self.alphabet == "protein":
            raise AlphabetError(f"{what}: {PROTEIN_HAS_NO_NUCLEOTIDE_PATTERNS}")

    def rows_list(self, perm=None):
        """Sequences as a list in taxa order (optionally permuted): the rows
        AS STORED, under either alphabet (a protein dataset's residues as they
        are, U kept).  The nucleotide site-pattern accessors below
        (raw_pattern_counts / fold_counts / m_mixed / stats) refuse a protein
        dataset by name (the alphabet law's backstop); every engine door runs
        alphabet_gate before it reads rows."""
        if self.kind != "sequences":
            raise ValueError("rows_list() needs a sequences dataset")
        seqs = [self.rows[t] for t in self.taxa]
        if perm is not None:
            seqs = [seqs[i] for i in perm]
        return seqs

    def raw_pattern_counts(self, perm=(0, 1, 2, 3)):
        """Quartet raw pattern counts (usable columns only), leaf-permuted."""
        if self.n_taxa != 4:
            raise ValueError("raw_pattern_counts() is quartet-only")
        self._nucleotide_patterns_or_refuse("raw_pattern_counts() (nucleotide site patterns)")
        if self.kind == "counts_fold":
            raise ValueError("raw patterns unavailable for folded counts")
        if self.kind == "counts_raw":
            out = Counter()
            for pat, n in self.counts.items():
                out["".join(pat[i] for i in perm)] += n
            return dict(out)
        out = Counter()
        for col in zip(*self.rows.values()):
            if set(col) <= _ACGT:
                out["".join(col[i] for i in perm)] += 1
        return dict(out)

    def fold_counts(self, perm=(0, 1, 2, 3)):
        """Quartet 15-class fold counts, leaf-permuted."""
        if self.n_taxa != 4:
            raise ValueError("fold_counts() is quartet-only")
        if self.kind == "counts_fold":
            out = Counter()
            for lab, n in self.counts.items():
                out[fold_label(lab[i] for i in perm)] += n
            return dict(out)
        out = Counter()
        for pat, n in self.raw_pattern_counts(perm).items():
            out[fold_label(pat)] += n
        return dict(out)

    def synth_raw_from_fold(self, perm=(0, 1, 2, 3)):
        """Representative raw patterns for folded counts (x->A y->G z->C
        w->T).  Valid for base-symmetric (JC/Neyman) evaluation ONLY: any
        raw lift with the right fold gives the same JC value."""
        return {"".join(_FOLD2ACGT[c] for c in lab): n
                for lab, n in self.fold_counts(perm).items()}

    def m_mixed(self, perm=(0, 1, 2, 3)):
        """m = number of sites NOT cherry-constant (fold label not in
        {xxxx, xxyy}) after the topology permutation.  This is the 'm' of
        dataset_stats: the mixed-cone size driver for the exact engines and
        the GPU-envelope coordinate for large-m JC."""
        fc = self.fold_counts(perm)
        return self.N - sum(fc.get(k, 0) for k in _COLLAPSED)

    def stats(self, topology="12|34"):
        """DatasetStats for a request: (n_taxa, N, m, folded/raw available).
        m is quartet+topology specific; None otherwise."""
        m = None
        if self.n_taxa == 4 and topology in TOPO_PERM:
            m = self.m_mixed(TOPO_PERM[topology])
        return DatasetStats(n_taxa=self.n_taxa, N=self.N, m=m,
                            folded_available=True,
                            raw_available=self.raw_available)

    # ---------------- canonical hash ----------------

    @property
    def sha256(self):
        """The dataset's identity (SPEC 'The dataset hash'): SHA-256 over the
        header line 'phyloexact/rows/v1', then -- for a PROTEIN-alphabet
        sequences dataset only -- the line 'alphabet<TAB>protein' (the same
        bytes read as amino acids are another dataset: no nucleotide site,
        another N; the reading enters the identity), then the sorted
        'name<TAB>normalised row' lines; a counts dataset hashes
        'phyloexact/counts/v1' and its sorted 'key<TAB>count' lines.  A
        NUCLEOTIDE dataset's input carries no alphabet line, so every
        nucleotide certificate ever issued keeps its sha; sha256_untagged is
        the input without the line under either alphabet (the form an earlier
        producer wrote for protein rows too)."""
        return self._sha256(tag_protein=True)

    @property
    def sha256_untagged(self):
        """The identity WITHOUT the alphabet line under either alphabet: the
        form an earlier producer (whose certificates carry no dataset.alphabet
        field) wrote; equal to sha256 for every nucleotide dataset."""
        return self._sha256(tag_protein=False)

    def _sha256(self, tag_protein):
        if self.kind == "sequences":
            body = "\n".join(f"{n}\t{s}" for n, s in sorted(self.rows.items()))
            head = "phyloexact/rows/v1\n" + ("alphabet\tprotein\n" if (tag_protein and self.alphabet == "protein") else "")
            blob = head + body
        else:
            body = "\n".join(f"{k}\t{v}" for k, v in sorted(self.counts.items()))
            blob = "phyloexact/counts/v1\n" + body
        return hashlib.sha256(blob.encode()).hexdigest()

    def __repr__(self):
        if self.kind == "sequences":
            if self.alphabet == "protein":
                return f"Dataset(sequences, protein, n_taxa={self.n_taxa}, L={self.L} columns)"
            return (f"Dataset(sequences, n_taxa={self.n_taxa}, N={self.N}, "
                    f"dropped={self.dropped})")
        return f"Dataset({self.kind}, taxa={self.taxa}, N={self.N})"


def file_sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def newick_for_topology(topology, taxa):
    """The UNROOTED Newick (a trifurcating top node: exactly 2n-3 branches,
    the edges an evidence integrates) of a CANONICAL topology key over the
    taxa names: a quartet key '12|34' -> '((t1,t2),t3,t4);', a quintet key
    'ab|cd|m' -> '((ta,tb),(tc,td),tm);', and the canonical Newick the front
    door writes for six or more taxa (lanes.r0_general.canonical_newick: hung
    from the first taxon's neighbour, unrooted) returned unchanged.  Any
    other label is a ValueError by name -- the front door
    (evidence.canonical_topology) has already refused it."""
    s = str(topology)
    if "(" in s:
        return s
    if s in TOPO_PERM:
        if len(taxa) != 4:
            raise ValueError(f"quartet topology key {s!r} needs exactly four taxa (got {len(taxa)})")
        p = TOPO_PERM[s]
        t = [taxa[i] for i in p]
        return f"(({t[0]},{t[1]}),{t[2]},{t[3]});"
    if len(taxa) == 5 and s.count("|") == 2:
        a, b, m = s.split("|")
        if len(a) == len(b) == 2 and len(m) == 1 and sorted(a + b + m) == list("12345"):
            i = [int(c) - 1 for c in a + b + m]
            return f"(({taxa[i[0]]},{taxa[i[1]]}),({taxa[i[2]]},{taxa[i[3]]}),{taxa[i[4]]});"
    raise ValueError(f"unknown topology {s!r} for {len(taxa)} taxa (a quartet key, a quintet key 'ab|cd|m' or a "
                     "canonical Newick over the taxa is expected)")
