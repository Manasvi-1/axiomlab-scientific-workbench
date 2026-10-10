"""HILL H2 — exact rational sup ceiling for ANY alignment, any taxa count.

Scale target: T ~ 10^3-10^4 taxa, N ~ 10^5-10^6 sites.  One O(N*T) column-
hash pass over site patterns; patterns are dict-hashed (never enumerated:
4^T is untouchable and untouched).  Fraction end-to-end; sympy.nsimplify is
BANNED on this path (no sympy import anywhere in this module).

Mathematics (identical to the pinned saturated.py, re-implemented
for scale; gate V20 checks the identities):

    THE theorem-grade nonparametric ceiling over site-pattern counts
    n = (n_1..n_K), N = sum n_k:

        Z_M  <=  sup_{p in simplex} prod_k p_k^{n_k}  =  prod_k (n_k/N)^{n_k}

    an EXACT positive rational  prod n_k^{n_k} / N^N,  valid for EVERY model
    whose per-site likelihoods are draws of ONE distribution over the
    pattern space (i.i.d. sites), and EVERY prior (evidence = prior-average
    of L(p) <= sup L).  Likelihood convention: ordered-data product over
    sites, NO multinomial coefficient (common footing with every phylo
    evidence in this program, and with IQ-TREE/RAxML/PAUP*/MrBayes site
    log-likelihoods).  The ln of this ceiling is Goldman's (1993, J. Mol.
    Evol. 36:182) unconstrained log-likelihood, which IQ-TREE reports
    under that name.

Missing-data conventions (DECLARED; the choice changes the ceiling)
--------------------------------------------------------------------
  * missing='drop'      (complete-column deletion): only columns where ALL
    taxa are in the declared alphabet (default ACGT, U->T) enter; the rest
    are dropped and counted.  This is the package's J3-meter convention.
  * missing='stratify'  (gap-mask stratification): sites are partitioned by
    their MISSINGNESS MASK (the subset of taxa whose character is outside
    the alphabet).  Within a stratum the pattern is the column restricted
    to the non-missing taxa.  The ceiling FACTORIZES over strata:

        Z_sup = prod_strata s  prod_k (n_{s,k}/N_s)^{n_{s,k}}

    CONVENTION + THEOREM STATUS: this is an upper bound for every model
    that (a) treats sites as independent, and (b) scores a gappy site by
    the MARGINAL probability of the observed (non-missing) characters —
    i.e. sums/integrates out the missing taxa, so that for a fixed mask the
    per-site probabilities form ONE sub-distribution over the restricted
    pattern space (sum over restricted patterns <= 1).  That is the
    standard missing-data treatment in IQ-TREE, RAxML, PAUP*, MrBayes,
    BEAST, physher.  Each stratum is then bounded by its own sup, and the
    product over strata bounds the product likelihood.  NOTE the direction:
    the stratified ceiling is LOOSER (larger) than pooling all masked
    patterns into one simplex; the pooled version would NOT be a valid
    bound (per-mask distributions each sum to 1, so the union sums to
    #strata > 1).  We ship the valid one.
  * missing='strict'    : raise on any out-of-alphabet character.

Per-partition mode: the user declares a site partition (e.g. codon
positions, loci).  The ceiling factorizes the same way:

        Z_sup = prod_parts P  prod_k (n_{P,k}/N_P)^{n_{P,k}}

valid for every model that is i.i.d. WITHIN each part (per-part parameters
free and unlinked or linked — either way bounded).  A partition ceiling is
always >= the unpartitioned ceiling of the pooled counts is FALSE in
general — it is >= because splitting can only refine; declared explicitly
in the certificate.  Gap-mask stratification composes with partitions
(strata are computed within each part).

Two-integer ceiling (audit mode; LEMMA_TWO_INTEGER.md):
    From (N, K) ALONE — no data needed:
        log Z_sup = max over compositions (n_1..n_K > 0, sum = N) of
                    sum n_k ln(n_k/N)
                  = (N-K+1) ln(N-K+1) - N ln N          [TIGHT form]
                 <= (N-K+1) ln((N-K+1)/N)               [simple form]
    maximizer (N-K+1, 1, ..., 1); proof + exact brute force in
    LEMMA_TWO_INTEGER.md, verified by gate V20.

Register: ceilings here are 'R1-saturated-sup' (exact rational; the float
logZ fields are VIEWS).  Certificates carry the declared convention block.

INT-CAP DISCIPLINE: certificates at large scale (T=2000, N=100000 =>
N^N ~ 5e5-digit denominators serialized via str) require CPython's
4300-digit int<->str cap raised.  This module raises the cap at its own
top, unconditionally of import order — never rely on another import's
side effect for it.  RECEIPT: gate V20 loads THIS file standalone by
path in a fresh subprocess (phyloexact never imported) and serializes a
>4300-digit ceiling certificate.
"""
import hashlib
import sys
import time
from fractions import Fraction
from math import log

# the explicit cap (GATE-ORDERING FOOTGUN fix, header above; same guard
# style as phyloexact/certs.py so a larger already-set cap is never lowered)
if hasattr(sys, "set_int_max_str_digits") and \
        sys.get_int_max_str_digits() < 2_000_000:
    sys.set_int_max_str_digits(2_000_000)

MODULE_VERSION = "hill-h2-ceiling/v1.0"
DNA = b"ACGT"
NUCLEOTIDE_LETTERS = frozenset(b"ACGTUNRYKMSWBDHV")   # the IUPAC nucleotide letters (dataset.NUCLEOTIDE_LETTERS, restated: no import here)


def _is_nucleotide_alphabet(alphabet):
    """True iff every declared state is an IUPAC nucleotide letter: only then
    is U read as T (alphabet law; a protein alphabet keeps selenocysteine)."""
    return bool(alphabet) and frozenset(bytes(alphabet).upper()) <= NUCLEOTIDE_LETTERS


NO_USABLE_SITE_REFUSAL = ("refused by name: no usable site, so no ceiling is certified (an empty-product Z = 1 is never "
                          "emitted)")


def normalize_alphabet(alphabet):
    """The ONE alphabet gate of the hill doors: ``alphabet`` is either one of
    the package's alphabet NAMES as a string ('nucleotide' / 'dna' / 'rna':
    the four bases; 'protein' / 'aa': the twenty amino-acid letters -- the
    Dataset door's names mean the same states here; an unknown name refused
    by name) or an explicit state SET as bytes (b'ACGT'), a set, a list or a
    tuple of letters (anything else refused by name), upper-cased (a
    lower-case declaration names the same states), non-empty; under a
    NUCLEOTIDE alphabet (every letter an IUPAC nucleotide letter) uracil and
    thymine are ONE state -- the rows' U is read as T (_pack_rows) AND a
    declared U is admitted as T -- so b'ACGU', b'ACGT', b'ACGTU', b'acgu'
    all declare the same four states and count the same columns.  Returns (alphabet bytes as used, {'declared',
    'nucleotide', 'U_folded_to_T'}) -- the convention block states what was
    done, from the decision actually taken."""
    named = None
    if isinstance(alphabet, str):
        # a str is one of the package's alphabet NAMES (the Dataset door's
        # vocabulary: 'nucleotide' / 'dna' / 'rna' / 'acgt' -> the four bases,
        # U read as T; 'protein' / 'aa' -> the twenty amino-acid letters), never a
        # set of letters spelled as a word -- an explicit state set is bytes
        # (b'ACGT'), a set, a list or a tuple of one-letter strings; an
        # unknown name is refused by name
        key = alphabet.strip().lower()
        if key in ALPHABET_NAMES:
            named = alphabet.strip()
            alphabet = ALPHABET_NAMES[key]
        else:
            raise ValueError(f"alphabet {alphabet!r} refused by name: a string names an alphabet -- one of "
                             f"{sorted(ALPHABET_NAMES)} (the Dataset door's names: 'nucleotide' reads U as T, 'protein' the "
                             "twenty amino-acid letters); an explicit state SET is spelled as bytes (b'ACGT'), a set, a list "
                             "or a tuple of letters")
    if isinstance(alphabet, (set, frozenset, list, tuple)):
        try:
            alphabet = "".join(sorted(str(x) for x in alphabet)).encode("ascii")
        except UnicodeEncodeError:
            raise ValueError(f"alphabet {alphabet!r} refused by name: the declared states must be ASCII letters") from None
    if isinstance(alphabet, (bytearray, memoryview)):
        alphabet = bytes(alphabet)
    if not isinstance(alphabet, bytes) or not alphabet:
        raise ValueError(f"alphabet {alphabet!r} refused by name: pass an alphabet NAME ('nucleotide' / 'protein') or the admissible states as bytes (b'ACGT'), a set, a list or a tuple")
    declared = (f"{named} (the name: states {alphabet.decode('ascii', 'replace')})" if named else alphabet.decode("ascii", "replace"))
    up = alphabet.upper()
    if not up.isalpha():
        raise ValueError(f"alphabet {declared!r} refused by name: every declared state must be a letter")
    nucleotide = _is_nucleotide_alphabet(up)
    if nucleotide:
        # U and T are the same state: the rows' U is read as T, so a declared
        # U admits T (and a declared T admits the rows' U)
        states = bytes(sorted(set(up.replace(b"U", b"T"))))
    else:
        states = bytes(sorted(set(up)))
    return states, {"declared": declared, "alphabet": states.decode(), "nucleotide": bool(nucleotide),
                    "U_folded_to_T": bool(nucleotide),
                    "alphabet_rule": ("nucleotide alphabet: U and T one state (the rows' U read as T, a declared U admits T); "
                                      "upper-cased" if nucleotide else
                                      "non-nucleotide alphabet: U kept as declared (selenocysteine under a protein alphabet); upper-cased")}
MISSING_MODES = ("drop", "stratify", "strict")
KEY_MODES = ("pattern", "digest")
# the package's alphabet NAMES -> the state set they declare at the hill doors
# (dataset.ALPHABETS restated for this stdlib-standalone module: 'nucleotide'
# the four bases with U read as T; 'protein' the twenty amino-acid letters)
PROTEIN_STATES = b"ACDEFGHIKLMNPQRSTVWY"
ALPHABET_NAMES = {"nucleotide": DNA, "dna": DNA, "rna": DNA, "acgt": DNA, "acgu": DNA, "acgtu": DNA,
                  "protein": PROTEIN_STATES, "aa": PROTEIN_STATES, "amino": PROTEIN_STATES}
# ('acgt' / 'acgu' / 'acgtu' name the nucleotide alphabet as well: the four
# bases spelled out are the one word that IS its own state set, so the
# earlier releases' alphabet='ACGT' keeps its meaning)


# ------------------------------------------------------------- exact views

def rising(a, m):
    """Rising factorial a(a+1)...(a+m-1) as an exact int (a int, m>=0)."""
    r = 1
    for j in range(m):
        r *= a + j
    return r


def log_int(n):
    """log of an arbitrarily large positive int, overflow-safe.
    Byte-identical to jill/saturated/saturated.py (gate (a) depends on it)."""
    if n <= 0:
        raise ValueError("log_int needs a positive integer")
    b = n.bit_length()
    if b <= 900:
        return log(n)
    s = b - 900
    return log(n >> s) + s * log(2.0)


def log_fraction(fr):
    """Float VIEW of log of a positive Fraction, overflow-safe."""
    return log_int(fr.numerator) - log_int(fr.denominator)


def counts_sha256(counts):
    """Canonical dataset hash, byte-identical to phyloexact's Dataset.sha256
    for count datasets (spec: dataset.py 'phyloexact/counts/v1')."""
    body = "\n".join(f"{k}\t{v}" for k, v in sorted(counts.items()) if v)
    return hashlib.sha256(("phyloexact/counts/v1\n" + body).encode()).hexdigest()


# ------------------------------------- the O(N*T) column-hash pattern pass

def _pack_rows(seqs, order, rna_as_dna=True):
    """-> (big row-major bytes, T, N).  seqs: name -> str/bytes.  U is read
    as T only when ``rna_as_dna`` (the declared alphabet is the DNA one):
    under a protein alphabet U is selenocysteine and is kept, so the
    declared missing-data convention decides its column (alphabet law).
    Duplicate names in `order` are refused BY NAME (scope certificate):
    a name -> sequence mapping cannot represent two rows sharing a name,
    so proceeding would silently substitute one row for the other."""
    order = list(order) if order is not None else []
    if not order:
        raise ValueError("order= must name at least one row of seqs (an empty / missing order has no alignment to count)")
    if len(set(order)) != len(order):
        dups = sorted({n for n in order if order.count(n) > 1})
        raise ValueError(
            f"duplicate taxon name(s) {dups}: a mapping cannot carry two "
            "rows with one name — the alignment would be silently "
            "corrupted; refusing (rename the taxa or drop the duplicates)")
    absent = [n for n in order if n not in seqs] if hasattr(seqs, "keys") else []
    if absent:
        raise ValueError(f"order= names row(s) {absent[:6]} that seqs does not carry (rows present: {list(seqs)[:12]})")
    rows = []
    N = None
    for name in order:
        s = seqs[name]
        b = s.encode() if isinstance(s, str) else bytes(s)
        b = b.upper()
        if rna_as_dna:
            b = b.replace(b"U", b"T")          # uracil read as T: a NUCLEOTIDE rule only (alphabet law)
        if N is None:
            N = len(b)
        elif len(b) != N:
            raise ValueError(f"ragged alignment: {name} has {len(b)} != {N}")
        rows.append(b)
    return b"".join(rows), len(rows), N


def pattern_counts(seqs, order, alphabet=DNA, missing="drop",
                   key_mode="pattern"):
    """One O(N*T) pass -> site-pattern counts, hash-keyed (never 4^T).

    seqs      : mapping taxon -> sequence (str or bytes), equal lengths.
    order     : taxon order defining the pattern string.
    alphabet  : bytes (or str) of admissible states (default ACGT), through
                the ONE gate normalize_alphabet: upper-cased; under a
                NUCLEOTIDE alphabet (every letter an IUPAC nucleotide letter)
                U and T are one state -- the rows' U is read as T and a
                declared U admits T, so b'ACGU' / b'ACGT' / b'ACGTU' / 'acgu'
                count the same columns; under a protein alphabet U is
                selenocysteine, kept as U, and the declared missing-data
                convention decides its column (alphabet law).  The
                convention block records the declared alphabet, the states
                used and whether U was folded, from the decision taken.
    missing   : 'drop' | 'stratify' | 'strict'  (module docstring).
    key_mode  : 'pattern' (default) — dict keyed on the exact column bytes:
                collision-free by construction (Python dict equality).
                'digest' — keyed on sha256(column)[:16]; O(1)-size keys for
                extreme T*K; collision probability < 2^-64 per pair, and the
                certificate is register-annotated with the digest convention
                (counts are what the ceiling needs; labels are lost).

    Columns are extracted as strided slices data[j::N] of the row-major
    byte block — C-speed transposition, no Python-level T-loop per column.

    Returns dict:
      strata: {mask_key: {'n_taxa_present', 'counts': {pattern: count},
               'N': stratum size}}   (single stratum '' when missing='drop')
      dropped_columns, N_total, N_used, T, convention block.
    """
    if missing not in MISSING_MODES:
        raise ValueError(f"missing must be one of {MISSING_MODES}")
    if key_mode not in KEY_MODES:
        raise ValueError(f"key_mode must be one of {KEY_MODES}; got {key_mode!r}")
    t0 = time.time()
    alphabet, alpha_conv = normalize_alphabet(alphabet)      # the ONE alphabet gate (U == T under a nucleotide alphabet)
    data, T, N = _pack_rows(seqs, order, rna_as_dna=alpha_conv["nucleotide"])
    ok = bytearray(256)
    for c in alphabet:
        ok[c] = 1
    ok = bytes(ok)

    strata = {}
    dropped = 0
    all_key = ""  # the no-missing stratum
    for j in range(N):
        col = data[j::N]
        clean = not col.translate(None, delete=alphabet)
        if clean:
            skey, pat = all_key, col
        elif missing == "strict":
            raise ValueError(f"column {j}: character outside alphabet "
                             f"(missing='strict')")
        elif missing == "drop":
            dropped += 1
            continue
        else:  # stratify: mask = indices of missing taxa
            mask = tuple(i for i, c in enumerate(col) if not ok[c])
            if len(mask) == T:      # nothing observed: column carries no
                dropped += 1        # data under the marginal convention
                continue
            skey = ",".join(map(str, mask))
            keep = bytearray(c for c in col if ok[c])
            pat = bytes(keep)
        if key_mode == "digest":
            pat = hashlib.sha256(pat).digest()[:16]
        st = strata.setdefault(skey, {})
        st[pat] = st.get(pat, 0) + 1

    out_strata = {}
    for skey, cnts in strata.items():
        n_miss = 0 if skey == "" else skey.count(",") + 1
        out_strata[skey] = {
            "n_taxa_present": T - n_miss,
            "counts": cnts,
            "N": sum(cnts.values()),
        }
    return {
        "strata": out_strata,
        "T": T,
        "N_total": N,
        "N_used": N - dropped,
        "dropped_columns": dropped,
        "convention": {
            "missing": missing,
            "alphabet": alpha_conv["alphabet"],
            "alphabet_declared": alpha_conv["declared"],
            "U_folded_to_T": alpha_conv["U_folded_to_T"],
            "alphabet_rule": alpha_conv["alphabet_rule"],
            "key_mode": key_mode,
            "pass": "single O(N*T) column-hash (strided-slice transpose); "
                    "4^T never enumerated",
        },
        "wall_seconds_pass": round(time.time() - t0, 6),
    }


def pattern_counts_from_fasta(path, **kw):
    """The FASTA at ``path`` read ONCE; counts from those bytes."""
    with open(path, "rb") as f:
        data = f.read()
    return pattern_counts_from_fasta_bytes(data, source=path, **kw)


_STDLIB_SIBLINGS = {}


def _stdlib_sibling(name):
    """One of the package's stdlib-only files (phyloexact/<name>.py):
    imported from the package when this module runs inside it, loaded by
    path from the parent directory when this module runs standalone (no
    phyloexact import either way beyond that one stdlib-only file)."""
    if __package__:
        import importlib as _il
        return _il.import_module(".." + name, __package__)
    mod = _STDLIB_SIBLINGS.get(name)
    if mod is None:
        import importlib.util as _ilu
        import os as _os
        p = _os.path.join(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))), name + ".py")
        spec = _ilu.spec_from_file_location("_phyloexact_%s_standalone" % name, p)
        mod = _ilu.module_from_spec(spec)
        spec.loader.exec_module(mod)
        _STDLIB_SIBLINGS[name] = mod
    return mod


def _fastaio():
    """The package's ONE FASTA parser and count validator (phyloexact/fastaio.py)."""
    return _stdlib_sibling("fastaio")


def _bigint():
    """The package's ONE big-integer writer / reduced-ratio builder (phyloexact/bigint.py)."""
    return _stdlib_sibling("bigint")


def pattern_counts_from_fasta_bytes(data, source="<bytes>", **kw):
    """Pattern counts from FASTA BYTES the caller already holds (the pin
    layer's sha-held bytes: the counts come from the bytes that were
    hashed), parsed by the package's ONE FASTA parser (fastaio: the BOM, a
    bare '>', text before the first header, a duplicate record name refused
    by name -- the second record would silently replace the first)."""
    fio = _fastaio()
    records = fio.parse_fasta_records(fio.decode_fasta_bytes(data), source)
    order = [n for n, _ in records]
    seqs = {n: "".join(str(s).split()).encode("ascii", errors="replace") for n, s in records}
    return pattern_counts(seqs, order, **kw)


# ------------------------------------------------------------- the ceiling

def int_str(x):
    """Decimal string of an exact integer of ANY size in sub-quadratic time,
    independent of the interpreter's int-to-str digit limit -- the package's
    ONE implementation (phyloexact/bigint.py, stdlib only; loaded by path
    when this module runs standalone)."""
    return _bigint().int_str(x)


def _sup_fraction(counts_values, N):
    """prod n_k^{n_k} / N^N in lowest terms, coprime by construction (prime
    exponents cancelled before any big integer is formed: no gcd of
    million-digit integers)."""
    ns = [int(n) for n in counts_values if n]
    if sum(ns) != N:
        raise ValueError("sup fraction: the counts do not sum to N")
    return _bigint().reduced_power_ratio([(n, n) for n in ns], [(N, N)])


def sup_ceiling_from_counts(counts, dataset_sha=None):
    """sup ceiling of ONE pattern-count table: exact Fraction
    prod n_k^{n_k} / N^N + certificate.  counts: mapping pattern->count or
    iterable of ints.  Reproduces jill sup_saturated_ceiling exactly."""
    t0 = time.time()
    count_value = _fastaio().count_value      # the package's ONE count validator (an integer, an integral number or a
    if hasattr(counts, "items"):              # decimal-integer string; a fractional / negative count refused BY NAME, never truncated)
        # the package's ONE key normaliser (fastaio.merge_count_keys, the one
        # Dataset.from_counts reads): two spellings of one pattern ('aaaa' /
        # 'AAAA'; 'ACGU' / 'ACGT' on a nucleotide quadruple table) are ONE
        # pattern and their counts add -- the same table gives the same
        # ceiling at this door and at px.grade_model on Dataset.from_counts
        try:
            _kind, merged = _fastaio().merge_count_keys(counts)
        except ValueError as exc:
            if "empty count vector" in str(exc):
                raise ValueError(f"sup ceiling of an empty / all-zero count table {NO_USABLE_SITE_REFUSAL}") from None
            raise
        labeled = dict(merged)
        ns = sorted(labeled.values())
        if dataset_sha is None:
            try:
                dataset_sha = counts_sha256(labeled)
            except Exception:
                dataset_sha = None
    else:
        ns = sorted(n for n in (count_value(i, v) for i, v in enumerate(counts)) if n)
    N = sum(ns)
    if N == 0:
        # an empty or all-zero table is NO data, never the empty-product
        # ceiling Z = 1 (0 nats/site would read as 'no model can do better')
        raise ValueError(f"sup ceiling of an empty / all-zero count table {NO_USABLE_SITE_REFUSAL}")
    Z = _sup_fraction(ns, N)
    logZ = log_fraction(Z)
    cert = {
        "register": "R1-saturated-sup",
        "model": "saturated-multinomial-sup (plug-in MLE ceiling)",
        "dataset_sha256": dataset_sha,
        "dataset": {"N_used": N, "K_observed": len(ns)},
        "convention": {"name": "sup", "likelihood":
                       "ordered-data product over sites; NO multinomial "
                       "coefficient", "closed_form":
                       "sup_p prod p_k^{n_k} = prod (n_k/N)^{n_k}"},
        "value": {"num": int_str(Z.numerator), "den": int_str(Z.denominator)},
        "logZ": logZ,
        "logZ_per_site": logZ / N if N else 0.0,
        "suite_version": MODULE_VERSION,
        "wall_seconds": round(time.time() - t0, 6),
    }
    return Z, cert


def sup_ceiling(pc, partitions=None):
    """Exact sup ceiling of a pattern_counts() result, factorized over
    gap-mask strata (and, if given, over partitions applied UPSTREAM — see
    sup_ceiling_partitioned).  Returns (Z, cert), Z an exact Fraction =
    prod over strata of prod n_k^{n_k} / N_s^{N_s}.
    """
    t0 = time.time()
    # NO usable site (every column dropped under the missing-data convention,
    # or an empty alignment) is no data: refused BY NAME with the one text the
    # count door uses (sup_ceiling_from_counts) -- never the empty product Z = 1
    if not int(pc.get("N_used") or 0) or not any((st.get("counts") or {}) for st in (pc.get("strata") or {}).values()):
        raise ValueError(f"sup ceiling of an alignment with no usable site ({pc.get('dropped_columns')} of {pc.get('N_total')} "
                         f"column(s) dropped under missing={((pc.get('convention') or {}).get('missing'))!r}, alphabet "
                         f"{((pc.get('convention') or {}).get('alphabet'))!r}) {NO_USABLE_SITE_REFUSAL}")
    Z = Fraction(1)
    per_stratum = []
    K_total = 0
    for skey in sorted(pc["strata"]):
        st = pc["strata"][skey]
        Ns = st["N"]
        Zs = _sup_fraction(st["counts"].values(), Ns)
        Z *= Zs
        K_total += len(st["counts"])
        per_stratum.append({
            "mask_missing_taxa": skey or "(none)",
            "n_taxa_present": st["n_taxa_present"],
            "N": Ns, "K": len(st["counts"]),
            "logZ": log_fraction(Zs),
        })
    N_used = pc["N_used"]
    logZ = log_fraction(Z)
    cert = {
        "register": "R1-saturated-sup",
        "model": "saturated-multinomial-sup, factorized over "
                 "missingness-mask strata",
        "dataset": {"T": pc["T"], "N_total": pc["N_total"],
                    "N_used": N_used,
                    "dropped_columns": pc["dropped_columns"],
                    "K_observed_total": K_total,
                    "n_strata": len(per_stratum)},
        "convention": dict(pc["convention"], name="sup-stratified",
                           theorem="Z_M <= prod_strata prod_k "
                                   "(n_{s,k}/N_s)^{n_{s,k}} for every model "
                                   "with independent sites scoring gappy "
                                   "sites by the marginal over missing taxa"),
        "per_stratum": per_stratum,
        "value": {"num": int_str(Z.numerator), "den": int_str(Z.denominator)},
        "logZ": logZ,
        "logZ_per_site": logZ / N_used,
        "suite_version": MODULE_VERSION,
        "wall_seconds": round(time.time() - t0, 6),
    }
    return Z, cert



def as_index(x):
    """ONE integer reader for every place an integer index / bound / count is
    read from the caller: any true integer (the builtin int, numpy integers,
    numbers.Integral -- anything operator.index() accepts) is returned as the
    python int; a bool, a float, a string or anything else is NOT an integer
    (TypeError).  A numpy spelling gives the python-int result, never a
    refusal and never a different value."""
    import operator as _op
    if isinstance(x, bool):
        raise TypeError(f"{x!r} is a bool, not an integer")
    return _op.index(x)


def _validated_parts(parts, N):
    """The (name, column index list) pairs of `parts` on an N-column
    alignment, VALIDATED by name: every part a (name, (start, end)) half-open
    0-based range with 0 <= start <= end <= N or a (name, [indices]) list of
    integers in [0, N) without repeats (integers per as_index: numpy integers
    and any numbers.Integral count, a bool or a float does not); parts
    pairwise DISJOINT (a column in two parts would be scored twice: the
    product would lie below the pooled sup and below what an admissible model
    attains -- not a ceiling); a part may leave columns unselected (an
    unscored column only loosens the bound).  `parts` is materialized ONCE
    here (a generator / zip / map is read once and the pairs returned), so no
    caller iterates it a second time.  Raises ValueError naming the offending
    part; never an IndexError, never a silently wrapped negative index."""
    out, seen = [], {}
    try:
        items = [(name, sel) for name, sel in list(parts)]
    except (TypeError, ValueError):
        raise ValueError("parts must be a list of (name, (start, end)) or (name, [column indices]) pairs") from None
    if not items:
        raise ValueError("parts is empty: name at least one partition")
    for name, sel in items:
        if isinstance(sel, tuple) and len(sel) == 2:
            try:
                a, b = as_index(sel[0]), as_index(sel[1])
            except TypeError:
                raise ValueError(f"partition {name!r}: range bounds must be integers, got {sel!r}") from None
            if not (0 <= a <= b <= N):
                raise ValueError(f"partition {name!r}: range {sel!r} lies outside the alignment's columns [0, {N}) "
                                 f"(half-open, 0-based; start <= end <= {N})")
            idx = list(range(a, b))
        else:
            try:
                raw = list(sel)
            except TypeError:
                raise ValueError(f"partition {name!r}: selector must be a (start, end) tuple or a list of column indices, got {sel!r}") from None
            idx = []
            for j in raw:
                try:
                    j = as_index(j)
                except TypeError:
                    raise ValueError(f"partition {name!r}: column index {j!r} is not an integer") from None
                if not (0 <= j < N):
                    raise ValueError(f"partition {name!r}: column index {j} lies outside the alignment's columns [0, {N})")
                idx.append(j)
            if len(set(idx)) != len(idx):
                raise ValueError(f"partition {name!r}: a column index is listed twice")
        for j in idx:
            if j in seen:
                raise ValueError(f"partitions {seen[j]!r} and {name!r} OVERLAP at column {j}: a column scored in two parts "
                                 f"double-counts its likelihood and the product is no ceiling -- parts must be disjoint")
            seen[j] = name
        out.append((str(name), idx))
    return out


def sup_ceiling_partitioned(seqs, order, parts, **kw):
    """Per-partition mode (experimental; see README.md 'Experimental features').  parts: list of (name, site_index_list) or
    (name, (start, end)) half-open 0-based column ranges, VALIDATED by name
    (_validated_parts: inside the alignment, no repeats, pairwise disjoint;
    columns may be left unselected).  Each part gets its own pattern pass
    (with the declared missing-data convention) and its own simplex; the
    total ceiling is the product; a part with no usable column contributes
    the factor 1 and its row says so (N_used 0); an alignment with no usable
    column in any part is refused by name.  Returns (Z, cert).
    """
    t0 = time.time()
    _alpha, _conv = normalize_alphabet(kw.get("alphabet", DNA))
    kw = dict(kw, alphabet=_alpha)
    data, T, N = _pack_rows(seqs, order, rna_as_dna=_conv["nucleotide"])
    rows = [data[i * N:(i + 1) * N] for i in range(T)]
    parts = _validated_parts(parts, N)          # (name, [indices]) pairs, materialized once: never iterate the caller's object again
    Z = Fraction(1)
    per_part = []
    N_used = 0
    for name, idx in parts:
        sub = {t: bytes(rows[i][j] for j in idx)
               for i, t in enumerate(order)}
        pc = pattern_counts(sub, order, **kw) if idx else None
        if pc is None or not int(pc.get("N_used") or 0):
            # a part with NO usable column (none selected, or every selected
            # column dropped under the missing-data convention) scores no site:
            # it contributes the factor 1 and says so -- the pooled door on the
            # same rows drops the same columns and agrees; only an alignment
            # with no usable column in ANY part is refused (below)
            per_part.append({"partition": name, "N_selected": len(idx), "N_used": 0, "K_observed_total": 0,
                             "n_strata": 0, "logZ": 0.0,
                             "note": "no usable column in this part under the missing-data convention: it scores no "
                                     "site and contributes the factor 1 (not a ceiling of its own)"})
            continue
        Zp, cp = sup_ceiling(pc)
        Z *= Zp
        N_used += cp["dataset"]["N_used"]
        per_part.append({"partition": name, "N_selected": len(idx), "N_used": cp["dataset"]["N_used"],
                         "K_observed_total":
                             cp["dataset"]["K_observed_total"],
                         "n_strata": cp["dataset"]["n_strata"],
                         "logZ": cp["logZ"]})
    if not per_part or not N_used:
        raise ValueError(f"sup ceiling over {len(per_part)} partition(s) with no usable site in any part {NO_USABLE_SITE_REFUSAL}")
    logZ = log_fraction(Z)
    cert = {
        "register": "R1-saturated-sup",
        "model": "saturated-multinomial-sup, factorized over partitions "
                 "(x gap-mask strata within each)",
        "dataset": {"T": T, "N_total": N, "N_used": N_used,
                    "n_partitions": len(parts)},
        "convention": {"name": "sup-partitioned",
                       "theorem": "Z_M <= prod_parts sup-ceiling(part) for "
                                  "every model i.i.d. within each part; "
                                  "partitioned ceiling >= pooled ceiling "
                                  "(refinement only raises the sup)",
                       "missing": kw.get("missing", "drop")},
        "per_partition": per_part,
        "value": {"num": int_str(Z.numerator), "den": int_str(Z.denominator)},
        "logZ": logZ,
        "logZ_per_site": logZ / N_used,
        "suite_version": MODULE_VERSION,
        "wall_seconds": round(time.time() - t0, 6),
    }
    return Z, cert


# --------------------------- Bayesian Dirichlet references (METER parity)

def dirichlet_evidence_from_counts(counts, K, alpha=1):
    """Exact Dirichlet(alpha) saturated evidence for declared category
    count K: Z = prod rising(alpha, n_k) / rising(K*alpha, N).  Reference
    convention, NOT a bound (see jill/saturated).  Fraction exact."""
    # every count through the package's ONE count validator (an int, an
    # integral number or a decimal-integer string; a fractional, negative or
    # boolean count refused BY NAME, never truncated); K and alpha through the
    # ONE integer reader (as_index: a bool / float / str is not an integer)
    count_value = _fastaio().count_value
    items = counts.items() if hasattr(counts, "items") else enumerate(counts)
    ns = [n for n in (count_value(k, v) for k, v in items) if n]
    try:
        K = as_index(K); alpha = as_index(alpha)
    except TypeError as exc:
        raise ValueError(f"dirichlet_evidence_from_counts: K and alpha are integers ({exc})") from None
    if alpha < 1:
        raise ValueError("alpha must be an integer >= 1 (exactness domain)")
    N = sum(ns)
    if K < len(ns):
        raise ValueError(f"K={K} < observed support {len(ns)}")
    num = 1
    for n in ns:
        num *= rising(alpha, n)
    return Fraction(num, rising(K * alpha, N))


# --------------------------------------------- two-integer ceiling (audit)

def two_integer_log_ceiling(N, K):
    """Ceiling on log Z_sup from (N, K) ALONE (LEMMA_TWO_INTEGER.md):
        tight : (N-K+1) ln(N-K+1) - N ln N     [= the exact max]
        simple: (N-K+1) ln((N-K+1)/N)          [>= tight; drops (K-1) ln N]
    Returns dict with float views AND the exact integer pair (a, b) such
    that tight = ln(a) - ln(b), a = (N-K+1)^(N-K+1), b = N^N, for exp-free
    exact comparisons downstream."""
    # N and K through the ONE integer reader (as_index): 10.9 is not 10, '10'
    # and True are not integers -- refused BY NAME, never truncated
    try:
        N, K = as_index(N), as_index(K)
    except TypeError as exc:
        raise ValueError(f"two_integer_log_ceiling(N, K): N and K are integers ({exc}); a float, a string or a bool is "
                         "refused, never truncated") from None
    if not (1 <= K <= N):
        raise ValueError(f"two_integer_log_ceiling(N, K): need 1 <= K <= N; got N={N}, K={K}")
    m = N - K + 1
    a, b = m ** m, N ** N
    tight = log_int(a) - log_int(b)
    simple = m * (log_int(m) - log_int(N))
    return {"N": N, "K": K, "maximizer": f"({m},1,...,1) [{K} parts]",
            "log_ceiling_tight_nats": tight,
            "log_ceiling_simple_nats": simple,
            "exact_tight_num": a, "exact_tight_den": b,
            "lemma": "LEMMA_TWO_INTEGER.md; brute-force verified "
                     "N<=30, K<=N (gate V20 (a) of phyloexact.validate)"}


if __name__ == "__main__":
    demo = {"AAAA": 3, "CCCC": 2, "ACGT": 1}
    Z, cert = sup_ceiling_from_counts(demo)
    print("sup ceiling:", Z, "logZ", cert["logZ"])
    seqs = {"a": "ACGT-A", "b": "ACGTTA", "c": "ACG-TA", "d": "ACGTTA"}
    pc = pattern_counts(seqs, ["a", "b", "c", "d"], missing="stratify")
    Z2, c2 = sup_ceiling(pc)
    print("stratified:", Z2, "strata", c2["dataset"]["n_strata"])
    print(two_integer_log_ceiling(100, 30))
