"""The package's ONE FASTA parser (stdlib only; no phyloexact import, so
the standalone hill ceiling module can load it by path).

Every FASTA front door -- Dataset.from_fasta / from_fasta_text,
hill.pattern_counts_from_fasta(_bytes), quintet.adjudicate -- reads its
records through parse_fasta_records and its bytes through
decode_fasta_bytes, so one file parses the same way, or is refused by the
same named ValueError, at every door: a UTF-8 byte-order mark is a mark,
not text (it once hid record 1 and the wrong quartet was read); a header
naming no record (a bare '>'), sequence text before the first header, a
record name occurring twice (the second record would silently replace the
first) and an empty file are refused BY NAME; an undecodable byte in a
description is replaced, never a traceback.  Normalisation (case, U, gaps)
is NOT the parser's: it belongs to the alphabet policy of the consumer
(dataset._norm_seq).  The ONE count-table validator (count_value) lives here
too, for the same reason: Dataset.from_counts and the standalone large-scale
rung's sup ceiling both read a count through it."""


def parse_fasta_records(text, source="<text>"):
    """The package's ONE FASTA parser: TEXT -> [(name, raw sequence), ...]
    in file order (the sequence lines joined, nothing normalised yet).  A
    leading U+FEFF byte-order mark is not text and is dropped; every defect
    is a ValueError BY NAME: sequence text before the first '>' header
    (never silently discarded), a header naming no record (a bare '>'), a
    record name occurring twice (the second record would silently replace
    the first), no records at all.  Every FASTA front door of the package
    (Dataset.from_fasta, hill.pattern_counts_from_fasta,
    quintet.adjudicate) reads through it."""
    text = str(text)
    if text.startswith("\ufeff"):
        text = text[1:]
    rows, name, buf, seen = [], None, [], {}
    n_headers = 0
    for lineno, ln in enumerate(text.splitlines(), 1):
        ln = ln.strip()
        if not ln:
            continue
        if ln.startswith(">"):
            if name is not None:
                rows.append((name, "".join(buf)))
            n_headers += 1
            fields = ln[1:].split()
            if not fields:
                raise ValueError(f"{source}: line {lineno}: header {n_headers} is a bare '>' naming no record "
                                 f"(an empty record name is refused by name)")
            name, buf = fields[0], []
            if name in seen:
                raise ValueError(f"{source}: line {lineno}: duplicate record name {name!r} (first at line {seen[name]}): "
                                 "refused by name -- the second record would silently replace the first")
            seen[name] = lineno
        elif name is None:
            raise ValueError(f"{source}: line {lineno}: sequence text before the first '>' header line "
                             f"(refused by name, never silently discarded): {ln[:40]!r}")
        else:
            buf.append(ln)
    if name is not None:
        rows.append((name, "".join(buf)))
    if not rows:
        raise ValueError(f"no fasta records in {source}")
    return rows


def decode_fasta_bytes(data):
    """FASTA file BYTES -> text: utf-8 with an optional byte-order mark
    ('utf-8-sig'); an undecodable byte (a Latin-1 letter in a description)
    is replaced, never a traceback -- record names and sequence letters are
    ASCII in every file the package reads."""
    return bytes(data).decode("utf-8-sig", errors="replace")


_KEY_WS = str.maketrans("", "", " \t\r\n\v\f")
_FOLD_CHARS_KEYS = "xyzw"


def _fold_label_key(pattern):
    """First-occurrence fold of a 4-letter pattern ('AACG' -> 'xxyz'): the
    dataset module's fold_label rule, restated here so this stdlib-only
    module (loadable beside the hill ceiling without the package) owns the
    ONE key normaliser."""
    m, out = {}, []
    for c in pattern:
        if c not in m:
            m[c] = _FOLD_CHARS_KEYS[len(m)]
        out.append(m[c])
    return "".join(out)


FOLD_LABELS_15 = tuple(sorted({_fold_label_key(f"{a}{b}{c}{d}") for a in "ACGT" for b in "ACGT" for c in "ACGT" for d in "ACGT"}))


def merge_count_keys(counts):
    """The ONE pattern-key normaliser of every count table the package reads
    (Dataset.from_counts, the large-scale rung's px.hill.sup_ceiling_from_counts):
    every value through count_value (the one count validator; zero counts
    dropped), whitespace stripped from every key, and keys that spell ONE
    pattern merged with their counts ADDED (a later key never replaces an
    earlier one) --
      'counts_raw'  every key a nucleotide quadruple: case-folded, U read as T
                    ('aaaa' + 'AAAA', 'ACGU' + 'ACGT' are one pattern each);
      'counts_fold' every key a 15-class fold label: lower-cased;
      'generic'     anything else (the hill door's general pattern tables):
                    case-folded only (no alphabet is declared, so no letter is
                    re-read as another).
    Returns (kind, dict).  An empty / all-zero table raises by name."""
    pairs = []
    for k, v in dict(counts).items():
        n = count_value(k, v)
        if n:
            pairs.append((str(k), n))
    if not pairs:
        raise ValueError("empty count vector (no usable site: every count is zero, or none was given)")
    raw_keys = [k.translate(_KEY_WS).upper().replace("U", "T") for k, _ in pairs]
    fold_keys = [k.translate(_KEY_WS).lower() for k, _ in pairs]
    if all(len(k) == 4 and set(k) <= set("ACGT") for k in raw_keys):
        kind, keys = "counts_raw", raw_keys
    elif all(k in FOLD_LABELS_15 for k in fold_keys):
        kind, keys = "counts_fold", fold_keys
    else:
        kind, keys = "generic", [k.translate(_KEY_WS).upper() for k, _ in pairs]
    items = {}
    for key, (_k, v) in zip(keys, pairs):
        items[key] = items.get(key, 0) + v          # colliding keys are ONE pattern: their counts add
    return kind, items


def count_value(key, v):
    """The ONE validator of a count-table entry (Dataset.from_counts, the
    large-scale rung's sup ceiling): a non-negative INTEGER -- an int, an
    integral float / Fraction / Decimal, or a decimal-integer STRING such as
    a CSV reader yields ('10', ' 7 ') -- returned as int; a fractional value
    (2.5, '2.5'), a negative one, a bool or any other object is refused BY
    NAME, never truncated."""
    import numbers
    label = f"count for {str(key)[:16]!r}"
    if isinstance(v, bool):
        raise ValueError(f"{label} is a bool ({v!r}), not an integer: refused by name")
    if isinstance(v, str):
        t = v.strip()
        if not t or not (t.isdigit() or (t[0] in "+-" and t[1:].isdigit())):
            raise ValueError(f"{label} is the string {v!r}, not a decimal integer (a fractional or non-numeric string is refused by "
                             "name, never truncated)")
        n = int(t)
    elif isinstance(v, numbers.Real) or type(v).__name__ == "Decimal":
        if v != v or v in (float("inf"), float("-inf")) or v != int(v):
            raise ValueError(f"{label} is not a non-negative integer ({v!r}): refused by name, never truncated")
        n = int(v)
    else:
        raise ValueError(f"{label} is a {type(v).__name__} ({str(v)[:20]!r}), not an integer count")
    if n < 0:
        raise ValueError(f"{label} is negative ({v!r}): refused by name")
    return n
