"""The ONE text rule for shipped records: every path-shaped fragment a shipped
pinned record, receipt or run log must not carry, found on the RAW bytes and on
every DECODED string of the parsed object (JSON escapes such as '\\/' resolved,
percent-encoding and backslash separators normalised), anywhere in a string --
never only at a string's start.  Gate V36 applies it to every pinned record it
reads and to the shipped run logs, gate V32 to the micro-force record, and the
ship scripts' --recheck modes call this same function through
scripts/ship_r2_receipts.py; no script carries a rule of its own.

The classes, each a named list in the scan (every list empty on a clean text):
  rooted_fragments      '/seg/seg/' not preceded by a word character -- a host path
                        anywhere in a string, a 'key=/abs/path' token, a rooted path
                        behind a '../' chain or a sentence's period included; a fraction
                        '1/2', a bundle path 'pins/x/y.json', 'erf/erfi' and 'Z_lo / Z_hi'
                        do not match
  rooted_strings        a decoded string that starts with '/'
  rooted_tokens         a whitespace-delimited token that starts with '/' (a single
                        segment such as '/scratch' or '/home)' included)
  run_tree_fragments    a run-tree citation 'runs/<name>' -- with or without a trailing
                        '/' (a bare 'runs/k2p_rung' once evaded the rule) -- regardless
                        of what precedes it ('./', '../', '/', '$HOME/', '~user/' or nothing)
  relative_fragments    a dot-relative path './x' or '../x' (a chain included)
  home_fragments        a home- or variable-rooted path: '~/x', '~user/x', '$HOME/x',
                        '${HOME}/x', '%HOME%/x'
  fleet_root_fragments  a producing host's filesystem roots and run-tree names anywhere in a string
                        ('mnt/data', 'Bootstrap/', 'scratchpad', '/home/', '/Users/',
                        '/tmp/claude', a 'round<n>...receipts' or 'receipts/<name>' citation)
  host_names            a host name of a producing machine ('<name>.internal',
                        'box<n>' with an optional '-suffix')
  host_process_fragments  a fragment that identifies the producing host's process
                        placement rather than the run: a process id ('pid <n>'), a
                        control-group leaf ('cgroup 0::/<leaf>', 'cgroup /<leaf>')
                        or a processor list ('"cpuset": "<list>"', 'cpuset <list>');
                        the scrubbed forms 'pid <removed>', 'cgroup <removed>' and
                        '"cpuset": "<removed>"' and the word 'cgroup' in prose or a
                        key such as 'cgroup_quota_cores' do not match
"""
import json
import re
from urllib.parse import unquote

_SEG = r"[A-Za-z0-9_.@+~-]+"
_NOWORD = r"(?<![A-Za-z0-9_])"
RULES = (
    ("rooted_fragments", re.compile(_NOWORD + r"/" + _SEG + r"/")),
    ("rooted_tokens", re.compile(r"(?:^|\s)(/" + _SEG + r")")),
    ("run_tree_fragments", re.compile(_NOWORD + r"runs/" + _SEG + r"(?:/|\b)")),
    ("relative_fragments", re.compile(_NOWORD + r"\.\.?/" + _SEG)),
    ("home_fragments", re.compile(_NOWORD + r"(?:~(?:[A-Za-z][A-Za-z0-9_.-]*)?|\$[A-Za-z_][A-Za-z0-9_]*|\$\{[A-Za-z_][A-Za-z0-9_]*\}"
                                  r"|%[A-Za-z_][A-Za-z0-9_]*%)/" + _SEG)),
    ("fleet_root_fragments", re.compile(r"mnt/data|Bootstrap/|scratchpad|/home/|/Users/|/tmp/claude"
                                        r"|round[0-9]+[A-Za-z]*_receipts|receipts/[A-Za-z0-9_]")),
    ("host_names", re.compile(r"\b[A-Za-z0-9-]+(?:\.[A-Za-z0-9-]+)*\.internal\b|\bbox[0-9]+(?:-[a-z]+)?\b")),
    ("host_process_fragments", re.compile(r"\bpid\s+[0-9]+\b|\bcgroup\s+(?:[0-9]+::)?/\S+"
                                          r"|\"cpuset\":\s*\"[0-9][0-9,-]*\"|\bcpuset\s+[0-9]+(?:[,-][0-9]+)+\b")),
)
CLASSES = tuple(k for k, _r in RULES) + ("rooted_strings",)


def _variants(s):
    """The forms of one string the rules run on: as decoded, percent-decoded,
    and with backslash separators as slashes."""
    out = [s]
    u = unquote(s)
    if u != s:
        out.append(u)
    b = s.replace("\\", "/")
    if b != s:
        out.append(b)
    return out


def _strings(o, out):
    if isinstance(o, dict):
        for k, v in o.items():
            if isinstance(k, str):
                out.append(k)
            _strings(v, out)
    elif isinstance(o, list):
        for v in o:
            _strings(v, out)
    elif isinstance(o, str):
        out.append(o)
    return out


def record_text_scan(raw, obj=None):
    """The scan of ONE shipped text: {class: [what was found]} over the raw bytes
    (or str) AND over every decoded string of the parsed object -- ``obj`` when
    given, else the text parsed as JSON when it is JSON (a run log is scanned as
    text alone).  Every list empty on a clean record (record_text_clean)."""
    txt = raw.decode("utf-8", errors="replace") if isinstance(raw, (bytes, bytearray)) else str(raw)
    if obj is None:
        try:
            obj = json.loads(txt)
        except ValueError:
            obj = None
    texts = [txt, txt.replace("\\/", "/")]
    out = {k: [] for k in CLASSES}
    seen = {k: set() for k in CLASSES}

    def _hit(kind, tok):
        if tok not in seen[kind]:
            seen[kind].add(tok)
            out[kind].append(tok)
    for t in texts:
        for kind, rx in RULES:
            for m in rx.finditer(t):
                _hit(kind, m.group(m.lastindex or 0))
    if obj is not None:
        for s in _strings(obj, []):
            if s.startswith("/"):
                _hit("rooted_strings", s)
            for v in _variants(s):
                for kind, rx in RULES:
                    for m in rx.finditer(v):
                        _hit(kind, m.group(m.lastindex or 0))
    return out


def record_text_clean(scan):
    """True when every class of the scan is empty."""
    return not any(scan.values())


def record_text_summary(scan):
    """{class: (count, first hit)} for a report."""
    return {k: (len(v), (v[0][:60] if v else None)) for k, v in scan.items()}


def record_text_findings(scan):
    """Every hit of every class, flattened (the ship scripts' one text rule)."""
    return [tok for k in CLASSES for tok in scan.get(k, [])]
