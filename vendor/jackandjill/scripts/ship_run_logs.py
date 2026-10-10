#!/usr/bin/env python3
"""Ship the RUN LOGS of the long-run assembly receipts under pins/r2_measure/
so the facts those receipts read off a log (the JOINED line's process count
and tag, the CELLS_LOG line's engine entry and printed pins, the last
[round] line's round / leaves / wall) are on a SHIPPED object that gate V36
re-parses -- never a claim the receipt makes about a file the package does
not carry.

Each log ships under its own basename (the name the receipt's run_log
block records) after ONE scrub, line by line: every whitespace-separated
token that starts with '/' is reduced to its basename (a token
'/abs/dir/file.py:293:' keeps its ':293:' suffix); the JOINED line's host
name, its process id (the token after 'pid') and its control-group leaf
(the token after 'cgroup') are each replaced by '<removed>'; a HEARTBEAT
line's processor list (the value of its cpuset field) is replaced by
'<removed>'; every
other byte is unchanged, so the line count, every [round] line, the JOINED
line's procs and tag and the CELLS_LOG line's RESUME entry and printed pins
are byte-identical to the received log (asserted).  After the scrub the log's text is clean under
the package's ONE text rule (phyloexact.textscan.record_text_scan: no
rooted path fragment, string or token, no run-tree citation behind any
prefix, no dot- or home-relative path, no fleet root, no fleet host name --
asserted; this script carries no rule of its own).  A log is shipped only when the
shipped receipt that names it (read through the pin layer) records exactly
its basename, its received sha256, its line count and its last [round]
line -- a mismatch refuses by name, so the record written here and the
receipt agree on the received log by construction.  A log past MAX_BYTES
is refused by name (a tail-from-the-last-RESUME-line mode would be the
cure; neither shipped log needs it and none is implemented).

pins/r2_measure/RUN_LOGS.json records, per log: its pin key and
bundle-relative path, the receipt it belongs to (name and pin key), the
received and shipped sha256 and byte counts, the line count, the scrub
(lines rewritten, the rewrite kinds), the facts re-parsed from the SHIPPED
bytes (the last [round] line, the JOINED procs / tag, the RESUME entry, the
printed pin prefixes) and the text scan; and a producer block (this script
and its sha, the package head the ship step ran from and its dirty flag).
The three shipped files (the two logs and the record) are single-file
pins: regenerate their PIN_SHA256 entries in phyloexact/lanes/_pins.py from
the shipped bytes (printed here; never hand-typed).

--recheck re-reads the SHIPPED logs and record: every shipped log's bytes
re-hashed against the record, its text re-scanned, its facts re-parsed and
held to the record and to the receipt, and the record re-emitted with the
rows carried, the rewrite_rule refreshed to this script's RULE and a fresh
producer block (this script, the head and tree of the recheck).

--rescrub applies the scrub of THIS script to the SHIPPED logs (a rule
extended after a log shipped: the process id, the control-group leaf and
the processor lists were once left in), holds every fact to the record and
to the receipt, writes the re-scrubbed logs and re-emits the record with
each row's shipped sha and byte count updated, the re-scrub recorded beside
the original scrub (rescrub: the previous shipped sha, the lines rewritten,
the rewrite kinds) and the received sha / byte count / line count carried.

    python3 scripts/ship_run_logs.py --log <run_gtrg12.log> --log <run_trnaq.log>
    python3 scripts/ship_run_logs.py --recheck
    python3 scripts/ship_run_logs.py --rescrub
"""
import argparse, hashlib, json, os, re, sys
from datetime import datetime, timezone

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.dirname(HERE)
sys.path.insert(0, PKG)
sys.path.insert(0, HERE)
import phyloexact  # noqa: E402,F401  FIRST: the pin finder is installed before any scripts/ helper is imported (a stale helper .pyc is never honoured)
from ship_r2_receipts import producer_block                          # noqa: E402
from phyloexact.lanes._pins import PIN_RELPATH, pin_path, json_pin    # noqa: E402
from phyloexact.textscan import record_text_scan, record_text_clean   # noqa: E402  (the ONE text rule)

DEST = os.path.join(PKG, "pins", "r2_measure")
NAME = "RUN_LOGS.json"
PIN_KEY = "r2_measure_run_logs"
# log basename -> (the log's pin key, the receipt's pin key, the receipt's file name)
LOGS = {"run_gtrg12.log": ("r2_measure_run_log_12site", "r2_measure_long_12site", "R2_MEASURE_long_assembly_12site.json"),
        "run_trnaq.log": ("r2_measure_run_log_trnaq", "r2_measure_long_trnaq", "R2_MEASURE_long_assembly_trnaq.json")}
MAX_BYTES = 2_000_000
ROUND_RE = re.compile(r"^\[round (\d+)\] leaves=(\d+) .*? t=(\d+)s\s*$", re.M)
JOINED_RE = re.compile(r"^JOINED .*? procs (\d+) tag (\S+)\s*$", re.M)
HOST_RE = re.compile(r"^JOINED .*? host (\S+) ", re.M)
CPUSET_RE = re.compile(r'"cpuset": "[0-9][0-9,-]*"')
CELLS_RE = re.compile(r"^CELLS_LOG \S+ RESUME (stage2_v3\(.*?\)) pins v3 ([0-9a-f]+) v2 ([0-9a-f]+) v1 ([0-9a-f]+)\s*$", re.M)
RULE = ("every whitespace-separated token starting with '/' reduced to its basename (a ':<line>:' suffix kept); "
        "the JOINED line's host name, its process id (the token after 'pid') and its control-group leaf (the "
        "token after 'cgroup') each replaced by '<removed>'; a HEARTBEAT line's processor list (the value of "
        "its cpuset field) replaced by '<removed>'; every other byte unchanged (the line count, every "
        "[round] line, the JOINED procs / tag and the CELLS_LOG RESUME entry and printed pins byte-identical to the "
        "received log, asserted); the shipped text clean under the package's ONE text rule "
        "(phyloexact.textscan.record_text_scan: no rooted path fragment, string or token, no run-tree citation "
        "behind any prefix, no dot- or home-relative path, no fleet root, no fleet host name -- asserted, the "
        "per-class counts recorded); the received sha256, line count and last [round] line held to the shipped "
        "receipt that names the log (read through the pin layer) before the log is written")


def sha(b):
    return hashlib.sha256(b).hexdigest()


def scrub_line(line):
    """(scrubbed line, [rewrite kinds]) -- the ONE rule, on one line."""
    kinds = []
    out = []
    toks = line.split(" ")
    for i, tok in enumerate(toks):
        prev = toks[i - 1] if i > 0 else ""
        if tok.startswith("/"):
            m = re.match(r"^(/[^:]*)(:.*)?$", tok)
            path, suffix = m.group(1), (m.group(2) or "")
            out.append(os.path.basename(path.rstrip("/")) + suffix)
            kinds.append("rooted token -> basename")
        elif prev == "pid" and tok.isdigit():
            out.append("<removed>")
            kinds.append("process id removed")
        elif prev == "cgroup" and re.match(r"^(?:[0-9]+::)?/", tok):
            out.append("<removed>")
            kinds.append("cgroup leaf removed")
        else:
            out.append(tok)
    line2 = " ".join(out)
    if line2.startswith("JOINED "):
        line3 = re.sub(r"( host )\S+", r"\1<removed>", line2, count=1)
        if line3 != line2:
            kinds.append("JOINED host name removed")
            line2 = line3
    line4 = CPUSET_RE.sub('"cpuset": "<removed>"', line2)
    if line4 != line2:
        kinds.append("cpuset list removed")
        line2 = line4
    return line2, kinds


def scrub(raw):
    """The scrubbed bytes of a whole log and the scrub's own facts."""
    txt = raw.decode("utf-8")
    lines = txt.split("\n")
    out, n_rw, kinds = [], 0, set()
    for ln in lines:
        ln2, k = scrub_line(ln)
        out.append(ln2)
        if k:
            n_rw += 1
            kinds |= set(k)
    return "\n".join(out).encode("utf-8"), n_rw, sorted(kinds)


def parse_facts(txt):
    """The facts a receipt reads off a log, re-parsed: the last [round] line
    (and every round line's monotonicity), the JOINED procs / tag, the RESUME
    entry and the printed pin prefixes; a log without them refuses by name."""
    rounds = ROUND_RE.findall(txt)
    mj, mc = JOINED_RE.search(txt), CELLS_RE.search(txt)
    if not rounds or mj is None or mc is None:
        sys.exit("refusing: the log lacks a [round] line, a JOINED line or a CELLS_LOG ... RESUME ... pins line")
    rr = [(int(a), int(b), int(c)) for a, b, c in rounds]
    mono = all(rr[i][0] < rr[i + 1][0] and rr[i][1] <= rr[i + 1][1] and rr[i][2] <= rr[i + 1][2] for i in range(len(rr) - 1))
    return {"last_round": {"round": rr[-1][0], "leaves": rr[-1][1], "wall_s": rr[-1][2]}, "round_lines": len(rr),
            "rounds_monotone": mono, "procs": int(mj.group(1)), "tag": mj.group(2), "entry": mc.group(1),
            "engine_pins_prefix": {"r2_enclosure_v3": mc.group(2), "r2_enclosure_v2": mc.group(3), "r2_enclosure": mc.group(4)}}


def text_scan(txt):
    """The per-class counts of the package's ONE text rule on a log's text, and
    the first hit (None when clean); the JOINED host token is held to
    '<removed>' beside it (host_token_left)."""
    sc = record_text_scan(txt)
    hosts = [m.group(1) for m in HOST_RE.finditer(txt) if m.group(1) != "<removed>"]
    out = {k: len(v) for k, v in sc.items()}
    out["host_token_left"] = len(hosts)
    out["example"] = next((v[0] for v in sc.values() if v), None) if not record_text_clean(sc) else (hosts[0] if hosts else None)
    return out


def _scan_dirty(scan):
    return any(v for k, v in scan.items() if k != "example")


def _print_pins(keys):
    for key in keys:
        fp = os.path.join(PKG, PIN_RELPATH[key])
        if os.path.exists(fp):
            h = sha(open(fp, "rb").read())
            print(f'    "{key}": ("{h[:40]}"\n{" " * (len(key) + 7)}"{h[40:]}"),')


def _producer_block():
    return producer_block(__file__)


def _receipt_block(name):
    """The shipped receipt's run_log block (through the pin layer) for the log basename."""
    _key, rkey, rname = LOGS[name]
    rec = json_pin(rkey)                      # the sha-held bytes parsed (one read), never a second open of the path
    rl = ((rec.get("producer") or {}).get("assembly") or {}).get("run_log") or {}
    return rl, rname


def _hold_to_receipt(name, rl, rname, sha_received, n_lines, facts):
    if rl.get("log") != name:
        sys.exit(f"refusing: the shipped receipt {rname} names the log {rl.get('log')!r}, not {name!r}")
    if rl.get("log_sha256") != sha_received:
        sys.exit(f"refusing: the shipped receipt {rname} records log_sha256 {str(rl.get('log_sha256'))[:16]}..., "
                 f"not the received log's {sha_received[:16]}...")
    if rl.get("lines") != n_lines:
        sys.exit(f"refusing: the shipped receipt {rname} records {rl.get('lines')} lines, the log has {n_lines}")
    if rl.get("last_round") != facts["last_round"]:
        sys.exit(f"refusing: the shipped receipt {rname} records the last round {rl.get('last_round')}, the log's is "
                 f"{facts['last_round']}")


def ship(paths):
    os.makedirs(DEST, exist_ok=True)
    logs = {}
    for p in paths:
        name = os.path.basename(p)
        if name not in LOGS:
            sys.exit(f"refusing: {name!r} is not a run log this script ships ({sorted(LOGS)})")
        raw = open(p, "rb").read()
        if len(raw) > MAX_BYTES:
            sys.exit(f"refusing: {name} is {len(raw)} bytes, past MAX_BYTES = {MAX_BYTES}; a tail from the last "
                     "RESUME line would be the shippable object (not implemented: no shipped log needs it)")
        out, n_rw, kinds = scrub(raw)
        txt_in, txt_out = raw.decode("utf-8"), out.decode("utf-8")
        f_in, f_out = parse_facts(txt_in), parse_facts(txt_out)
        if f_in != f_out or txt_in.count("\n") != txt_out.count("\n") or ROUND_RE.findall(txt_in) != ROUND_RE.findall(txt_out):
            sys.exit(f"refusing: the scrub changed a fact of {name} (line count, a [round] line, the JOINED procs / "
                     "tag or the RESUME entry / pins)")
        scan = text_scan(txt_out)
        if _scan_dirty(scan):
            sys.exit(f"refusing: {name}: the scrub left {scan} in the shipped text")
        n_lines = txt_in.count("\n")
        rl, rname = _receipt_block(name)
        _hold_to_receipt(name, rl, rname, sha(raw), n_lines, f_out)
        key, rkey, _rn = LOGS[name]
        open(os.path.join(DEST, name), "wb").write(out)
        logs[name] = {"pin_key": key, "relpath": PIN_RELPATH[key], "receipt": rname, "receipt_pin_key": rkey,
                      "sha256_received": sha(raw), "sha256_shipped": sha(out),
                      "bytes_received": len(raw), "bytes_shipped": len(out), "lines": n_lines,
                      "scrub": {"lines_rewritten": n_rw, "rewrites": kinds}, "facts": f_out, "text_scan": scan}
        print(f"{name}: received {sha(raw)[:16]} -> shipped {sha(out)[:16]} ({n_rw} line(s) rewritten: {kinds}); "
              f"last round {f_out['last_round']}; bound to {rname}")
    if set(logs) != set(LOGS):
        sys.exit(f"refusing: every log of {sorted(LOGS)} ships together; got {sorted(logs)}")
    rec = {"record": "the run logs of the long-run assembly receipts, shipped scrubbed (RULE) under their own pin "
                     "keys, each bound to the receipt that names it; gate V36 re-parses every fact from the SHIPPED "
                     "bytes and holds the receipt to them",
           "rewrite_rule": RULE, "logs": logs, "producer": _producer_block()}
    text = json.dumps(rec, indent=1) + "\n"
    if not record_text_clean(record_text_scan(text)):
        sys.exit("refusing: the record's own text is not clean under the package's text rule")
    with open(os.path.join(DEST, NAME), "w") as f:
        f.write(text)
    print(f"{NAME} written")
    _print_pins([PIN_KEY] + [v[0] for v in LOGS.values()])


def recheck():
    rec_path = os.path.join(DEST, NAME)
    prev_raw = open(rec_path, "rb").read()
    prev = json.loads(prev_raw)
    logs = prev.get("logs") or {}
    if set(logs) != set(LOGS):
        sys.exit(f"refusing to re-emit: the record lists {sorted(logs)}, not {sorted(LOGS)}")
    for name, row in logs.items():
        raw = open(os.path.join(DEST, name), "rb").read()
        if sha(raw) != row.get("sha256_shipped"):
            sys.exit(f"{name}: shipped bytes {sha(raw)[:16]} != the record's sha256_shipped "
                     f"{str(row.get('sha256_shipped'))[:16]}; this mode never re-pins an edited log")
        txt = raw.decode("utf-8")
        scan = text_scan(txt)
        if _scan_dirty(scan):
            sys.exit(f"{name}: {scan} in the shipped text; refusing to re-emit")
        facts = parse_facts(txt)
        if facts != row.get("facts") or txt.count("\n") != row.get("lines"):
            sys.exit(f"{name}: the facts re-parsed from the shipped bytes differ from the record's; refusing to re-emit")
        rl, rname = _receipt_block(name)
        _hold_to_receipt(name, rl, rname, row["sha256_received"], row["lines"], facts)
        row["text_scan"] = scan
    prev["rewrite_rule"] = RULE          # the record states THIS script's rule (its sha is the producer's)
    prev["producer"] = _producer_block()
    prev["recheck"] = {"from_record_sha256": sha(prev_raw),
                       "note": "rows carried from the previous record (its sha256 recorded); every shipped log's bytes "
                               "re-hashed against its row, its text re-scanned, its facts re-parsed and held to the row "
                               "and to the receipt that names it; the rewrite_rule refreshed to this script's RULE"}
    with open(rec_path, "w") as f:
        f.write(json.dumps(prev, indent=1) + "\n")
    print(f"{NAME} re-emitted: {len(logs)} logs re-hashed, re-scanned, re-parsed and held to their receipts")
    _print_pins([PIN_KEY] + [v[0] for v in LOGS.values()])


def rescrub():
    """Apply THIS script's scrub to the shipped logs (see the module docstring)."""
    rec_path = os.path.join(DEST, NAME)
    prev_raw = open(rec_path, "rb").read()
    prev = json.loads(prev_raw)
    logs = prev.get("logs") or {}
    if set(logs) != set(LOGS):
        sys.exit(f"refusing to re-scrub: the record lists {sorted(logs)}, not {sorted(LOGS)}")
    for name, row in logs.items():
        raw = open(os.path.join(DEST, name), "rb").read()
        if sha(raw) != row.get("sha256_shipped"):
            sys.exit(f"{name}: shipped bytes {sha(raw)[:16]} != the record's sha256_shipped "
                     f"{str(row.get('sha256_shipped'))[:16]}; refusing to re-scrub an edited log")
        out, n_rw, kinds = scrub(raw)
        txt_in, txt_out = raw.decode("utf-8"), out.decode("utf-8")
        f_in, f_out = parse_facts(txt_in), parse_facts(txt_out)
        if f_in != f_out or txt_in.count("\n") != txt_out.count("\n") or ROUND_RE.findall(txt_in) != ROUND_RE.findall(txt_out):
            sys.exit(f"refusing: the re-scrub changed a fact of {name}")
        if f_out != row.get("facts") or txt_out.count("\n") != row.get("lines"):
            sys.exit(f"{name}: the facts re-parsed from the re-scrubbed bytes differ from the record's; refusing")
        scan = text_scan(txt_out)
        if _scan_dirty(scan):
            sys.exit(f"{name}: the re-scrub left {scan} in the shipped text")
        rl, rname = _receipt_block(name)
        _hold_to_receipt(name, rl, rname, row["sha256_received"], row["lines"], f_out)
        open(os.path.join(DEST, name), "wb").write(out)
        row["rescrub"] = {"from_sha256_shipped": sha(raw), "lines_rewritten": n_rw, "rewrites": kinds}
        row["sha256_shipped"], row["bytes_shipped"], row["text_scan"] = sha(out), len(out), scan
        print(f"{name}: re-scrubbed {sha(raw)[:16]} -> {sha(out)[:16]} ({n_rw} line(s) rewritten: {kinds}); "
              f"facts unchanged; bound to {rname}")
    prev["rewrite_rule"] = RULE
    prev["producer"] = _producer_block()
    prev["rescrub"] = {"from_record_sha256": sha(prev_raw),
                       "note": "the shipped logs re-scrubbed under this script's RULE (the process id, the control-group "
                               "leaf and the processor lists removed, a rule extended after the logs shipped); every "
                               "fact re-parsed and held to the row and to the receipt that names the log; the received "
                               "sha, byte count and line count carried; each row's shipped sha and byte count updated"}
    with open(rec_path, "w") as f:
        f.write(json.dumps(prev, indent=1) + "\n")
    print(f"{NAME} re-emitted after the re-scrub")
    _print_pins([PIN_KEY] + [v[0] for v in LOGS.values()])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--log", action="append", default=[])
    ap.add_argument("--recheck", action="store_true")
    ap.add_argument("--rescrub", action="store_true")
    a = ap.parse_args()
    if a.recheck:
        recheck()
        return
    if a.rescrub:
        rescrub()
        return
    if not a.log:
        sys.exit("pass --log <run log> (once per log; both ship together), --recheck or --rescrub")
    ship(a.log)


if __name__ == "__main__":
    main()
