#!/usr/bin/env python3
"""A measurement receipt (the pins/r2_measure form) from the EXACT ASSEMBLY
of a long checkpointed stage-2 run on the v3 box path.

The object this script reads is an assembly record (ASSEMBLY_GTR_*.json)
written by the assembly step of a long run: the v3 engine's own
crash-safe path (enclosure_v3.assemble_only3 on the run's cells log --
replay, the exact-Fraction partition identity, exact assembly; no compute
re-done) at the engine's pinned GTR+Gamma4 point on one of the package's
fixtures, selected by the record's own producer.fixture name: '12site'
(the battery's 12-site count quartet, rebuilt from the counts) or 'trnaq'
(the pinned tRNA-Gln quartet, Dataset.from_fasta through the pin layer
on pin key trnaq_fasta).  It carries the assembled exact endpoints (Z_lo / Z_hi /
Z_mid / Z_rad as rationals), the leaf count, the partition gate, the
engine pins the run used, the pinned point, and the assembly facts (the
source checkpoint's sha256 / byte and line counts, orphans dropped, the
replay wall, the assembler's memory peak).

What this script does with it:

  1. binds the record to THIS package: the recorded engine pins (v3, v2,
     v1) equal the package's pin table, the recorded pinned point equals
     lanes.r2._enc()'s (GTR_PI, GTR_S, ALPHA, NCAT), the fixture the
     record names is one this script knows and, rebuilt here (the 12-site
     counts; the tRNA-Gln fasta through the pin layer), has the recorded
     dataset sha, the
     partition gate passed with deficit 0 and no orphan was dropped -- a
     mismatch refuses by name (never a receipt from a foreign point or a
     foreign engine);
  2. builds ONE certificate through the live route's own builder: the
     front door px.evidence(model='GTR+G', register='R2') is called with
     lanes.r2v3.stage2_v3 replaced, for that one call, by a function that
     checks the front door asked for exactly the recorded point on the
     recorded fixture and returns the assembled engine result (mid, rad
     as exact fmpq, leaves, prec, partition_gate, box_path 'v3',
     engine_model_path 'gtr') -- so the certificate is the one the route
     emits (router notes, R0 pre-check, certs.r2_block, the engine
     identity with the v2 / v1 module shas, the RIGOR_V3.md pin, the
     label by measurement, SPEC rule 3); nothing in it is typed here;
  3. verifies that certificate with px.verify_certificate -- with the
     dataset, without it and after a JSON round trip -- and refuses to
     emit a receipt unless every performed check passes (the containment
     cross-check is the verifier's own named skip on a stage-2 point away
     from the JC limit); the three verify summaries are recorded as
     emitted;
  4. writes the receipt: a PRODUCER block (this script and its sha, the
     package's git identity -- head, branch, the dirty flag with the
     dirty file list when any -- the engine pins, the interpreter and
     platform of the SHIP step (the process that built and verified the
     embedded certificate; the ship host's core count is dropped: it is
     not the run's), the dataset block (the fixture name; the counts, or
     the fasta's pin key, bundle-relative path and pin sha; the site
     count, the dataset sha and the taxa), and the assembly facts as
     recorded facts: the assembly record's sha256 and its assembler
     script sha, the source checkpoint's basename / sha256 / line and
     byte counts, the replay wall, the memory peak, the run's clock and
     precision AS RECORDED -- the assembly record's run block where it
     carries one, the precision otherwise the run entry's own default
     (the run log names the entry, stage2_v3; its `prec` default is read
     from the shipped lane's signature by inspect -- a bound constant,
     never a regex over the engine's text), a clock on no record recorded
     as null; the assembler's process id scrubbed from the engine case
     name; the run log's own facts, REQUIRED (--run-log; the script
     refuses to run without it): the JOINED line's process count and
     tag, the CELLS_LOG line's engine entry (RESUME <entry>, the text
     the run printed, carrying the run's tag) and printed engine pins
     (bound to the package's pin table by prefix; a mismatch refuses),
     and the last [round] line's round, leaves and wall -- the log named
     by its basename and sha256, nothing else read from it (never the
     host name it prints); the run's launch script is on NO record (the
     run log names none; the assembly record's script is the
     assembler's) and the run block says so by name (script null,
     script_source 'not recorded'), never a typed name -- and ONE leg
     ('long_assembly') whose summary fields (register, interval, width,
     one_sided / two_sided, leaves, box_path, engine_pin,
     partition_gate, exact endpoints) are read off the embedded
     certificate.  The embedded certificate carries the RUN's facts:
     wall_seconds is the run's own wall as the run log's last [round]
     line records it (never the ship call's wall, never the assembler's
     replay wall -- that is producer.assembly.engine_wall_s), and that
     wall belongs to the ROUND that line records, not to the assembled
     state: wall_seconds_round carries the round, its leaves and wall
     beside the assembled leaf count (node_count.leaves, the
     checkpoint's), which is >= that round's leaves -- the assembly's
     own wall is on no record and none is typed; wall_seconds_source
     names all of it; budget_minutes is the run's recorded clock when on
     record and otherwise null with budget_minutes_source naming the
     reason (never a typed 0.0); capability_snapshot is an 'omitted'
     marker (the ship host's snapshot is not the producer's).  No host
     name, no process id and no absolute path is written: the launch
     line is recorded with every absolute token reduced to its basename
     (the '--key=/abs/path' form included), the source checkpoint by its
     basename, the blocks this script writes are asserted free of rooted
     path fragments here, and scripts/ship_r2_receipts.py asserts the
     whole shipped receipt text.

The receipt is shipped by scripts/ship_r2_receipts.py (prefix
R2_MEASURE_) under pins/r2_measure/ and pinned in lanes/_pins.py
(r2_measure_long_12site, r2_measure_long_trnaq); gate V36 reads them
through the pin layer.  Both arguments below are required; --run-log
names the run's own log (the JOINED line, the CELLS_LOG line and the
[round] lines of the run whose checkpoint the assembly record names):

    python3 scripts/ship_long_run_assembly.py --assembly ASSEMBLY_GTR_12site_<tag>.json \
        --run-log run_<tag>.log --out R2_MEASURE_long_assembly_12site.json
    python3 scripts/ship_long_run_assembly.py --assembly ASSEMBLY_GTR_trnaq_<tag>.json \
        --run-log run_<tag>.log --out R2_MEASURE_long_assembly_trnaq.json
"""
import argparse, hashlib, inspect, json, os, re, sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.dirname(HERE)
sys.path.insert(0, PKG)
sys.path.insert(0, HERE)
import phyloexact as px                                   # noqa: E402
from phyloexact.evidence import evidence                  # noqa: E402
from phyloexact.lanes import r2 as l2, r2v3               # noqa: E402
from phyloexact.lanes._pins import PIN_SHA256, PIN_RELPATH, pin_path   # noqa: E402
from _producer import producer, stamp, sha_file           # noqa: E402
from ship_r2_receipts import reduce_launch, rooted_in_text  # noqa: E402

ENGINE_PIN_KEYS = ("r2_enclosure_v3", "r2_enclosure_v2", "r2_enclosure", "r2_rigor_v3")
# the battery's 12-site count quartet (gate V29 / V36; scripts/r2_measure.py)
FIXTURE = {"AAAA": 3, "AGCT": 1, "AACC": 2, "ACAC": 1, "GGTT": 1, "CCCC": 2, "TTTT": 1, "AATT": 1}
LEG = "long_assembly"


def _fixture(name):
    """The dataset the assembly record names (producer.fixture) and its
    receipt block: '12site' from the counts, 'trnaq' from the pinned fasta
    (the pin layer sha-checks the file on read); any other name refuses."""
    if name == "12site":
        ds = px.Dataset.from_counts(FIXTURE)
        blk = {"fixture": name, "counts": FIXTURE, "n_sites": sum(FIXTURE.values())}
    elif name == "trnaq":
        ds = px.Dataset.from_fasta(pin_path("trnaq_fasta"))
        blk = {"fixture": name, "pin": "trnaq_fasta", "relpath": PIN_RELPATH["trnaq_fasta"],
               "fixture_sha256": PIN_SHA256["trnaq_fasta"], "n_sites": ds.N}
    else:
        refuse(f"the assembly's fixture is {name!r}; this script binds the 12-site count quartet ('12site') "
               f"and the pinned tRNA-Gln quartet ('trnaq') only")
    blk.update({"sha256": ds.sha256, "taxa": list(ds.taxa)})
    return ds, blk


def refuse(msg):
    sys.exit("refusing to emit a receipt: " + msg)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--assembly", required=True, help="the ASSEMBLY_GTR_*.json record of the exact assembly")
    ap.add_argument("--out", required=True)
    ap.add_argument("--run-log", required=True,
                    help="REQUIRED: the run's own log (JOINED line, CELLS_LOG line, [round] lines). Its recorded "
                         "facts -- the process count and tag, the engine entry and printed pins, the last round's "
                         "round / leaves / wall, the line count and the log's sha256 -- enter the receipt by the "
                         "log's basename; the last round's wall is the certificate's wall_seconds and that round's "
                         "leaves are recorded beside the assembled leaf count; nothing else is read from it and "
                         "nothing is typed in its place")
    a = ap.parse_args()

    asm_raw = open(a.assembly, "rb").read()
    asm = json.loads(asm_raw)
    apr, ares, aasm = asm.get("producer") or {}, asm.get("result") or {}, asm.get("assembly") or {}

    # ---- (1) bind the record to this package ----
    for k in ("r2_enclosure_v3", "r2_enclosure_v2", "r2_enclosure"):
        if (apr.get("engine_pins") or {}).get(k) != PIN_SHA256[k]:
            refuse(f"the assembly's engine pin {k} = {str((apr.get('engine_pins') or {}).get(k))[:16]}... "
                   f"is not this package's pin {PIN_SHA256[k][:16]}...")
    fixture = apr.get("fixture")
    ds, ds_block = _fixture(fixture)
    if apr.get("dataset_sha256") != ds.sha256:
        refuse(f"the assembly's dataset sha {str(apr.get('dataset_sha256'))[:16]}... is not the {fixture} "
               f"fixture's {ds.sha256[:16]}...")
    enc = l2._enc()
    want_point = {"pi": [str(tuple(x)) for x in enc.GTR_PI], "s": [str(tuple(x)) for x in enc.GTR_S],
                  "alpha": str(tuple(enc.ALPHA)), "ncat": enc.NCAT}
    if apr.get("pinned_point") != want_point:
        refuse(f"the assembly's pinned point {apr.get('pinned_point')} is not the engine's pinned point {want_point}")
    pg = ares.get("partition_gate") or {}
    if not (pg.get("passed") is True and str(pg.get("deficit")) == "0" and pg.get("leaves") == ares.get("leaves")):
        refuse(f"the assembly's partition gate did not pass with deficit 0 on every leaf: {pg} / leaves {ares.get('leaves')}")
    if ares.get("engine_model_path") != "gtr":
        refuse(f"the assembly's engine model path is {ares.get('engine_model_path')!r}, not the v3 GTR path")
    if aasm.get("orphans_dropped") != 0:
        refuse(f"the assembly dropped {aasm.get('orphans_dropped')!r} orphan cells (a torn tail); an exact receipt "
               f"names an assembly with none")
    if not re.fullmatch(r"[0-9a-f]{64}", str(aasm.get("source_sha256"))) or not isinstance(aasm.get("source_lines"), int):
        refuse(f"the assembly names no source checkpoint sha / line count: {aasm.get('source_sha256')!r} / "
               f"{aasm.get('source_lines')!r}")
    # the run's clock and precision are READ FROM RECORD, never typed: a
    # 'run' block of the assembly record when the assembler wrote one
    # (minutes / prec / procs / wall_s), else the precision is the run entry's
    # own default -- the run log's CELLS_LOG line names the entry (stage2_v3,
    # bound below), whose `prec` default is read from the SHIPPED lane's
    # signature (inspect: a bound constant of the code that ran, never a regex
    # over the engine's text) -- and the clock is recorded as NOT on record
    run_rec = (asm.get("run") if isinstance(asm.get("run"), dict) else
               apr.get("run") if isinstance(apr.get("run"), dict) else {})
    prec_src = None
    entry_prec = inspect.signature(r2v3.stage2_v3).parameters["prec"].default
    if isinstance(run_rec.get("prec"), int):
        prec, prec_src = int(run_rec["prec"]), "the assembly record's run block"
    elif isinstance(ares.get("prec"), int):
        prec, prec_src = int(ares["prec"]), "the assembly record's result block"
    else:
        if not isinstance(entry_prec, int):
            refuse("the run's precision is on no record: the assembly record carries no prec and the run entry "
                   "lanes.r2v3.stage2_v3 has no integer prec default")
        prec, prec_src = int(entry_prec), ("the run entry's own default: lanes.r2v3.stage2_v3(prec=<n>) read from "
                                           "the shipped lane's signature (inspect.signature); the run was launched "
                                           "at the entry's default precision")
    if prec != entry_prec:
        refuse(f"the recorded assembly precision is {prec}, not the run entry's {entry_prec}; a receipt at another "
               f"precision would contradict the entry's own default")
    minutes_rec = run_rec.get("minutes")
    minutes_on_record = isinstance(minutes_rec, (int, float)) and not isinstance(minutes_rec, bool)
    # the front door's clock argument: the recorded clock when on record; the
    # call below builds the certificate from the ASSEMBLED result and runs no
    # clock, so with no clock on record the argument is 0.0 (the true clock of
    # that call); the certificate's budget_minutes is then set to null with
    # its reason (below), never left at that call's 0.0
    minutes_fd = float(minutes_rec) if minutes_on_record else 0.0
    # the run log's recorded facts (REQUIRED, argparse enforces it: the run's
    # wall, its process count, its engine entry and its printed pins are
    # run-log facts on no other record): never typed, read off the log -- the
    # JOINED line's procs and tag (its host name is never read), the CELLS_LOG
    # line's RESUME <entry> text and the three pin prefixes it prints, the last
    # [round] line's round / leaves / wall
    raw_log = open(a.run_log, "rb").read()
    txt = raw_log.decode("utf-8", errors="replace")
    mj = re.search(r"^JOINED .*? procs (\d+) tag (\S+)", txt, re.M)
    mc = re.search(r"^CELLS_LOG \S+ RESUME (stage2_v3\(.*?\)) pins v3 ([0-9a-f]+) v2 ([0-9a-f]+) v1 ([0-9a-f]+)\s*$",
                   txt, re.M)
    rounds = re.findall(r"^\[round (\d+)\] leaves=(\d+) .*? t=(\d+)s", txt, re.M)
    if mj is None:
        refuse("the run log carries no JOINED line (procs and tag): the run's process count and tag are on no record")
    if mc is None:
        refuse("the run log carries no CELLS_LOG ... RESUME stage2_v3(...) pins v3 .. v2 .. v1 .. line: the run's "
               "engine entry and printed pins are on no record")
    if not rounds:
        refuse("the run log carries no [round] line: the run's wall is on no record")
    pins_printed = {"r2_enclosure_v3": mc.group(2), "r2_enclosure_v2": mc.group(3), "r2_enclosure": mc.group(4)}
    for k, pref in pins_printed.items():
        if len(pref) < 12 or not PIN_SHA256[k].startswith(pref):
            refuse(f"the run log's printed engine pin {k} {pref} is not a prefix of this package's pin "
                   f"{PIN_SHA256[k][:16]}...: the run ran on another engine")
    entry = mc.group(1)
    mt = re.search(r"tag='([^']*)'", entry)
    run_log = {"log": os.path.basename(a.run_log), "log_sha256": hashlib.sha256(raw_log).hexdigest(),
               "lines": txt.count("\n"), "procs": int(mj.group(1)), "tag": mj.group(2),
               "entry": entry, "entry_tag": (mt.group(1) if mt else None),
               "engine_pins_prefix": pins_printed,
               "engine_pins_prefix_note": "the pin prefixes the run printed on its CELLS_LOG line, each bound here to "
                                          "the package's pin table (a mismatch refuses the receipt)",
               "last_round": {"round": int(rounds[-1][0]), "leaves": int(rounds[-1][1]), "wall_s": int(rounds[-1][2])},
               "note": "facts read off the run's own log (the JOINED line's procs and tag; the CELLS_LOG line's "
                       "RESUME entry and printed pins; the last [round] line's round, leaves and wall); the log is "
                       "named by its basename and sha256; the host name the log prints is never read"}
    if run_log["tag"] != apr.get("tag") or run_log["entry_tag"] != apr.get("tag"):
        refuse(f"the run log's tag {run_log['tag']!r} / entry tag {run_log['entry_tag']!r} is not the assembly "
               f"record's {apr.get('tag')!r}")
    last = run_log["last_round"]
    if int(ares["leaves"]) < last["leaves"]:
        refuse(f"the assembly's leaf count {ares['leaves']} is below the run log's last printed round "
               f"({last['leaves']} leaves at round {last['round']}): the log is not this checkpoint's run, or it "
               f"ran past the checkpoint")
    # the run block's process count and wall: the assembly record's run block
    # where it carries them, else the run log's (the JOINED line; the last
    # [round] line) -- each with its source named
    if isinstance(run_rec.get("procs"), int) and not isinstance(run_rec.get("procs"), bool):
        procs_run, procs_src = int(run_rec["procs"]), "the assembly record's run block"
    else:
        procs_run, procs_src = run_log["procs"], "the run log's JOINED line (producer.assembly.run_log.procs)"
    if isinstance(run_rec.get("wall_s"), (int, float)) and not isinstance(run_rec.get("wall_s"), bool):
        wall_run, wall_src = float(run_rec["wall_s"]), "the assembly record's run block"
    else:
        wall_run, wall_src = last["wall_s"], ("the run log's last [round] line (producer.assembly.run_log.last_round: "
                                              "the wall at that round's leaves, below the assembled leaf count)")

    # ---- (2) the assembled engine result, as stage2_v3 would have returned it ----
    r2v3.preflight_v3()                # flint, the fork start method, every engine pin sha-verified
    from flint import fmpq
    def q(s):
        f = Fraction(s)
        return fmpq(f.numerator, f.denominator)
    mid, rad = q(ares["Z_mid"]), q(ares["Z_rad"])
    if not (mid - rad == q(ares["Z_lo"]) and mid + rad == q(ares["Z_hi"])):
        refuse("the assembly's Z_lo / Z_hi are not Z_mid -/+ Z_rad (exact)")
    # the engine case name carries the assembler's process id as its last
    # '_<digits>' segment (lanes.r2._materialize_case's case_name): scrubbed
    # here -- a producing-host process id is not part of the record
    case_rec = str(ares.get("engine_case") or "")
    case_scrubbed = re.sub(r"_\d+$", "", case_rec)
    res = {"case": case_scrubbed, "model": "gtr", "tag": apr.get("tag"), "mid": mid, "rad": rad,
           "leaves": int(ares["leaves"]), "wall_s": float(aasm.get("engine_wall_s")), "prec": prec,
           "procs": 0, "partition_gate": pg, "v3": True, "box_path": "v3", "engine_model_path": "gtr"}
    asked = {}

    def stage2_v3_assembled(ds_, topology, pi_pairs, s_pairs, alpha_pair, ncat, minutes=5.0,
                            target_nats=0.05, procs=None, prec=128, tag=None, verbose=False):
        # the front door must ask for exactly the recorded point on the recorded fixture
        got = {"pi": [str(tuple(x)) for x in pi_pairs], "s": [str(tuple(x)) for x in s_pairs],
               "alpha": str(tuple(alpha_pair)), "ncat": ncat}
        if not (ds_.sha256 == ds.sha256 and topology == "12|34" and got == want_point and prec == res["prec"]):
            refuse(f"the front door asked for {got} at prec {prec} on {ds_.sha256[:16]}..., not the assembled "
                   f"point {want_point} at prec {res['prec']} on {ds.sha256[:16]}...")
        asked.update(dict(point=got, prec=prec, minutes=minutes, topology=topology))
        return dict(res)

    saved = r2v3.stage2_v3
    r2v3.stage2_v3 = stage2_v3_assembled
    try:
        rep = evidence(ds, "12|34", model="GTR+G", register="R2", minutes=minutes_fd, procs=1, prec=prec)
    finally:
        r2v3.stage2_v3 = saved
    if not asked:
        refuse("the front door did not route through lanes.r2v3.stage2_v3 (no certificate from the assembly)")
    cert = rep.certificate
    encb = cert.get("enclosure") or {}
    if not (encb.get("Z_lo") == ares["Z_lo"] and encb.get("Z_hi") == ares["Z_hi"]
            and (cert.get("node_count") or {}).get("leaves") == int(ares["leaves"])
            and cert.get("partition_gate") == pg and cert.get("box_path") == "v3"):
        refuse("the certificate the route built does not carry the assembled endpoints / leaves / gate")
    # the certificate's compute-provenance fields describe the RUN, not the
    # ship call: wall_seconds := the run's own wall as the run log's last
    # [round] line records it (the assembler's replay wall stays in
    # producer.assembly.engine_wall_s), and that wall belongs to the ROUND the
    # line records -- wall_seconds_round carries the round, its leaves and its
    # wall beside the assembled leaf count (node_count.leaves, the
    # checkpoint's, >= that round's leaves, bound above); the wall at the
    # assembled state is on no record and none is typed; the ship process's
    # capability snapshot is replaced by a marker -- the producing host's
    # snapshot is not on the assembly record and the ship host's is not the
    # producer's
    cert["wall_seconds"] = float(last["wall_s"])
    cert["wall_seconds_round"] = {"round": last["round"], "leaves": last["leaves"], "wall_s": last["wall_s"],
                                  "assembled_leaves": int(ares["leaves"]),
                                  "note": "the round the wall belongs to: the last [round] line the run printed "
                                          "(producer.assembly.run_log.last_round); the assembled leaf count is "
                                          "node_count.leaves (the checkpoint's) and is >= this round's leaves -- "
                                          "the cells between the last printed line and the checkpoint carry no "
                                          "printed wall, so the wall at the assembled state is on no record"}
    cert["wall_seconds_source"] = ("the run's own wall at the last printed round: the last [round] line of the run "
                                   "log (wall_seconds_round: its round, leaves and wall beside the assembled leaf "
                                   "count; producer.assembly.run_log.last_round, the log named by basename and "
                                   "sha256) -- not the wall at the assembled leaf count, which is on no record; the "
                                   "assembler's replay wall is producer.assembly.engine_wall_s, not this field")
    if minutes_on_record:
        cert["budget_minutes"] = float(minutes_rec)
        cert["budget_minutes_source"] = "the assembly record's run block (the run's recorded clock)"
    else:
        cert["budget_minutes"] = None
        cert["budget_minutes_source"] = ("null: the run's clock is on no record (the assembly record carries no run "
                                         "block); the certificate was built from the assembled result by a call "
                                         "that ran no clock -- nothing is typed in its place")
    cert["capability_snapshot"] = {"omitted": True,
                                   "note": "the producing host's capability snapshot is not on the assembly "
                                           "record and the ship process's is not the producer's; the engine "
                                           "pins the run used are bound in producer.engine_pins and the "
                                           "certificate's engine block"}

    # ---- (3) the certificate verifies: with the dataset, without it, after a round trip ----
    def summ(r):
        return {"ok": r["ok"], "n_performed": r["n_performed"], "n_skipped": r["n_skipped"],
                "failed": [c["check"] for c in r["checks"] if c["status"] == "fail"],
                "skipped": [c["check"] for c in r["checks"] if c["status"] == "skipped"]}
    v_with = summ(px.verify_certificate(cert, dataset=ds))
    v_without = summ(px.verify_certificate(cert))
    v_round = summ(px.verify_certificate(json.loads(json.dumps(cert)), dataset=ds))
    for name, v in (("with the dataset", v_with), ("without the dataset", v_without), ("after a JSON round trip", v_round)):
        if not (v["ok"] and not v["failed"]):
            refuse(f"the certificate does not verify {name}: {v['failed'][:3]}")

    # ---- (4) the receipt ----
    pr = producer(__file__, ENGINE_PIN_KEYS)
    # the ship host's core count is not the run's: dropped (the run's process
    # count is producer.assembly.run_log.procs); the interpreter and platform
    # strings stay -- they describe the ship step, the process that built and
    # verified the embedded certificate
    pr.pop("cores_logical", None)
    # record-relative by construction: basenames only (the ship step would reduce
    # an absolute token the same way; here nothing rooted is ever written)
    pr["launch"] = reduce_launch(" ".join([os.path.basename(sys.argv[0])] + sys.argv[1:]))
    pr["dataset"] = ds_block
    pr["assembly"] = {
        "record": os.path.basename(a.assembly), "record_sha256": hashlib.sha256(asm_raw).hexdigest(),
        "assembler_script": apr.get("script"), "assembler_script_sha256": apr.get("script_sha256"),
        "path": aasm.get("path"), "tag": apr.get("tag"), "engine_case": case_scrubbed,
        "engine_case_note": "the assembler's process-id suffix ('_<pid>') removed from the recorded case name",
        "pinned_point": apr.get("pinned_point"), "engine_model_path": ares.get("engine_model_path"),
        "source_checkpoint": os.path.basename(str(aasm.get("source_checkpoint"))),
        "source_sha256": aasm.get("source_sha256"), "source_lines": aasm.get("source_lines"),
        "source_bytes": aasm.get("source_bytes"), "orphans_dropped": aasm.get("orphans_dropped"),
        "gate_line": aasm.get("gate_line"),
        "replay_wall_s": aasm.get("replay_wall_s"), "engine_wall_s": aasm.get("engine_wall_s"),
        "memory_peak_kb": aasm.get("ru_maxrss_kb"),
        "memory_peak_note": "ru_maxrss of the assembler process (kB), as the assembly record reports it",
        "assembled_started_utc": apr.get("started_utc"), "assembled_finished_utc": apr.get("finished_utc"),
        "assembly_wall_s": apr.get("wall_s"),
        "run": {"script": None,
                "script_source": ("not recorded: the run log names no launch script (its JOINED line carries the "
                                  "process id, start stamp, cgroup, process count and tag; its CELLS_LOG line the "
                                  "cells log, the engine entry and the engine pins) and the assembly record's "
                                  "script field is the ASSEMBLER's (producer.assembly.assembler_script), not the "
                                  "run's -- null, nothing typed in its place"),
                "entry": run_log["entry"],
                "entry_source": ("the run log's CELLS_LOG line, RESUME <entry>: the engine entry the run resumed "
                                 "under, as the run printed it (the tag it carries is the assembly record's, bound; "
                                 "the arguments the run elided are on no record)"),
                "minutes": (float(minutes_rec) if minutes_on_record else None),
                "minutes_on_record": bool(minutes_on_record),
                "prec": prec, "prec_source": prec_src,
                "procs": procs_run, "procs_source": procs_src,
                "wall_s": wall_run, "wall_s_source": wall_src,
                "note": ("a long checkpointed run: the engine's cells log is the checkpoint (resume by tag); every "
                         "value here is read off a record and its source named -- the assembly record's run block "
                         "where it carries one, else the run log (procs, wall_s, entry) or the run entry's own "
                         "default (prec, prec_source); a value on no record is null by name (script) -- nothing "
                         "here is typed; the certificate's budget_minutes is the recorded clock when on record and "
                         "otherwise null (budget_minutes_source), and its wall_seconds the run's wall from the run "
                         "log's last [round] line, bound to that round (wall_seconds_round, wall_seconds_source)")},
        "run_log": run_log,
    }
    pr["certificate_builder"] = ("px.evidence(ds, '12|34', model='GTR+G', register='R2') with lanes.r2v3.stage2_v3 "
                                 "replaced for that one call by a function returning the assembled engine result "
                                 "(mid, rad exact; leaves; prec; partition_gate; box_path 'v3'; engine_model_path "
                                 "'gtr') after checking the front door asked for the recorded point on the recorded "
                                 "fixture; the wrapper (evidence -> _run_r2_gtr -> certs.r2_block / "
                                 "certs.base_certificate) is the live route's; then wall_seconds := the run's wall "
                                 "from the run log's last [round] line, bound to that round (wall_seconds_round; "
                                 "wall_seconds_source names it), budget_minutes := the recorded "
                                 "clock or null with budget_minutes_source, and capability_snapshot := an "
                                 "'omitted' marker (the ship process's snapshot is not the producer's); the "
                                 "replay wall and the run's facts are above")
    pr["front_door_asked"] = asked
    print("PRODUCER " + json.dumps(pr, sort_keys=True), flush=True)
    lo_f, hi_f = encb.get("logZ_lo_float"), encb.get("logZ_hi_float")
    two = Fraction(encb["Z_lo"]) > 0
    leg = {"register": rep.register, "interval": list(rep.interval), "width_nats": rep.width,
           "one_sided": rep.one_sided, "two_sided": two,
           "leaves": (cert.get("node_count") or {}).get("leaves"),
           "pinned_point": cert.get("pinned_point"), "partition_gate": cert.get("partition_gate"),
           "box_path": cert.get("box_path"), "engine_pin": (cert.get("engine") or {}).get("pin"),
           "Z_lo": encb.get("Z_lo"), "Z_hi": encb.get("Z_hi"), "logZ_enclosure": encb.get("logZ_enclosure"),
           "verify": {"with_dataset": v_with, "without_dataset": v_without, "json_round_trip": v_round},
           "certificate": cert}
    out = {"producer": pr, "legs": {LEG: leg}}
    # no rooted path in the TEXT of what this script writes itself (the launch
    # line, the key=value form included; the dataset and assembly blocks with
    # the run's facts), asserted on the serialized blocks before the receipt is
    # written; the certificate's engine paths and the producer's repository
    # toplevel are the ship step's to rewrite, and scripts/ship_r2_receipts.py
    # asserts the WHOLE shipped receipt text afterwards
    own = {k: pr.get(k) for k in ("launch", "dataset", "assembly", "certificate_builder", "front_door_asked")}
    frag = rooted_in_text(json.dumps(own, default=str))
    if frag:
        refuse(f"{len(frag)} rooted path fragment(s) in the receipt's own blocks, e.g. {frag[0][:80]!r}")
    print(f"RESULT {LEG} model=GTR+G register={rep.register} two_sided={two} interval=[{lo_f}, {hi_f}] "
          f"width={rep.width} leaves={leg['leaves']} gate={pg.get('passed')} deficit={pg.get('deficit')} "
          f"verify_with={v_with['n_performed']}/{v_with['n_skipped']}skipped "
          f"without={v_without['n_performed']}/{v_without['n_skipped']}skipped "
          f"roundtrip={v_round['n_performed']}/{v_round['n_skipped']}skipped {stamp()}", flush=True)
    out["producer"]["finished_utc"] = stamp()
    with open(a.out, "w") as f:
        json.dump(out, f, indent=1, default=str)
    print(f"DONE receipt {a.out} sha256 {sha_file(a.out)} {stamp()}", flush=True)


if __name__ == "__main__":
    main()
