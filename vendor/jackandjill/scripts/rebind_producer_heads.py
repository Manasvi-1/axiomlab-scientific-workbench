#!/usr/bin/env python3
"""Re-bind the package_git_head every shipped record names to a commit that
RESOLVES in the delivered history, by the TREE.

A record's producer block names the package head the ship or measurement
step ran from.  A history rewrite that touches commit messages only (a
trailer strip) replaces every commit by one with the SAME tree, so the
recorded heads resolve to nothing in the delivered repository while the
trees they named survive.  This script, for every record it governs
(RECORDS: the five producer records gate V36 binds, the seven shipped
receipts whose producer blocks the PROVENANCE rows copy, and the two
certificate-fixture records -- every head they carry under any key ending
in 'git_head': the emitting package's, a source receipt's producer, the
scrub block's -- walked recursively; a superseded 'from_...' record is
never re-bound):

  * reads every key starting with 'package_git_head' (H, 40 hex);
  * resolves H^{tree} = T in THIS repository -- the pre-rewrite objects
    must still be present (a backup ref such as refs/original keeps them);
    a head that resolves nowhere REFUSES by name, never a guess;
  * finds H' = the EARLIEST commit in the delivered history (git rev-list
    --reverse HEAD) whose tree is T (H' == H when H already is one);
  * writes 'package_git_tree' = T beside the head (the key with 'head'
    replaced by 'tree') and, when H' != H, 'package_git_head' = H' and a
    'head_rebind' block {from, to, tree, why} beside it;
  * for a PROVENANCE record, copies each receipt's re-bound producer block
    into its row and recomputes the row's sha256_shipped (and the carried /
    rechecked text-scan shas) from the receipt's new bytes -- gate V36 holds
    the rows equal to the receipts' own blocks; for the 0.1.0 fixture record,
    refreshes a fixture's shipped_successor block that names a re-bound
    receipt (its receipt_sha256 to the receipt's new bytes, its
    producer_git_head to the re-bound head with the tree beside it, the
    previous values recorded in successor_rebind);
  * regenerates the PIN_SHA256 entry of every changed pinned file from the
    shipped bytes (never hand-typed) and prints the table.

Every other byte of every record is unchanged (indent=1 formatting kept,
asserted by a round trip).  --check reports without writing (exit 1 on an
unresolvable head).

    python3 scripts/rebind_producer_heads.py [--check]
"""
import argparse, hashlib, json, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.dirname(HERE)
sys.path.insert(0, PKG)
from phyloexact.lanes._pins import PIN_RELPATH   # noqa: E402

PINS_PY = os.path.join(PKG, "phyloexact", "lanes", "_pins.py")
# the receipts first (the PROVENANCE rows copy their producer blocks)
RECEIPTS = ("r2_measure_5min", "r2_measure_1min", "r2_measure_long_12site", "r2_measure_long_trnaq",
            "k3st_measure", "frontier_pilots", "jcr_r2_measure_ladder")
RECORDS = ("jcr_micro_force_ceiling", "r2_measure_run_logs", "r2_measure_provenance", "jcr_r2_measure_provenance",
           "frontier_measure_provenance", "cert_0_1_0_provenance", "cert_0_2_0_provenance")
# the certificate-fixture records carry heads under OTHER key names than the
# producer blocks (emitting_package.git_head, source.producer_git_head, the
# scrub block's package_git_head_before_scrub): every key ending in 'git_head'
# that is not a superseded 'from_...' record is re-bound with its tree beside
# it, wherever it sits in the record (a recursive walk)
FIXTURE_RECORDS = ("cert_0_1_0_provenance", "cert_0_2_0_provenance")
WHY = ("the producing history was rewritten after the record shipped (commit messages only: the tree of every "
       "commit is unchanged); the head re-bound to the commit of the same tree in the delivered history")


def sha(b):
    return hashlib.sha256(b).hexdigest()


def git(*args):
    """ONE isolated git invocation (phyloexact.validate._git_isolated:
    plumbing under a scratch HOME, every program-valued configuration key
    neutralised) -- the same reader the battery uses."""
    if PKG not in sys.path:
        sys.path.insert(0, PKG)
    from phyloexact.validate import _git_isolated
    rc, out, _err = _git_isolated(list(args), cwd=PKG)
    return (rc if rc is not None else 1), out.strip()


def dump(o):
    return json.dumps(o, indent=1)


def _load(path):
    raw = open(path, "rb").read()
    d = json.loads(raw)
    for tail in ("", "\n"):
        if (dump(d) + tail).encode("utf-8") == raw:
            return d, tail
    sys.exit(f"{os.path.relpath(path, PKG)}: the file does not round-trip through json (indent=1); refusing")


class Rebinder:
    def __init__(self):
        rc, top = git("rev-parse", "--show-toplevel")
        if rc != 0:
            sys.exit("not inside a git repository; nothing to re-bind against")
        rc, hist = git("rev-list", "--reverse", "HEAD")
        self.history = hist.splitlines()
        self.tree_of = {}
        self.first_by_tree = {}
        for c in self.history:
            rc, t = git("rev-parse", c + "^{tree}")
            self.tree_of[c] = t
            self.first_by_tree.setdefault(t, c)
        self.map = {}          # H -> (H', T)
        self.unresolved = []

    def resolve(self, head):
        if head in self.map:
            return self.map[head]
        rc, t = git("rev-parse", "--verify", "--quiet", head + "^{tree}")
        if rc != 0 or not re.fullmatch(r"[0-9a-f]{40}", t):
            self.unresolved.append(head)
            return None
        new = head if head in self.tree_of else self.first_by_tree.get(t)
        if new is None:
            self.unresolved.append(head)
            return None
        self.map[head] = (new, t)
        return self.map[head]

    def rebind_block(self, blk, log, where, any_git_head=False):
        """Re-bind every 'package_git_head*' key of one mapping in place --
        with ``any_git_head`` every key ENDING in 'git_head' (git_head,
        producer_git_head, package_git_head_before_scrub) that is not a
        superseded 'from_...' record: the tree key is the head key with
        'git_head' -> 'git_tree', the rebind key with 'git_head' ->
        'head_rebind'."""
        keys = [k for k in blk if (k.endswith("git_head") or k.startswith("package_git_head")) and not k.startswith("from_")] \
            if any_git_head else [k for k in blk if k.startswith("package_git_head")]
        for key in keys:
            head = blk.get(key)
            if not isinstance(head, str) or not re.fullmatch(r"[0-9a-f]{40}", head):
                continue
            res = self.resolve(head)
            if res is None:
                log.append(f"{where}.{key}: {head[:12]} resolves to NOTHING here")
                continue
            new, tree = res
            if key.startswith("package_git_head"):
                tkey = key.replace("package_git_head", "package_git_tree", 1)
                rkey = key.replace("package_git_head", "head_rebind", 1)
            else:
                tkey = key[:-len("git_head")] + "git_tree"
                rkey = key[:-len("git_head")] + "head_rebind"
            items = list(blk.items())
            out = {}
            for k, v in items:
                out[k] = v
                if k == key:
                    out[key] = new
                    out[tkey] = tree
                    if new != head:
                        out[rkey] = {"from": head, "to": new, "tree": tree, "why": WHY}
            blk.clear()
            blk.update(out)
            log.append(f"{where}.{key}: {head[:12]} -> {new[:12]} tree {tree[:12]}" + ("" if new != head else " (kept)"))

    def rebind_walk(self, obj, log, where):
        """Every mapping of a record walked; each re-bound with any_git_head."""
        if isinstance(obj, dict):
            self.rebind_block(obj, log, where, any_git_head=True)
            for k, v in list(obj.items()):
                self.rebind_walk(v, log, f"{where}.{k}")
        elif isinstance(obj, list):
            for i, v in enumerate(obj):
                self.rebind_walk(v, log, f"{where}[{i}]")


def _repin(changed):
    src = open(PINS_PY, encoding="utf-8").read()
    for key in changed:
        h = sha(open(os.path.join(PKG, PIN_RELPATH[key]), "rb").read())
        pat = re.compile(r'("%s": \()"[0-9a-f]{40}"\n(\s+)"[0-9a-f]{24}"\)' % re.escape(key))
        src, n = pat.subn(lambda m: '%s"%s"\n%s"%s")' % (m.group(1), h[:40], m.group(2), h[40:]), src)
        if n != 1:
            sys.exit(f"{key}: {n} PIN_SHA256 entries matched in _pins.py (expected exactly 1); refusing")
        print(f"PIN_SHA256[{key}] = {h}")
    open(PINS_PY, "w", encoding="utf-8").write(src)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    rb = Rebinder()
    log = []
    new_bytes = {}          # pin key -> bytes after the rebind
    receipts_prod = {}      # receipt file name -> its re-bound producer block
    changed = []
    for key in RECEIPTS + RECORDS:
        path = os.path.join(PKG, PIN_RELPATH[key])
        d, tail = _load(path)
        before = sha(open(path, "rb").read())
        if key in FIXTURE_RECORDS:
            rb.rebind_walk(d, log, key)
            by_pin = {rkey: name for name, (_p, rkey) in receipts_prod.items()}
            for row in (d.get("engine_bound_fixtures") or []):
                suc = ((row.get("source") or {}).get("shipped_successor")) if isinstance(row.get("source"), dict) else None
                if isinstance(suc, dict) and suc.get("pin_key") in by_pin:
                    rkey = suc["pin_key"]
                    prod = receipts_prod[by_pin[rkey]][0] or {}
                    new_sha = sha(new_bytes[rkey])
                    if suc.get("receipt_sha256") != new_sha or suc.get("producer_git_head") != prod.get("package_git_head"):
                        suc["successor_rebind"] = {"from_receipt_sha256": suc.get("receipt_sha256"),
                                                   "from_producer_git_head": suc.get("producer_git_head"),
                                                   "why": "the shipped successor receipt was re-bound (its producer head "
                                                          "re-bound by the tree after a history rewrite), so its bytes "
                                                          "and head changed; the previous values recorded"}
                        suc["receipt_sha256"] = new_sha
                        suc["producer_git_head"] = prod.get("package_git_head")
                        suc["producer_git_tree"] = prod.get("package_git_tree")
                        log.append(f"{key}.engine_bound_fixtures[{row.get('file')}].shipped_successor: sha {new_sha[:12]}, "
                                   f"head {str(prod.get('package_git_head'))[:12]}")
        else:
            if isinstance(d.get("producer"), dict):
                rb.rebind_block(d["producer"], log, f"{key}.producer")
        if key in RECEIPTS:
            receipts_prod[os.path.basename(PIN_RELPATH[key])] = (d.get("producer"), key)
        if key.endswith("_provenance") and isinstance(d.get("receipts"), list):
            for row in d["receipts"]:
                name = row.get("name")
                if name in receipts_prod:
                    prod, rkey = receipts_prod[name]
                    row["producer"] = json.loads(json.dumps(prod))
                    row["sha256_shipped"] = sha(new_bytes[rkey])
                    log.append(f"{key}.receipts[{name}]: producer copied from the receipt, sha256_shipped {row['sha256_shipped'][:12]}")
            for blk_name in ("carried_forward", "recheck"):
                blk = d.get(blk_name)
                ts = blk.get("text_scan") if isinstance(blk, dict) else None
                if isinstance(ts, dict):
                    for name, row_ts in ts.items():
                        if name in receipts_prod and isinstance(row_ts, dict) and "sha256_shipped" in row_ts:
                            row_ts["sha256_shipped"] = sha(new_bytes[receipts_prod[name][1]])
        out = (dump(d) + tail).encode("utf-8")
        new_bytes[key] = out
        if sha(out) != before:
            changed.append(key)
            if not a.check:
                open(path, "wb").write(out)
    for line in log:
        print(line)
    if rb.unresolved:
        print(f"UNRESOLVED heads: {sorted(set(rb.unresolved))}")
        sys.exit(1)
    print(f"{'would change' if a.check else 'changed'}: {changed}")
    if not a.check and changed:
        _repin(changed)


if __name__ == "__main__":
    main()
