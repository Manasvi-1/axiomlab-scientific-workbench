#!/usr/bin/env python3
"""Ship the STAGED GM CERTIFICATE fixture under pins/verifier_coverage/: the
GM R3 certificate the front door emits under gate V17 (d)'s construction --
a staged synthetic calibration record and the lane's deterministic stub
sampler (phyloexact.plants fixture r3_gm_staged: replicate values a function
of the seed and the replicate index only, the point their numpy mean, the SD
their numpy sample SD) -- recorded once, on an install that carries numba
(the GM route refuses without it), with the dataset's counts beside it and a
producer block (this script and its sha, the package head WITH ITS TREE and
its dirty flag through scripts/_producer.git_info; never a host or a path).
The plant registry reads the record through the pin layer (fixture
r3_gm_pinned, no capability class) so the GM lane's RECORD row -- reached by
every GM-labelled certificate on every host -- carries planted controls on
every install, numba or not; the honest record fails exactly the three
calibration rows (the package ships no GM calibration table), declared as the
plants' twin_fails.  Gate V36 holds the record's producer block under the ONE
head law like every other shipped record.  Ship from a COMMITTED clean tree.

The certificate's two rooted strings -- the synthetic calibration record's
temporary path and the GM lane module's absolute path -- are rewritten to
their basename / bundle-relative form (the record says so); every other byte
is as the front door emitted it.  The record is a single-file pin: regenerate
its PIN_SHA256 entry in phyloexact/lanes/_pins.py from the shipped bytes
(printed here; never hand-typed).

    python3 scripts/ship_gm_staged_fixture.py
"""
import hashlib, json, os, sys
from datetime import datetime, timezone

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.dirname(HERE)
sys.path.insert(0, PKG)
sys.path.insert(0, HERE)
import phyloexact                                                    # noqa: E402,F401  (FIRST: the pin finder then governs scripts/, so _producer loads from source, never a stale pyc)
from phyloexact import plants                                        # noqa: E402
from _producer import git_info                                       # noqa: E402  (through the finder)
from phyloexact.textscan import record_text_scan, record_text_clean  # noqa: E402

DEST = os.path.join(PKG, "pins", "verifier_coverage")
NAME = "GM_STAGED_CERTIFICATE.json"
PIN_KEY = "gm_staged_certificate"


def sha(b):
    return hashlib.sha256(b).hexdigest()


def _producer_block():
    g = git_info()
    if not g.get("package_git_head") or not g.get("package_git_tree"):
        sys.exit("refusing: no git head / tree to record (ship from a checkout of the delivered history)")
    if g.get("package_git_dirty") is not False:
        # True (dirty) AND 'undecidable' both refuse: a record's package_git_dirty is False only when the helper DECIDED
        # it by object (the delivered files' tree sha == HEAD's committed subtree), never by default
        sys.exit("refusing: the package tree is dirty or its dirty flag is undecidable (ship from a committed clean tree of the "
                 "package's own history: " + "; ".join(g.get("package_git_status", [])[:5]) + ")")
    return {"script": os.path.relpath(os.path.abspath(__file__), PKG),
            "script_sha256": sha(open(__file__, "rb").read()),
            "package_git_head": g["package_git_head"],
            "package_git_tree": g["package_git_tree"],
            "package_git_dirty": g["package_git_dirty"],          # decided False by object above (never hard-coded)
            "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")}


def _relativize(o, rewrites):
    """Rooted strings rewritten: a path under the package root to its
    bundle-relative form, any other rooted path to its basename."""
    if isinstance(o, dict):
        return {k: _relativize(v, rewrites) for k, v in o.items()}
    if isinstance(o, list):
        return [_relativize(v, rewrites) for v in o]
    if isinstance(o, str) and o.startswith("/"):
        new = os.path.relpath(o, PKG) if o.startswith(PKG + os.sep) else os.path.basename(o)
        rewrites.append({"to": new, "was_rooted": True})
        return new
    return o


def ship():
    cert, ds = plants.build_fixture("r3_gm_staged")          # refuses by name without numba
    rewrites = []
    cert = _relativize(cert, rewrites)
    rec = {"record": "the STAGED GM certificate: the GM R3 certificate the front door emits under gate V17 (d)'s construction "
                     "(a staged synthetic calibration record, the lane's deterministic stub sampler with numpy arithmetic), "
                     "recorded on an install carrying numba with its dataset's counts; the plant registry's fixture "
                     "r3_gm_pinned reads it through the pin layer so the GM lane's record row carries planted controls on "
                     "every install; its three calibration rows fail by name (the package ships no GM calibration table)",
           "dataset": {"counts": {"".join(k) if not isinstance(k, str) else k: int(v) for k, v in ds.counts.items()}, "taxa": list(ds.taxa),
                       "sha256": ds.sha256},
           "certificate": cert,
           "scrub": {"rule": "rooted path strings rewritten: a path under the package root to its bundle-relative form, the "
                             "synthetic calibration record's temporary path to its basename; every other byte as emitted",
                     "rewrites": rewrites},
           "producer": _producer_block()}
    text = json.dumps(rec, indent=1) + "\n"
    if not record_text_clean(record_text_scan(text.encode("utf-8"), rec)):
        sys.exit("refusing: the record's own text is not clean under the package's text rule")
    os.makedirs(DEST, exist_ok=True)
    with open(os.path.join(DEST, NAME), "w") as f:
        f.write(text)
    h = sha(text.encode("utf-8"))
    print(f"{NAME} written: point {cert['point']!r}, {len(rewrites)} rooted string(s) rewritten, dataset {rec['dataset']['counts']}")
    print(f'    "{PIN_KEY}": ("{h[:40]}"\n{" " * (len(PIN_KEY) + 7)}"{h[40:]}"),')
    return h


if __name__ == "__main__":
    ship()
