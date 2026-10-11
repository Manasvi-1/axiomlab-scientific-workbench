"""External checkpoints for the local SQLite event chain.

An anchor is useful only if retained independently of the database and protected
from the same writer. These checkpoints are hashes, not digital signatures.
"""
from datetime import datetime, timezone
import json
from pathlib import Path
import re

from .core import InputError
from .store import Store

ANCHOR_FORMAT = "axiomlab-audit-anchor-v1"
MAX_ANCHOR_BYTES = 8192
HEX_256 = re.compile(r"[0-9a-f]{64}\Z")


def create_anchor(db, output):
    """Write a checked, nonempty chain checkpoint; never replace an existing file."""
    if not Path(db).is_file():
        raise InputError("An existing audit database is required.")
    store = Store(db)
    # Reserve the SQLite writer slot so the audit and checkpoint use a stable
    # history while concurrent application writers are blocked.
    with store.connect() as conn:
        conn.execute("BEGIN IMMEDIATE")
        audit = store.audit()
        if not audit["ok"]:
            raise InputError("Audit failed; refusing to anchor an inconsistent history.")
        if audit["events"] == 0:
            raise InputError("Cannot anchor an empty audit history.")
        anchor = {
            "format": ANCHOR_FORMAT,
            "sequence": audit["events"],
            "head_sha256": audit["head_hash"],
            "created_utc": datetime.now(timezone.utc).isoformat(),
            "disclaimer": "Not a signature or trusted timestamp. Protect this file separately from the database.",
        }
        output = Path(output)
        # Exclusive creation prevents accidental replacement of a trusted anchor.
        with output.open("x", encoding="utf-8") as stream:
            json.dump(anchor, stream, indent=2, sort_keys=True)
            stream.write("\n")
    return anchor


def verify_anchor(db, anchor_path):
    """Verify complete local history and that the saved chain prefix still exists."""
    if not Path(db).is_file():
        raise InputError("An existing audit database is required.")
    path = Path(anchor_path)
    with path.open("rb") as stream:
        raw = stream.read(MAX_ANCHOR_BYTES + 1)
    if len(raw) > MAX_ANCHOR_BYTES:
        raise InputError("Anchor exceeds the 8192-byte limit.")

    def unique_pairs(pairs):
        values = {}
        for key, value in pairs:
            if key in values:
                raise InputError("Anchor contains duplicate JSON keys.")
            values[key] = value
        return values

    try:
        anchor = json.loads(raw.decode("utf-8"), object_pairs_hook=unique_pairs)
    except (UnicodeError, ValueError, RecursionError) as exc:
        raise InputError("Invalid anchor JSON.") from exc
    if not isinstance(anchor, dict) or anchor.get("format") != ANCHOR_FORMAT:
        raise InputError("Unsupported audit anchor format.")
    sequence = anchor.get("sequence")
    head = anchor.get("head_sha256")
    if type(sequence) is not int or not 1 <= sequence <= 1_000_000_000:
        raise InputError("Anchor sequence is invalid.")
    if not isinstance(head, str) or not HEX_256.fullmatch(head):
        raise InputError("Anchor head SHA-256 is invalid.")

    store = Store(db)
    with store.connect() as conn:
        conn.execute("BEGIN IMMEDIATE")
        audit = store.audit()
        if not audit["ok"]:
            return {"verified": False, "reason": "Current database audit failed.", "audit": audit}
        if audit["events"] < sequence:
            return {"verified": False, "reason": "Anchored history was truncated.", "sequence": sequence, "events": audit["events"]}
        row = conn.execute("SELECT hash FROM events ORDER BY seq LIMIT 1 OFFSET ?", (sequence - 1,)).fetchone()
    matched = row is not None and row["hash"] == head
    return {
        "verified": matched,
        "reason": "Anchored prefix preserved." if matched else "Anchored history differs.",
        "sequence": sequence,
        "events": audit["events"],
        "anchor_head_sha256": head,
        "current_prefix_sha256": row["hash"] if row else None,
        "limit": "A local hash checkpoint, not authentication. Independent storage and access control are required.",
    }
