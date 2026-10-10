#!/usr/bin/env python3
"""Repository hygiene and pinned-source checks; not a full security/legal audit."""
from pathlib import Path
import json
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import workbench

REQUIRED = ["LICENSE", "NOTICE", "README.md", "THIRD_PARTY.md", "SECURITY.md", "CONTRIBUTING.md",
            "requirements.lock", "requirements-simulation.lock", "requirements-pari.lock", "docs/VALIDATION.md", "docs/ENGINES.md", "docs/PUBLISH.md",
            "vendor/bootloops/LICENSE", "vendor/bootloops/LICENSE-CONTENT", "vendor/bootloops/NOTICE",
            "vendor/skills/LICENSE", "vendor/skills/LICENSE-CONTENT", "vendor/kira/COPYING",
            "vendor/blade/LICENSE.md", "vendor/amflow-cpp/LICENSE", "vendor/jackandjill/LICENSE",
            "vendor/jackandjill/LICENSE-GPL-3.0", "vendor/jackandjill/LICENSE-CONTENT"]
TOKEN_PATTERNS = [rb"gh[pousr]_[A-Za-z0-9]{36,}", rb"github_pat_[A-Za-z0-9_]{50,}",
                  rb"AKIA[0-9A-Z]{16}", rb"-----BEGIN (?:RSA |EC |OPENSSH )?PRIVATE KEY-----"]


def main():
    issues = []
    integrity = workbench.source_check()
    issues.extend(integrity["problems"])
    issues.extend("missing required file: " + p for p in REQUIRED if not (ROOT / p).is_file())
    try:
        assert len(workbench.catalog()) == 50
    except (AssertionError, ValueError) as exc:
        issues.append("package catalog mismatch: " + str(exc))
    # Inspect tracked files when Git exists. Before initialization, inspect the
    # release tree while excluding environments and non-delivery run output.
    try:
        result = subprocess.run(["git", "ls-files", "-z"], cwd=ROOT, check=True, capture_output=True)
        paths = [ROOT / p.decode() for p in result.stdout.split(b"\0") if p]
        tracked = {p.relative_to(ROOT).as_posix() for p in paths}
        required_tracked = set(REQUIRED)
        lock = json.loads((ROOT / "UPSTREAM.lock.json").read_text())
        for snapshot in lock["snapshots"]:
            required_tracked.update(snapshot["path"] + "/" + name for name in snapshot["files"])
        issues.extend("not tracked in Git: " + name for name in sorted(required_tracked - tracked))
    except (OSError, subprocess.CalledProcessError):
        paths = [p for p in ROOT.rglob("*") if p.is_file() and not any(x in {".git", ".venv", "__pycache__"} for x in p.parts)]
    for p in paths:
        rel = p.relative_to(ROOT)
        if not p.is_file() or p.is_symlink():
            issues.append("missing or symlinked release file: " + str(rel))
            continue
        if p.stat().st_size > 95 * 1024 * 1024:
            issues.append("oversize GitHub file: " + str(rel))
        if p.suffix in {".pyc", ".sqlite3"} or ".venv" in rel.parts or p.name == ".env":
            issues.append("runtime/private file tracked: " + str(rel))
        data = p.read_bytes()
        if any(re.search(pattern, data) for pattern in TOKEN_PATTERNS):
            issues.append("credential-pattern review required: " + str(rel))
    report = {"ok": not issues, "pinned_files_verified": integrity["checked_files"], "files_scanned": len(paths),
              "issues": issues, "scope": "File hygiene, common credential patterns, source hashes and notice presence only. Not blanket rights, vulnerability, or scientific clearance."}
    print(json.dumps(report, indent=2))
    return int(bool(issues))


if __name__ == "__main__":
    raise SystemExit(main())
