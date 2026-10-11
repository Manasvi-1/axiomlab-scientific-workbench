#!/usr/bin/env python3
"""Local entry point for the attributed AxiomLab scientific distribution.

Copyright (c) 2026 Manasvi Gowda P. SPDX-License-Identifier: MIT
"""
from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
from contextlib import nullcontext
from datetime import datetime, timezone
import hashlib
import importlib.metadata
import importlib.util
import json
import os
from pathlib import Path
import platform
import re
import shutil
import signal
import subprocess
import sys
import tempfile
import threading
import time
import venv

ROOT = Path(__file__).resolve().parent
JULIA_LOCK = threading.Lock()
BAD = {"FAILED", "TIMEOUT", "INTERNAL_ERROR"}
CORE_MODULES = ["mpmath", "sympy", "numpy", "python-flint", "pytest", "scipy", "PyYAML", "gmpy2", "networkx", "dynesty"]
CRASH = re.compile(r"(?:Traceback \(most recent call last\):|(?:[\w.]*)(?:Error|Exception|Exit):)")
DATA_REFUSAL = re.compile(r"^(?:DATA GATE:|REFUSED:|SELFTEST DATA-GATED REFUSAL:)\s+\S", re.M)


def atomic_json(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, name = tempfile.mkstemp(prefix=".report-", dir=path.parent)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as f:
            json.dump(data, f, indent=2, sort_keys=True)
            f.write("\n")
        os.replace(name, path)
    finally:
        Path(name).unlink(missing_ok=True)


def source_check(root=ROOT):
    """Check every pinned file. Hashes detect drift, not malicious rewrites."""
    lock = json.loads((root / "UPSTREAM.lock.json").read_text())
    checked, problems = 0, []
    for snapshot in lock["snapshots"]:
        base = root / snapshot["path"]
        actual = {str(p.relative_to(base)) for p in base.rglob("*") if p.is_file()
                  and "__pycache__" not in p.parts and p.suffix != ".pyc"}
        for name in sorted(actual - set(snapshot["files"])):
            problems.append(f"extra: {snapshot['name']}/{name}")
        for name, expected in snapshot["files"].items():
            file = base / name
            checked += 1
            if not file.is_file():
                problems.append(f"missing: {snapshot['name']}/{name}")
            elif file.is_symlink():
                problems.append(f"symlink: {snapshot['name']}/{name}")
            elif hashlib.sha256(file.read_bytes()).hexdigest() != expected:
                problems.append(f"changed: {snapshot['name']}/{name}")
    return {"checked_files": checked, "ok": not problems, "problems": problems}


def proc_consistent():
    if sys.platform != "linux":
        return False
    try:
        return int(Path("/proc/self/stat").read_text().split()[0]) == os.getpid()
    except (OSError, ValueError):
        return False


def doctor():
    packages = {}
    for name in CORE_MODULES + ["msprime", "tskit", "numba", "cypari2"]:
        try:
            packages[name] = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            packages[name] = None
    engines = {name: shutil.which(name) for name in ["julia", "gp", "kira", "fer64", "form", "amflow_cli", "fflowcli", "msolve", "Singular", "cmake"]}
    return {"python": sys.version, "platform": platform.platform(), "packages": packages,
            "engines": engines, "proc_pid_matches_python": proc_consistent(),
            "core_ready": sys.version_info >= (3, 12) and all(packages[n] for n in CORE_MODULES),
            "note": "Presence checks do not validate engine versions or numerical correctness."}


def catalog(root=ROOT):
    base = root / "vendor" / "bootloops"
    manifest = json.loads((base / "tools" / "BATTERIES.json").read_text())
    classes = dict(re.findall(r"\| `([A-Za-z0-9_.-]+)/` \|.*\| ([a-z-]+)", (base / "tools" / "README.md").read_text()))
    if set(manifest) != set(classes):
        raise ValueError("The upstream battery manifest and package index disagree")
    return {name: dict(entry, verification_class=classes[name]) for name, entry in manifest.items()}


def classify(rc, output, verification_class):
    if rc == -999:
        return "TIMEOUT"
    lines = [line.strip() for line in output.splitlines() if line.strip()]
    if rc == 0:
        # Conservative output flag: a mention may be an intentional control.
        # It is never promoted to complete scientific coverage.
        skipped = any(re.search(r"\bskip(?:s|ped|ping)?\b",
                               re.sub(r"\b(?:0|no)\s+skip(?:s|ped|ping)?\b", "", line, flags=re.I), re.I)
                      for line in lines)
        # Pytest may emit only compact progress when the retained log is
        # truncated before its summary. In that format, 's' denotes a skip.
        # Require a full progress line to avoid matching ordinary prose.
        compact_skipped = any(
            "s" in line and re.fullmatch(r"[.sFxXE]+(?:\s+\[\s*\d{1,3}%\])?", line)
            for line in lines
        )
        return "PASS_WITH_NOTICES" if skipped or compact_skipped else "PASS"
    # A wrapper footer must not hide an earlier exception. Only the pinned
    # packages' explicit refusal prefixes qualify; exit code 4 alone does not.
    if verification_class == "data-gated" and rc == 4 and DATA_REFUSAL.search(output) and not CRASH.search(output):
        return "BLOCKED_DATA"
    return "FAILED"


def command(cmd, cwd, env, timeout, logfile):
    """Run a fixed, repository-declared command; retain its full output."""
    start = time.monotonic()
    with open(logfile, "w", encoding="utf-8") as log:
        proc = subprocess.Popen(cmd, shell=True, executable="/bin/bash", cwd=cwd, env=env,
                                stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT,
                                start_new_session=True)
        try:
            rc = proc.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            rc = -999
        finally:
            # This session was created by this invocation, never attach to an
            # unrelated PID discovered from /proc.
            try:
                os.killpg(proc.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            proc.wait(timeout=10)
    output = Path(logfile).read_text(errors="replace")
    return rc, output, round(time.monotonic() - start, 3)


def battery(name, spec, workspace, reportdir, timeout, prepare_julia=False):
    base = workspace / "bootloops"
    package = base / "tools" / name
    record = {"package": name, "command": spec["cmd"], "verification_class": spec["verification_class"], "seconds": 0}
    uses_julia = "julia" in spec["cmd"] or (package / "Project.toml").is_file() or spec.get("serial", False)
    if "julia" in spec["cmd"] and not shutil.which("julia"):
        return dict(record, status="BLOCKED_DEPENDENCY", reason="Julia is not installed; see docs/ENGINES.md.")
    if name == "abacus":
        missing = [n for n in ["gp", "julia"] if not shutil.which(n)]
        if importlib.util.find_spec("cypari2") is None:
            missing.append("cypari2")
        if missing:
            return dict(record, status="BLOCKED_DEPENDENCY", reason="Required by the abacus battery: " + ", ".join(missing))
    if name == "frobenius-boundary" and not shutil.which("gp"):
        return dict(record, status="BLOCKED_DEPENDENCY", reason="The initial arithmetic control requires the PARI/GP executable gp.")
    if name in {"amflow-kit", "seedling"} and not proc_consistent():
        return dict(record, status="BLOCKED_PLATFORM", reason="The process-discovery tests require Linux /proc PIDs to match Python PIDs. This host remaps them, so process-discovery/termination tests cannot be validated here.")
    paths = [package / "src", base / "tools", package, base]
    env = dict(os.environ)
    env.update(PYTHONPATH=os.pathsep.join(map(str, paths)), PYTHONDONTWRITEBYTECODE="1", PYTHONUNBUFFERED="1",
               PATH=str(Path(sys.executable).parent) + os.pathsep + os.environ.get("PATH", ""),
               OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    env["BOOTLOOPS_KIRA_TOOLS"] = str(workspace / "kira" / "bootloops-tools")
    env["AMFLOW_CPP_SRC"] = str(workspace / "amflow-cpp")
    log = reportdir / f"{name}.log"
    with JULIA_LOCK if uses_julia else nullcontext():
        if prepare_julia and (package / "Project.toml").is_file() and shutil.which("julia"):
            rc, output, secs = command("julia --project=. -e 'using Pkg; Pkg.instantiate()'", package, env, timeout, reportdir / f"{name}-setup.log")
            if rc:
                return dict(record, status="TIMEOUT" if rc == -999 else "FAILED", reason="Julia environment preparation failed", returncode=rc, seconds=secs, tail=output[-3000:])
        rc, output, secs = command(spec["cmd"], package if spec.get("cwd") == "package" else base, env, timeout, log)
    return dict(record, status=classify(rc, output, spec["verification_class"]), returncode=rc,
                seconds=secs, log=log.name, tail=output[-4000:])


def test_toolkit(args):
    if os.name != "posix":
        raise ValueError("The scientific batteries use POSIX shell commands. Use WSL2 or Linux; the AxiomLab app also runs natively on Windows.")
    integrity = source_check()
    if not integrity["ok"]:
        print(json.dumps(integrity, indent=2))
        return 1
    entries = catalog()
    names = list(dict.fromkeys(args.packages)) if args.packages else sorted(entries)
    unknown = set(names) - set(entries)
    if unknown:
        raise ValueError(f"Unknown packages: {sorted(unknown)}")
    reportdir = Path(args.output).resolve()
    reportdir.mkdir(parents=True, exist_ok=True)
    result = {"schema": 1, "started_utc": datetime.now(timezone.utc).isoformat(),
              "environment": doctor(), "selected_packages": names, "results": {},
              "all_selected_pass_without_notices": False,
              "coverage_note": "PASS means the declared battery exited zero; it does not prove every numerical branch or external engine works. Notices are detected conservatively from output."}
    # Batteries write fixtures and receipts. Run in a disposable sibling layout
    # so neither upstream snapshots nor the user's working data are modified.
    with tempfile.TemporaryDirectory(prefix="axiomlab-batteries-") as temp:
        workspace = Path(temp) / "vendor"
        shutil.copytree(ROOT / "vendor", workspace)
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            futures = {pool.submit(battery, n, entries[n], workspace, reportdir, args.timeout, args.prepare_julia): n for n in names}
            for future in as_completed(futures):
                name = futures[future]
                try:
                    row = future.result()
                except Exception as exc:
                    row = {"package": name, "status": "INTERNAL_ERROR", "reason": f"{type(exc).__name__}: {exc}"}
                result["results"][name] = row
                print(f"{row['status']:>23}  {name}", flush=True)
                atomic_json(reportdir / "results.json", result)
    result["counts"] = dict(Counter(x["status"] for x in result["results"].values()))
    result["all_selected_pass_without_notices"] = all(x["status"] == "PASS" for x in result["results"].values())
    result["finished_utc"] = datetime.now(timezone.utc).isoformat()
    atomic_json(reportdir / "results.json", result)
    print(json.dumps(result["counts"], indent=2))
    failed = any(x["status"] in BAD for x in result["results"].values())
    if args.require_complete and not result["all_selected_pass_without_notices"]:
        return 2
    return int(failed)


def setup(args):
    if sys.version_info < (3, 12):
        raise ValueError("Scientific setup requires Python 3.12 or newer; Python 3.12 on Linux is the tested target.")
    target = ROOT / ".venv"
    if not target.exists():
        venv.create(target, with_pip=True)
    executable = target / ("Scripts/python.exe" if os.name == "nt" else "bin/python")
    subprocess.run([str(executable), "-m", "pip", "install", "--require-hashes", "-r", str(ROOT / "requirements.lock")], check=True)
    if args.simulation:
        subprocess.run([str(executable), "-m", "pip", "install", "--require-hashes", "-r", str(ROOT / "requirements-simulation.lock")], check=True)
    if args.pari:
        subprocess.run([str(executable), "-m", "pip", "install", "--require-hashes", "-r", str(ROOT / "requirements-pari.lock")], check=True)
    subprocess.run([str(executable), "-m", "pip", "check"], check=True)
    print(f"Ready: {executable} workbench.py doctor")
    return 0


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    p = sub.add_parser("setup", help="Create .venv and install hash-locked Python dependencies")
    p.add_argument("--simulation", action="store_true")
    p.add_argument("--pari", action="store_true", help="Install the pinned cypari2 bridge wheels (CPython 3.12 / Linux x86_64); the gp executable is separate")
    sub.add_parser("doctor", help="Inspect installed prerequisites")
    sub.add_parser("verify-source", help="Verify all pinned source files")
    sub.add_parser("list", help="List all upstream scientific packages")
    p = sub.add_parser("test", help="Run original toolkit batteries in disposable copies")
    p.add_argument("packages", nargs="*")
    p.add_argument("--jobs", type=int, default=4)
    p.add_argument("--timeout", type=int, default=300)
    p.add_argument("--output", default="reports/latest")
    p.add_argument("--prepare-julia", action="store_true", help="Allow Julia Pkg.instantiate downloads before applicable batteries")
    p.add_argument("--require-complete", action="store_true", help="Exit 2 if any selected package is blocked or has skip notices")
    p = sub.add_parser("app", help="Launch the AxiomLab scientific and gravitational-wave dashboard")
    p.add_argument("--port", type=int, default=8765)
    p = sub.add_parser("run", help="Run a toolkit script or module with the source paths configured")
    p.add_argument("package")
    p.add_argument("arguments", nargs=argparse.REMAINDER)
    args = parser.parse_args(argv)
    if args.action == "setup":
        return setup(args)
    if args.action == "doctor":
        result = doctor()
        print(json.dumps(result, indent=2))
        return 0 if result["core_ready"] else 1
    if args.action == "verify-source":
        result = source_check()
        print(json.dumps(result, indent=2))
        return 0 if result["ok"] else 1
    if args.action == "list":
        for name, spec in catalog().items():
            print(f"{name:22} {spec['verification_class']:12} {spec['cmd']}")
        return 0
    if args.action == "test":
        if not 1 <= args.jobs <= 32 or not 1 <= args.timeout <= 86400:
            parser.error("jobs must be 1..32 and timeout must be 1..86400 seconds")
        return test_toolkit(args)
    if args.action == "app":
        return subprocess.call([sys.executable, "-m", "axiomlab", "serve", "--port", str(args.port), "--db", str(ROOT / "data" / "axiomlab.sqlite3")], cwd=ROOT / "apps" / "axiomlab")
    if args.action == "run":
        if args.package not in catalog() or not args.arguments:
            parser.error("run requires a registered package and Python script/module arguments")
        base = ROOT / "vendor" / "bootloops"
        package = base / "tools" / args.package
        env = dict(os.environ, PYTHONPATH=os.pathsep.join(map(str, [package / "src", base / "tools", package, base])),
                   BOOTLOOPS_KIRA_TOOLS=str(ROOT / "vendor" / "kira" / "bootloops-tools"),
                   AMFLOW_CPP_SRC=str(ROOT / "vendor" / "amflow-cpp"))
        return subprocess.call([sys.executable, *args.arguments], cwd=package, env=env)
    return 1


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (ValueError, subprocess.CalledProcessError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        raise SystemExit(1)

