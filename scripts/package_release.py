#!/usr/bin/env python3
"""Package a clean committed tree and a credential-free local Git repository.

Copyright (c) 2026 Manasvi Gowda P. SPDX-License-Identifier: MIT
"""
from pathlib import Path
import argparse
import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parents[1]


def git(*args, cwd=ROOT):
    return subprocess.check_output(["git", *args], cwd=cwd, text=True).strip()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "dist" / "AxiomLab_Scientific_Workbench_v0.12.0.zip")
    args = parser.parse_args()
    subprocess.run([sys.executable, str(ROOT / "scripts/release_check.py")], check=True)
    if git("status", "--porcelain", "--untracked-files=all"):
        raise SystemExit("Commit the intended release changes before packaging.")
    if git("branch", "--show-current") != "main":
        raise SystemExit("Package from the main branch.")
    commit = git("rev-parse", "HEAD")
    output = args.output.resolve()
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="axiomlab-release-") as temp:
        stage = Path(temp) / "axiomlab-scientific-workbench"
        # Use the normal Git transfer so unreachable local objects are not
        # copied into the delivered repository.
        subprocess.run(["git", "clone", "--quiet", "--no-local", str(ROOT), str(stage)], check=True)
        git("remote", "remove", "origin", cwd=stage)
        git("config", "core.filemode", "false", cwd=stage)
        # Remove only newly created clone metadata, which embeds the local
        # workspace path. No source or commit history is removed.
        shutil.rmtree(stage / ".git/logs", ignore_errors=True)
        (stage / ".git/FETCH_HEAD").unlink(missing_ok=True)
        shutil.rmtree(stage / ".git/hooks", ignore_errors=True)
        if git("remote", cwd=stage) or git("status", "--porcelain", cwd=stage):
            raise SystemExit("Staged release is not clean and destination-free.")
        if git("rev-parse", "HEAD", cwd=stage) != commit:
            raise SystemExit("Staged commit changed.")
        subprocess.run([sys.executable, "workbench.py", "verify-source"], cwd=stage, check=True)
        staged_zip = Path(temp) / "release.zip"
        with zipfile.ZipFile(staged_zip, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as archive:
            for path in sorted(stage.rglob("*")):
                if path.is_file():
                    if path.is_symlink():
                        raise SystemExit("Symlinks are not supported in this release: " + str(path))
                    archive.write(path, path.relative_to(Path(temp)).as_posix())
        with zipfile.ZipFile(staged_zip) as archive:
            if archive.testzip() is not None:
                raise SystemExit("ZIP integrity check failed.")
        shutil.copyfile(staged_zip, output)
    print(json.dumps({"archive": str(output), "bytes": output.stat().st_size,
                      "commit": commit, "sha256": hashlib.sha256(output.read_bytes()).hexdigest()}, indent=2))


if __name__ == "__main__":
    main()
