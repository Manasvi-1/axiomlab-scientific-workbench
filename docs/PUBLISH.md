# Publishing and releases

## Publish a local copy

The source archive includes a local Git repository on `main`. Create an empty GitHub repository in your account, without a generated README or license, then add the remote and push:

```sh
git status
python3 scripts/release_check.py
git remote add origin https://github.com/YOUR-USERNAME/axiomlab-scientific-workbench.git
git push -u origin main
```

Replace `YOUR-USERNAME` with the intended owner. If `origin` already exists, inspect it with `git remote -v` before making any changes. Use your credential manager or GitHub CLI to authenticate; do not put access tokens in the remote URL or source files.

If your archive extractor omitted `.git`, initialize a new repository and commit the full source tree. Some upstream ignore rules exclude published fixtures, so retain every file listed in `UPSTREAM.lock.json` and run the release check before pushing.

Keep `LICENSE`, `NOTICE`, `THIRD_PARTY.md`, the source inventory, and every component's original notices in the published tree.

## Make a release

1. Run the application and distribution tests from the README.
2. Run the scientific batteries affected by your changes, and keep their full reports.
3. Update the changelog and validation notes. Record missing engines, data, and incomplete checks explicitly.
4. Commit the intended release on `main` and confirm that the working tree is clean.
5. Create an archive:

```sh
python3 scripts/package_release.py --output dist/AxiomLab_Scientific_Workbench_v0.2.0.zip
```

The script checks the source inventory, packages a fresh clone without remotes or local runtime files, and prints the archive's SHA-256.

## Check GitHub Actions

The application/distribution workflow and selected scientific batteries run on pushes and pull requests. The complete toolkit workflow is manual. A passing application job does not establish full scientific coverage; inspect each workflow's logs and uploaded reports.

Repository administrators can choose required branch checks and enable private vulnerability reporting in GitHub settings. Those account settings are separate from the source distribution.
