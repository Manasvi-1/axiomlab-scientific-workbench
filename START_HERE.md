# AxiomLab Scientific Workbench 0.3.0

This repository contains the complete published source snapshots of six
BootLoops projects, all 50 toolkit packages, and the separate AxiomLab
dashboard. The scientific code retains its authorship and licenses.

## Open the dashboard

Install Python 3.11 or newer, open a terminal in this directory, and run:

```sh
python workbench.py app
```

Open <http://127.0.0.1:8765>. On Linux, the command may be `python3`.
The dashboard provides four exact-arithmetic tools and four bounded gravitational-wave experiments. It does not expose all
50 scientific packages graphically.

## Use the scientific toolkit

Use Linux or WSL2 with Python 3.12:

```sh
python3 workbench.py setup --simulation
.venv/bin/python workbench.py doctor
.venv/bin/python workbench.py list
.venv/bin/python workbench.py test coalescer gatekeeper cutbasis
```

See [runtime setup](docs/ENGINES.md) for additional engines and each package's
`GUIDE.md` for the calculation inputs. Read [validation](docs/VALIDATION.md)
before interpreting a passing battery as evidence for your own research.

## Publish the repository

The local `main` branch is ready to push to an empty repository that you own.
Follow [PUBLISH.md](docs/PUBLISH.md). Preserve the included license and
attribution files. If this copy already has a remote, inspect it with
`git remote -v` before configuring a publishing destination.

Published source coverage is complete for the six pinned snapshots. Full
scientific runtime coverage is not: external engines, unavailable research
inputs, and platform-dependent tests remain explicitly reported.
