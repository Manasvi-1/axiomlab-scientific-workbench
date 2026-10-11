# Baseline CI evidence — 11 October 2026

The [checked CI run](https://github.com/Manasvi-1/axiomlab-scientific-workbench/actions/runs/38138455059)
exercised commit `17d228d044b5924860a7735c5c2fd82cab989e56`.
These results supplement the historical delivery matrix; they do not replace
its original inputs, logs or timestamps.

| Check | Observed evidence |
|---|---|
| Source and repository hygiene | Distribution job passed |
| Distribution regression suite | 29 tests passed |
| Core application suite | 147 discovered; 135 passed and 12 optional HDF5 tests skipped |
| Optional observational importer | Separate observational-import job passed, including its 12 HDF5 tests |
| Portability | Application jobs passed on Ubuntu/Python 3.11 and Windows/Python 3.12 |
| Dashboard | Browser smoke job passed |
| GW calibration and robustness | Calibration job passed |
| Linux process identity | Matching Python and /proc PID check passed |
| amflow-kit | PASS_WITH_NOTICES on compatible Linux host |
| seedling | PASS_WITH_NOTICES on compatible Linux host |
| Docker | Image built; non-root identity and pinned-source checks passed; core application suite passed with the same 12 optional skips |

The process reports are retained in the run's `linux-process-batteries` artifact.
Those two batteries are no longer exclusively evidenced as host-blocked.
Their notices still limit coverage: a zero exit is not complete native-solver,
real-cgroup, model-artifact or historical-data validation.

## Distribution artifact

After the complete main-branch workflow succeeds, its `axiomlab-checked-release`
artifact contains a committed source ZIP and SHA-256 checksum. The packaging
script requires a clean main branch, checks pinned sources, removes remote
configuration from the bundled Git repository, and checks ZIP integrity.

## Remaining release gates

- Authentic FireFly reconstruction state, Kira reduction table and svalign
  reference bank for the three data-blocked packages.
- Built Kira, Blade/FiniteFlow and AMFlow.cpp solver paths with numerical smoke
  evidence, plus a completed JaCKandJill verdict.
- Pinned independent GW reference comparisons and their discrepancy reports.
- Expanded uncertainty and sampler validation before broader inference claims.
- Reviewed experiment orchestration and isolation before untrusted extensions.
- External scientific, security and licence review before a stable v1.0 claim.

These are incomplete requirements. CI success for the bounded baseline does
not mark the roadmap's future scientific milestones complete.
