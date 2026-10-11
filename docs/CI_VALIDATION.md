# Current and historical CI evidence — 11 October 2026

## Latest checked main build: v0.11.0

GitHub Actions run [38164073297](https://github.com/Manasvi-1/axiomlab-scientific-workbench/actions/runs/38164073297)
passed all 12 jobs for commit `f13127014887366cffee3a9e4dc489e0d80b4359`.
This includes the complete application and distribution suites, HDF5 import,
Linux/Python 3.11 and Windows/Python 3.12 portability, browser automation,
scientific validation, Linux process batteries, Docker smoke checks, and the
checked release archive. The v0.11 source discovers 208 application tests;
the HDF5-dependent tests run in the pinned dependency job. The application
contains 14 built-in tools and 19 dependency-free examples.

The [checked v0.11 release artifact](https://github.com/Manasvi-1/axiomlab-scientific-workbench/actions/runs/38164073297/artifacts/11711218295)
is the canonical package for that commit. The report numbers below are
historical baseline evidence, not claims about later versions.

The v0.12 pull request run [38167554313](https://github.com/Manasvi-1/axiomlab-scientific-workbench/actions/runs/38167554313)
passed all 11 executed validation jobs on commit
`abd0fe2a7f1d0a0b599031d71a96767eddd45be7`, including 214 application tests
on Ubuntu/Python 3.11 and Windows/Python 3.12, 29 distribution tests, the
30-case nonspinning and eight-case aligned-spin LALSimulation campaign,
scientific-toolkit batteries, browser, HDF5 import, container and process
checks. Its release-archive job was skipped because pull-request runs do not
create main-branch release archives. The merge triggered the main-branch
release workflow separately.

The merged v0.13 pull request run [38168491071](https://github.com/Manasvi-1/axiomlab-scientific-workbench/actions/runs/38168491071)
passed all 11 executed validation jobs on final PR commit
`0fcf1088111baaa78a70b9ddc9ad08aa24aa1da3`. It passed 214 application tests
in the container and Linux/Windows matrices, all 29 distribution tests, the
30-case nonspinning and 40-case aligned-spin specialist campaign, and the
scientific, browser, observational-import, container and process checks. The
PR-only release-archive job was skipped by design; a local checked archive was
also built and its ZIP integrity and SHA-256 were verified. The local sandbox
still cannot bind the application test-server socket or install the optional
HDF5/LALSimulation wheels, so GitHub CI supplies the authoritative integration
evidence.

## Historical baseline run — 11 October 2026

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
| amflow-kit | PASS_WITH_NOTICES: 50 passed, 3 skipped; [log](../reports/linux-process-ci/amflow-kit.log) |
| seedling | PASS_WITH_NOTICES: 51 passed, 3 skipped; [log](../reports/linux-process-ci/seedling.log) |
| Docker | Image built; non-root identity and pinned-source checks passed; core application suite passed with the same 12 optional skips |

The process reports and full logs are archived in [the repository](../reports/linux-process-ci/results.json)
and retained in the run's `linux-process-batteries` artifact.
The [updated combined record](../reports/evidence-closure/combined-results.json)
now has 47 successful battery exits: 18 PASS, 29 PASS_WITH_NOTICES and 3 BLOCKED_DATA.
Historical source reports remain unchanged.
Those two batteries are no longer exclusively evidenced as host-blocked.
Their notices still limit coverage: a zero exit is not complete native-solver,
real-cgroup, model-artifact or historical-data validation.

## Distribution artifact

After the complete main-branch workflow succeeds, its `axiomlab-checked-release`
artifact contains a committed source ZIP and SHA-256 checksum. The packaging
script requires a clean main branch, checks pinned sources, removes remote
configuration from the bundled Git repository, and checks ZIP integrity.

## Remaining release gates recorded by the historical baseline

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

For current gaps, use the [versioned roadmap status](ROADMAP.md); later bounded
milestones have closed several items from this historical list, while native
engines, unavailable datasets and independent review remain open.
