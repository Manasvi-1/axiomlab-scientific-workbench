# Data gates

The full published source contains three declared data-gated packages. Their missing private research inputs are not a source-code omission that can be repaired with invented fixtures.

| Package | Required input | Contract |
|---|---|---|
| `ffcapital` | User-supplied FireFly `ff_save/` reconstruction state and declared coverage configuration | Synthetic controls may pass; harvesting real reconstruction state remains gated |
| `galois` | Explicit `svalign` directory or `GALOIS_CAMPAIGN_BANK` with the required reference banks | Exit 4 with a reason when reference data is absent |
| `frobenius-boundary` | PARI/GP for the first control; package-specific deformation/transport reference data for the data-gated members | Missing executable is a dependency failure; later missing data must be reported separately |

Read each `vendor/bootloops/tools/<package>/GUIDE.md` for schemas and explicit paths. Do not use training data as independent verification evidence. Other optional legs and the JaCKandJill GM lane also have banked-data requirements described in their own guides.

Reference inputs may be used through environment variables read by the original tools. The workbench inherits explicitly supplied variables. Relative paths should be converted to absolute paths because batteries run in temporary source copies. Keep private datasets outside the public repository.
