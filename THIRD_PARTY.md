# Third-party source and license map

This index accompanies the original, unmodified notices. It is a packaging inventory, not a legal opinion or warranty of title. The exact license files are included and integrity-checked.

| Source subtree | Declared terms and controlling records |
|---|---|
| `vendor/bootloops/` | MIT code; CC BY 4.0 prose/figures; exceptions listed in `NOTICE` and `THIRD_PARTY.md` |
| `vendor/skills/` | MIT code/packaging; CC BY 4.0 documentation; `LICENSE`, `LICENSE-CONTENT`, `NOTICE` |
| `vendor/jackandjill/` | MIT code, CC BY 4.0 written pages; sequence-data terms and a GPL-3.0 parity fixture in `THIRD_PARTY.md` and `NOTICE` |
| `vendor/kira/` | GPL-3.0-or-later; `COPYING`, `AUTHORS`, `PATCHES.md`; component notices remain in source headers |
| `vendor/blade/` | MIT; `LICENSE.md`, original authors and changes in `PATCHES.md` |
| `vendor/amflow-cpp/` | MIT; `LICENSE`, `NOTICE`, original authors and changes in `PATCHES.md` |

Important mixed-license areas within BootLoops include:

- `tools/subtropica/src/lr_refine.jl` and its test: GPL-3.0-or-later, derived from HyperInt; see `tools/subtropica/NOTICE`.
- `tools/eichler/genus2/mestre_port.py`: GPL-2.0-or-later, derived from SageMath; see `tools/eichler/NOTICE`.
- `tools/formglue/form_hyper.py`: GPL-3.0-only; see `tools/formglue/NOTICE`.
- Reference datasets and adapted fixtures: see the upstream `THIRD_PARTY.md` and per-package provenance records for CC BY and other data terms.

The included GPL source and license texts remain available in full. They are not relicensed MIT. If you distribute modified versions or linked combinations, evaluate the obligations of those specific components. Preserve attribution and indicate modifications to CC BY content.

External packages installed from `requirements*.lock` are not copied into this repository. Their installed distributions carry their own license metadata. Native-engine installers may fetch further third-party dependencies; these are not covered by the root license. Fermat, Mathematica, model subscriptions, and unavailable reference banks are not bundled or represented as freely redistributable.

`scripts/release_check.py` verifies the presence and bytes of the included upstream license records. That automated check cannot establish patent clearance, trademark permission, or the provenance of every original upstream contribution.

## GWOSC observational fixture (0.5.0)

`apps/axiomlab/examples/gw_strain_check.json` and its packaged copy within `apps/axiomlab/axiomlab/data/examples.json` contain a cropped public GW150914 H1 data window under CC BY 4.0. [The data notice](apps/axiomlab/axiomlab/data/GWOSC_NOTICE.md) identifies providers, source, license and modifications. The MIT application license does not relicense these data.

## Optional specialist reference

`requirements-reference.lock` pins an external LALSuite wheel for separate validation runs. Its installed distribution declares GPL-2.0-or-later. It is not bundled or relicensed by AxiomLab. Preserve and review the installed distribution's original license metadata when redistributing it. The generated CycloneDX inventory lists declarations and source revisions; it does not certify every component's license or native transitive dependencies.
