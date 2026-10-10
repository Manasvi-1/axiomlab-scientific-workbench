# Noise assumptions and scientific robustness

AxiomLab 0.4.0 adds `gw_sensitivity`, a bounded comparison of amplitude inference under uniform PSD scales. It makes changes in conditional precision visible without assigning probabilities to those alternatives. The browser shows an interval plot and a numerical table; the CLI and API retain the same data in the receipt.

```sh
cd apps/axiomlab
python -m axiomlab run examples/gw_sensitivity.json --out sensitivity-receipt.json
python -m axiomlab replay sensitivity-receipt.json
```

Use the amplitude tool's required inputs plus `psd_scales`: three to nine distinct finite values in `[0.25, 4]`, including `1`. Every scale runs the amplitude tool's numerical checks. Uniform rescaling must leave the maximum-likelihood amplitude unchanged and widen the posterior as noise increases. The reported interval envelope is a scenario range, not a marginalized credible interval. It excludes uncertainty in PSD shape, waveform physics, calibration, glitches and nonstationary noise.

## A negative control that exposes overconfidence

The reproducible campaign uses 512 prior-predictive injections per case. It draws independent unit-variance white samples in the time domain, separate from the application's frequency-domain noise generator. A normal prior generates the signed amplitude; the fixed template is held constant. All three cases pass their numerical comparisons.

| Experiment | True noise standard deviation | Assumed PSD scale | Coverage of nominal 90% interval |
|---|---:|---:|---:|
| Correctly specified noise | 1 | 1 | 461/512 = 90.04% |
| Underestimated noise | 2 | 1 | 309/512 = 60.35% |
| Corrected noise scale | 2 | 4 | 465/512 = 90.82% |

The deliberately wrong noise model loses coverage despite passing every arithmetic comparison. Correcting its known variance restores coverage in this experiment. This does not estimate a PSD from observations or establish coverage for real detector data.

Run `python scripts/validate_robustness.py` from the repository root. The [stored report](../reports/gw-robustness.json) contains the seed, source hashes, counts, Wilson intervals, posterior-rank diagnostics and acceptance checks. The calibration CI job repeats both this campaign and the original Gaussian calibration.

## Release checks

The 0.4.0 application suite has 107 tests, including 16 HTTP/input security regressions and four PSD-sensitivity regressions. The distribution suite has 23 tests. Package inspection checks that the wheel includes HTML, JavaScript, CSS and example data.

The preceding 0.3.0 release passed all four [GitHub CI jobs](https://github.com/Manasvi-1/axiomlab-scientific-workbench/actions/runs/38073235932), including browser automation. The expanded 0.4.0 browser job exercises eleven presets, the sensitivity plot, receipt replay/download, mobile layout, and an attempted inline script injection. Consult the commit's CI result for its final outcome.
