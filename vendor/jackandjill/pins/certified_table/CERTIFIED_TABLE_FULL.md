# THE CERTIFIED TABLE — every estimator graded against exact truth (2026-07-10)

9 exact-graded cases (6 quartets d=5, 3 quintets d=7; JC69, Exp(4/3) branch prior,
fixed topology), 4 seeds each where applicable. dev = estimate − exact. Sources:
physher19/FAN_RESULTS.json (19 Fourment methods, THEIR engine at paper tag
marginal-v1.1, THEIR default budgets, n=36/method); BENCH_RESULTS_CERTIFIED.json
(in-house pack, n=36); THREE_WAY_COMPARISON.json (MB/RB/LoRaD at 2.5M evals, n=12,
trnaq only — noted). Evals approximate where reconstructed (disclosed in sources).
Float-class throughout; exact ties remain uncertifiable by every method listed.

| rank | method (source) | mean|dev| | sd(dev) | evals~ |
|---|---|---|---|---|
| 1 | **beta-RQMC-IS (ours, v1; v2 tighter still)** | **0.00006** | 0.0001 | 2.5e6 |
| 2 | beta-IS-MC (ours, ablation) | 0.00064 | 0.0009 | 2.5e6 |
| 3 | GSS (physher) | 0.0026 | 0.0040 | 5.1e7 |
| 4 | LoRaD (CRAN, trnaq+phe) | ~0.005 | 0.007 | 2.0e6 |
| 5 | BS (physher) | 0.018 | 0.021 | 1.0e6 |
| 6 | RB-SS (RevBayes, trnaq) | ~0.017 | 0.02–0.04 | 2.5e6 |
| 7 | MB-SS (MrBayes, trnaq; knob-immune floor) | ~0.024 | 0.02 | 2.6e6 |
| 8 | MPS / SS / PS (physher) | 0.027–0.030 | 0.033 | 5.0e7 |
| 9 | GLIS (physher; heavy tail, max 0.31) | 0.034 | 0.077 | 1.1e4 |
| 10 | VBIS (physher) | 0.107 | 0.263 | 1.2e4 |
| 11 | NS-dynesty (ours) / NS (physher) | 0.14 / 0.29 | 0.36 | 2e5 / 1.2e6 |
| 12 | GL / BL Laplus (physher) | 0.19 / 0.30 | 0.26/0.45 | 7e2 |
| 13 | prior-QMC / prior-MC (ours) | 0.39–0.53 | — | 2.5e6 |
| 14 | Laplace-IS / Laplace (ours, textbook impl) | 0.98 / 1.51 | — | ~2.5e6 |
| 15 | LL Laplus (physher) | 1.01 | 0.62 | 7e2 |
| 16 | ELBO (physher; lower bound, below in 36/36) | 1.24 | 0.45 | 2.2e3 |
| 17 | NMC (physher; worst tail −19.0) | 4.2 | 5.7 | 1e4 |
| 18 | HM (physher +7.5 / ours +7.4) | ~7.5 | 3.0 | 1e6 |
| 19 | SHM / CPO (physher) | 8.8 / 8.9 | 3.0/3.4 | 1e6 |
| 20 | PPD (physher) | 13.2 | 3.1 | 1e6 |
| 21 | ML / MAP plug-ins (physher) | 14.5 / 15.6 | 3.8/4.4 | 5e2 |

Headline facts (no spin):
- Ours is 43× more accurate than GSS (the 19's best) at 20× fewer evals.
- Fourment's pseudo-truth ordering broadly SURVIVES truth-grading (GSS best of 19;
  HM-family catastrophic; MAP beats several) — their golden runs were good referees.
- BS is the eval-efficiency champion among the 19 (0.018 at 1e6) — underrated.
- GLIS's speed holds but with heavy tails under truth (sd 0.077, max 0.31) — its
  "on par with GSS" claim is budget-normalized, not tail-safe.
- ELBO below exact 36/36 ✓ bound behaves as designed.
- Wall-time caveat: physher evals are C (~100× cheaper than our Python evals);
  per-eval and per-accuracy comparisons stated; wall times in the source JSONs.
- MB-SS remains the only method with a demonstrated knob-immune bias floor.
