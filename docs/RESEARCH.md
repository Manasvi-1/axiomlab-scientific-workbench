# Gravitational-wave research notes

Checked 10 October 2026. Discovery used SciSpace, alphaXiv, Sider Scholar and an existing completed Undermind review. Primary arXiv abstracts were checked for the four entries below. This is a curated snapshot, not a claim to have found all new papers. Search indices returned both older relevant work and irrelevant matches; discovery rank was not treated as evidence of correctness. Wolfram checked symbolic equivalence of the Gaussian log-evidence expressions (result: zero difference); this checks algebra, not physics.

| Paper | Date | What informs AxiomLab | Implementation status |
|---|---|---|---|
| [Ando, gravitational-wave background without merger trees, 2610.06220](https://arxiv.org/abs/2610.06220) | 5 Oct 2026 | Direct integration can enable fast population inference; track population and noise assumptions | Preprint abstract reviewed; population model not implemented |
| [Garg & Cannon, ML surrogate waveforms, 2608.20222](https://arxiv.org/abs/2608.20222) | 20 Aug 2026 | Authors report posterior bias when recovering EOB targets with surrogate waveforms; numerical waveform metrics alone are insufficient | Preprint, under review according to arXiv; no surrogate trained or reproduced |
| [Williams, ASPIRE, 2511.04218](https://arxiv.org/abs/2511.04218) | 6 Nov 2025; revised 6 Jul 2026 | Reanalysis can reuse posterior samples and evidence, with validation of transformed results | Accepted version per arXiv; abstract reviewed; ASPIRE not implemented |
| [Liang & Wang, recent advances in SBI, 2507.11192](https://arxiv.org/abs/2507.11192) | Jul 2025 | Review emphasizes model and prior dependence and the need for broader accuracy validation | Published review (journal DOI 10.61977/ati2025020); abstract plus alphaXiv generated report reviewed; no neural inference implemented |

The implemented response is a transparent reference baseline: Fourier normalization, independent direct sums, planted truth, statistical simulation diagnostics, and explicit model limits. Paper speedups and scientific results are not claimed for AxiomLab.

The [Undermind review](https://app.undermind.ai/projects/d2a40ce5-edfa-441f-9d22-c4620d1f1159?path=%2FReliable%20gravitational%20wave%20inference%20and%20validation) contains a wider abstract/metadata synthesis of validation, waveform error, PSD uncertainty and glitches. It is not a full-text systematic review. Foundational methods remain relevant despite being older; see GRAVITATIONAL_WAVES.md.

No organization listed here issued a certificate, audited the software, or endorsed the project. Future paper additions should retain title, stable identifier, publication/version date, reading depth, limitations and a precise distinction between proposed and reproduced results.
