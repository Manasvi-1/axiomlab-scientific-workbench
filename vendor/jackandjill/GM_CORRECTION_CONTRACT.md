# GM CORRECTION CONTRACT — collapsed-SMC GM evidence lane (r3-gm-csmc): validity envelope of record

This artifact names the GM evidence lane's validity envelope precisely; the
naming is binding on every use of the lane (`MODELS.md` GM row cross-links
here).

## 1. The envelope rule

GM evidence values (logZ / Bayes factors) are licensed ONLY where a
calibration or referee record validates them:

- **Exact-referee tier.** Evidence values are validated where the backing
  calibration record grades them against Fraction-exact referee anchors.
  The exact GM sum costs >= 16^K for K distinct site patterns, so exact
  referees exist only at micro scale — the record's own case grid IS the
  tier boundary.
- **Coherence tier.** Internal-coherence checks (independent self-referee
  agreement, annealed bracketing) can extend confidence beyond the exact
  tier, but coherence is NOT exact-reference validation; a coherence tier
  is only as strong as the data class it was established on.
- **Beyond the validated tiers => fit-ladders only. NO evidence claims.**
  Outside its validated envelope a sequential sampler can return
  alive-looking, arbitrarily wrong logZ values while its diagnostics look
  healthy (an adaptive ladder's ESS setpoint is a control target, not a
  health metric).  ML fit ladders, adequacy calibrations, and ceiling gaps
  remain licensed; GM *evidence* values are NOT, at any budget, until a
  referee at the target scale exists.

## 2. Why the fence is placed at the record, not at a scale constant

The failure mode this contract fences is silent: an out-of-envelope run
does not crash, it returns a number.  A computed lower bound (e.g. exact
vertex minimization of the concave root coordinates) can refute such a
number by thousands of nats while every sampler diagnostic reads healthy.
The only sound license is therefore the calibration record's own validated
grid — never an extrapolation from it.

## 3. Consumer rule

Any GM-class evidence cell must state which tier of its backing record
covers its N, or ship as fit-ladder-only with no evidence claim.

## 4. Mechanism

In this release the GM R3 route is WITHHELD: `phyloexact.lanes.gm.RELEASE_OFFERS_GM_R3 = False`, the front door and
`px.route` refuse every GM R3 request by name on every host (no always-valid cross-build reproduction bound is
derivable for a resampling particle estimator, and no GM calibration record is a pin with a sha authority), and the
verifier's point row for a GM certificate is the named refusal `verify.GM_POINT_REFUSAL`.  The record mechanism
below is what the flag gates, kept for a version that ships a pinned record.

Behind the flag the lane refuses BY NAME without a calibration record
(`$PHYLOEXACT_GM_CALIBRATION`, or a record staged at
`phyloexact/lanes/data/calibration_gm_v1.json`); no record is bundled with
the package.  A record's tiers travel WITH the record: swapping in a new
record moves the envelope, and the certificate's calibration reference
names which record licensed the number.
