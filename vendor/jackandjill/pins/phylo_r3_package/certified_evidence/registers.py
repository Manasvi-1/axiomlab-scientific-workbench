"""The register ladder and the register law.

Every number this suite emits carries (register, certificate).  This package
lives on ONE rung:

  R0  DECIDABILITY   theorems about all methods/priors (tie/stabilizer)
  R1  EXACT          rational numbers, zero error (group-based models)
  R2  ENCLOSURE      rigorous interval/ball results with proof
  R3  ESTIMATE       float Monte Carlo estimators whose accuracy is MEASURED
                     on a calibration class against R1/R2 anchors and whose
                     every result carries its replicate spread   <-- THIS PACKAGE
  (R4 = the field:   samplers with unknown error; graded, not shipped)

REGISTER LAW (float-class):
  1. R3 output is an ESTIMATE (float-class).  It NEVER feeds an exact or
     enclosure (R0/R1/R2) claim and is never called one.
  2. R3 accuracy is MEASURED against exact/enclosure anchors on a stated
     calibration class, never the other way around; the measured figure is
     indicative accuracy on that class, not a bound.
  3. Every R3 estimate ships with its calibration reference (the versioned
     calibration file) and with its REPLICATE SPREAD (independent internal
     replicates of the same run): replicates that disagree by more than the
     class tolerance make the estimate UNGRADED by name.
  4. Any estimator change re-measures the calibration record on the new
     bytes before a tolerance is printed from it, and re-passes the
     regression gate's accuracy checks (``python -m certified_evidence.gate``).
"""

REGISTER = 'R3-estimate'

REGISTER_LAW = (
    'Float-class register: R3 numbers are ESTIMATES -- never exact or '
    'enclosure claims; their accuracy is measured against exact/enclosure '
    'anchors on a stated calibration class (indicative, not a bound); every '
    'estimate ships with its versioned calibration reference and its '
    'replicate spread; estimator changes re-measure the record.'
)
