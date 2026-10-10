#!/usr/bin/env python3
"""The README API example, verbatim (gate 3: this must run)."""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
# (bootstrap for in-place runs; unnecessary once pip-installed)

from certified_evidence import Estimator, JC69, load_calibration

cal = load_calibration()                       # R3-cal-synth-v1
ds, tree, exact = cal.calibration_case(cal.case_ids[0])

est = Estimator(model=JC69(), mode='v2')       # v2 = copula + scaled pilot (default)
res = est.evidence(ds, tree=tree, budget=100000, seed=1)

print(res.logZ)                                # the logZ estimate
print(res.register)                            # 'R3-estimate'
print(res.replicate_logZ, res.replicate_spread) # the internal replicates and their spread (nats)
print(res.calibration_ref)                     # version + truth-graded summary
print(f'dev vs R1-exact anchor: {res.logZ - exact:+.5f}')
print(res.certificate())                       # JSON-ready claim record
