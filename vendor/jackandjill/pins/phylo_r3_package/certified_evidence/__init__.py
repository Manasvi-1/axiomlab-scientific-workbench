"""certified_evidence — the R3 Bayesian tree-evidence ESTIMATOR (float Monte
Carlo, measured calibration, a replicate spread on every result) with
first-class calibration files and a regression gate.

Register law (float-class): R3 numbers are ESTIMATES -- never exact or
enclosure (R0/R1/R2) claims and never called one; their accuracy is
MEASURED against exact/enclosure anchors on a stated calibration class
(indicative accuracy on that class, not a bound); every estimate ships
with its versioned calibration reference and its replicate spread;
estimator changes re-measure the record and re-pass
``python -m certified_evidence.gate``.

Quick start
-----------
>>> from certified_evidence import Estimator, JC69, load_calibration
>>> cal = load_calibration()
>>> ds, tree, exact = cal.calibration_case('trnaq_12-34')
>>> res = Estimator(model=JC69(), mode='v2').evidence(
...     ds, tree=tree, budget=100000, seed=1)
>>> res.register
'R3-estimate'
>>> res.replicate_spread          # max - min of the internal replicates, nats
"""
from .dataset import Dataset, quartet_fold_classes
from .models import Model, JC69, PlugInLoglik
from .k2p import K2P, K2PTreeLik, dataset_from_u36
from .estimator import Estimator, EvidenceResult, SurveyResult
from .prior import (BetaPrior, prior_sensitivity, beta_moment,
                    exact_moment_table, exact_reweight)
from .calibration import (CalibrationTable, CalibrationRef, load_calibration,
                          default_calibration)
from .registers import REGISTER, REGISTER_LAW
from .survey import stabilizer_order

__version__ = '0.3.0'

__all__ = [
    'Dataset', 'quartet_fold_classes',
    'Model', 'JC69', 'PlugInLoglik',
    'K2P', 'K2PTreeLik', 'dataset_from_u36',
    'Estimator', 'EvidenceResult', 'SurveyResult',
    'BetaPrior', 'prior_sensitivity', 'beta_moment', 'exact_moment_table',
    'exact_reweight',
    'CalibrationTable', 'CalibrationRef', 'load_calibration',
    'default_calibration',
    'REGISTER', 'REGISTER_LAW', 'stabilizer_order',
    '__version__',
]
