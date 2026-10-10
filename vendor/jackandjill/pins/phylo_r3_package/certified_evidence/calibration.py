"""Calibration files as first-class objects.

A calibration file is the truth-graded error record of a named estimator
version: every banked run (case x budget x seed), its deviation from the
R1-exact anchor, summary statistics, gate tolerances, field-baseline
context, and provenance hashes.  It is versioned data shipped INSIDE the
package; every estimate the API returns carries a reference to it.

The default table (R3-cal-synth-v2): 6 exact-graded synthetic JC69
quartet cases (d=5) x 2 budgets (1e4, 1e5 evals) x 4 seeds, banked on the
v1 mode of THIS estimator (multi-start pilot, symmetric images,
deterministic mixture, replicated importance stage), graded against exact
rational-arithmetic evidence values computed live by the shipped engine;
'k2p-v2' is the K2P lane's table on the same estimator (21 cases).  The
previous estimator's tables ('v1', 'k2p-v1', 'k2p-v1.1': single-chain
pilot, one product-Beta proposal) stay shipped as ITS record -- their
banked runs are not this estimator's and its REPRO check does not apply to
them.  The cases are synthetic (simulated under the model itself); a
record grades the estimator's machinery — for production error bars on
your own data class, re-calibrate against your own exact anchors.
"""
import json
import os
from dataclasses import dataclass

from .dataset import Dataset

_DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data')

VERSIONS = {'v2': 'calibration_v2',
            'k2p-v2': 'calibration_k2p_v2',
            'v1': 'calibration_v1',
            'k2p-v1': 'calibration_k2p_v1',
            'k2p-v1.1': 'calibration_k2p_v1_1'}
DEFAULT_VERSION = 'v2'
# the tables banked on THIS estimator; the rest are the previous estimator's record
CURRENT_ESTIMATOR_VERSIONS = ('v2', 'k2p-v2')


class CalibrationUnavailable(RuntimeError):
    """A registered calibration version has no record present in this
    installation.  The message names the version and the staging path;
    consumers may supply calibration=CalibrationTable(path) instead."""


@dataclass(frozen=True)
class CalibrationRef:
    """What every EvidenceResult carries: which calibration file backs it."""
    version: str          # e.g. 'R3-cal-2026-07-10-v1'
    path: str             # calibration.json location
    summary: str          # one-line truth-graded error summary

    def __str__(self):
        return f'{self.version} [{self.summary}]'


class CalibrationTable:
    def __init__(self, path):
        self.path = os.path.abspath(path)
        self.raw = json.load(open(path))
        self.version = self.raw['calibration_version']
        self.tolerances = self.raw['tolerances']
        self.cases = {c['case']: c for c in self.raw['cases']}
        self.runs = self.raw['runs']
        self._banked = {(r['case'], r['budget'], r['seed']): r
                        for r in self.runs}
        self._dir = os.path.dirname(self.path)

    # ---------- identity / reference ----------

    def ref(self):
        s = self.raw['summary']
        parts = []
        for b in sorted(s, key=int):
            parts.append(f"mean|dev|={s[b]['mean_abs_dev']:.1e} @{int(b):.1e} evals")
        # 'model_label' is optional; the banked v1 file predates it and is
        # not edited (sha-referenced), so its historic 'JC' label is the
        # fallback default
        label = self.raw.get('model_label', 'JC')
        return CalibrationRef(
            version=self.version, path=self.path,
            summary=(f"{len(self.cases)} {label} cases vs "
                     f"{self.raw['anchor_register']} anchors; "
                     + ', '.join(parts)))

    # ---------- banked data access ----------

    @property
    def case_ids(self):
        return sorted(self.cases)

    @property
    def budgets(self):
        return list(self.raw['design']['budgets'])

    @property
    def seeds(self):
        return list(self.raw['design']['seeds'])

    def exact(self, case):
        """The R1-exact anchor value for a banked case."""
        return self.cases[case]['exact']

    def banked(self, case, budget, seed):
        """Banked (logZ, dev) for one grid cell, or None."""
        return self._banked.get((case, budget, seed))

    def summary(self, budget=None):
        s = self.raw['summary']
        return s if budget is None else s[str(budget)]

    # ---------- shipped case inputs ----------

    def case_paths(self, case):
        c = self.cases[case]
        return (os.path.join(self._dir, c['data']),
                os.path.join(self._dir, c['newick']))

    def calibration_case(self, case):
        """Returns (Dataset, newick string, exact logZ) for a banked case —
        ready to feed to Estimator.evidence()."""
        nex, tre = self.case_paths(case)
        return (Dataset.from_nexus(nex), open(tre).read().strip(),
                self.exact(case))

    def __repr__(self):
        return (f'CalibrationTable({self.version}: {len(self.cases)} cases, '
                f'{len(self.runs)} banked runs)')


def load_calibration(version=DEFAULT_VERSION):
    """Load a calibration table by version key ('v1', ...)."""
    if version not in VERSIONS:
        raise KeyError(f'unknown calibration version {version!r}; '
                       f'registered: {sorted(VERSIONS)}')
    path = os.path.join(_DATA, VERSIONS[version], 'calibration.json')
    if not os.path.exists(path):
        raise CalibrationUnavailable(
            f'calibration record {version!r} is not present in this '
            f'installation (expected at {path}); stage a record there, '
            f'or pass calibration=CalibrationTable(<your calibration '
            f'json>) built against your own anchors')
    return CalibrationTable(path)


_default = None


def default_calibration():
    global _default
    if _default is None:
        _default = load_calibration(DEFAULT_VERSION)
    return _default
