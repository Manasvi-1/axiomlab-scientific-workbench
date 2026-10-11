import math
import unittest
from unittest.mock import patch

from axiomlab.core import InputError
from axiomlab.reference import _load_lalsuite, compare_aligned_spin, psd_weighted_overlap


class SpecialistReferenceTests(unittest.TestCase):
    def test_weighted_overlap_is_phase_invariant_and_bounded(self):
        reference = [1 + 2j, 3 - 1j, -2 + 0.5j]
        phase = complex(math.cos(0.73), math.sin(0.73))
        actual = [phase * value for value in reference]
        result = psd_weighted_overlap(actual, reference, [0.5, 2.0, 7.0])
        self.assertAlmostEqual(result['phase_maximized_overlap'], 1.0, places=14)
        self.assertFalse(result['time_shift_maximized'])

    def test_weighted_overlap_reacts_to_psd_weights(self):
        low_second_bin = psd_weighted_overlap([1, 1], [1, 0], [1, 100])
        high_second_bin = psd_weighted_overlap([1, 1], [1, 0], [100, 1])
        self.assertGreater(low_second_bin['phase_maximized_overlap'],
                           high_second_bin['phase_maximized_overlap'])

    def test_weighted_overlap_handles_large_finite_norms(self):
        result = psd_weighted_overlap([1e154, 0], [1e154, 0], [1, 1])
        self.assertAlmostEqual(result['phase_maximized_overlap'], 1.0)

    def test_weighted_overlap_rejects_bad_contracts(self):
        for actual, reference, psd in (
            ([1], [1], [1]),
            ([1, 2], [1, 2], [1]),
            ([1, 'bad'], [1, 2], [1, 1]),
            ([True, 1], [1, 2], [1, 1]),
            ([1, 2], [1, 2], [1, 0]),
            ([1, 2], [1, 2], [1, True]),
            ([1, 2], [1, 2], [1, 5e-324]),
            ([1, 2], [1, 2], [1, float('nan')]),
            ([1, complex(float('inf'), 0)], [1, 2], [1, 1]),
            ([0, 0], [1, 2], [1, 1]),
            ([1e308, 1e308], [1e308, 1e308], [1, 1]),
        ):
            with self.subTest(psd=psd), self.assertRaises(InputError):
                psd_weighted_overlap(actual, reference, psd)

    def test_optional_dependency_failure_is_actionable(self):
        from importlib.metadata import PackageNotFoundError
        with patch('axiomlab.reference.version', side_effect=PackageNotFoundError('lalsuite')):
            with self.assertRaisesRegex(InputError, 'requirements-reference.lock'):
                _load_lalsuite()

    def test_aligned_spin_contract_rejects_invalid_parameters_before_loading(self):
        spec = {'mass1_solar': 10, 'mass2_solar': 10, 'f_low_hz': 20,
                'f_high_hz': 60, 'samples': 256, 'sample_rate_hz': 256,
                'distance_mpc': 100}
        for spins, order in (((True, 0), 7), ((1.0, 0), 7), ((0.2, 0.1), 1)):
            with self.subTest(spins=spins, order=order), self.assertRaises(InputError):
                compare_aligned_spin(spec, *spins, phase_order=order)


if __name__ == '__main__':
    unittest.main()
