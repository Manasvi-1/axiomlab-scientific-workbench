"""Offline public-data fixture, policy failures and truthful provenance labels."""
import copy
import json
from pathlib import Path
import unittest
from axiomlab.core import calculate, digest, InputError, ProvenanceError
from axiomlab.runtime import execute, replay, read_json
from axiomlab.observations import REFERENCE_PAYLOAD_SHA256

FIXTURE = Path(__file__).resolve().parents[1]/'examples/gw_strain_check.json'


def example():
    return json.loads(FIXTURE.read_text())


def rehash(spec):
    spec['payload_sha256'] = digest({k: spec[k] for k in ('source', 'segment')})
    return spec


class ObservationTests(unittest.TestCase):
    def test_reference_window(self):
        result = calculate(example())
        self.assertEqual(result['status'], 'VERIFIED')
        r = result['result']
        self.assertEqual(r['gps_start'], '1126259462.3125')
        self.assertEqual(r['gps_end_exclusive'], '1126259462.4375')
        self.assertEqual(r['payload_sha256'], REFERENCE_PAYLOAD_SHA256)
        self.assertIn('matches bundled', r['origin_status'])
        self.assertEqual(r['sample_count'], 512)
        self.assertIsNone(r['detection_claim'])

    def test_run_and_replay_without_hdf5(self):
        spec = example(); report = execute(spec)
        self.assertEqual(report['status'], 'VERIFIED')
        self.assertTrue(replay({'request': spec, 'report': report})['reproduced'])

    def test_tampered_payload(self):
        spec = example(); spec['segment']['strain'][0] += 1e-20
        with self.assertRaises(ProvenanceError): calculate(spec)

    def test_recomputed_hash_does_not_authenticate_changed_data(self):
        spec = example(); spec['segment']['strain'][0] += 1e-20
        result = calculate(rehash(spec))['result']
        self.assertIn('declared source', result['origin_status'])
        self.assertNotIn('matches bundled', result['origin_status'])

    def test_every_flag_is_enforced(self):
        for kind, count in [('dq', 7), ('injections', 5)]:
            for bit in range(count):
                spec = example(); spec['segment']['quality'][kind][0] &= ~(1 << bit)
                result = calculate(rehash(spec))
                self.assertEqual(result['status'], 'REJECTED')
                self.assertEqual(len(result['result']['failed_flags']), 1)

    def test_cross_second_coverage_and_half_open_boundary(self):
        spec = example(); s = spec['segment']; s['offset_samples'] = 4096-256
        s['quality']['gps_start'] = s['source_gps_start']; s['quality']['dq'] = [127, 127]; s['quality']['injections'] = [31, 31]
        self.assertEqual(calculate(rehash(spec))['status'], 'VERIFIED')
        s['quality']['dq'][1] = 126
        self.assertEqual(calculate(rehash(spec))['status'], 'REJECTED')
        s['offset_samples'] = 4096-512; s['quality']['dq'] = [127]; s['quality']['injections'] = [31]
        self.assertEqual(calculate(rehash(spec))['status'], 'VERIFIED')

    def test_missing_or_misaligned_quality(self):
        for value in [[], [127, 127]]:
            spec = example(); spec['segment']['quality']['dq'] = value
            with self.assertRaises(InputError): calculate(rehash(spec))
        spec = example(); spec['segment']['quality']['gps_start'] += 1
        with self.assertRaises(InputError): calculate(rehash(spec))

    def test_gap_and_nonfinite_refusal(self):
        for value in [None, True, float('nan'), float('inf'), '1e-21', 10**400]:
            spec = example(); spec['segment']['strain'][10] = value
            with self.subTest(value=value), self.assertRaises(InputError): calculate(spec)

    def test_units_rate_range_and_types(self):
        for key, value in [('unit','metre'), ('sample_rate_hz',8192), ('sample_rate_hz',4096.0),
                           ('offset_samples',True), ('offset_samples',131071), ('source_duration_seconds',64), ('detector','X1')]:
            spec = example(); spec['segment'][key] = value
            with self.subTest(key=key), self.assertRaises(InputError): calculate(rehash(spec))

    def test_unsupported_quality_definitions(self):
        spec = example(); spec['segment']['quality']['dq_names'].reverse()
        with self.assertRaises(InputError): calculate(rehash(spec))

    def test_oversized_and_unknown_fields(self):
        spec = example(); spec['segment']['strain'] *= 2
        with self.assertRaises(InputError): calculate(rehash(spec))
        spec = example(); spec['segment']['extra'] = 1
        with self.assertRaises(InputError): calculate(rehash(spec))

    def test_invalid_source(self):
        for url in ['http://gwosc.org/a.hdf5', 'https://gwosc.org.evil.example/a.hdf5',
                    'https://user@gwosc.org/a.hdf5', 'file:///tmp/data.hdf5', example()['source']['url']+'?secret=1']:
            spec = example(); spec['source']['url'] = url
            with self.assertRaises(InputError): calculate(rehash(spec))

    def test_tiny_nonzero_rms_does_not_underflow(self):
        spec = example(); spec['segment']['strain'] = [1e-300]*512
        rms = calculate(rehash(spec))['result']['raw_summary']['rms']
        self.assertAlmostEqual(rms/1e-300, 1.0, places=14)

    def test_fixture_fits_request_and_is_packaged(self):
        self.assertEqual(read_json(FIXTURE.read_text()), example())
        packaged = json.loads((FIXTURE.parents[1]/'axiomlab/data/examples.json').read_text())
        self.assertEqual(packaged['gw_strain_check'], example())


if __name__ == '__main__': unittest.main()
