#!/usr/bin/env python3
"""Replay the frozen window; optionally reproduce it from the original HDF5."""
import argparse
import json
from pathlib import Path
import platform
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'apps/axiomlab'))
from axiomlab.runtime import execute, replay, read_file, source_fingerprint


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, help='Optional downloaded original HDF5; never fetched by this script')
    parser.add_argument('--output', type=Path, default=ROOT/'reports/observational-validation.json')
    args = parser.parse_args()
    spec = read_file(ROOT/'apps/axiomlab/examples/gw_strain_check.json')
    result = execute(spec)
    checks = {'fixture_verified': result['status'] == 'VERIFIED',
              'receipt_reproduced': replay({'request': spec, 'report': result})['reproduced'],
              'no_detection_claim': result['result']['detection_claim'] is None}
    source_check = {'performed': False, 'reason': 'Original HDF5 was not supplied; offline fixture checks only.'}
    if args.source:
        from axiomlab.gwosc_import import import_file
        segment = spec['segment']; original = spec['source']
        reconstructed = import_file(args.source, original['url'], original['sha256'],
                                    segment['offset_samples'], len(segment['strain']))
        checks['reimport_matches_frozen_fixture'] = reconstructed == spec
        # Direct slice as a separate extraction route, sharing the HDF5 decoding library.
        import h5py
        with h5py.File(args.source, 'r') as f:
            values = f['strain/Strain'][62720:63232].tolist()
        checks['direct_slice_matches_every_sample'] = values == segment['strain']
        source_check = {'performed': True, 'sha256': original['sha256'], 'bytes': original['bytes'],
                        'h5py': h5py.__version__, 'hdf5': h5py.version.hdf5_version,
                        'shared_dependency': 'Both extraction routes decode HDF5 through h5py.'}
    report = {'version': '0.5.0', 'python': platform.python_version(), 'implementation': source_fingerprint(),
              'source': spec['source'], 'payload_sha256': spec['payload_sha256'],
              'gps_start': result['result']['gps_start'], 'gps_end_exclusive': result['result']['gps_end_exclusive'],
              'sample_count': len(spec['segment']['strain']), 'source_reproduction': source_check,
              'checks': checks, 'all_passed': all(checks.values()),
              'scope': 'Import integrity, quality policy and replay only; no astrophysical detection or parameter estimation.'}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps({'all_passed': report['all_passed'], 'source_reproduction': source_check, 'checks': checks}, indent=2))
    return int(not report['all_passed'])


if __name__ == '__main__': raise SystemExit(main())
