"""Bounded, offline checks for explicitly sampled GWOSC strain windows."""
from decimal import Decimal
from fractions import Fraction
import math
import re
from .core import InputError, ProvenanceError, check, digest, required

MAX_SOURCE_BYTES = 8 * 1024 * 1024
DQ_NAMES = ['DATA', 'CBC_CAT1', 'CBC_CAT2', 'CBC_CAT3', 'BURST_CAT1', 'BURST_CAT2', 'BURST_CAT3']
INJ_NAMES = ['NO_CBC_HW_INJ', 'NO_BURST_HW_INJ', 'NO_DETCHAR_HW_INJ', 'NO_CW_HW_INJ', 'NO_STOCH_HW_INJ']
# Digest of the entire bundled source+segment payload, not only its claimed file hash.
REFERENCE_PAYLOAD_SHA256 = 'f919d45d40eaacb7b6696ee2790ef3dad0d43a0785d3983242618bbc1732aab4'
OBSERVATION_POLICY = {'schema': 1, 'max_samples': 512, 'source_duration_seconds': 32,
                      'required_quality_bits': 127, 'required_no_injection_bits': 31,
                      'timing': 'exact integer sample indices on a declared regular grid'}


def integer(value, name, lower, upper):
    if type(value) is not int or not lower <= value <= upper:
        raise InputError(f'{name} must be an integer in {lower}..{upper}.')
    return value


def keys(value, expected, name):
    if not isinstance(value, dict) or set(value) != set(expected):
        raise InputError(f'{name} requires exactly: '+', '.join(sorted(expected)))


def source_url(value):
    if not isinstance(value, str) or len(value) > 500:
        raise InputError('A versioned GWOSC HTTPS HDF5 source URL is required.')
    if not re.fullmatch(r'https://gwosc\.org/eventapi/json/[A-Za-z0-9_-]+/[A-Za-z0-9_-]+/v[1-9][0-9]*/[A-Za-z0-9_.-]+\.hdf5', value):
        raise InputError('Use a versioned https://gwosc.org/eventapi/json/ HDF5 URL without query or credentials.')
    return value


def gps_text(start, offset, rate):
    """Power-of-two sample rates have an exact terminating decimal expansion."""
    value = Fraction(start) + Fraction(offset, rate)
    return format(Decimal(value.numerator) / Decimal(value.denominator), 'f')


def validate_window(spec):
    source, segment = required(spec, 'source'), required(spec, 'segment')
    keys(source, {'url', 'sha256', 'bytes', 'format'}, 'source')
    source_url(source['url'])
    if source['format'] != 'GWOSC-HDF5':
        raise InputError('source.format must be GWOSC-HDF5.')
    if not isinstance(source['sha256'], str) or not re.fullmatch('[a-f0-9]{64}', source['sha256']):
        raise InputError('source.sha256 must be a lowercase SHA-256 digest.')
    integer(source['bytes'], 'source.bytes', 1, MAX_SOURCE_BYTES)
    keys(segment, {'detector', 'source_gps_start', 'source_duration_seconds', 'sample_rate_hz',
                   'offset_samples', 'unit', 'strain', 'quality'}, 'segment')
    if segment['detector'] not in ('H1', 'L1', 'V1') or segment['unit'] != 'strain':
        raise InputError('Expected H1/L1/V1 detector and dimensionless strain units.')
    start = integer(segment['source_gps_start'], 'source_gps_start', 1, 3000000000)
    rate = integer(segment['sample_rate_hz'], 'sample_rate_hz', 4096, 16384)
    if rate not in (4096, 16384) or type(segment['source_duration_seconds']) is not int or segment['source_duration_seconds'] != 32:
        raise InputError('Only 32-second sources at 4096 or 16384 Hz are supported.')
    offset = integer(segment['offset_samples'], 'offset_samples', 0, 32 * rate - 1)
    strain = segment['strain']
    if not isinstance(strain, list) or not 16 <= len(strain) <= 512:
        raise InputError('A strain window must contain 16..512 consecutive samples.')
    if offset + len(strain) > 32 * rate:
        raise InputError('Window extends past the source time range.')
    if any(type(x) not in (float, int) or abs(x) > 1 or not math.isfinite(x) for x in strain):
        raise InputError('Strain samples must be finite numbers with absolute value at most 1; gaps are refused.')
    quality = segment['quality']
    keys(quality, {'gps_start', 'dq', 'injections', 'dq_names', 'injection_names'}, 'quality')
    first, last = offset // rate, (offset + len(strain) - 1) // rate
    if type(quality['gps_start']) is not int or quality['gps_start'] != start + first:
        raise InputError('Quality GPS start must align with the first intersected second.')
    if quality['dq_names'] != DQ_NAMES or quality['injection_names'] != INJ_NAMES:
        raise InputError('Unsupported quality-bit definitions or ordering.')
    for name, upper in [('dq', 127), ('injections', 31)]:
        values = quality[name]
        if not isinstance(values, list) or len(values) != last - first + 1:
            raise InputError('Quality masks must cover every intersected second exactly once.')
        for value in values:
            integer(value, name, 0, upper)
    actual = digest({'source': source, 'segment': segment})
    if required(spec, 'payload_sha256') != actual:
        raise ProvenanceError('Window payload digest mismatch. Re-import the original file.')
    return source, segment, actual


def inspect_strain(spec):
    source, segment, payload_hash = validate_window(spec)
    quality, strain = segment['quality'], segment['strain']
    checks = [check('finite_contiguous_window', True, 'No missing samples; regular timing is encoded by integer sample indices.'),
              check('payload_integrity', True, 'SHA-256 matches source metadata and the complete extracted window.'),
              check('quality_coverage', True, 'Every second intersecting the half-open sample window has a mask.')]
    failed = []
    for key, names in [('dq', DQ_NAMES), ('injections', INJ_NAMES)]:
        for bit, name in enumerate(names):
            bad = [quality['gps_start'] + i for i, mask in enumerate(quality[key]) if not mask & (1 << bit)]
            checks.append(check(name.lower(), not bad, 'Passes for all intersected seconds.' if not bad else {'failed_gps_seconds': bad}))
            failed.extend(f'{name}@{second}' for second in bad)
    n, rate, offset = len(strain), segment['sample_rate_hz'], segment['offset_samples']
    result = {'detector': segment['detector'], 'sample_count': n, 'sample_rate_hz': rate,
              'gps_start': gps_text(segment['source_gps_start'], offset, rate),
              'gps_end_exclusive': gps_text(segment['source_gps_start'], offset+n, rate),
              'duration_seconds': n/rate, 'unit': 'strain', 'source': source,
              'payload_sha256': payload_hash,
              'origin_status': ('matches bundled GW150914 H1 reference window' if payload_hash == REFERENCE_PAYLOAD_SHA256
                                else 'declared source; original HDF5 bytes are not present in this receipt'),
              'quality_passed': not failed, 'failed_flags': failed,
              'raw_summary': {'minimum': min(strain), 'maximum': max(strain),
                              'mean': math.fsum(strain)/n, 'rms': math.hypot(*strain)/math.sqrt(n)},
              'preview': {'strain': strain, 'seconds_from_start': [i/rate for i in range(n)]},
              'detection_claim': None}
    contract = {'claim': 'Integrity, timing, units and declared data-quality checks for a bounded GWOSC strain window.',
                'arithmetic': 'integer-index timing, SHA-256 and binary64 descriptive statistics',
                'routes': ['source/segment consistency', 'per-second bitmask inspection'],
                'shared': ['supplied strain and metadata', 'GWOSC quality definitions'],
                'limits': ['Raw strain is not whitened, band-passed or a reconstructed signal.',
                           'This tool does not estimate a PSD, detection significance or source parameters.',
                           'A payload hash checks consistency, not authorship. Only the exact bundled window is recognized against a pinned digest.',
                           'Quality flags do not exclude every glitch, calibration error or model mismatch.',
                           'All seven quality bits and all five no-hardware-injection bits are required by this conservative policy.']}
    return result, checks, contract


OBSERVATION_TOOLS = {'gw_strain_check': inspect_strain}
OBSERVATION_FIELDS = {'gw_strain_check': {'tool', 'source', 'segment', 'payload_sha256'}}
