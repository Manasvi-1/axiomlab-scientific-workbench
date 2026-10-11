"""Optional CLI-only HDF5 adapter. No network access or server file-reading API."""
import hashlib
import io
import math
from pathlib import Path
import re
from .core import InputError, ProvenanceError, digest
from .observations import (MAX_SOURCE_BYTES, DQ_NAMES, INJ_NAMES, integer,
                           source_url, inspect_strain)


def import_file(path, url, expected_sha256, offset_samples, samples=512):
    source_url(url)
    if not isinstance(expected_sha256, str) or not re.fullmatch('[a-f0-9]{64}', expected_sha256):
        raise InputError('Provide the expected lowercase SHA-256 before importing.')
    integer(samples, 'samples', 16, 512)
    integer(offset_samples, 'offset_samples', 0, 32*16384-1)
    if not Path(path).is_file():
        raise InputError('Import requires a local regular file.')
    with Path(path).open('rb') as stream:
        raw = stream.read(MAX_SOURCE_BYTES + 1)
    if not raw or len(raw) > MAX_SOURCE_BYTES:
        raise InputError('HDF5 source must be nonempty and at most 8 MiB.')
    sha = hashlib.sha256(raw).hexdigest()
    if sha != expected_sha256:
        raise ProvenanceError('Source SHA-256 mismatch; no HDF5 parsing was performed.')
    try:
        import h5py
    except ImportError as exc:
        raise InputError('HDF5 import needs the optional dependency: pip install "axiomlab-local[gwosc]"') from exc

    def text(value):
        if isinstance(value, bytes):
            value = value.decode('ascii')
        if not isinstance(value, str) or len(value) > 100:
            raise InputError('Unsupported text metadata.')
        return value

    with h5py.File(io.BytesIO(raw), 'r') as source:
        def dataset(path, shape=None, kind=None):
            obj = source
            for part in path.split('/'):
                if not isinstance(obj, h5py.Group) or not isinstance(obj.get(part, getlink=True), h5py.HardLink):
                    raise InputError('Only internal hard-linked HDF5 objects are supported.')
                obj = obj[part]
            if not isinstance(obj, h5py.Dataset):
                raise InputError('Expected a dataset at '+path)
            if (obj.is_virtual or obj.external or obj.size is None or obj.size > 32*16384
                    or obj.dtype.itemsize > 128 or (shape is not None and obj.shape != shape)
                    or (kind is not None and obj.dtype.kind not in kind)):
                raise InputError('Unsupported dataset shape, type or external storage at '+path)
            # Refuse custom filters before reading any payload (including native plugins).
            props = obj.id.get_create_plist()
            if any(props.get_filter(i)[0] not in (1, 2, 3) for i in range(props.get_nfilters())):
                raise InputError('Only built-in gzip/shuffle/Fletcher32 filters are supported.')
            return obj

        def scalar_int(path):
            value = dataset(path, (), 'iu')[()]
            return int(value)

        start, duration = scalar_int('meta/GPSstart'), scalar_int('meta/Duration')
        detector = text(dataset('meta/Detector', ())[()])
        if duration != 32:
            raise InputError('Only 32-second GWOSC sources are supported.')
        strain = dataset('strain/Strain', kind='f')
        if strain.shape not in ((32*4096,), (32*16384,)):
            raise InputError('Expected 32 seconds at 4096 or 16384 Hz.')
        rate = strain.size // duration

        def grid(obj, count, spacing):
            # Scalar attribute shape is checked before comparisons to avoid ambiguous arrays.
            for name in ('Xstart', 'Xspacing', 'Npoints', 'Xunits'):
                if name not in obj.attrs or obj.attrs.get_id(name).shape != ():
                    raise InputError('Missing or nonscalar timing metadata: '+name)
            if (obj.attrs['Xstart'] != start or obj.attrs['Xspacing'] != spacing
                    or obj.attrs['Npoints'] != count or text(obj.attrs['Xunits']) != 'second'):
                raise InputError('HDF5 sample timing or lengths disagree with metadata.')
        grid(strain, strain.size, 1/rate)
        if 'Yunits' not in strain.attrs or strain.attrs.get_id('Yunits').shape != () or text(strain.attrs['Yunits']) not in ('', 'strain'):
            raise InputError('Expected dimensionless strain units.')
        if offset_samples + samples > strain.size:
            raise InputError('Requested window exceeds the source range.')
        first, last = offset_samples//rate, (offset_samples+samples-1)//rate
        quality = {'gps_start': start+first}
        for path, mask, names, expected, output, names_output in [
                ('quality/simple', 'DQmask', 'DQShortnames', DQ_NAMES, 'dq', 'dq_names'),
                ('quality/injections', 'Injmask', 'InjShortnames', INJ_NAMES, 'injections', 'injection_names')]:
            values = dataset(path+'/'+mask, (32,), 'iu')
            grid(values, 32, 1)
            if ('Bits' not in values.attrs or values.attrs.get_id('Bits').shape != ()
                    or values.attrs['Bits'] != len(expected)):
                raise InputError('Unsupported quality bit count.')
            labels = [text(x) for x in dataset(path+'/'+names, (len(expected),), 'S')[()]]
            if labels != expected:
                raise InputError('Unsupported data-quality bit definitions.')
            quality[output] = [int(x) for x in values[first:last+1]]
            quality[names_output] = labels
        segment = {'detector': detector, 'source_gps_start': start, 'source_duration_seconds': duration,
                   'sample_rate_hz': rate, 'offset_samples': offset_samples, 'unit': 'strain',
                   'strain': [float(x) for x in strain[offset_samples:offset_samples+samples]], 'quality': quality}
    payload = {'source': {'url': url, 'sha256': sha, 'bytes': len(raw), 'format': 'GWOSC-HDF5'}, 'segment': segment}
    # Reject NaNs before canonical JSON hashing.
    if any(not math.isfinite(x) for x in segment['strain']):
        raise InputError('Selected strain includes non-finite or missing samples.')
    spec = {'tool': 'gw_strain_check', **payload, 'payload_sha256': digest(payload)}
    _, checks, _ = inspect_strain(spec)
    if not all(item['passed'] for item in checks):
        raise InputError('Selected window fails quality/injection policy: '+', '.join(x['name'] for x in checks if not x['passed']))
    return spec
