"""Optional HDF5 adapter regression tests; no live downloads."""
import hashlib
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from axiomlab.core import InputError, ProvenanceError
from axiomlab.gwosc_import import import_file
from axiomlab.observations import DQ_NAMES, INJ_NAMES

URL = 'https://gwosc.org/eventapi/json/GWTC-1-confident/GW150914/v3/H-H1_GWOSC_4KHZ_R1-1126259447-32.hdf5'


@unittest.skipUnless(importlib.util.find_spec('h5py'), 'Optional h5py adapter dependency is not installed')
class ImportTests(unittest.TestCase):
    def setUp(self):
        import h5py
        import numpy as np
        self.h5py, self.np = h5py, np
        self.tmp = tempfile.TemporaryDirectory(); self.path = Path(self.tmp.name)/'source.hdf5'
        with h5py.File(self.path, 'w') as f:
            f['meta/GPSstart'] = 1126259447; f['meta/Duration'] = 32; f['meta/Detector'] = 'H1'
            strain = f.create_dataset('strain/Strain', data=np.full(32*4096, 1e-21))
            strain.attrs['Yunits'] = ''
            for path, count, names in [('quality/simple/DQ', 7, DQ_NAMES), ('quality/injections/Inj', 5, INJ_NAMES)]:
                mask = f.create_dataset(path+'mask', data=np.full(32, 2**count-1, dtype='uint32'))
                mask.attrs['Bits'] = count
                f[path+'Shortnames'] = np.array(names, dtype='S32')
            for path, count, step in [('strain/Strain',32*4096,1/4096),('quality/simple/DQmask',32,1),('quality/injections/Injmask',32,1)]:
                f[path].attrs.update(Xstart=1126259447, Xspacing=step, Npoints=count, Xunits='second')

    def tearDown(self): self.tmp.cleanup()

    def sha(self): return hashlib.sha256(self.path.read_bytes()).hexdigest()

    def run_import(self, **kwargs):
        return import_file(self.path, URL, self.sha(), kwargs.get('offset', 0), kwargs.get('samples', 512))

    def test_exact_sample_window(self):
        with self.h5py.File(self.path,'a') as f: f['strain/Strain'][4090:4106] = self.np.arange(16)*1e-21
        spec = self.run_import(offset=4090, samples=16)
        self.assertEqual(spec['segment']['strain'], (self.np.arange(16)*1e-21).tolist())
        self.assertEqual(spec['segment']['quality']['dq'], [127, 127])

    def test_digest_checked_before_parser(self):
        self.path.write_bytes(b'not an hdf5 file')
        with self.assertRaises(ProvenanceError): import_file(self.path, URL, '0'*64, 0)

    def test_quality_and_injection_refusal(self):
        for path in ['quality/simple/DQmask','quality/injections/Injmask']:
            with self.h5py.File(self.path,'a') as f: f[path][0] = 0
            with self.assertRaises(InputError): self.run_import()
            with self.h5py.File(self.path,'a') as f: f[path][0] = 127 if 'DQ' in path else 31

    def test_nan_gap_refused(self):
        with self.h5py.File(self.path,'a') as f: f['strain/Strain'][8] = float('nan')
        with self.assertRaises(InputError): self.run_import()

    def test_timing_mismatch_refused(self):
        with self.h5py.File(self.path,'a') as f: f['strain/Strain'].attrs['Xspacing'] = 1/2048
        with self.assertRaises(InputError): self.run_import()

    def test_units_refused(self):
        with self.h5py.File(self.path,'a') as f: f['strain/Strain'].attrs['Yunits'] = 'metre'
        with self.assertRaises(InputError): self.run_import()

    def test_bit_order_refused(self):
        with self.h5py.File(self.path,'a') as f: f['quality/simple/DQShortnames'][0] = b'WRONG'
        with self.assertRaises(InputError): self.run_import()

    def test_external_and_soft_links_refused(self):
        for link in [self.h5py.ExternalLink('/no/access/allowed.hdf5','/strain'), self.h5py.SoftLink('/meta')]:
            with self.h5py.File(self.path,'a') as f:
                if 'strain' in f: del f['strain']
                f['strain'] = link
            with self.assertRaises(InputError): self.run_import()

    def test_virtual_external_storage_and_custom_filters_refused(self):
        with self.h5py.File(self.path,'a') as f:
            del f['strain/Strain']
            layout = self.h5py.VirtualLayout(shape=(32*4096,), dtype='f8')
            layout[:] = self.h5py.VirtualSource('/no/access/allowed.hdf5','/data',shape=(32*4096,))
            f.create_virtual_dataset('strain/Strain',layout)
        with self.assertRaises(InputError): self.run_import()
        with self.h5py.File(self.path,'a') as f:
            del f['strain/Strain']
            f.create_dataset('strain/Strain', shape=(32*4096,), dtype='f8',
                             external=[('not-to-be-opened.bin', 0, self.h5py.h5f.UNLIMITED)])
        with self.assertRaises(InputError): self.run_import()
        with self.h5py.File(self.path,'a') as f:
            del f['strain/Strain']
            f.create_dataset('strain/Strain', shape=(32*4096,), dtype='f8',
                             compression=32001, allow_unknown_filter=True)
        with self.assertRaises(InputError): self.run_import()

    def test_oversized_file_refused(self):
        with self.path.open('ab') as f: f.truncate(8*1024*1024+1)
        with self.assertRaises(InputError): self.run_import()

    def test_unsupported_duration_and_out_of_range(self):
        with self.assertRaises(InputError): self.run_import(offset=32*4096-8)
        with self.h5py.File(self.path,'a') as f: f['meta/Duration'][()] = 4096
        with self.assertRaises(InputError): self.run_import()

    def test_cli_import_no_overwrite(self):
        output = Path(self.tmp.name)/'window.json'
        args = [sys.executable,'-m','axiomlab','import-gwosc',str(self.path),'--source-url',URL,
                '--sha256',self.sha(),'--offset-samples','0','--out',str(output)]
        a = subprocess.run(args, capture_output=True, text=True)
        self.assertEqual(a.returncode,0,a.stderr)
        saved = output.read_bytes()
        b = subprocess.run(args, capture_output=True, text=True)
        self.assertEqual(b.returncode,2)
        self.assertEqual(output.read_bytes(),saved)
        self.assertEqual(json.loads(saved)['tool'],'gw_strain_check')


if __name__ == '__main__': unittest.main()
