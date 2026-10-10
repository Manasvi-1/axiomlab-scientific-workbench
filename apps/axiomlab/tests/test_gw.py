"""Planted-truth, independent-route and rejection regression tests."""
import json, math, random, subprocess, sys, unittest
from pathlib import Path
from axiomlab.core import calculate, InputError, ProvenanceError
from axiomlab.gw import fft, direct_dft, prepare, noise_spectrum, correlations, amplitude_posterior
from axiomlab.runtime import execute, replay
ROOT=Path(__file__).resolve().parents[1]
def example(name):return json.loads((ROOT/'examples'/f'gw_{name}.json').read_text())
class GWTests(unittest.TestCase):
 def test_direct_import(self):
  p=subprocess.run([sys.executable,'-c','import axiomlab.gw'],capture_output=True);self.assertEqual(p.returncode,0,p.stderr)
 def test_all_examples_and_controls(self):
  for name in ('inspiral','waveform','matched_filter','amplitude'):
   r=calculate(example(name));self.assertEqual(r['status'],'VERIFIED');self.assertTrue(all(c['passed'] for c in r['checks']));self.assertIn('negative_control',[c['name'] for c in r['checks']])
 def test_fft_random_vs_direct(self):
  rng=random.Random(9)
  for n in (32,64,128):
   x=[rng.uniform(-1,1) for _ in range(n)];a=fft(x);b=direct_dft(x,range(n));self.assertLess(max(abs(i-j) for i,j in zip(a,b)),1e-10);self.assertLess(max(abs(i-j) for i,j in zip(x,fft(a,True))),1e-12)
 def test_fft_parseval(self):
  x=[math.sin(j)+math.cos(j*.7) for j in range(64)];self.assertAlmostEqual(sum(i*i for i in x),sum(abs(i)**2 for i in fft(x))/64,places=10)
 def test_equal_mass_chirp(self):
  s=example('inspiral');s.update(mass1_solar=30,mass2_solar=30);self.assertAlmostEqual(calculate(s)['result']['chirp_mass_solar'],30/2**(.2),places=11)
 def test_mass_swap(self):
  s=example('inspiral');s.update(mass1_solar=20,mass2_solar=35);a=calculate(s)['result'];s['mass1_solar'],s['mass2_solar']=s['mass2_solar'],s['mass1_solar'];self.assertAlmostEqual(a['duration_seconds'],calculate(s)['result']['duration_seconds'],places=12)
 def test_close_cutoffs(self):
  s=example('inspiral');s['f_high_hz']=s['f_low_hz']*(1+1e-8);self.assertEqual(calculate(s)['status'],'VERIFIED')
 def test_isco_refused(self):
  s=example('inspiral');s['f_high_hz']=1000
  with self.assertRaises(InputError):calculate(s)
 def test_wrong_timing_rejected(self):
  s=example('inspiral');s['candidate_duration_seconds']=999;self.assertEqual(calculate(s)['status'],'REJECTED')
 def test_distance_scaling(self):
  s=example('waveform');a=calculate(s)['result']['strain'];s['distance_mpc']*=2;b=calculate(s)['result']['strain'];self.assertLess(max(abs(x-2*y) for x,y in zip(a,b)),1e-30)
 def test_nyquist_refused(self):
  s=example('waveform');s['sample_rate_hz']=100
  with self.assertRaises(InputError):calculate(s)
 def test_shift_and_norm(self):
  s=example('matched_filter');r=calculate(s)['result'];self.assertEqual(r['lag_samples'],5);self.assertAlmostEqual(r['peak_snr'],math.sqrt(sum(x*x for x in s['template'])),places=10)
 def test_wrong_snr_rejected(self):
  s=example('matched_filter');s['candidate_peak_snr']=999;self.assertEqual(calculate(s)['status'],'REJECTED')
 def test_psd_scaling(self):
  s=example('matched_filter');a=calculate(s)['result']['peak_snr'];s['psd']=[4*x for x in s['psd']];self.assertAlmostEqual(calculate(s)['result']['peak_snr'],a/2,places=10)
 def test_zero_data(self):
  s=example('matched_filter');s['data']=[0]*64;r=calculate(s);self.assertEqual(r['status'],'VERIFIED');self.assertEqual(r['result']['background']['exceedances'],128)
 def test_background_reproducible(self):
  s=example('matched_filter');a=calculate(s)['result']['background'];self.assertEqual(a,calculate(s)['result']['background']);self.assertGreaterEqual(a['finite_simulation_p_value'],1/129)
 def test_unspecified_noise_no_confidence(self):
  s=example('matched_filter');s['noise_model']='unspecified';s.pop('seed');s.pop('background_trials');r=calculate(s)['result'];self.assertIsNone(r['background']);self.assertIsNone(r['detection_claim'])
 def test_psd_lineage_refused(self):
  s=example('amplitude');s['parents']={s['psd_source']:[s['data_source']]}
  with self.assertRaises(ProvenanceError):calculate(s)
 def test_invalid_arrays(self):
  for key,value in [('psd',[0]*33),('data',[0]*63),('template',[0]*64),('data',[float('nan')]*64)]:
   s=example('matched_filter');s[key]=value
   with self.subTest(key=key),self.assertRaises(InputError):calculate(s)
 def test_amplitude_truth(self):
  r=calculate(example('amplitude'))['result'];self.assertAlmostEqual(r['amplitude_mle'],1.5,places=12);self.assertLess(r['credible_interval'][0],1.5);self.assertGreater(r['credible_interval'][1],1.5)
 def test_wrong_evidence_rejected(self):
  s=example('amplitude');s['candidate_log_bayes_factor']=999;self.assertEqual(calculate(s)['status'],'REJECTED')
 def test_amplitude_noise_required(self):
  s=example('amplitude');s['noise_model']='unspecified'
  with self.assertRaises(InputError):calculate(s)
 def test_noise_variance(self):
  p=prepare(example('matched_filter'));rng=random.Random(7);xs=[correlations(p,noise_spectrum(p,rng))[0] for _ in range(1024)]
  for component in (lambda z:z.real,lambda z:z.imag):
   values=[component(x) for x in xs];mean=sum(values)/len(values);var=sum((x-mean)**2 for x in values)/len(values);self.assertLess(abs(mean),.12);self.assertLess(abs(var-1),.15)
 def test_evidence_reference(self):
  mean,sigma,logbf=amplitude_posterior(4,6,0,2);self.assertAlmostEqual(mean,6/4.25);self.assertAlmostEqual(sigma,1/math.sqrt(4.25));self.assertAlmostEqual(logbf,-.5*math.log(17)+18/4.25)
 def test_receipt_replay(self):
  s=example('matched_filter');r=execute(s);self.assertEqual(r['status'],'VERIFIED');self.assertTrue(replay({'request':s,'report':r})['reproduced'])
 def test_bad_scalars(self):
  for field,value in [('samples',True),('samples',33),('distance_mpc',-1),('mass1_solar','nan')]:
   s=example('waveform');s[field]=value
   with self.subTest(field=field),self.assertRaises(InputError):calculate(s)
 def test_sensitivity_widens_intervals(self):
  r=calculate(example('sensitivity'));self.assertEqual(r['status'],'VERIFIED')
  rows=r['result']['scenarios'];self.assertEqual(len(rows),4)
  self.assertTrue(all(a['posterior_sigma']<b['posterior_sigma'] for a,b in zip(rows,rows[1:])))
  self.assertAlmostEqual(rows[0]['amplitude_mle'],rows[-1]['amplitude_mle'],places=12)
 def test_sensitivity_baseline_matches_amplitude(self):
  s=example('sensitivity');base=calculate(s)['result']['baseline'];s.pop('psd_scales');s['tool']='gw_amplitude'
  r=calculate(s)['result'];self.assertEqual(base['posterior_mean'],r['posterior_mean'])
  self.assertEqual(base['credible_interval'],r['credible_interval'])
 def test_sensitivity_declared_range_is_not_probability(self):
  r=calculate(example('sensitivity'))['result'];self.assertIsNone(r['detection_claim'])
  self.assertIn('not a marginalized credible interval',r['interpretation'])
 def test_sensitivity_scales_refused(self):
  for scales in ([.5,2,4],[1,1,2],[.1,1,2],[1,2],[1,2,True]):
   s=example('sensitivity');s['psd_scales']=scales
   with self.subTest(scales=scales),self.assertRaises(InputError):calculate(s)
if __name__=='__main__':unittest.main()
