"""Optional, version-pinned specialist comparison; no dependency in the core app."""
from importlib.metadata import version
import math

from .core import InputError, digest
from .gw import GM_SUN_NOMINAL_SI, MPC_M, fft, gw_waveform

LALSUITE_VERSION = '7.26.16'
REFERENCE_POLICY = {
    'version': 1, 'reference': 'LALSimulation TaylorF2',
    'lalsuite_version': LALSUITE_VERSION, 'phase_order': 0, 'amplitude_order': 0,
    'complex_relative_tolerance': 1e-8,
    'conversion': 'negative complex conjugation of LAL TaylorF2; no fitted alignment',
    'masses': 'nominal solar GM / LAL G_SI, preserving gravitational mass',
    'scope': 'Newtonian nonspinning face-on waveform on identical interior bins',
}


def metrics(actual, reference):
    if len(actual) != len(reference) or len(actual) < 2:
        raise InputError('Comparison requires equal arrays with at least two bins.')
    if not all(math.isfinite(z.real) and math.isfinite(z.imag) for z in actual + reference):
        raise InputError('Comparison bins must be finite.')
    aa = math.fsum(abs(z)**2 for z in actual)
    bb = math.fsum(abs(z)**2 for z in reference)
    if min(aa, bb) <= 0 or any(abs(z)==0 for z in reference):
        raise InputError('Comparison waveforms must have nonzero norm.')
    inner = sum(a * b.conjugate() for a, b in zip(actual, reference))
    return {'complex_relative_error': max(abs(a-b)/abs(b) for a,b in zip(actual,reference)),
            'phase_maximized_overlap': min(1.0, abs(inner)/math.sqrt(aa*bb)),
            'norm_ratio': math.sqrt(aa/bb)}


def compare_waveform(spec):
    # Validate and calculate the original waveform before loading the optional engine.
    result, checks, _ = gw_waveform(spec)
    if not all(c['passed'] for c in checks):
        raise InputError('Original waveform contract failed.')
    installed = version('lalsuite')
    if installed != LALSUITE_VERSION:
        raise InputError(f'Reference requires lalsuite=={LALSUITE_VERSION}; got {installed}.')
    import lal
    import lalsimulation as ls
    n, fs = result['samples'], result['sample_rate_hz']
    df = fs / n
    bins = [k for k in range(1,n//2) if float(spec['f_low_hz']) <= k*df <= float(spec['f_high_hz'])]
    # Do not replace either implementation's constants or fit away discrepancies.
    mass_unit = GM_SUN_NOMINAL_SI / lal.G_SI
    def generate(order):
        params = lal.CreateDict()
        ls.SimInspiralWaveformParamsInsertPNPhaseOrder(params, order)
        ls.SimInspiralWaveformParamsInsertPNAmplitudeOrder(params, 0)
        series = ls.SimInspiralTaylorF2(0,df,float(spec['mass1_solar'])*mass_unit,
            float(spec['mass2_solar'])*mass_unit,0,0,float(spec['f_low_hz']),
            float(spec['f_high_hz']),0,float(spec['distance_mpc'])*MPC_M,params)
        if series.f0 != 0 or series.deltaF != df or len(series.data.data) <= max(bins):
            raise InputError('Reference returned an incompatible frequency grid.')
        return [-complex(series.data.data[k]).conjugate() for k in bins]
    original = [z/fs for k,z in enumerate(fft(result['strain'])) if k in bins]
    reference = generate(0)
    comparison = metrics(original,reference)
    tolerance = REFERENCE_POLICY['complex_relative_tolerance']
    controls = {
        'amplitude_perturbation_rejected': metrics([z*1.01 for z in original],reference)['complex_relative_error'] > tolerance,
        'opposite_phase_rejected': metrics([z.conjugate() for z in original],reference)['complex_relative_error'] > tolerance,
    }
    return {'status':'PASS' if comparison['complex_relative_error'] <= tolerance and all(controls.values()) else 'FAIL',
            'request':spec,'input_sha256':digest(spec),'policy':REFERENCE_POLICY,
            'reference_versions':{'lalsuite':installed,'lal':lal.__version__,'lalsimulation':ls.__version__},
            'active_bins':len(bins),'comparison':comparison,'negative_controls':controls,
            'higher_order_model_difference':metrics(original,generate(7)),
            'spectrum_sha256':digest([[z.real,z.imag] for z in reference]),
            'limits':['Agreement at common Newtonian order does not establish accuracy of that model.',
                      '3.5PN differences are reported, not hidden through phase/time fitting.',
                      'No spin, merger, ringdown, observational detection or specialist sampler validation.']}
