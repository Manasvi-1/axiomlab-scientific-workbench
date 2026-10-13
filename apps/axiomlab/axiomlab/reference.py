"""Optional, version-pinned specialist comparisons; no dependency in the core app."""
from importlib.metadata import PackageNotFoundError, version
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


def psd_weighted_overlap(actual, reference, psd):
    """Return a phase-maximized, no-time-shift overlap on already aligned bins.

    The common positive factor (4 * delta_f) cancels in the normalized overlap.
    Inputs are complex frequency-series values and one-sided PSD values for the
    same strictly interior frequency bins. This is a comparison metric, not a
    search statistic or detector-noise model.
    """
    if not (len(actual) == len(reference) == len(psd)) or len(actual) < 2:
        raise InputError('Weighted overlap requires equal arrays with at least two bins.')
    values = (*actual, *reference)
    if any(isinstance(z, bool) or not isinstance(z, (int, float, complex)) for z in values):
        raise InputError('Weighted overlap bins must be real or complex numbers.')
    try:
        finite_values = all(math.isfinite(float(z.real)) and math.isfinite(float(z.imag))
                            for z in values)
    except (OverflowError, TypeError, ValueError):
        finite_values = False
    if not finite_values:
        raise InputError('Weighted overlap bins must be finite.')
    if not all(not isinstance(s, bool) and isinstance(s, (int, float))
               and math.isfinite(float(s)) and float(s) > 0 for s in psd):
        raise InputError('PSD values must be finite and strictly positive.')
    try:
        weights = [1.0 / float(s) for s in psd]
        if any(not math.isfinite(w) or w <= 0 for w in weights):
            raise InputError('PSD inverse weights exceed the finite numeric range.')
        aa = math.fsum(w * abs(a)**2 for w, a in zip(weights, actual))
        bb = math.fsum(w * abs(b)**2 for w, b in zip(weights, reference))
    except InputError:
        raise
    except (OverflowError, ValueError) as exc:
        raise InputError('Weighted overlap exceeds the finite numeric range.') from exc
    if not math.isfinite(aa) or not math.isfinite(bb) or min(aa, bb) <= 0:
        raise InputError('Weighted overlap waveforms must have nonzero norm.')
    try:
        real = math.fsum(w * (a * b.conjugate()).real
                         for w, a, b in zip(weights, actual, reference))
        imag = math.fsum(w * (a * b.conjugate()).imag
                         for w, a, b in zip(weights, actual, reference))
    except (OverflowError, ValueError) as exc:
        raise InputError('Weighted overlap exceeds the finite numeric range.') from exc
    if not math.isfinite(real) or not math.isfinite(imag):
        raise InputError('Weighted overlap exceeds the finite numeric range.')
    return {'phase_maximized_overlap': min(1.0, math.hypot(real, imag) / (math.sqrt(aa) * math.sqrt(bb))),
            'actual_weighted_norm': math.sqrt(aa),
            'reference_weighted_norm': math.sqrt(bb),
            'time_shift_maximized': False,
            'psd_model': 'caller-declared one-sided PSD on supplied bins'}


def time_phase_maximized_overlap(actual, reference, psd, frequency_bins, sample_count):
    """Directly maximize a one-sided PSD overlap over phase and circular sample shifts.

    Arrays contain frequency-domain values at the supplied positive-frequency
    bin indices. The finite, periodic segment and integer-sample shift grid are
    explicit; this is not a zero-padded, edge-safe, or continuous-time search.
    The O(N * number_of_bins) implementation is deliberately bounded and is
    intended as a transparent normalization reference.
    """
    if (type(sample_count) is not int or sample_count < 32 or sample_count > 4096
            or sample_count & (sample_count - 1)):
        raise InputError('sample_count must be a power of two in 32..4096.')
    if not isinstance(frequency_bins, (list, tuple)) or len(frequency_bins) != len(actual):
        raise InputError('frequency_bins must identify each supplied spectrum bin.')
    previous = 0
    for index in frequency_bins:
        if type(index) is not int or not previous < index < sample_count // 2:
            raise InputError('frequency_bins must be strictly increasing interior positive bins.')
        previous = index
    base = psd_weighted_overlap(actual, reference, psd)
    actual_norm = base['actual_weighted_norm']
    reference_norm = base['reference_weighted_norm']
    whitened_actual = [(a / actual_norm) * math.sqrt(1.0 / float(s))
                       for a, s in zip(actual, psd)]
    whitened_reference = [(b / reference_norm) * math.sqrt(1.0 / float(s))
                          for b, s in zip(reference, psd)]
    correlations = []
    for lag in range(sample_count):
        real_terms, imag_terms = [], []
        for k, a, b in zip(frequency_bins, whitened_actual, whitened_reference):
            cross = a * b.conjugate()
            angle = 2 * math.pi * k * lag / sample_count
            cosine, sine = math.cos(angle), math.sin(angle)
            real_terms.append(cross.real * cosine - cross.imag * sine)
            imag_terms.append(cross.real * sine + cross.imag * cosine)
        correlations.append(complex(math.fsum(real_terms), math.fsum(imag_terms)))
    peak_lag = max(range(sample_count), key=lambda lag: abs(correlations[lag]))
    return {'time_phase_maximized_overlap': min(1.0, abs(correlations[peak_lag])),
            'zero_lag_phase_maximized_overlap': base['phase_maximized_overlap'],
            'maximized_lag_samples': peak_lag,
            'sample_count': sample_count,
            'time_shift_maximized': True,
            'shift_grid': 'all integer circular shifts of the declared periodic segment',
            'psd_model': base['psd_model']}


def _load_lalsuite():
    try:
        installed = version('lalsuite')
    except PackageNotFoundError as exc:
        raise InputError(
            'Optional reference dependency is missing: install the pinned '
            'requirements-reference.lock in CPython 3.12 Linux x86_64 after '
            'requirements.lock.'
        ) from exc
    if installed != LALSUITE_VERSION:
        raise InputError(f'Reference requires lalsuite=={LALSUITE_VERSION}; got {installed}.')
    try:
        import lal
        import lalsimulation as ls
    except ImportError as exc:
        raise InputError('Pinned lalsuite metadata is present but lal/lalsimulation cannot be imported.') from exc
    return installed, lal, ls


def _lal_taylorf2(spec, spin1z=0.0, spin2z=0.0, phase_order=0, amplitude_order=0):
    """Generate a pinned LAL TaylorF2 spectrum on the declared FFT grid."""
    _, lal, ls = _load_lalsuite()
    n, fs = int(spec['samples']), float(spec['sample_rate_hz'])
    df = fs / n
    bins = [k for k in range(1, n // 2)
            if float(spec['f_low_hz']) <= k * df <= float(spec['f_high_hz'])]
    if len(bins) < 2:
        raise InputError('Reference comparison requires at least two active interior bins.')
    mass_unit = GM_SUN_NOMINAL_SI / lal.G_SI
    params = lal.CreateDict()
    ls.SimInspiralWaveformParamsInsertPNPhaseOrder(params, int(phase_order))
    ls.SimInspiralWaveformParamsInsertPNAmplitudeOrder(params, int(amplitude_order))
    series = ls.SimInspiralTaylorF2(
        0, df, float(spec['mass1_solar']) * mass_unit,
        float(spec['mass2_solar']) * mass_unit, float(spin1z), float(spin2z),
        float(spec['f_low_hz']), float(spec['f_high_hz']), 0,
        float(spec['distance_mpc']) * MPC_M, params)
    if series.f0 != 0 or series.deltaF != df or len(series.data.data) <= max(bins):
        raise InputError('Reference returned an incompatible frequency grid.')
    return bins, [-complex(series.data.data[k]).conjugate() for k in bins], lal, ls


def compare_waveform(spec):
    # Validate and calculate the original waveform before loading the optional engine.
    result, checks, _ = gw_waveform(spec)
    if not all(c['passed'] for c in checks):
        raise InputError('Original waveform contract failed.')
    installed, lal, ls = _load_lalsuite()
    n, fs = result['samples'], result['sample_rate_hz']
    df = fs / n
    bins = [k for k in range(1,n//2) if float(spec['f_low_hz']) <= k*df <= float(spec['f_high_hz'])]
    def generate(order):
        actual_bins, values, _, _ = _lal_taylorf2(spec, phase_order=order)
        if actual_bins != bins:
            raise InputError('Reference returned an incompatible active-bin grid.')
        return values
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


def compare_aligned_spin(spec, spin1z, spin2z, phase_order=7):
    """Measure aligned-spin/higher-PN differences and weighted filtering overlap.

    The in-project waveform is Newtonian and nonspinning. Consequently this
    reports a model discrepancy and filter sensitivity; it never labels the
    richer LAL model as an independently validated AxiomLab spin waveform.
    """
    for name, value in (('spin1z', spin1z), ('spin2z', spin2z)):
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value) or abs(value) > 0.99:
            raise InputError(f'{name} must be finite and within [-0.99, 0.99].')
    if isinstance(phase_order, bool) or not isinstance(phase_order, int) or phase_order not in (0, 2, 3, 4, 5, 6, 7):
        raise InputError('phase_order must be one of 0, 2, 3, 4, 5, 6, or 7 (twice PN order).')
    base, checks, _ = gw_waveform(spec)
    if not all(c['passed'] for c in checks):
        raise InputError('Original waveform contract failed.')
    bins, spin_wave, lal, ls = _lal_taylorf2(spec, spin1z, spin2z, phase_order, 0)
    _, zero_spin_wave, _, _ = _lal_taylorf2(spec, 0.0, 0.0, phase_order, 0)
    original_fft = fft(base['strain'])
    original = [original_fft[k] / base['sample_rate_hz'] for k in bins]
    # This declared flat PSD supports a stable algorithm comparison only; it is
    # not inferred from data and cannot justify an observational claim.
    flat_psd = [1.0] * len(bins)
    rich_model = metrics(original, spin_wave)
    spin_delta = metrics(spin_wave, zero_spin_wave)
    filter_overlap = psd_weighted_overlap(original, spin_wave, flat_psd)
    return {'status':'MODEL_DISCREPANCY_REPORTED', 'request':spec,
            'spin1z':float(spin1z),'spin2z':float(spin2z),
            'phase_order_twice_pn':phase_order,'amplitude_order_twice_pn':0,
            'reference_versions':{'lalsuite':version('lalsuite'),'lal':lal.__version__,'lalsimulation':ls.__version__},
            'active_bins':len(bins),'nonspinning_newtonian_vs_spin_pn':rich_model,
            'spin_only_effect_at_same_order':metrics(spin_wave,zero_spin_wave),
            'filter_overlap_flat_psd':filter_overlap,
            'checks':{'spin_changes_reference':spin_delta['complex_relative_error'] > 1e-8,
                      'weighted_overlap_bounded':0.0 <= filter_overlap['phase_maximized_overlap'] <= 1.0},
            'limits':['AxiomLab production waveform remains Newtonian and nonspinning.',
                      'TaylorF2 is a frequency-domain inspiral approximation; this does not test merger/ringdown or precession.',
                      'The flat PSD is a declared numerical comparison weight, not detector data.',
                      'No time maximization, search statistic, detection claim, or independent spin-physics validation.']}
