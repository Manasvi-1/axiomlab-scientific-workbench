"""Bounded gravitational-wave calculations with explicit numerical contracts.

Copyright (c) 2026 Manasvi Gowda P. SPDX-License-Identifier: MIT
This is original code implementing the equations cited in docs/GRAVITATIONAL_WAVES.md.
It does not import LAL, PyCBC, Bilby, or a paper's implementation.
"""
from __future__ import annotations

import cmath
from decimal import Decimal, localcontext
import math
import random
from statistics import NormalDist

from .core import InputError, check, digest, enforce_provenance, required

C_SI = 299792458
GM_SUN_NOMINAL_SI = 132712440000000000000
MTSUN_S = GM_SUN_NOMINAL_SI / C_SI**3
AU_M = 149597870700
MPC_M = 1e6 * AU_M * 648000 / math.pi
GW_POLICY = {
    "version": 1,
    "arithmetic": "IEEE-754 binary64 with separate numerical comparisons",
    "agreement_rtol": 1e-9,
    "max_samples": 512,
    "endpoints": "exclude DC and Nyquist",
    "transform": "dt times unnormalized forward DFT; periodic finite segment",
    "noise": "stationary Gaussian, known one-sided PSD, conditional on declaration",
    "no_detection_claim": True,
    "constants": "IAU 2015 nominal solar GM and exact SI c; not measured solar mass",
}


def scalar(value, name, minimum=-1e100, maximum=1e100):
    if isinstance(value, bool) or not isinstance(value, (str, int, float)):
        raise InputError(f"{name} must be a finite real number.")
    if len(str(value)) > 64:
        raise InputError(f"{name} is oversized.")
    try:
        result = float(value)
    except (ValueError, OverflowError) as exc:
        raise InputError(f"{name} must be a finite real number.") from exc
    if not math.isfinite(result) or not minimum <= result <= maximum:
        raise InputError(f"{name} must be finite and within {minimum:g}..{maximum:g}.")
    return result


def integer(value, name, lo, hi):
    if type(value) is not int or not lo <= value <= hi:
        raise InputError(f"{name} must be an integer in {lo}..{hi}.")
    return value


def close(a, b, rtol=GW_POLICY["agreement_rtol"], scale=None):
    scale = max(abs(a), abs(b), 1e-300) if scale is None else max(scale, 1e-300)
    return math.isfinite(abs(a - b)) and abs(a - b) <= rtol * scale


def array_agrees(actual, expected):
    scale = max((abs(x) for x in expected), default=0.0)
    return len(actual) == len(expected) and all(close(a, b, scale=scale) for a, b in zip(actual, expected))


def fft(values, inverse=False):
    """Radix-2 DFT; inverse divides by N. No third-party runtime is needed."""
    n = len(values)
    if n < 2 or n & (n - 1):
        raise InputError("The transform length must be a power of two.")
    out = [complex(x) for x in values]
    j = 0
    for i in range(1, n):
        bit = n >> 1
        while j & bit:
            j ^= bit
            bit >>= 1
        j ^= bit
        if i < j:
            out[i], out[j] = out[j], out[i]
    width = 2
    while width <= n:
        step = cmath.exp((2j if inverse else -2j) * math.pi / width)
        for start in range(0, n, width):
            phase = 1 + 0j
            for offset in range(width // 2):
                even = out[start + offset]
                odd = phase * out[start + offset + width // 2]
                out[start + offset] = even + odd
                out[start + offset + width // 2] = even - odd
                phase *= step
        width *= 2
    return [x / n for x in out] if inverse else out


def direct_dft(values, indices):
    """Independent O(N^2) route, using compensated real/imaginary summation."""
    n = len(values)
    output = []
    for k in indices:
        output.append(complex(
            math.fsum(x * math.cos(2 * math.pi * k * j / n) for j, x in enumerate(values)),
            -math.fsum(x * math.sin(2 * math.pi * k * j / n) for j, x in enumerate(values))))
    return output


def simpson(function, lo, hi, steps):
    step = (hi - lo) / steps
    terms = [function(lo), function(hi)]
    terms.extend((4 if j % 2 else 2) * function(lo + j * step) for j in range(1, steps))
    return step * math.fsum(terms) / 3


def chirp_mass(m1, m2):
    total = m1 + m2
    eta = (m1 / total) * (m2 / total)
    return total * eta**(3 / 5)


def decimal_chirp(m1, m2):
    with localcontext() as ctx:
        ctx.prec = 60
        a, b = Decimal(str(m1)), Decimal(str(m2))
        return float(((a.ln() + b.ln()) * Decimal(3) / 5 - (a + b).ln() / 5).exp())


def isco_hz(m1, m2):
    return 1 / (6**1.5 * math.pi * MTSUN_S * (m1 + m2))


def inspiral_time(m1, m2, flo, fhi):
    mc = MTSUN_S * chirp_mass(m1, m2)
    # expm1 prevents loss of accuracy for nearby frequency cutoffs.
    return 5 / (256 * math.pi**(8 / 3) * mc**(5 / 3)) * flo**(-8 / 3) * (-math.expm1(-8 / 3 * math.log1p((fhi - flo) / flo)))


def _mass_range(value, name):
    raw = value if isinstance(value, list) else [value, value]
    if len(raw) != 2:
        raise InputError(f"{name} requires a number or [lower, upper].")
    lo, hi = [scalar(x, name, 0.01, 1e7) for x in raw]
    if lo > hi:
        raise InputError(f"{name} lower must not exceed upper.")
    return lo, hi


def _physical(spec):
    m1 = _mass_range(required(spec, "mass1_solar"), "mass1_solar")
    m2 = _mass_range(required(spec, "mass2_solar"), "mass2_solar")
    flo = scalar(required(spec, "f_low_hz"), "f_low_hz", 1e-8, 1e6)
    fhi = scalar(required(spec, "f_high_hz"), "f_high_hz", 1e-8, 1e6)
    if flo >= fhi:
        raise InputError("f_low_hz must be below f_high_hz.")
    if fhi > isco_hz(m1[1], m2[1]):
        raise InputError("The upper frequency exceeds the nonspinning ISCO cutoff for the declared mass range.")
    return m1, m2, flo, fhi


def _contract(claim, routes, limits):
    return {"claim": claim, "routes": routes,
            "arithmetic": GW_POLICY["arithmetic"], "numerical_policy": GW_POLICY,
            "shared": ["binary64 arithmetic", "declared model and mathematical definitions"],
            "limits": limits + ["Numerical comparisons are not certified error bounds or independent physical validation."]}


def gw_inspiral(spec):
    m1, m2, flo, fhi = _physical(spec)
    a, b = sum(m1) / 2, sum(m2) / 2
    mc = chirp_mass(a, b)
    duration = inspiral_time(a, b, flo, fhi)
    coefficient = 5 / (96 * math.pi**(8 / 3) * (MTSUN_S * mc)**(5 / 3))
    loglo, loghi = 0.0, math.log1p((fhi - flo) / flo)
    integrand = lambda y: coefficient * flo**(-8 / 3) * math.exp(-8 * y / 3)
    steps = 64
    coarse = simpson(integrand, loglo, loghi, steps)
    while True:
        steps *= 2
        refined = simpson(integrand, loglo, loghi, steps)
        difference = abs(refined - coarse)
        if close(refined, coarse, rtol=1e-10) or steps >= 16384:
            break
        coarse = refined
    candidate = scalar(spec.get("candidate_duration_seconds", duration), "candidate_duration_seconds", 0, 1e100)
    checks = [
        check("binary64_vs_decimal_chirp_mass", close(mc, decimal_chirp(a, b)), "Separate 60-digit Decimal log/exp evaluation; same physical formula."),
        check("analytic_vs_frequency_evolution_integral", close(duration, refined), {"relative_discrepancy": abs(duration - refined) / duration, "quadrature_steps": steps}),
        check("quadrature_refinement", close(refined, coarse, rtol=1e-10), {"successive_difference_seconds": difference, "certified_bound": False}),
        check("candidate_duration", close(candidate, refined), {"candidate": candidate, "reference": refined}),
        check("negative_control", not close(duration * 1.01, refined), "The same tolerance rejects a 1% timing perturbation."),
    ]
    result = {"chirp_mass_solar": mc, "duration_seconds": duration,
              "quadrature_seconds": refined, "nonspinning_isco_hz": isco_hz(a, b),
              "mass_input_ranges_solar": [list(m1), list(m2)],
              "duration_input_range_seconds": [inspiral_time(m1[1], m2[1], flo, fhi), inspiral_time(m1[0], m2[0], flo, fhi)],
              "chirp_mass_input_range_solar": [chirp_mass(m1[0], m2[0]), chirp_mass(m1[1], m2[1])],
              "uncertainty": {"input": "Monotone corner range for the supplied mass intervals; approximate floating-point endpoints.",
                              "numerical": "Observed independent-route discrepancy and quadrature refinement only.",
                              "model": "Newtonian, circular, nonspinning inspiral; model error is not quantified.",
                              "statistical": "No probability distribution is asserted for the mass interval."},
              "units": {"mass": "nominal solar mass units", "frequency": "Hz", "duration": "s"}}
    return result, checks, _contract(
        "Leading-order inspiral timing within the declared nonspinning cutoff.",
        ["closed-form time difference", "quadrature of inverse frequency evolution in log frequency", "Decimal chirp mass"],
        ["An ISCO cutoff does not make a Newtonian model accurate near merger.", "Input ranges exclude waveform, spin, eccentricity, redshift and calibration uncertainties."])


def _sampling(spec):
    n = integer(required(spec, "samples"), "samples", 32, GW_POLICY["max_samples"])
    if n & (n - 1):
        raise InputError("samples must be a power of two.")
    fs = scalar(required(spec, "sample_rate_hz"), "sample_rate_hz", 1e-5, 65536)
    return n, fs


def gw_waveform(spec):
    m1, m2, flo, fhi = _physical(spec)
    if m1[0] != m1[1] or m2[0] != m2[1]:
        raise InputError("Waveform generation requires point masses, not mass ranges.")
    n, fs = _sampling(spec)
    if fhi >= fs / 2:
        raise InputError("f_high_hz must be strictly below Nyquist.")
    distance = scalar(required(spec, "distance_mpc"), "distance_mpc", 1e-8, 1e8)
    mc = chirp_mass(m1[0], m2[0]) * MTSUN_S
    dtime = distance * MPC_M / C_SI
    coefficient = math.sqrt(5 / 24) * math.pi**(-2 / 3) * mc**(5 / 6) / dtime
    spectrum = [0j] * n
    used = []
    for k in range(1, n // 2):
        f = k * fs / n
        if flo <= f <= fhi:
            amplitude = coefficient * f**(-7 / 6)
            phase = -math.pi / 4 + 3 / 128 * (math.pi * mc * f)**(-5 / 3)
            spectrum[k] = amplitude * cmath.exp(1j * phase) * fs
            spectrum[n - k] = spectrum[k].conjugate()
            used.append(k)
    if len(used) < 2:
        raise InputError("The grid must contain at least two interior frequency bins in the analysis band.")
    strain = [x.real for x in fft(spectrum, inverse=True)]
    rebuilt = fft(strain)
    direct = direct_dft(strain, used)
    positive = [spectrum[k] for k in used]
    recovered = [rebuilt[k] for k in used]
    f1, f2 = used[0] * fs / n, used[-1] * fs / n
    ratio = abs(spectrum[used[-1]]) / abs(spectrum[used[0]])
    controls = [x * 1.01 for x in positive]
    checks = [check("inverse_vs_forward_transform", array_agrees(recovered, positive), "Every active Fourier bin is checked."),
              check("independent_direct_dft", array_agrees(direct, positive), "Direct compensated DFT checks every active bin."),
              check("stationary_phase_amplitude_scaling", close(ratio, (f2 / f1)**(-7 / 6)), "Restricted Newtonian amplitude follows f^(-7/6)."),
              check("negative_control", not array_agrees(controls, direct), "The same comparison rejects a 1% amplitude perturbation.")]
    result = {"strain": strain, "samples": n, "sample_rate_hz": fs,
              "delta_f_hz": fs / n, "active_bins": len(used), "distance_mpc": distance,
              "chirp_mass_solar": mc / MTSUN_S, "data_kind": "synthetic",
              "model": "restricted Newtonian stationary-phase inspiral; face-on optimal response",
              "fourier_convention": "h_tilde = dt * DFT(h); h_tilde has units of seconds",
              "segment": "periodic synthesis; hard frequency cutoffs; coalescence phase and time fixed at zero"}
    return result, checks, _contract(
        "Synthetic band-limited Newtonian inspiral with checked transform and amplitude conventions.",
        ["stationary-phase formula", "inverse/forward FFT", "direct DFT", "analytic amplitude scaling"],
        ["No merger, ringdown, spin, higher modes, detector geometry or cosmological conversion.",
         "Hard cutoffs and periodic synthesis are demonstration choices; this is not an observational search waveform.",
         "The finite segment may be much shorter than the full physical inspiral."])


COMMON_FIELDS = {"tool", "data", "template", "psd", "sample_rate_hz", "f_low_hz", "f_high_hz", "data_source", "psd_source", "parents", "noise_model"}


def prepare(spec, verify=False):
    data, template, psd = [required(spec, x) for x in ("data", "template", "psd")]
    if not isinstance(data, list) or not isinstance(template, list) or not isinstance(psd, list):
        raise InputError("data, template and psd must be arrays.")
    n = integer(len(data), "number of data samples", 32, GW_POLICY["max_samples"])
    if n & (n - 1) or len(template) != n or len(psd) != n // 2 + 1:
        raise InputError("Equal power-of-two data/template lengths and N/2+1 one-sided PSD values are required.")
    data = [scalar(x, "strain", -1e10, 1e10) for x in data]
    template = [scalar(x, "template strain", -1e10, 1e10) for x in template]
    psd = [scalar(x, "one-sided PSD", 1e-80, 1e20) for x in psd]
    fs = scalar(required(spec, "sample_rate_hz"), "sample_rate_hz", 1e-5, 65536)
    flo = scalar(required(spec, "f_low_hz"), "f_low_hz", 1e-8, 1e6)
    fhi = scalar(required(spec, "f_high_hz"), "f_high_hz", 1e-8, 1e6)
    if not 0 < flo < fhi < fs / 2:
        raise InputError("The band must satisfy 0 < f_low_hz < f_high_hz < Nyquist.")
    noise_model = required(spec, "noise_model")
    if noise_model not in ("stationary_gaussian_known_psd", "unspecified"):
        raise InputError("noise_model must be stationary_gaussian_known_psd or unspecified.")
    data_source, psd_source = [required(spec, x) for x in ("data_source", "psd_source")]
    if not isinstance(data_source, str) or not isinstance(psd_source, str):
        raise InputError("data_source and psd_source must be source identifiers.")
    lineage = enforce_provenance([psd_source], [data_source], spec.get("parents", {}))
    bins = [k for k in range(1, n // 2) if flo <= k * fs / n <= fhi]
    if len(bins) < 2:
        raise InputError("At least two interior frequency bins must lie in the analysis band.")
    dt, df = 1 / fs, fs / n
    dft_data, dft_template = fft(data), fft(template)
    d, h = [x * dt for x in dft_data], [x * dt for x in dft_template]
    hh = 4 * df * math.fsum(abs(h[k])**2 / psd[k] for k in bins)
    if not math.isfinite(hh) or hh <= 1e-280:
        raise InputError("The template must have a finite, nonzero norm in the analysis band.")
    prepared = {"n": n, "fs": fs, "df": df, "data": data, "template": template,
                "psd": psd, "bins": bins, "d": d, "h": h, "hh": hh, "lineage": lineage,
                "noise_model": noise_model}
    if verify:
        dd = [x * dt for x in direct_dft(data, bins)]
        hd = [x * dt for x in direct_dft(template, bins)]
        prepared["direct_d"] = dd
        prepared["direct_h"] = hd
        prepared["transform_ok"] = array_agrees([d[k] for k in bins], dd) and array_agrees([h[k] for k in bins], hd)
    return prepared


def correlations(p, data=None):
    data = p["d"] if data is None else data
    q = [0j] * p["n"]
    for k in p["bins"]:
        q[k] = data[k] * p["h"][k].conjugate() / p["psd"][k]
    factor = 4 * p["df"] * p["n"] / math.sqrt(p["hh"])
    return [factor * z for z in fft(q, inverse=True)]


def direct_correlations(p):
    q = [d * h.conjugate() / p["psd"][k] for k, d, h in zip(p["bins"], p["direct_d"], p["direct_h"])]
    factor = 4 * p["df"] / math.sqrt(p["hh"])
    return [factor * complex(
        math.fsum(z.real * math.cos(2 * math.pi * k * lag / p["n"]) - z.imag * math.sin(2 * math.pi * k * lag / p["n"]) for k, z in zip(p["bins"], q)),
        math.fsum(z.real * math.sin(2 * math.pi * k * lag / p["n"]) + z.imag * math.cos(2 * math.pi * k * lag / p["n"]) for k, z in zip(p["bins"], q))) for lag in range(p["n"])]


def noise_spectrum(p, rng):
    d = [0j] * p["n"]
    for k in p["bins"]:
        sigma = math.sqrt(p["psd"][k] / (4 * p["df"]))
        d[k] = sigma * complex(rng.gauss(0, 1), rng.gauss(0, 1))
    return d


def wilson(count, trials, z=1.959963984540054):
    fraction = count / trials
    denominator = 1 + z * z / trials
    center = (fraction + z * z / (2 * trials)) / denominator
    half = z * math.sqrt(fraction * (1 - fraction) / trials + z * z / (4 * trials * trials)) / denominator
    return [max(0.0, center - half), min(1.0, center + half)]


def gw_matched_filter(spec):
    p = prepare(spec, verify=True)
    scores, direct = correlations(p), direct_correlations(p)
    magnitudes = [abs(z) for z in scores]
    peak_index = max(range(p["n"]), key=magnitudes.__getitem__)
    peak = magnitudes[peak_index]
    shifted = [p["h"][k] * cmath.exp(-2j * math.pi * k * 5 / p["n"]) for k in range(p["n"])]
    planted = correlations(p, shifted)
    checks = [check("fft_vs_direct_dft", p["transform_ok"], "Every active bin of both inputs is checked by compensated direct DFT."),
              check("fft_vs_direct_correlation", array_agrees(scores, direct), "The independent direct route checks every circular lag."),
              check("planted_shift_normalization", close(abs(planted[5]), math.sqrt(p["hh"])), "A template shifted by five samples recovers its known optimal SNR at that lag."),
              check("negative_control", not array_agrees([x * 1.01 for x in scores], direct) if peak > 0 else not array_agrees(planted, [0j] * p["n"]), "A wrong normalization or erased planted signal fails the same comparison."),
              check("declared_psd_lineage", True, p["lineage"])]
    if "candidate_peak_snr" in spec:
        candidate = scalar(spec["candidate_peak_snr"], "candidate_peak_snr", 0, 1e100)
        checks.append(check("candidate_peak_snr", close(candidate, max(map(abs, direct))), {"candidate": candidate, "reference": max(map(abs, direct))}))
    seed = integer(spec.get("seed", 2026), "seed", 0, 2**32 - 1)
    trials = integer(spec.get("background_trials", 128), "background_trials", 32, 256)
    background = None
    if p["noise_model"] == "stationary_gaussian_known_psd":
        rng = random.Random(seed)
        maxima = [max(map(abs, correlations(p, noise_spectrum(p, rng)))) for _ in range(trials)]
        exceedances = sum(x >= peak for x in maxima)
        background = {"model": p["noise_model"], "seed": seed, "trials": trials,
                      "exceedances": exceedances, "finite_simulation_p_value": (exceedances + 1) / (trials + 1),
                      "minimum_p_value_resolution": 1 / (trials + 1),
                      "tail_fraction_wilson_95": wilson(exceedances, trials),
                      "null_peak_snrs": maxima,
                      "interpretation": "Conditional simulation calibration of the same maximum over all circular lags and phase. Not real detector background, FAR, or astrophysical probability."}
    elif "background_trials" in spec or "seed" in spec:
        raise InputError("Background simulation options require the declared Gaussian known-PSD noise model.")
    signed_lag = peak_index if peak_index < p["n"] // 2 else peak_index - p["n"]
    result = {"peak_snr": peak, "lag_samples": signed_lag, "lag_seconds": signed_lag / p["fs"],
              "phase_radians": cmath.phase(scores[peak_index]), "fixed_lag_zero_signed_snr": scores[0].real,
              "template_norm": math.sqrt(p["hh"]), "active_bins": len(p["bins"]),
              "snr_series": magnitudes, "lag_seconds_grid": [(k if k < p["n"] // 2 else k - p["n"]) / p["fs"] for k in range(p["n"])],
              "background": background, "data_sha256": digest(spec["data"]), "psd_sha256": digest(spec["psd"]),
              "detection_claim": None, "noise_model": p["noise_model"],
              "search": "one template; all circular sample lags; phase maximized; no template-bank trials"}
    return result, checks, _contract(
        "Checked one-template periodic matched-filter score, with optional conditional noise calibration.",
        ["radix-2 forward/inverse FFT", "compensated direct DFT and full lag sum", "known shifted-template normalization", "seeded null simulations"],
        ["Circular correlations require appropriate padding/tapering before observational use; no edge-safe real-data search is implemented.",
         "Gaussian simulated tails do not establish real detector false-alarm rates or astrophysical probability.",
         "PSD and noise assumptions are user declarations; lineage checks cannot authenticate external history."])


def amplitude_posterior(hh, dh, prior_mean, prior_sigma):
    precision = hh + 1 / prior_sigma**2
    sigma = 1 / math.sqrt(precision)
    mean = (dh + prior_mean / prior_sigma**2) / precision
    log_bf = -.5 * math.log1p(prior_sigma**2 * hh) + .5 * ((dh + prior_mean / prior_sigma**2)**2 / precision - prior_mean**2 / prior_sigma**2)
    return mean, sigma, log_bf


def gw_amplitude(spec):
    p = prepare(spec, verify=True)
    if p["noise_model"] != "stationary_gaussian_known_psd":
        raise InputError("Amplitude inference requires the stationary Gaussian known-PSD likelihood.")
    mu = scalar(required(spec, "prior_mean"), "prior_mean", -1e6, 1e6)
    prior_sigma = scalar(required(spec, "prior_sigma"), "prior_sigma", 1e-6, 1e6)
    credible = scalar(spec.get("credible_level", .9), "credible_level", .5, .999)
    hh = p["hh"]
    dh = 4 * p["df"] * math.fsum((p["d"][k] * p["h"][k].conjugate()).real / p["psd"][k] for k in p["bins"])
    mean, sigma, log_bf = amplitude_posterior(hh, dh, mu, prior_sigma)
    direct_hh = 4 * p["df"] * math.fsum(abs(h)**2 / p["psd"][k] for k, h in zip(p["bins"], p["direct_h"]))
    direct_dh = 4 * p["df"] * math.fsum((d * h.conjugate()).real / p["psd"][k] for k, d, h in zip(p["bins"], p["direct_d"], p["direct_h"]))
    log_joint = lambda a: a * direct_dh - .5 * a * a * direct_hh - .5 * ((a - mu) / prior_sigma)**2 - math.log(prior_sigma * math.sqrt(2 * math.pi))
    peak = log_joint(mean)
    integrand = lambda z: math.exp(log_joint(mean + sigma * z) - peak) * sigma
    integral = simpson(integrand, -9, 9, 512)
    log_bf_quad = math.log(integral) + peak
    z = NormalDist().inv_cdf((1 + credible) / 2)
    checks = [check("fft_vs_direct_dft", p["transform_ok"], "Every active input bin is independently evaluated."),
              check("analytic_vs_quadrature_log_evidence", close(log_bf, log_bf_quad, scale=max(1, abs(log_bf))), {"analytic": log_bf, "quadrature": log_bf_quad, "tail": "Truncated at nine posterior standard deviations; convergence check, not a certified bound."}),
              check("posterior_stationary_point", close(mean * (direct_hh + 1 / prior_sigma**2), direct_dh + mu / prior_sigma**2, scale=max(1, abs(direct_dh), abs(mu / prior_sigma**2))), "Posterior mean satisfies the independently evaluated normal equation."),
              check("negative_control", not close(log_bf + .01 * max(1, abs(log_bf)), log_bf_quad, scale=max(1, abs(log_bf))), "The same tolerance rejects a perturbed log Bayes factor."),
              check("declared_psd_lineage", True, p["lineage"])]
    if "candidate_log_bayes_factor" in spec:
        candidate = scalar(spec["candidate_log_bayes_factor"], "candidate_log_bayes_factor")
        checks.append(check("candidate_log_bayes_factor", close(candidate, log_bf_quad, scale=max(1, abs(log_bf_quad))), {"candidate": candidate, "reference": log_bf_quad}))
    result = {"posterior_mean": mean, "posterior_sigma": sigma,
              "credible_interval": [mean - z * sigma, mean + z * sigma], "credible_level": credible,
              "prior": {"distribution": "normal", "mean": mu, "sigma": prior_sigma},
              "log_bayes_factor_vs_zero_amplitude": log_bf,
              "quadrature_log_bayes_factor": log_bf_quad,
              "amplitude_mle": dh / hh, "amplitude_standard_error": 1 / math.sqrt(hh),
              "residual_band_chi_square_at_posterior_mean": 4 * p["df"] * math.fsum(abs(p["d"][k] - mean * p["h"][k])**2 / p["psd"][k] for k in p["bins"]),
              "conditioning": "Fixed template, phase, time, band, known PSD and Gaussian noise. Signed dimensionless amplitude; proper normal prior.",
              "uncertainty": {"statistical": "Conditional Gaussian posterior.", "systematic": "Waveform, calibration and PSD errors are not marginalized."},
              "detection_claim": None}
    return result, checks, _contract(
        "Conditional one-parameter amplitude posterior and proper-prior evidence ratio.",
        ["Gaussian completion of square", "independent direct-DFT likelihood", "numerical integration of likelihood times normalized prior"],
        ["This is not full binary parameter estimation; mass, spin, sky position and distance are not jointly inferred.",
         "A Bayes factor is prior dependent and does not itself provide detection confidence.",
         "Model mismatch and non-Gaussian noise can invalidate credible intervals."])


def gw_sensitivity(spec):
    """Expose conditional inference under a declared set of PSD scalings."""
    scales = required(spec, "psd_scales")
    if not isinstance(scales, list) or not 3 <= len(scales) <= 9:
        raise InputError("psd_scales requires 3..9 distinct values, including 1.")
    scales = [scalar(x, "PSD scale", 0.25, 4) for x in scales]
    if len(set(scales)) != len(scales) or 1.0 not in scales:
        raise InputError("PSD scales must be distinct and include the baseline 1.")
    # Validate once before any scale operation, including numeric-string PSDs.
    prepared = prepare(spec)
    base = {k: v for k, v in spec.items() if k != "psd_scales"}
    base["tool"] = "gw_amplitude"
    scenarios, checks = [], []
    for scale in sorted(scales):
        request = {**base, "psd": [value * scale for value in prepared["psd"]]}
        result, scenario_checks, _ = gw_amplitude(request)
        scenarios.append({"psd_scale": scale, "posterior_mean": result["posterior_mean"],
                          "posterior_sigma": result["posterior_sigma"],
                          "credible_interval": result["credible_interval"],
                          "log_bayes_factor": result["log_bayes_factor_vs_zero_amplitude"],
                          "amplitude_mle": result["amplitude_mle"]})
        checks.append(check(f"scenario_{scale:g}_numerical_contract",
                            all(item["passed"] for item in scenario_checks), scenario_checks))
    baseline = next(row for row in scenarios if row["psd_scale"] == 1)
    checks.extend([
        check("mle_invariant_to_uniform_psd_scale",
              all(close(row["amplitude_mle"], baseline["amplitude_mle"],
                        scale=max(1, abs(baseline["amplitude_mle"]))) for row in scenarios),
              "Uniform PSD rescaling changes precision, not the amplitude MLE."),
        check("posterior_width_monotone",
              all(a["posterior_sigma"] < b["posterior_sigma"] for a, b in zip(scenarios, scenarios[1:])),
              "A larger declared noise PSD must widen the conditional posterior."),
    ])
    result = {"scenarios": scenarios, "baseline": baseline,
              "credible_level": spec.get("credible_level", .9),
              "mean_span": [min(row["posterior_mean"] for row in scenarios),
                            max(row["posterior_mean"] for row in scenarios)],
              "interval_envelope": [min(row["credible_interval"][0] for row in scenarios),
                                    max(row["credible_interval"][1] for row in scenarios)],
              "widest_to_narrowest_sigma_ratio": scenarios[-1]["posterior_sigma"] / scenarios[0]["posterior_sigma"],
              "interpretation": "Each row is conditional on that PSD scale. The envelope is a scenario range, not a marginalized credible interval.",
              "detection_claim": None}
    return result, checks, _contract(
        "Sensitivity of a fixed-template amplitude posterior to declared uniform PSD scales.",
        ["Gaussian posterior at each PSD scale", "direct DFT and evidence quadrature at each scale", "MLE scale invariance", "posterior-width monotonicity"],
        ["The supplied PSD scales have no assigned probabilities and are not inferred from data.",
         "No PSD shape uncertainty, calibration, waveform mismatch or nonstationary noise is modeled.",
         "Sensitivity analysis does not increase detection significance or establish real-data coverage."])


GW_TOOLS = {"gw_inspiral": gw_inspiral, "gw_waveform": gw_waveform,
            "gw_matched_filter": gw_matched_filter, "gw_amplitude": gw_amplitude,
            "gw_sensitivity": gw_sensitivity}
GW_FIELDS = {
    "gw_inspiral": {"tool", "mass1_solar", "mass2_solar", "f_low_hz", "f_high_hz", "candidate_duration_seconds"},
    "gw_waveform": {"tool", "mass1_solar", "mass2_solar", "f_low_hz", "f_high_hz", "samples", "sample_rate_hz", "distance_mpc"},
    "gw_matched_filter": COMMON_FIELDS | {"seed", "background_trials", "candidate_peak_snr"},
    "gw_amplitude": COMMON_FIELDS | {"prior_mean", "prior_sigma", "credible_level", "candidate_log_bayes_factor"},
    "gw_sensitivity": COMMON_FIELDS | {"prior_mean", "prior_sigma", "credible_level", "psd_scales"},
}
