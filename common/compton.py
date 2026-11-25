"""Compton electron edges fitted with a Gaussian-broadened Klein–Nishina spectrum.

The fitted center is the endpoint before instrumental broadening. It is not the
maximum or a fixed percentage of the falling edge. A local linear component
accounts for a smooth residual continuum after measured-background subtraction.
See https://doi.org/10.1140/epjc/s10052-017-5484-3, section 2.2, and
https://arxiv.org/abs/2404.06950 for the convolution calibration approach.
"""

from __future__ import annotations

from functools import lru_cache

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import least_squares
from scipy.signal import find_peaks
from scipy.special import ndtr

ELECTRON_REST_ENERGY_KEV = 510.99895
MODEL = "klein_nishina_gaussian"
FWHM_PER_SIGMA = 2 * np.sqrt(2 * np.log(2))


def compton_edge_energy(gamma_energy_keV: float) -> float:
    """Maximum deposited electron energy for a single Compton scatter, in keV."""
    energy = float(gamma_energy_keV)
    if not np.isfinite(energy) or energy <= 0:
        raise ValueError("Compton source energy must be finite and positive")
    return 2 * energy**2 / (ELECTRON_REST_ENERGY_KEV + 2 * energy)


def klein_nishina_recoil(energy_keV, gamma_energy_keV: float):
    """Unnormalised dσ/dT, including the angle-to-electron-energy Jacobian."""
    gamma = float(gamma_energy_keV)
    endpoint = compton_edge_energy(gamma)
    electron = np.asarray(energy_keV, dtype=float)
    valid = np.isfinite(electron) & (electron >= 0) & (electron <= endpoint)
    safe = np.where(valid, electron, 0.)
    ratio = 1 - safe / gamma
    angular_loss = ELECTRON_REST_ENERGY_KEV * safe / (gamma * (gamma - safe))
    density = ratio + 1 / ratio - 2 * angular_loss + angular_loss**2
    return np.where(valid, density, 0.)


@lru_cache(maxsize=32)
def _quadrature(gamma_energy_keV):
    nodes, weights = np.polynomial.legendre.leggauss(192)
    fraction = (nodes + 1) / 2
    probability = weights * klein_nishina_recoil(
        fraction * compton_edge_energy(gamma_energy_keV), gamma_energy_keV
    )
    return fraction, probability / probability.sum()


def _component(x, edge, sigma, gamma, bin_width=0.):
    fraction, probability = _quadrature(float(gamma))
    distance = (np.asarray(x)[:, None] - edge * fraction[None, :]) / sigma
    if bin_width > 0:
        half_bin_sigma = bin_width / (2 * sigma)
        return ((ndtr(distance + half_bin_sigma) - ndtr(distance - half_bin_sigma)) @ probability) / bin_width
    return (np.exp(-0.5 * distance**2) @ probability) / (np.sqrt(2 * np.pi) * sigma)


def evaluate_compton(x, model_parameters: dict, *, components: bool = False):
    """Reconstruct the saved ordinate at arbitrary ADC positions.

    Amplitudes integrate over ADC. If input is counts/bin, they therefore carry
    the bin width. Density input is supported without another implicit rebinning.
    The ADC zero is fixed. Companion lines share gain, with σ proportional to
    square root of their endpoint energy across lines.
    """
    x = np.asarray(x, dtype=float)
    params = model_parameters
    reference = compton_edge_energy(params["source_energy_keV"])
    continuum = np.zeros_like(x)
    for gamma, amplitude in zip(params["gamma_energies_keV"], params["amplitudes"], strict=True):
        energy_ratio = compton_edge_energy(gamma) / reference
        continuum += amplitude * _component(
            x, params["edge_ADC"] * energy_ratio,
            params["sigma_ADC"] * np.sqrt(energy_ratio), gamma,
            params.get("integration_bin_width_ADC", 0.),
        )
    background = params["background_intercept"] + params["background_slope"] * (
        (x - params["background_origin_ADC"]) / params["background_scale_ADC"]
    )
    return (continuum + background, continuum, background) if components else continuum + background


def _edge_seeds(x, y, errors, expected):
    if expected is not None:
        value = float(expected)
        if not np.isfinite(value) or not x[0] < value < x[-1]:
            raise ValueError("Expected Compton edge must lie inside the fitted ADC range")
        return [value]
    positive = np.maximum(y, 0)
    if positive.sum() <= 0:
        raise ValueError("No positive continuum is available for Compton fitting")
    cumulative = np.cumsum(positive)
    support = x[min(np.searchsorted(cumulative, .998 * cumulative[-1]), len(x) - 1)]
    cutoff = max(x[0] + .1 * (support - x[0]), x[0] + 5 * np.median(np.diff(x)))
    seeds = []
    for width in (2., 4., 8.):
        smooth = gaussian_filter1d(y, width)
        derivative = -np.gradient(smooth, x)
        peaks, _ = find_peaks(derivative, prominence=max(float(derivative.max()) * .015, 0))
        for index in peaks:
            if not cutoff < x[index] < support or derivative[index] <= 0:
                continue
            half = max(3, int(2 * width))
            left = slice(max(index - half, 0), index)
            right = slice(index, min(index + half, len(x)))
            contrast = float(np.mean(y[left]) - np.mean(y[right]))
            uncertainty = float(np.sqrt(np.mean(errors[left]**2) + np.mean(errors[right]**2)))
            significance = contrast / max(uncertainty, np.finfo(float).eps)
            if significance > 1:
                seeds.append((significance * np.sqrt(max(x[index] - x[0], 0)), float(x[index])))
    selected = []
    for _, center in sorted(seeds, reverse=True):
        if all(abs(center - previous) > max(4 * np.median(np.diff(x)), .06 * center)
               for previous in selected):
            selected.append(center)
        if len(selected) == 6:
            break
    if not selected:
        raise ValueError("No statistically visible falling Compton edge was found")
    return selected


def fit_compton_edge(
    x, y, errors=None, *, gamma_energy_keV=661.657, window=None,
    expected_center=None, companion_energies_keV=None,
):
    """Fit a local edge in raw or background-subtracted histogram ordinates.

    Explicit windows are used unchanged. Without one, derivative proposals set
    candidate windows. Fit quality is advisory, including weak edge evidence,
    boundary contact and low R². Numerical/input failures raise ValueError.
    """
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    if x.ndim != 1 or y.shape != x.shape or len(x) < 12:
        raise ValueError("Compton fitting requires at least 12 aligned spectrum bins")
    if not np.isfinite(x).all() or not np.isfinite(y).all() or not (np.diff(x) > 0).all():
        raise ValueError("Compton ADC bins must be finite and increasing; counts must be finite")
    uncertainty = np.sqrt(np.maximum(np.abs(y), 1.)) if errors is None else np.asarray(errors, dtype=float)
    if uncertainty.shape != y.shape or not np.isfinite(uncertainty).all() or (uncertainty <= 0).any():
        raise ValueError("Compton uncertainties must be finite, positive and aligned with bins")
    source_energy = float(gamma_energy_keV)
    edge_energy = compton_edge_energy(source_energy)
    gammas = [source_energy] + [float(e) for e in (companion_energies_keV or [])
                               if not np.isclose(float(e), source_energy)]
    for energy in gammas:
        compton_edge_energy(energy)
    energy_ratios = np.array([compton_edge_energy(energy) / edge_energy for energy in gammas])
    width = float(np.median(np.diff(x)))
    if not np.allclose(np.diff(x), width, rtol=1e-5, atol=1e-8):
        raise ValueError("Compton fitting requires equally spaced histogram bins")
    if window is not None:
        lo, hi = map(float, window)
        if not np.isfinite([lo, hi]).all() or hi - lo < 11 * width:
            raise ValueError("Compton window must be finite and contain at least 12 bins")
        use = (x >= lo) & (x <= hi)
        seeds = _edge_seeds(x[use], y[use], uncertainty[use], expected_center) if use.sum() >= 12 else []
    else:
        proposals = _edge_seeds(x, y, uncertainty, expected_center)
        seeds = proposals
        if len(gammas) > 1 and expected_center is None:
            seeds = []
            for proposal in proposals:
                for ratio in energy_ratios:
                    center = float(proposal / ratio)
                    if x[0] < center < x[-1] and all(abs(center - old) > .06 * center for old in seeds):
                        seeds.append(center)
    attempts = []
    for seed in seeds:
        lo, hi = (map(float, window) if window is not None else
                  (max(float(x[0]), .58 * seed * energy_ratios.min()),
                   min(float(x[-1]), 1.35 * seed * energy_ratios.max())))
        mask = (x >= lo) & (x <= hi)
        xf, yf, ef = x[mask], y[mask], uncertainty[mask]
        if len(xf) < 12:
            continue
        height = max(float(np.ptp(yf)), float(np.max(np.abs(yf))), 1.)
        span, origin = hi - lo, (hi + lo) / 2
        amplitude = max(height * seed, 1.)
        minimum_sigma = max(.8 * width, .003 * seed)
        maximum_sigma = .4 * span
        edge_lo, edge_hi = lo + width, hi - width
        if minimum_sigma >= maximum_sigma:
            continue

        def parameters(values, origin=origin, span=span):
            return {"model": MODEL, "source_energy_keV": source_energy,
                    "gamma_energies_keV": gammas, "edge_ADC": float(values[0]),
                    "sigma_ADC": float(values[1]), "amplitudes": values[2:2 + len(gammas)].tolist(),
                    "background_intercept": float(values[-2]), "background_slope": float(values[-1]),
                    "background_origin_ADC": origin, "background_scale_ADC": span, "adc_zero": 0.,
                    "integration_bin_width_ADC": width}

        initial = [np.clip(seed, edge_lo + .01 * width, edge_hi - .01 * width),
                   np.clip(.07 * seed, minimum_sigma * 1.01, maximum_sigma * .99)]
        initial += [amplitude / len(gammas)] * len(gammas) + [float(np.median(yf[-max(3, len(yf)//8):])), 0.]
        lower = [edge_lo, minimum_sigma] + [0.] * len(gammas) + [-5 * height, -10 * height]
        upper = [edge_hi, maximum_sigma] + [amplitude * 100] * len(gammas) + [5 * height, 10 * height]
        result = least_squares(
            lambda values, xf=xf, yf=yf, ef=ef, parameters=parameters: (
                evaluate_compton(xf, parameters(values)) - yf
            ) / ef,
            np.clip(initial, np.array(lower) + 1e-10, np.array(upper) - 1e-10),
            bounds=(lower, upper), x_scale="jac", max_nfev=300,
        )
        if not result.success or not np.isfinite(result.x).all():
            continue
        best, continuum, background = evaluate_compton(xf, parameters(result.x), components=True)
        residual = yf - best
        chi2, ndf = float(np.sum((residual / ef)**2)), len(xf) - len(result.x)
        nuisance = np.column_stack([np.ones(len(xf)), (xf-origin)/span])
        null = nuisance @ np.linalg.lstsq(nuisance / ef[:, None], yf / ef, rcond=None)[0]
        evidence = float(np.sum(((yf-null)/ef)**2) - chi2 - (len(result.x)-2) * np.log(len(xf)))
        attempts.append((evidence, result, parameters(result.x), xf, yf, ef,
                         best, continuum, background, residual, chi2, ndf, lo, hi))
    if not attempts:
        raise ValueError("Compton fit could not converge in a window containing at least 12 bins")
    (evidence, result, params, xf, yf, ef, best, continuum, background,
     residual, chi2, ndf, lo, hi) = max(
         attempts,
         key=lambda attempt: (
             attempt[10] / max(attempt[11], 1) <= 3,
             attempt[0] / max(attempt[10] / max(attempt[11], 1), 1)**2,
         ),
     )
    inverse_jacobian = np.linalg.pinv(result.jac)
    covariance = inverse_jacobian @ inverse_jacobian.T
    stderr = np.sqrt(np.maximum(np.diag(covariance), 0))
    total_variation = float(np.sum((yf - yf.mean())**2))
    r_squared = 1 - float(np.sum(residual**2)) / total_variation if total_variation else 0.
    names = ["edge_ADC", "sigma_ADC"] + [f"amplitude_{energy:g}" for energy in gammas]
    names += ["background_intercept", "background_slope"]
    hits = [names[index] for index, active in enumerate(result.active_mask) if active]
    warnings = []
    if evidence < 10:
        warnings.append("Compton edge is weak relative to a smooth continuum (ΔBIC < 10)")
    if hits:
        warnings.append("Compton fit parameters reach bounds: " + ", ".join(hits))
    if r_squared < .9:
        warnings.append("Compton spectral fit R² < 0.9")
    if chi2 / max(ndf, 1) > 3:
        warnings.append("Compton residuals exceed counting uncertainty (reduced χ² > 3)")
    if params["amplitudes"][0] < 3 * stderr[2]:
        warnings.append("Selected gamma line contributes less than 3σ to the fitted continuum")
    return {
        "center": params["edge_ADC"], "center_err": float(stderr[0]),
        "sigma": params["sigma_ADC"], "sigma_err": float(stderr[1]),
        "amplitude": params["amplitudes"][0], "amplitude_err": float(stderr[2]),
        "height": float(np.max(continuum)), "fwhm": float(FWHM_PER_SIGMA * params["sigma_ADC"]),
        "rsquared": r_squared, "redchi": chi2 / max(ndf, 1), "ndf": ndf,
        "lo": lo, "hi": hi, "fit_mode": "compton_kn", "model": MODEL,
        "edge_energy_keV": edge_energy, "source_energy_keV": source_energy,
        "model_parameters": params, "parameter_names": names,
        "parameter_covariance": covariance.tolist(), "center_sigma_covariance": float(covariance[0, 1]),
        "x_fit": xf, "best_fit": best, "continuum_fit": continuum,
        "background_fit": background, "residual": residual,
        "fit_quality": {"accepted": not warnings, "status": "suspect" if warnings else "accepted",
                        "warnings": warnings, "boundary_hits": hits, "delta_bic_background": evidence},
        "peak_detection": {"algorithm": "compton-derivative-kn-v1", "model": MODEL,
                           "candidates": [{"center": seed} for seed in seeds],
                           "noise_boundary": None, "warnings": warnings},
    }
