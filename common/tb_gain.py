"""Empirical spectral-template gain for repeated TB irradiation conditions.

The fitted feature is a scale relative to a saved reference spectrum. Its ADC
anchor defines a reproducible coordinate without assigning a photon energy or
an interaction model to the structure. A local baseline and slope account for
changes in the smooth continuum between repeated measurements.
"""

from __future__ import annotations

import hashlib

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import least_squares, minimize

MODEL = "empirical_spectral_gain"


def make_reference(
    energy, ref_window=(1000., 2300.), *, bin_width=6., adc_max=14000.,
    smooth_sigma_bins=1.8, anchor_adc=None,
):
    """Freeze the observed reference histogram and local feature window."""
    samples = np.asarray(energy, dtype=float)
    samples = samples[np.isfinite(samples)]
    lo, hi = map(float, ref_window)
    width, upper = float(bin_width), float(adc_max)
    if (not np.isfinite([lo, hi, width, upper, smooth_sigma_bins]).all()
            or width <= 0 or not 0 <= lo < hi <= upper or hi - lo < 8 * width
            or smooth_sigma_bins < 0):
        raise ValueError("Invalid spectral reference range, bin width or smoothing")
    edges = np.arange(0., upper + width, width)
    counts = np.histogram(samples, edges)[0]
    mids = (edges[:-1] + edges[1:]) / 2
    if counts.sum() < 100 or counts[(mids >= lo) & (mids <= hi)].sum() < 50:
        raise ValueError("The spectral reference contains too few events in its feature window")
    smoothed = (gaussian_filter1d(counts.astype(float), smooth_sigma_bins)
                if smooth_sigma_bins > 0 else counts.astype(float))
    anchor = float(anchor_adc) if anchor_adc is not None else (lo + hi) / 2
    if not lo < anchor < hi:
        raise ValueError("Reference anchor must lie inside the feature window")
    identity = hashlib.sha256()
    identity.update(counts.astype("<i8").tobytes())
    identity.update(np.asarray([lo, hi, width, upper, smooth_sigma_bins, anchor], dtype="<f8").tobytes())
    return {"model": MODEL, "sha256": identity.hexdigest(), "x": mids.tolist(),
            "counts": counts.tolist(), "smoothed": smoothed.tolist(),
            "bin_width": width, "adc_max": upper, "smooth_sigma_bins": float(smooth_sigma_bins),
            "window": [lo, hi], "anchor_adc": anchor, "events": int(len(samples)),
            "feature_kind": "relative spectral template; no assigned deposited energy"}


def evaluate_spectral_gain(x, model_parameters, *, components=False):
    """Reconstruct the saved template and smooth baseline in counts/bin."""
    params = model_parameters
    reference = params["reference"]
    x = np.asarray(x, dtype=float)
    gain = float(params["scale"])
    template = float(params["normalization"]) * np.interp(
        x / gain, reference["x"], reference["smoothed"], left=0., right=0.,
    ) / gain
    background = params["background_intercept"] + params["background_slope"] * (
        (x - params["background_origin_adc"]) / params["background_scale_adc"]
    )
    return (template + background, template, background) if components else template + background


def fit_spectral_gain(energy, reference, expected_scale, *, window=None):
    """Estimate a CH3 gain independently inside a reference-scaled local window.

    ``expected_scale`` seeds the local search. It is neither an observed CH3
    gain nor an additional fit constraint. The gain may range from 0.55 to 1.6
    times that seed. The search uses 0.8, 1.0 and 1.2 times the seed as starts.
    """
    samples = np.asarray(energy, dtype=float)
    samples = samples[np.isfinite(samples)]
    guess = float(expected_scale)
    if not np.isfinite(guess) or guess <= 0:
        raise ValueError("Template expected_scale must be finite and positive")
    width, upper = float(reference["bin_width"]), float(reference["adc_max"])
    edges = np.arange(0., upper + width, width)
    histogram = np.histogram(samples, edges)[0].astype(float)
    mids = (edges[:-1] + edges[1:]) / 2
    lo, hi = map(float, window if window is not None else np.asarray(reference["window"]) * guess)
    if not np.isfinite([lo, hi]).all() or hi - lo < 8 * width:
        raise ValueError("Template window must contain at least eight histogram bins")
    use = (mids >= lo) & (mids <= hi)
    x, observed = mids[use], histogram[use]
    if len(x) < 8 or observed.sum() < 50:
        raise ValueError("Too few CH3 events to identify the spectral-template scale")
    errors = np.sqrt(np.maximum(observed, 1.))
    origin, span = (lo + hi) / 2, hi - lo

    def parameters(values):
        return {"model": MODEL, "reference": reference, "scale": float(np.exp(values[0])),
                "normalization": float(np.exp(values[1])),
                "background_intercept": float(values[2]), "background_slope": float(values[3]),
                "background_origin_adc": origin, "background_scale_adc": span}

    def residual(values):
        return (evaluate_spectral_gain(x, parameters(values)) - observed) / errors

    lower = [np.log(guess * .55), -5., -100., -100.]
    upper_bounds = [np.log(guess * 1.6), 5., 100., 100.]
    fits = []
    for factor in (.8, 1., 1.2):
        initial = [np.log(guess * factor), np.log(len(samples) / reference["events"]), 0., 0.]
        fit = least_squares(residual, initial, bounds=(lower, upper_bounds), max_nfev=150)
        if fit.success and np.isfinite(fit.x).all():
            fits.append(fit)
    if not fits:
        raise ValueError("No spectral-template gain fit converged")
    fit = min(fits, key=lambda result: np.sum(result.fun**2))
    params = parameters(fit.x)
    best, template, baseline = evaluate_spectral_gain(x, params, components=True)
    residual_y = observed - best
    ndf = len(x) - 4
    chi2 = float(np.sum((residual_y / errors)**2))
    inverse = np.linalg.pinv(fit.jac)
    covariance = inverse @ inverse.T
    scale = params["scale"]
    scale_error = float(scale * np.sqrt(max(covariance[0, 0], 0.)))
    anchor = float(reference["anchor_adc"])
    variation = float(np.sum((observed - observed.mean())**2))
    r_squared = 1 - float(np.sum(residual_y**2)) / variation if variation > 0 else 0.
    names = ["log_scale", "log_normalization", "background_intercept", "background_slope"]
    hits = [names[index] for index, value in enumerate(fit.active_mask) if value]
    warnings = []
    if hits:
        warnings.append("Template fit parameters reach bounds: " + ", ".join(hits))
    if chi2 / ndf > 3:
        warnings.append("Reference spectral shape differs beyond counting uncertainty (reduced χ² > 3)")
    if scale_error / scale > .04:
        warnings.append("Template gain statistical uncertainty exceeds 4%")
    return {"model": MODEL, "fit_mode": "template_gain", "center": anchor * scale,
            "center_err": anchor * scale_error, "scale": scale, "scale_err": scale_error,
            "reference_sha256": reference["sha256"], "anchor_adc": anchor,
            "expected_scale": guess, "lo": lo, "hi": hi, "x": x, "x_fit": x,
            "y": observed, "observed": observed, "errors": errors,
            "mids": mids, "hist": histogram, "best_fit": best, "template_fit": template,
            "background_fit": baseline, "residual": residual_y,
            "rsquared": r_squared, "redchi": chi2 / ndf, "ndf": ndf,
            "model_parameters": params, "parameter_names": names,
            "parameter_covariance": covariance.tolist(), "warnings": warnings,
            "fit_quality": {"accepted": not warnings, "status": "suspect" if warnings else "accepted",
                            "warnings": warnings, "boundary_hits": hits,
                            "reference_uncertainty": "finite reference spectrum contributes a shared uncertainty"}}


def fit_gain_surface(fit_data, *, anchor_adc=None, leave_one_out=True, objective="equal_relative_gain"):
    """Fit the existing five-parameter TB response with equal relative weights.

    Relative residuals give each measured operating condition the same weight
    in correction accuracy. Parameter covariance uses the observed relative
    scatter. The original statistical χ² is reported separately whenever each
    feature supplies a positive gain error. Leave-one-out points are refitted.
    """
    if len(fit_data) < 8:
        raise ValueError("TB template surface requires at least eight operating conditions")
    if objective not in ("equal_relative_gain", "minimax_relative"):
        raise ValueError("Unknown TB template surface objective")
    temperatures = np.array([row["temp"] for row in fit_data], dtype=float)
    biases = np.array([row["bias"] for row in fit_data], dtype=float)
    gains = np.array([row["gain"] for row in fit_data], dtype=float)
    errors = np.array([row.get("gain_err", 0.) for row in fit_data], dtype=float)
    if not np.isfinite([temperatures, biases, gains]).all() or (gains <= 0).any():
        raise ValueError("TB conditions and feature coordinates must be finite, with positive gains")
    anchor = float(anchor_adc) if anchor_adc is not None else float(np.median(gains))
    if not np.isfinite(anchor) or anchor <= 0:
        raise ValueError("TB template anchor must be finite and positive")
    observed = gains / anchor

    def prediction(values):
        a, k, voltage, linear, quadratic = values
        return np.exp(a) * (biases - k * temperatures - voltage)**2 * (
            1 + linear * temperatures + quadratic * temperatures**2
        )

    lower = [-10., .001, 22., -.03, -.001]
    upper = [5., .05, 26., .03, -1e-9]

    def fit_subset(indices, initial):
        def residual(values):
            return prediction(values)[indices] / observed[indices] - 1

        result = least_squares(
            residual,
            initial, bounds=(lower, upper), max_nfev=3000, x_scale="jac",
        )
        if not result.success or not np.isfinite(result.x).all():
            raise ValueError("The relative-gain TB surface did not converge")
        if objective == "minimax_relative":
            scales = np.array([1., 100., 1., 100., 10000.])
            start = np.r_[result.x * scales, np.max(np.abs(result.fun)) + 1e-8]

            def constraints(values):
                deviation = residual(values[:5] / scales)
                return np.r_[values[5] - deviation, values[5] + deviation,
                             prediction(values[:5] / scales)[indices]]

            minimized = minimize(
                lambda values: values[5], start, method="SLSQP",
                bounds=[*zip(np.array(lower) * scales, np.array(upper) * scales, strict=True), (0., 1.)],
                constraints={"type": "ineq", "fun": constraints},
                options={"maxiter": 500, "ftol": 1e-11},
            )
            violation = float(np.min(constraints(minimized.x)))
            if not minimized.success or violation < -1e-7 or not np.isfinite(minimized.x).all():
                raise ValueError(f"TB minimax surface did not converge: {minimized.message}; constraint={violation:g}")
            result.x = minimized.x[:5] / scales
            # Re-evaluate the relative-residual Jacobian at the minimax solution
            # to propagate the same empirical-scatter covariance convention.
            evaluated = least_squares(residual, result.x, bounds=(lower, upper), max_nfev=1)
            result.jac, result.fun = evaluated.jac, residual(result.x)
        return result

    all_indices = np.arange(len(fit_data))
    result = fit_subset(all_indices, [-2.3, .02, 24., -.001, -.00004])
    relative = prediction(result.x) / observed - 1
    predicted_adc = prediction(result.x) * anchor
    if (predicted_adc <= 0).any():
        raise ValueError("The fitted TB response is nonpositive within measured operating conditions")
    dof = len(fit_data) - 5
    inverse = np.linalg.pinv(result.jac)
    covariance = inverse @ inverse.T * float(np.sum(relative**2) / dof)
    a, k, voltage, linear, quadratic = result.x
    gain_zero = -anchor * np.exp(a) * quadratic
    b, c = -linear / quadratic, -1 / quadratic
    transform = np.zeros((5, 5))
    transform[0, 0], transform[0, 4] = gain_zero, -anchor * np.exp(a)
    transform[1, 1] = transform[2, 2] = 1.
    transform[3, 3], transform[3, 4] = -1 / quadratic, linear / quadratic**2
    transform[4, 4] = 1 / quadratic**2
    parameter_covariance = transform @ covariance @ transform.T
    names = ["G0", "k", "V0", "b", "c"]
    values = [gain_zero, k, voltage, b, c]
    output = {name: float(value) for name, value in zip(names, values, strict=True)}
    output.update({name + "_err": float(np.sqrt(max(parameter_covariance[index, index], 0.)))
                   for index, name in enumerate(names)})
    statistical = bool(np.isfinite(errors).all() and (errors > 0).all())
    chi2 = float(np.sum(((predicted_adc - gains) / errors)**2)) if statistical else None
    loo_points = []
    if leave_one_out:
        for index, row in enumerate(fit_data):
            trained = np.delete(all_indices, index)
            held_out = fit_subset(trained, result.x)
            residual = 100 * (prediction(held_out.x)[index] / observed[index] - 1)
            loo_points.append({"file": row.get("file", str(index)), "channel": row.get("channel", 3),
                               "temp": float(temperatures[index]), "bias": float(biases[index]),
                               "residual_percent": float(residual)})
    loo = np.array([row["residual_percent"] for row in loo_points])
    warnings = []
    if quadratic >= -1e-8:
        warnings.append("Thermal curvature is at its near-zero bound; individual G0, b and c are weakly identifiable")
    output.update(
        chi2=chi2, chi2_reduced=chi2 / dof if statistical else None,
        rmse=float(np.sqrt(np.mean((predicted_adc - gains)**2))),
        mape_percent=float(np.mean(np.abs(relative)) * 100), n_points=len(fit_data),
        rms_percent=float(np.sqrt(np.mean(relative**2)) * 100),
        max_abs_percent=float(np.max(np.abs(relative)) * 100),
        objective=objective, objective_sum_squares=float(np.sum(relative**2)),
        anchor_adc=anchor, parameter_names=names, parameter_covariance=parameter_covariance.tolist(),
        covariance_basis="observed relative gain residual scatter; shared reference uncertainty excluded",
        normalized_parameter_names=["log_scale", "k", "V0", "linear_T", "quadratic_T"],
        normalized_parameters=result.x.tolist(), normalized_covariance=covariance.tolist(),
        relative_residual_percent=(100 * relative).tolist(),
        loo_max_abs_percent=float(np.max(np.abs(loo))) if len(loo) else None,
        loo_rms_percent=float(np.sqrt(np.mean(loo**2))) if len(loo) else None,
        loo_points=loo_points,
        warnings=warnings,
    )
    return output
