import json

import numpy as np
import pytest

from calibration_lib.common.tb_gain import evaluate_spectral_gain, fit_gain_surface, fit_spectral_gain, make_reference
from calibration_lib.ec.processors.L1_processor import ECL1Processor


def test_template_fit_uses_the_measured_ch3_scale_and_reopens_its_curve():
    rng = np.random.default_rng(92)
    reference_events = np.r_[rng.normal(1200., 100., 16000), rng.normal(1520., 75., 8000)]
    reference = make_reference(reference_events, (975., 1730.), bin_width=12.)
    fit = fit_spectral_gain(reference_events * 1.18, reference, 1.05, window=(1050., 2150.))

    assert fit["scale"] == pytest.approx(1.18, abs=.008)
    assert fit["center"] == pytest.approx(1.18 * reference["anchor_adc"], abs=12.)
    assert fit["reference_sha256"] == reference["sha256"]
    restored = json.loads(json.dumps(fit["model_parameters"]))
    np.testing.assert_allclose(evaluate_spectral_gain(fit["x"], restored), fit["best_fit"])


def test_template_surface_serializes_to_the_regular_ec_correction_equation(tmp_path):
    temp, bias = (axis.ravel() for axis in np.meshgrid([-20., 0., 20., 40.], [26.5, 27.5, 28.5, 29.5]))
    coefficients = {"G0": .002, "k": .018, "V0": 23.8, "b": 50., "c": 23500.}
    evaluator = ECL1Processor("10B", tmp_path)._gain_temp_bias_model
    gain = evaluator(temp, bias, coefficients)
    rows = [{"file": f"measurement-{i}", "temp": t, "bias": v, "gain": g, "gain_err": 1., "channel": 3}
            for i, (t, v, g) in enumerate(zip(temp, bias, gain, strict=True))]
    result = fit_gain_surface(rows, leave_one_out=True)

    np.testing.assert_allclose(evaluator(temp, bias, result), gain, rtol=1e-6)
    assert result["max_abs_percent"] < 1e-4
    assert result["loo_max_abs_percent"] < 1e-4
    assert len(result["loo_points"]) == len(rows)
