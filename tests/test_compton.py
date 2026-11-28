"""Physics and numerical regression for the plastic scintillator response."""

import json

import numpy as np
import pytest
from calibration_lib.common.compton import (
    compton_edge_energy,
    evaluate_compton,
    fit_compton_edge,
    klein_nishina_recoil,
)


def parameters(energy=661.657, *, companions=()):
    return {"source_energy_keV": energy, "gamma_energies_keV": [energy, *companions],
            "edge_ADC": 900., "sigma_ADC": 50., "amplitudes": [2e6] * (len(companions) + 1),
            "background_intercept": 10., "background_slope": -3.,
            "background_origin_ADC": 850., "background_scale_ADC": 700.}


def test_compton_kinematics_and_recoil_support():
    assert compton_edge_energy(661.657) == pytest.approx(477.334, abs=.01)
    endpoint = compton_edge_energy(511.)
    assert endpoint == pytest.approx(340.667, abs=.001)
    assert np.all(klein_nishina_recoil([0, endpoint / 2, endpoint], 511.) > 0)
    assert np.array_equal(klein_nishina_recoil([-1, endpoint + 1], 511.), [0, 0])
    with pytest.raises(ValueError):
        compton_edge_energy(-1)


@pytest.mark.parametrize("width", [2., 8.])
def test_known_broadened_edge_recovered_with_counting_uncertainty(width):
    x = np.arange(width / 2, 1500., width)
    params = parameters()
    params["amplitudes"] = [params["amplitudes"][0] * width]
    params["background_intercept"] *= width
    params["background_slope"] *= width
    expected = evaluate_compton(x, params)
    observed = np.random.default_rng(801).poisson(expected)
    fit = fit_compton_edge(x, observed, gamma_energy_keV=661.657,
                          window=[550., 1250.], expected_center=880.)
    assert fit["center"] == pytest.approx(900., abs=2.)
    assert fit["sigma"] == pytest.approx(50., abs=2.)
    assert fit["center_err"] > 0
    assert fit["rsquared"] > .99
    assert fit["fit_quality"]["delta_bic_background"] > 10
    saved = json.loads(json.dumps(fit["model_parameters"]))
    np.testing.assert_allclose(evaluate_compton(fit["x_fit"], saved), fit["best_fit"])


def test_background_subtracted_density_and_count_ordinates_have_same_edge():
    x = np.arange(1., 1500., 4.)
    params = parameters()
    density = evaluate_compton(x, params)
    density_error = np.sqrt(np.maximum(density * 4 + 20, 1)) / 4
    fit_density = fit_compton_edge(x, density, density_error,
                                  window=[550., 1250.], expected_center=880.)
    fit_counts = fit_compton_edge(x, density * 4, density_error * 4,
                                 window=[550., 1250.], expected_center=880.)
    assert fit_density["center"] == pytest.approx(fit_counts["center"], abs=1e-5)
    assert fit_density["sigma"] == pytest.approx(fit_counts["sigma"], abs=1e-5)
    assert fit_density["center_err"] == pytest.approx(fit_counts["center_err"], rel=1e-4)


def test_automatic_derivative_window_finds_the_edge():
    x = np.arange(2., 1500., 4.)
    y = np.random.default_rng(22).poisson(evaluate_compton(x, parameters()))
    fit = fit_compton_edge(x, y)
    assert fit["center"] == pytest.approx(900., abs=4.)
    assert fit["lo"] < 900 < fit["hi"]


def test_cobalt_edges_share_gain_and_have_saved_covariance():
    x = np.arange(2., 1600., 4.)
    params = parameters(1173.228, companions=(1332.492,))
    y = np.random.default_rng(13).poisson(evaluate_compton(x, params))
    fit = fit_compton_edge(x, y, gamma_energy_keV=1173.228,
                          companion_energies_keV=[1332.492],
                          window=[550., 1400.], expected_center=900.)
    assert fit["center"] == pytest.approx(900., abs=4.)
    assert fit["sigma"] == pytest.approx(50., abs=4.)
    assert np.shape(fit["parameter_covariance"]) == (6, 6)
    assert fit["model_parameters"]["gamma_energies_keV"] == [1173.228, 1332.492]


@pytest.mark.parametrize("gammas", [(511., 1274.537), (1274.537, 511.)])
def test_independent_doublet_reconstructs_both_ordered_edges(gammas):
    x = np.arange(4., 6500., 8.)
    low_high_edges = {511.: 1500., 1274.537: 4840.}
    edges = [low_high_edges[gamma] for gamma in gammas]
    sigma = {511.: 125., 1274.537: 125. * np.sqrt(compton_edge_energy(1274.537) / compton_edge_energy(511.))}
    norm = {511.: 6e5, 1274.537: 3e5}
    params = parameters(gammas[0], companions=gammas[1:])
    params.update(edge_ADC=edges[0], edge_ADCs=edges, sigma_ADC=sigma[gammas[0]],
                  amplitudes=[norm[g] for g in gammas], integration_bin_width_ADC=8.)
    observed = evaluate_compton(x, params)
    fit = fit_compton_edge(x, observed, np.sqrt(np.maximum(observed, 1.)), gamma_energy_keV=gammas[0],
                          companion_energies_keV=gammas[1:], window=[720., 6200.],
                          expected_center=edges[0] * .97, independent_endpoints=True)
    saved = json.loads(json.dumps(fit["model_parameters"]))
    assert saved["edge_ADCs"] == pytest.approx(edges, abs=1.)
    assert np.linalg.det(fit["edge_covariance_ADC2"]) > 0
    np.testing.assert_allclose(evaluate_compton(fit["x_fit"], saved), fit["best_fit"])


def test_automatic_sodium_fit_keeps_the_selected_high_gamma_identity():
    x = np.arange(4., 6500., 8.)
    params = parameters(1274.537, companions=(511.,))
    params.update(edge_ADC=4500., sigma_ADC=220., amplitudes=[2e5, 1e6],
                  background_intercept=2., background_slope=-1.,
                  background_origin_ADC=3000., background_scale_ADC=6000.,
                  integration_bin_width_ADC=8.)
    observed = np.random.default_rng(30).poisson(evaluate_compton(x, params))
    fit = fit_compton_edge(x, observed, gamma_energy_keV=1274.537,
                          companion_energies_keV=[511.])
    assert fit["source_energy_keV"] == 1274.537
    assert fit["center"] == pytest.approx(4500., abs=30.)
    assert fit["lo"] < 4500 * compton_edge_energy(511.) / compton_edge_energy(1274.537)
    assert fit["hi"] > 4500


@pytest.mark.parametrize("case", ["flat", "negative", "too_few", "bad_error", "bad_window", "unequal_bins"])
def test_unavailable_edge_or_invalid_input_has_an_explicit_reason(case):
    x = np.arange(100., dtype=float)
    y = np.ones(100)
    options = {}
    if case == "negative":
        y[:] = -1
    elif case == "too_few":
        x, y = x[:8], y[:8]
    elif case == "bad_error":
        options["errors"] = np.zeros(100)
    elif case == "bad_window":
        options["window"] = [20, 25]
    elif case == "unequal_bins":
        x[50:] += .5
    with pytest.raises(ValueError):
        fit_compton_edge(x, y, **options)
