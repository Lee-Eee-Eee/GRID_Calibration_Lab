"""Per-acquisition backgrounds and Compton identity through real EC processing."""

from dataclasses import replace

import numpy as np
import pandas as pd
import pytest

from calibration_lib.common.compton import compton_edge_energy, evaluate_compton
from calibration_lib.common.utils import read_json, read_parquet, read_parquet_metadata, write_json, write_parquet
from calibration_lib.config.payload_config import SourceSpec, get_payload_config
from calibration_lib.ec.processors.L1_processor import ECL1Processor
from calibration_lib.ec.processors.L2_processor import ECL2Processor
from calibration_lib.ec.processors.L3_processor import ECL3Processor


def configured_inputs(tmp_path):
    root = tmp_path / "products"
    directory = root / "10B/ec/L0/parquet"
    rng = np.random.default_rng(637)
    x = np.arange(1., 1000., 2.)
    parameters = {"source_energy_keV": 661.657, "gamma_energies_keV": [661.657],
                  "edge_ADC": 520., "sigma_ADC": 28., "amplitudes": [10000.],
                  "background_intercept": 0., "background_slope": 0.,
                  "background_origin_ADC": 520., "background_scale_ADC": 400.}
    probabilities = evaluate_compton(x, parameters)
    plastic = rng.choice(x, 30000, p=probabilities / probabilities.sum()) + rng.uniform(-1, 1, 30000)
    frames = []
    for channel in range(4):
        amplitudes = plastic if channel == 3 else rng.normal(520. + channel * 15, 18., 10000)
        frames.append(pd.DataFrame({"channel": channel, "amp": amplitudes,
                                    "temp": 25., "bias": 28.5, "utc": np.linspace(10., 47., len(amplitudes)),
                                    "crc_check": True}))
    source = pd.concat(frames, ignore_index=True)
    backgrounds = pd.concat([pd.DataFrame({"channel": channel, "amp": rng.uniform(0, 1000, 1000),
                                           "temp": 25., "bias": 28.5, "utc": np.linspace(0, 13, 1000),
                                           "crc_check": True}) for channel in range(4)], ignore_index=True)
    for stem, channels, minutes in (("src_Cs137_gagg", [0, 1, 2], 1.), ("src_Cs137_plastic", [3], 1.5)):
        acquisition = {"profile_sha256": "plastic-preset", "observation": {
            "kind": "source", "source": "Cs137", "channels": channels,
            "exposure_minutes": minutes, "exposure_minutes_by_channel": {str(ch): minutes for ch in channels}}}
        write_parquet(directory / f"{stem}.l0.parquet", source, schema_metadata={"acquisition": acquisition})
    for stem, minutes in (("src_bkg_gagg", 2.), ("src_bkg_plastic", 4.)):
        acquisition = {"profile_sha256": "plastic-preset", "observation": {
            "kind": "background", "exposure_minutes": minutes,
            "exposure_minutes_by_channel": {str(ch): minutes + .1 * ch for ch in range(4)}}}
        write_parquet(directory / f"{stem}.l0.parquet", backgrounds, schema_metadata={"acquisition": acquisition})
    cfg = replace(get_payload_config("14B"), source_specs=[SourceSpec("Cs137", "", "", 1., [661.657])])
    response = {"enabled": True, "source_backgrounds": {
        "src_Cs137_gagg": "src_bkg_gagg", "src_Cs137_plastic": "src_bkg_plastic"}}
    tb = tmp_path / "tb.json"
    write_json(tb, [{"G0": .001, "k": .0184, "V0": 24.11, "b": 54.31, "c": 23459.83}] * 4)
    return root, cfg, response, tb


def test_custom_acquisition_names_keep_their_channels_backgrounds_and_exposure(tmp_path):
    root, cfg, response, tb = configured_inputs(tmp_path)
    result = ECL1Processor("10B", root, response_config=response).process(cfg, tb)
    assert not result["errors"], result["errors"]
    assert result["n_processed"] == 4
    directory = root / "10B/ec/L1/parquet"
    for stem, channels, expected_background, minutes in (
        ("src_Cs137_gagg", [0, 1, 2], "src_bkg_gagg", 1.),
        ("src_Cs137_plastic", [3], "src_bkg_plastic", 1.5),
    ):
        path = directory / f"{stem}_corr.l1.parquet"
        assert sorted(read_parquet(path)["channel"].unique()) == channels
        metadata = read_parquet_metadata(path, "tb_correction")
        assert metadata["source_name"] == "Cs137"
        assert metadata["background_stem"] == expected_background
        assert metadata["exposure_minutes"] == minutes


def test_source_compton_fit_uses_mapped_background_and_replaces_its_gamma_identity(tmp_path, monkeypatch):
    root, cfg, response, tb = configured_inputs(tmp_path)
    correction = ECL1Processor("10B", root, response_config=response).process(cfg, tb)
    assert not correction["errors"], correction["errors"]
    processor = ECL2Processor("10B", root, response_config=response)
    monkeypatch.setattr(processor, "_load_source_windows", lambda: {})
    monkeypatch.setattr(processor, "_plot_energy_file", lambda *args: None)
    point_id = "10B:ec:src_Cs137:3:661.657"
    config = {"only_point": point_id, "ec_windows": {point_id: {"lo": 300., "hi": 740.}}, "bin_width": 4.}
    first = processor.process(root / "10B/ec/L1", config)
    assert not first["errors"], first["errors"]
    assert first["outputs"][0]["points_updated"] == [point_id]
    path = root / "10B/ec/L2/json/src_Cs137_fit_results.l2.json"
    records = read_json(path)
    assert len(records) == 1
    record = records[0]
    assert record["fit_mode"] == "compton_kn"
    assert record["E"] == pytest.approx(compton_edge_energy(661.657))
    assert record["gamma_energy_keV"] == 661.657
    assert record["center"] == pytest.approx(520., abs=8.)
    assert record["signal_file"] == "src_Cs137_plastic_corr.l1.parquet"
    assert record["background_file"] == "src_bkg_plastic_corr.l1.parquet"
    assert record["primary_exposure_s"] == 90.
    assert record["background_exposure_s"] == 258.
    assert record["normalization"] == "configured_role_exposure"
    config["ec_windows"][point_id] = {"lo": 310., "hi": 720.}
    second = processor.process(root / "10B/ec/L1", config)
    assert not second["errors"], second["errors"]
    assert second["outputs"][0]["points_updated"] == [point_id]
    assert len(read_json(path)) == 1


def test_ec_plastic_can_keep_adc_without_inventing_a_tb_channel(tmp_path):
    root, cfg, response, tb = configured_inputs(tmp_path)
    response["plastic_tb_correction"] = "uncorrected"
    write_json(tb, read_json(tb)[:3] + [None])
    result = ECL1Processor("10B", root, response_config=response).process(cfg, tb)
    assert not result["errors"] and result["uncorrected_channels"] == [3]
    path = root / "10B/ec/L1/parquet/src_Cs137_plastic_corr.l1.parquet"
    frame = read_parquet(path)
    np.testing.assert_array_equal(frame["amp_corr"], frame["amp"])
    metadata = read_parquet_metadata(path, "tb_correction")
    assert metadata["uncorrected_channels"] == [3]
    assert set(metadata["tb_params_used"]) == {"0", "1", "2"}


def test_explicit_role_exposures_do_not_follow_the_observed_utc_span(tmp_path):
    processor = ECL2Processor("10B", tmp_path, response_config={"enabled": True})
    frame = pd.DataFrame({"channel": 3, "amp_corr": [10., 10., 12., 12.], "utc": [0., 1., 2., 3.]})
    signal, background = frame.copy(), frame.copy()
    signal.attrs["exposure_seconds"] = 10.
    background.attrs["exposure_seconds"] = 20.
    spectrum = processor._prepare_spectrum(signal, background, 2.)
    assert spectrum["primary_exposure_s"] == 10.
    assert spectrum["background_exposure_s"] == 20.
    assert spectrum["spec"].sum() == pytest.approx(4 / (10 * 2))
    assert spectrum["bkg_spec"].sum() == pytest.approx(4 / (20 * 2))


def test_xray_uses_the_same_detector_in_another_illumination_slot(tmp_path):
    rng = np.random.default_rng(26)
    directory = tmp_path / "11B/ec/L1"
    for slot in (2, 3):
        frames = []
        for channel in range(4):
            amplitude = rng.uniform(100., 650., 500)
            if channel == slot:
                amplitude = np.r_[amplitude, rng.normal(470. + 45. * (slot - 2), 24., 6000)]
            frames.append(pd.DataFrame({"channel": channel, "amp_corr": amplitude,
                                        "utc": np.linspace(0., 60., len(amplitude)), "temp": 20. + channel}))
        write_parquet(directory / "parquet" / f"90keV_ch{slot}_corr.l1.parquet",
                      pd.concat(frames, ignore_index=True))
    processor = ECL2Processor("11B", tmp_path, response_config={"enabled": True, "plastic_tb_correction": "gain_surface"})
    result = processor.process(directory, {"only_energies": ["90keV"], "fit_channels": [2], "bin_width": 4.})

    assert not result["errors"], result["errors"]
    record, = read_json(tmp_path / "11B/ec/L2/json/90keV_fit_results.l2.json")
    assert record["signal_file"] == "90keV_ch2_corr.l1.parquet"
    assert record["background_file"] == "90keV_ch3_corr.l1.parquet"
    assert record["background_slot"] == 3
    assert record["background_channel"] == record["channel"] == 2
    assert record["temp"] == 22.
    assert record["center"] == pytest.approx(470., abs=2.)


def test_low_energy_resolved_plastic_photopeak_keeps_its_gamma_energy(tmp_path):
    rng = np.random.default_rng(17)
    signal = pd.DataFrame({"channel": 3, "amp_corr": rng.normal(50., 4., 5000),
                           "utc": np.linspace(0, 30, 5000)})
    background = pd.DataFrame({"channel": 3, "amp_corr": rng.uniform(0, 100, 500),
                               "utc": np.linspace(0, 60, 500)})
    processor = ECL2Processor("10B", tmp_path, response_config={"enabled": True})
    fit, _ = processor._fit_energy_spectrum(
        "src_Am241", signal, background, channel=3, background_channel=3,
        bin_width=1., forced_window=[30., 70.], forced_peak_energy=59.54,
        peak_config={"expected_center": 50., "infer_noise": False},
    )
    assert fit["fit_mode"] != "compton_kn"
    assert fit["E"] == 59.54
    assert fit["center"] == pytest.approx(50., abs=.5)


def test_calibrated_plastic_keeps_both_anchor_types_on_one_energy_curve(tmp_path):
    response = {"enabled": True, "plastic_tb_correction": "gain_surface"}
    processor = ECL3Processor("10B", tmp_path, response_config=response)
    directory = tmp_path / "10B/ec/L2"
    for label, energy, gamma, confirmed in (
        ("20keV", 20., None, True), ("40keV", 40., None, True), ("55keV", 55., None, True),
        ("65keV", 65., None, False),
        ("src_Cs137", compton_edge_energy(661.657), 661.657, False),
        ("src_Co60", compton_edge_energy(1332.492), 1332.492, False),
    ):
        row = {"E": energy, "center": 4 * energy + 3, "center_err": 1., "rsquared": .99, "sigma": 5.,
               "resolution": 8 + 10 / np.sqrt(energy), "resolution_err": .25, "source": "src" if gamma else "x"}
        records = [{**row, "channel": ch} for ch in range(4)]
        if gamma:
            records[3].update(fit_mode="compton_kn", feature="compton_edge", gamma_energy_keV=gamma)
        if confirmed:
            records[3]["deposition_anchor"] = True
        write_json(directory / "json" / f"{label}_fit_results.l2.json", records)

    result = processor.process(directory)

    assert not result["errors"], result["errors"]
    ch3 = result["calibration_params"]["3"]
    assert ch3["calibration_model"] == "deposited_energy"
    assert ch3["correction"] == "gain_surface"
    assert ch3["EC_low"] == ch3["EC_high"] == pytest.approx([0., .25, -.75])
    assert ch3["rsquared"] == pytest.approx(1.)
    assert [point["feature"] for point in ch3["calibration_points"]] == ["photopeak"] * 3 + ["compton_edge"] * 2
    assert ch3["calibration_points"][-1]["gamma_energy_keV"] == 1332.492
    assert ch3["calibration_points"][-1]["energy_keV"] == pytest.approx(compton_edge_energy(1332.492))
    assert result["calibration_params"]["2"]["n_points"] == 6


@pytest.mark.parametrize("automatic,different_windows", [(True, False), (False, False), (False, True)])
def test_cobalt_endpoints_share_one_fit_and_covariance_for_the_same_scope(tmp_path, monkeypatch, automatic, different_windows):
    root, cfg, response, tb = configured_inputs(tmp_path)
    correction = ECL1Processor("10B", root, response_config=response).process(cfg, tb)
    assert not correction["errors"]
    path = root / "10B/ec/L1/parquet/src_Cs137_plastic_corr.l1.parquet"
    rng = np.random.default_rng(845)
    x = np.arange(1., 1000., 2.)
    parameters = {"source_energy_keV": 1173.228, "gamma_energies_keV": [1173.228, 1332.492],
                  "edge_ADC": 520., "edge_ADCs": [520., 625.],
                  "sigma_ADC": 28., "amplitudes": [20000., 20000.],
                  "background_intercept": 0., "background_slope": 0.,
                  "background_origin_ADC": 520., "background_scale_ADC": 400.}
    probabilities = evaluate_compton(x, parameters)
    amplitudes = rng.choice(x, 50000, p=probabilities / probabilities.sum()) + rng.uniform(-1., 1., 50000)
    frame = pd.DataFrame({"channel": 3, "amp_corr": amplitudes, "crc_check": True,
                          "utc": np.linspace(0., 90., len(amplitudes)), "temp": 25., "bias": 28.5})
    metadata = read_parquet_metadata(path, "tb_correction")
    metadata.update(source_name="Co60", peak_energies_keV=[1173.228, 1332.492])
    write_parquet(path, frame, metadata=metadata, meta_key="tb_correction")
    processor = ECL2Processor("10B", root, response_config=response)
    monkeypatch.setattr(processor, "_load_source_windows", lambda: {})
    monkeypatch.setattr(processor, "_plot_energy_file", lambda *args: None)
    original_fit = processor._fit_energy_spectrum
    calls = []

    def count_fit(*args, **kwargs):
        calls.append(kwargs["forced_peak_energy"])
        return original_fit(*args, **kwargs)

    monkeypatch.setattr(processor, "_fit_energy_spectrum", count_fit)
    windows = {f"10B:ec:src_Co60:3:{energy:g}": {"lo": 300., "hi": 750.}
               for energy in (1173.228, 1332.492)}
    if different_windows:
        windows["10B:ec:src_Co60:3:1332.49"] = {"lo": 320., "hi": 780.}
    result = processor.process(root / "10B/ec/L1", {
        "only_energies": ["src_Co60"], "only_stems": ["src_Cs137_plastic", "src_bkg_plastic"],
        "fit_channels": [3], "automatic_window": automatic,
        "ec_windows": {} if automatic else windows,
        "peak_detection": {"expected_center": 520., "expected_energy_keV": 1173.228},
    })
    assert not result["errors"], result["errors"]
    records = sorted(read_json(root / "10B/ec/L2/json/src_Co60_fit_results.l2.json"), key=lambda record: record["E"])
    assert len(records) == 2
    assert len(calls) == (2 if different_windows else 1)
    if different_windows:
        assert records[0]["fit_group"] != records[1]["fit_group"]
        assert [(row["lo"], row["hi"]) for row in records] == [(300., 750.), (320., 780.)]
        return
    first, second = records
    ratio = compton_edge_energy(1332.492) / compton_edge_energy(1173.228)
    assert first["center"] == pytest.approx(520., abs=10.)
    assert second["center"] == pytest.approx(625., abs=12.)
    assert second["center"] > first["center"] * ratio + 5.
    assert second["sigma"] == pytest.approx(first["sigma"] * np.sqrt(ratio), rel=1e-12)
    assert first["fit_group"] == second["fit_group"]
    assert first["model_parameters"] == second["model_parameters"]
    joint = first["joint_fit"]
    assert joint == second["joint_fit"]
    assert not joint["shared_gain"] and joint["independent_endpoints"]
    covariance = np.asarray(joint["center_covariance_ADC2"])
    assert np.linalg.det(covariance) > 0
    assert joint["edge_centers_ADC"] == [first["center"], second["center"]]
    assert covariance[0, 0] == pytest.approx(first["center_err"]**2)
    assert covariance[1, 1] == pytest.approx(second["center_err"]**2)
    assert result["outputs"][0]["points_updated"] == ["10B:ec:src_Co60:3:1173.23", "10B:ec:src_Co60:3:1332.49"]
    if automatic:
        point = "10B:ec:src_Co60:3:1332.49"
        update = processor.process(root / "10B/ec/L1", {
            "only_point": point, "ec_windows": {point: {"lo": 310., "hi": 760.}},
            "peak_detection": {"expected_center": 520., "expected_energy_keV": 1173.228},
        })
        assert not update["errors"], update["errors"]
        assert update["outputs"][0]["points_updated"] == [point]
        saved = read_json(root / "10B/ec/L2/json/src_Co60_fit_results.l2.json")
        assert next(row for row in saved if row["gamma_energy_keV"] == 1173.228) == first
        revised = next(row for row in saved if row["gamma_energy_keV"] == 1332.492)
        assert (revised["lo"], revised["hi"]) == (310., 760.)
