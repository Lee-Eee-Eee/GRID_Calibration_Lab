import numpy as np
import pandas as pd
import pytest

from calibration_lib.common.utils import read_json, write_json, write_parquet
from calibration_lib.ec.processors.L2_processor import ECL2Processor
from calibration_lib.workbench.acquisition import default_profile, validate_profile


def test_reviewed_xray_guide_uses_same_detector_and_preserves_other_channel(tmp_path, monkeypatch):
    rng = np.random.default_rng(174)
    background = rng.uniform(30., 430., 10000)
    threshold = rng.normal(70., 7., 22000)
    signal = rng.normal(246., 17., 2000)
    l1 = tmp_path / "10B/ec/L1"
    for energy, peak in ((51, signal), (60, np.empty(0))):
        for slot, amplitude in ((0, background), (3, np.r_[background, threshold, peak])):
            def frame(channel, values):
                return pd.DataFrame({"channel": channel, "amp": values / 1.03, "amp_corr": values,
                                     "utc": np.linspace(0., 90., len(values)), "crc_check": True})

            write_parquet(l1 / "parquet" / f"{energy}keV_ch{slot}_corr.l1.parquet",
                          pd.concat([frame(0, threshold), frame(3, amplitude)], ignore_index=True))
    guide = {"center": 240., "sigma": 17., "window": [180., 300.]}
    response = {"enabled": True, "channels": [3], "plastic_tb_correction": "gain_surface",
                "xray_peak_guides_raw_adc": {"51": guide, "60": guide}}
    processor = ECL2Processor("10B", tmp_path, response_config=response)
    monkeypatch.setattr(processor, "_plot_energy_file", lambda *_: None)
    l2 = tmp_path / "10B/ec/L2/json"
    previous_channel = {"channel": 0, "E": 51., "center": 448., "status": "reviewed"}
    write_json(l2 / "51keV_fit_results.l2.json", [previous_channel])

    result = processor.process(l1, {"fit_channels": [3], "bin_width": 4.})
    assert not result["errors"], result["errors"]
    rows = read_json(l2 / "51keV_fit_results.l2.json")
    assert rows[0] == previous_channel
    fitted = rows[1]
    assert fitted["signal_file"] == "51keV_ch3_corr.l1.parquet"
    assert fitted["background_file"] == "51keV_ch0_corr.l1.parquet"
    assert fitted["background_channel"] == fitted["channel"] == 3
    assert fitted["signal_sha256"] and fitted["background_sha256"]
    assert fitted["center"] == pytest.approx(246., abs=2.)
    assert fitted["lo"] == pytest.approx(180. * 1.03)
    assert fitted["deposition_anchor"] is True
    assert fitted["window_source"] == "reviewed_xray_guide"
    unmatched = read_json(l2 / "60keV_fit_results.l2.json")[0]
    assert unmatched.get("deposition_anchor") is not True
    assert unmatched["fit_quality"]["suspect"]

    point_id = "10B:ec:51keV:3:51"
    result = processor.process(l1, {"only_point": point_id, "bin_width": 4.,
                                    "ec_windows": {point_id: {"lo": 191., "hi": 303.}}})
    assert not result["errors"], result["errors"]
    rows = read_json(l2 / "51keV_fit_results.l2.json")
    assert rows[0] == previous_channel
    assert (rows[1]["lo"], rows[1]["hi"], rows[1]["window_source"]) == (191., 303., "manual")


def test_acquisition_validates_reviewed_guide_location_and_window():
    profile = default_profile("11B")
    config = {"enabled": True, "xray_peak_guides_raw_adc": {
        "65.0": {"center": 349., "sigma": 41., "window": [204., 494.]}}}
    profile.setdefault("fitting", {})["plastic_compton"] = config
    validated = validate_profile(profile)["fitting"]["plastic_compton"]
    assert "65" in validated["xray_peak_guides_raw_adc"]
    config["xray_peak_guides_raw_adc"]["65.0"]["window"] = [370., 494.]
    with pytest.raises(ValueError, match="X 射线参考峰位"):
        validate_profile(profile)
