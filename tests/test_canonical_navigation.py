"""Canonical layer names do not opt a staged detector into native processing."""

import copy
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from calibration_lib.common.utils import write_json, write_parquet
from calibration_lib.workbench.acquisition import default_profile
from calibration_lib.workbench.acquisition_store import freeze_profile, prepare_profile
from calibration_lib.workbench.ec_interactive import ECInspector
from calibration_lib.workbench.service import Workbench, _navigation_contract


def adapter(payload, response=None, analysis_contract=None):
    return SimpleNamespace(acquisition={"analysis_contract": analysis_contract},
                           response_config=lambda: response or {}, detector_payload=lambda output: payload)


@pytest.mark.parametrize("payload", ["10B", "11B"])
def test_reviewed_staged_models_share_navigation_without_native_algorithm(payload):
    staged = adapter(payload, {"enabled": True, "plastic_tb_correction": "gain_surface"})
    assert _navigation_contract(staged, "renamed-output") == "cali_proc@0.5"
    assert staged.acquisition["analysis_contract"] is None


@pytest.mark.parametrize("physical,response", [
    ("10B", {"enabled": False, "plastic_tb_correction": "gain_surface"}),
    ("11B", {"enabled": True, "plastic_tb_correction": "uncorrected"}),
    ("14B", {"enabled": True, "plastic_tb_correction": "gain_surface"}),
])
def test_navigation_requires_the_reviewed_detector_response(physical, response):
    assert _navigation_contract(adapter(physical, response), "10B") is None


def test_native_navigation_remains_enabled_without_plastic_configuration():
    assert _navigation_contract(adapter("14B", analysis_contract="cali_proc@0.5"), "14B") == "cali_proc@0.5"


def seed(tmp_path, payload="10B"):
    history = tmp_path / "historical" / payload
    frame = pd.DataFrame({"channel": np.repeat(np.arange(4), 24),
                          "amp": np.tile(np.linspace(1900, 2500, 24), 4), "crc_check": True})
    write_parquet(history / "tb/L0/parquet/case.l0.parquet", frame,
                  metadata={"temp": [25.] * 4, "bias": [28.5] * 4}, meta_key="hk_data")
    write_json(history / "tb/L1/json/case_fit_results.l1.json", [
        {"channel": ch, "center": 2200., "sigma": 85., "amplitude": 1000.,
         "window_lo": 1900., "window_hi": 2500., "fit_mode": "gaus", "rsquared": .99}
        for ch in range(4)])
    return history


@pytest.mark.parametrize("payload", ["10B", "11B"])
def test_navigation_view_and_job_alias_keep_actual_profile_and_input(tmp_path, monkeypatch, payload):
    history = seed(tmp_path, payload)
    source_bytes = (history / "tb/L0/parquet/case.l0.parquet").read_bytes()
    service = Workbench(tmp_path)
    try:
        dataset = service.scan_datasets(product_dir=str(history))["datasets"][0]
        run = service.create(payload, dataset_id=dataset["id"])
        state = service.read(run["id"])
        profile = default_profile("10B")
        profile["fitting"]["plastic_compton"] = {
            "enabled": True, "plastic_tb_correction": "gain_surface", "crystal_ec_fit": "piecewise_odr"}
        state["acquisition"] = freeze_profile(service.root(run["id"]), prepare_profile(tmp_path, profile), 1)
        service.save(state)
        viewed = service.view(run["id"])
        assert viewed["analysis_contract"] is None
        assert viewed["navigation_contract"] == "cali_proc@0.5"
        assert viewed["contract_stages"]["EC_corr"]["processor_operation"] == "EC_L1"
        assert viewed["contract_stages"]["EC_L1"]["processor_operation"] == "EC_L2"
        assert viewed["contract_stages"]["EC_L2"]["processor_operation"] == "EC_L3"
        assert "同系数" not in " ".join(viewed["scientific_notes"])
        calls = []
        monkeypatch.setattr(service.executor, "submit", lambda *args: calls.append(args))
        job = service.submit(run["id"], {"contract_layer": "TB_L1", "representative": False,
                                         "stems": ["case"], "fit_channels": [0]})
        assert job["layer"] == "TB_L1" and job["config"]["fit_channels"] == [0]
        job_adapter = service.adapter_for(service.read(run["id"]))
        assert job_adapter.acquisition.get("analysis_contract") is None
        assert job_adapter.detector_payload(payload) == payload
        assert (history / "tb/L0/parquet/case.l0.parquet").read_bytes() == source_bytes
        item = next(row for row in service.bootstrap()["runs"] if row["id"] == run["id"])
        assert item["source"]["product_dir"] == str(history)
        assert item["products_dir"].endswith(str(service.root(run["id"]) / "products" / payload))
    finally:
        service.close()


def test_piecewise_draft_points_exclude_the_transition_and_manual_masks(tmp_path, monkeypatch):
    history = seed(tmp_path)
    service = Workbench(tmp_path)
    try:
        dataset = service.scan_datasets(product_dir=str(history))["datasets"][0]
        run = service.create("10B", dataset_id=dataset["id"])
        state = service.read(run["id"])
        state["config"]["ec_excluded"] = ["masked"]
        service.save(state)
        result = {"params": {"calibration_model": "piecewise_odr"}, "energy_split": 49.,
                  "energy_split_high": 55., "points": [
                      {"id": key, "E": energy, "quality_pass": True, "used": used}
                      for key, energy, used in (("low", 48., True), ("transition", 52., False),
                                                ("high", 55., True), ("masked", 80., True))]}
        monkeypatch.setattr(ECInspector, "overview", lambda *args, **kwargs: copy.deepcopy(result))
        result = service.ec_overview(run["id"], 0, "EC_L3")
        points = {point["id"]: point for point in result["points"]}
        assert points["low"]["draft_used"] and points["high"]["draft_used"]
        assert not points["transition"]["draft_used"]
        assert not points["masked"]["draft_used"] and not points["masked"]["used"]
        assert points["masked"]["actual_used"] is True
    finally:
        service.close()
