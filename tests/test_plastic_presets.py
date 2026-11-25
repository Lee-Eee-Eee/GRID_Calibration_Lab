"""Plastic manifests keep physical channels, source identity and clock exposure."""

import json

import pytest
from calibration_lib.workbench.plastic_presets import SOURCE_LINES, build_plastic_profile


def waveform(path):
    path.parent.mkdir(parents=True, exist_ok=True)
    packets = []
    for seconds in (10, 130):
        for channel in range(4):
            packet = bytearray(560)
            packet[:4] = b"\x2e\x2e\x33\xff"
            packet[20:22] = channel.to_bytes(2, "big")
            packet[26:28] = (256).to_bytes(2, "big")
            packet[540:548] = (seconds * 100000000).to_bytes(8, "big")
            packet[556:560] = b"\x22\xee\xff\x33"
            packets.append(packet)
    path.write_bytes(b"".join(packets))


def pair(event, hk_name):
    waveform(event)
    event.with_name(hk_name).write_bytes(b"HK input")


def test_10b_manifest_limits_compton_to_ec_and_preserves_source_background_identities(tmp_path):
    (tmp_path / "x_data").mkdir()
    pair(tmp_path / "tb_data/094_observe_50C_290.dat", "094_hk_50C_290.dat")
    for source, source_number, background_number in (
        ("Cs137", "073", "075"), ("Co60", "077", "078"),
        ("Na22", "085", "086"), ("Am241", "089", "090"),
    ):
        pair(tmp_path / f"src_data/{source_number}_observe_{source}.dat",
             f"{source_number}_hk_{source}.dat")
        pair(tmp_path / f"src_data/{background_number}_observe_{source}_bkg.dat",
             f"{background_number}_hk_{source}_bkg.dat")
    profile, audit = build_plastic_profile("10B", tmp_path)
    assert audit["counts"] == {"tb": 1, "xray": 0, "source": 4, "background": 4}
    assert profile["reading_basis"]["hk_bytes"] == 106
    assert profile["fitting"]["plastic_compton"]["layers"] == ["EC_L2", "EC_L3"]
    rows = profile["discovery"]["manifest"]
    tb = next(row for row in rows if row["kind"] == "tb")
    assert "source" not in tb and "peak_energies_keV" not in tb
    source = next(row for row in rows if row.get("stem") == "src_Cs137_073")
    assert source["background_stem"] == "src_bkg_Cs137_075"
    assert source["peak_energies_keV"] == SOURCE_LINES["Cs137"]
    assert source["nominal_exposure_minutes"] == 60
    assert source["exposure_minutes"] == 2
    assert source["exposure_minutes_by_channel"] == {str(channel): 2. for channel in range(4)}
    with pytest.raises(ValueError, match="138_observe_20C_285"):
        build_plastic_profile("10B", tmp_path, full_ec=True)
    pair(tmp_path / "tb_data/138_observe_20C_285.dat", "138_hk_20C_285.dat")
    configured, _ = build_plastic_profile("10B", tmp_path, full_ec=True)
    assert configured["fitting"]["plastic_tb_gain"]["reference_stem"] == "138_observe_20C_285"
    assert configured["fitting"]["plastic_compton"]["plastic_tb_correction"] == "gain_surface"
    assert configured["fitting"]["plastic_compton"]["xray_anchor_raw_adc"]["20"] == 78.


def test_11b_profile_uses_confirmed_tb_index_and_dedicated_source_channels(tmp_path):
    root = tmp_path / "raw"
    shared = tmp_path / "shared/11B"
    pair(root / "tempbias/run/44_40_28.3_Cs_observe.dat", "44_40_28.3_Cs.hk")
    metadata = shared / "tb/L0/44_40_28.3_Cs_observe.dat/meta.json"
    metadata.parent.mkdir(parents=True)
    metadata.write_text(json.dumps({
        "source": {"path": "raw_data/tempbias/run/44_40_28.3_Cs_observe.dat"},
        "hk_source": {"path": "44_40_28.3_Cs.hk"},
    }))
    directory = root / "src/能量道址实验——1.19/能量道址数据_1.19"
    for name in ("062_bendi", "063_Cs_ch012", "064_Cs_ch3", "067_Na22", "068_Na22_ch3",
                 "069_Co60", "070_Co60_ch3", "071_Am241", "072_Am241_ch3"):
        pair(directory / f"{name}_observe.dat", f"{name}.hk")
    protocol = root / "src/能量道址实验——1.19/python_Grid11B/grid_packet.xml"
    protocol.parent.mkdir(parents=True)
    protocol.write_text('<grid><hk_grid1x_packet packet_len="139"/></grid>')
    profile, audit = build_plastic_profile("11B", root, shared_root=shared)
    assert audit["counts"] == {"tb": 1, "xray": 0, "source": 8, "background": 1}
    assert profile["reading_basis"]["hk_bytes"] == 139
    assert "tb_source" not in profile["reading_basis"]
    assert profile["parser"]["transform"]["bias_mode"] == "grid11_current_drop"
    sources = {row["stem"]: row for row in profile["discovery"]["manifest"] if row["kind"] == "source"}
    assert sources["src_Cs137_0119_063"]["channels"] == [0, 1, 2]
    assert sources["src_Cs137_0119_064"]["channels"] == [3]
    assert sources["src_Cs137_0119_064"]["background_stem"] == "src_bkg_0119_062"
    assert sources["src_Cs137_0119_063"]["event"] != sources["src_Cs137_0119_064"]["event"]


def test_plastic_preset_rejects_an_unpaired_confirmed_tb_input(tmp_path):
    metadata = tmp_path / "shared/tb/L0/missing/meta.json"
    metadata.parent.mkdir(parents=True)
    metadata.write_text(json.dumps({"source": {"path": "raw_data/missing.dat"},
                                    "hk_source": {"path": "missing.hk"}}))
    root = tmp_path / "raw"
    protocol = root / "src/能量道址实验——1.19/python_Grid11B/grid_packet.xml"
    protocol.parent.mkdir(parents=True)
    protocol.write_text("<grid/>")
    with pytest.raises(ValueError, match="confirmed TB event/HK is missing"):
        build_plastic_profile("11B", root, shared_root=tmp_path / "shared")
