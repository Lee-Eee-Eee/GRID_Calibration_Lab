"""Acquisition manifests for the 10B and 11B plastic scintillators."""

from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

from .acquisition import default_profile, discover

SOURCE_LINES = {
    "Cs137": [661.657],
    "Na22": [511.0, 1274.537],
    "Co60": [1173.228, 1332.492],
    "Am241": [59.5409],
}

# ADC guides measured in the indexed 10B/11B campaign, before TB correction.
_TB_REFERENCE = {
    "10B": ("138_observe_20C_285", (1000., 2300.), 2309.8679149782447, "equal_relative_gain"),
    "11B": ("022_Cs_20_28.5_observe", (1800., 3200.), 3982.184321249175, "minimax_relative"),
}
_XRAY_ANCHORS = {
    "10B": {"20": 78., "25": 98., "30": 126., "35": 142., "40": 166., "45": 190.},
    "11B": {"20": 94., "25": 126., "30": 150., "35": 174., "40": 210., "45": 238.,
            "47": 254., "49": 258., "50": 274., "51": 270., "55": 286.},
}

# Center, width and window in uncorrected ADC. Reviewed against independent
# X-ray energies and CH3 spectra from the three non-illuminating slots.
_XRAY_PEAK_GUIDES = {
    "10B": {
        "15": (53., 18.2, 43.3, 120.9),
        "47": (200., 29., 103., 297.),
        "49": (208., 29., 111., 305.),
        "50": (214., 30., 113., 315.),
        "51": (217., 30., 112., 322.),
        "53": (227., 31., 122., 332.),
        "55.1": (236., 31.5, 125., 353.),
        "60": (259., 33., 143., 375.),
    },
    "11B": {
        "20": (96., 22., 85., 162.),
        "25": (125., 26., 112., 207.),
        "53": (283., 37., 156., 410.),
        "60": (320., 40., 181., 459.),
        "65": (349., 41., 204., 494.),
    },
}


def _waveform_endpoints(path: Path) -> dict[str, float]:
    """Read channel clock endpoints from 560-byte waveform packets.

    This indexes preliminary acquisition duration without loading waveforms.
    Complete clock and CRC checks belong to the recorded acquisition audit.
    """
    packet_bytes, sample_bytes = 560, 560 * 8192
    size = path.stat().st_size
    if size < packet_bytes or size % packet_bytes:
        raise ValueError(f"Waveform file is not an aligned 560-byte packet stream: {path}")
    with path.open("rb") as stream:
        first = stream.read(sample_bytes)
        stream.seek(max(0, size - sample_bytes))
        last = stream.read()

    def clocks(block):
        values = {channel: [] for channel in range(4)}
        for start in range(0, len(block), packet_bytes):
            packet = block[start:start + packet_bytes]
            if (packet[:4] != b"\x2e\x2e\x33\xff"
                    or packet[556:560] != b"\x22\xee\xff\x33"
                    or int.from_bytes(packet[26:28], "big") != 256):
                raise ValueError(f"Unexpected waveform geometry in {path}")
            channel = int.from_bytes(packet[20:22], "big")
            if channel not in values:
                raise ValueError(f"Unexpected physical channel in {path}: {channel}")
            values[channel].append(int.from_bytes(packet[540:548], "big"))
        return values

    left, right = clocks(first), clocks(last)
    result = {}
    for channel in range(4):
        if left[channel] and right[channel]:
            duration = (max(right[channel]) - min(left[channel])) / 6e9
            if duration <= 0:
                raise ValueError(f"Nonpositive acquisition clock span for {path}, CH{channel}")
            result[str(channel)] = duration
    return result


def _source_row(root, relative, source, acquisition_id, channels, background, *, minutes=None):
    event = root / relative
    hk_name = event.name.removesuffix("_observe.dat") + ".hk"
    if event.parent.name == "src_data":
        hk_name = event.name.replace("_observe_", "_hk_")
    hk = event.with_name(hk_name)
    if not hk.is_file():
        raise ValueError(f"Missing source HK for {event.name}: {hk}")
    exposures = _waveform_endpoints(event)
    reference_channel = str(channels[0])
    if reference_channel not in exposures:
        raise ValueError(f"Missing clock endpoints for {event.name}, CH{channels[0]}")
    stem = f"src_{source}_{acquisition_id}"
    row = {
        "kind": "background" if source == "bkg" else "source",
        "event": event.relative_to(root).as_posix(),
        "hk": hk.relative_to(root).as_posix(),
        "stem": stem,
        "acquisition_id": acquisition_id,
        "source": source,
        "channels": list(channels),
        "exposure_minutes": exposures[reference_channel],
        "exposure_minutes_by_channel": exposures,
        "exposure_basis": "SCI 100 MHz counter endpoints; see acquisition clock audit",
    }
    if source != "bkg":
        row["peak_energies_keV"] = list(SOURCE_LINES[source])
        row["background_stem"] = background
        row["source_background_stem"] = background
    if minutes is not None:
        row["nominal_exposure_minutes"] = minutes
    return row


def _ten_b(root):
    preview = discover(root, default_profile("10B"))
    if preview["errors"]:
        raise ValueError(f"10B file pairing failed: {preview['errors']}")
    rows = [dict(row) for row in preview["rows"] if row["kind"] in ("tb", "xray")]
    for row in rows:
        for role in ("event", "hk"):
            row[role] = Path(row[role]).relative_to(root).as_posix()
    for source, number, background, minutes, background_minutes in (
        ("Cs137", "073", "075", 60, 30),
        ("Co60", "077", "078", 60, 30),
        ("Na22", "085", "086", 6, 6),
        ("Am241", "089", "090", 15, 7.5),
    ):
        background_stem = f"src_bkg_{source}_{background}"
        row = _source_row(root, f"src_data/{number}_observe_{source}.dat", source,
                          number, range(4), background_stem, minutes=minutes)
        bkg = _source_row(root, f"src_data/{background}_observe_{source}_bkg.dat", "bkg",
                          f"{source}_{background}", range(4), None, minutes=background_minutes)
        rows.extend((row, bkg))
    return rows


def _eleven_b(root, shared):
    rows = []
    for meta_path in sorted((shared / "tb/L0").glob("*/meta.json")):
        metadata = json.loads(meta_path.read_text(encoding="utf-8"))
        source = metadata["source"]["path"].removeprefix("raw_data/")
        event = root / source
        hk = event.with_name(Path(metadata["hk_source"]["path"]).name)
        if not event.is_file() or not hk.is_file():
            raise ValueError(f"11B confirmed TB event/HK is missing: {event}, {hk}")
        rows.append({"kind": "tb", "event": event.relative_to(root).as_posix(),
                     "hk": hk.relative_to(root).as_posix(), "stem": event.stem,
                     "index_basis": str(meta_path)})
    if not rows:
        raise ValueError(f"11B confirmed TB index is empty: {shared / 'tb/L0'}")
    pattern = re.compile(r"^\d+_observe_(\d+(?:\.\d+)?)_ch([0-3])\.dat$")
    for event in sorted((root / "GRID-11B_x_data").glob("*.dat")):
        match = pattern.fullmatch(event.name)
        if match is None:
            continue
        hk = event.with_name(event.name.replace("_observe_", "_hk_"))
        if not hk.is_file():
            raise ValueError(f"11B X-ray HK is missing: {hk}")
        rows.append({"kind": "xray", "event": event.relative_to(root).as_posix(),
                     "hk": hk.relative_to(root).as_posix(), "energy_keV": float(match[1]),
                     "channel": int(match[2])})
    directory = "src/能量道址实验——1.19/能量道址数据_1.19"
    bkg = _source_row(root, f"{directory}/062_bendi_observe.dat", "bkg", "0119_062",
                      range(4), None)
    rows.append(bkg)
    for source, number, filename, channels in (
        ("Cs137", "063", "063_Cs_ch012_observe.dat", [0, 1, 2]),
        ("Cs137", "064", "064_Cs_ch3_observe.dat", [3]),
        ("Na22", "067", "067_Na22_observe.dat", [0, 1, 2]),
        ("Na22", "068", "068_Na22_ch3_observe.dat", [3]),
        ("Co60", "069", "069_Co60_observe.dat", [0, 1, 2]),
        ("Co60", "070", "070_Co60_ch3_observe.dat", [3]),
        ("Am241", "071", "071_Am241_observe.dat", [0, 1, 2]),
        ("Am241", "072", "072_Am241_ch3_observe.dat", [3]),
    ):
        rows.append(_source_row(root, f"{directory}/{filename}", source, f"0119_{number}",
                                channels, bkg["stem"]))
    return rows


def build_plastic_profile(payload: str, raw_root: Path, *, shared_root: Path | None = None,
                          full_ec: bool = False):
    """Build a manifest with acquisition identities and per-source backgrounds."""
    if payload not in ("10B", "11B"):
        raise ValueError("Plastic preset requires 10B or 11B")
    selected_root = Path(raw_root).absolute()
    root = selected_root.resolve()
    profile = default_profile("10B")
    if payload == "11B":
        shared = Path(shared_root) if shared_root is not None else selected_root.parents[2] / "11B"
        xml = root / "src/能量道址实验——1.19/python_Grid11B/grid_packet.xml"
        profile["xml"] = {role: {"source_path": str(xml), "text": xml.read_text(encoding="utf-8")}
                          for role in ("event", "hk")}
        profile["parser"]["transform"].update(temp_mode="affine", bias_mode="grid11_current_drop")
        rows = _eleven_b(root, shared)
    else:
        rows = _ten_b(root)
    profile["discovery"].update(mode="manifest", manifest=rows)
    profile["discovery"]["sources"] = [
        {"name": name, "aliases": [name.lower()], "energies_keV": lines}
        for name, lines in SOURCE_LINES.items()
    ]
    source_backgrounds = {row["stem"]: row["background_stem"] for row in rows if row["kind"] == "source"}
    profile["fitting"]["plastic_compton"] = {
        "enabled": True, "channels": [3],
        "layers": ["EC_L2", "EC_L3"],
        "plastic_tb_correction": "uncorrected",
        "compton_min_gamma_keV": 200.,
        "source_backgrounds": source_backgrounds,
    }
    if full_ec:
        stem, window, peer, objective = _TB_REFERENCE[payload]
        if not any(row["kind"] == "tb" and row["stem"] == stem for row in rows):
            raise ValueError(f"{payload} full EC preset requires the reviewed TB reference {stem}")
        profile["fitting"]["plastic_tb_gain"] = {
            "method": "spectral_alignment", "reference_stem": stem, "reference_window": list(window),
            "peer_reference_adc": peer, "objective": objective,
        }
        profile["fitting"]["plastic_compton"].update(
            plastic_tb_correction="gain_surface", xray_anchor_raw_adc=dict(_XRAY_ANCHORS[payload]),
            xray_peak_guides_raw_adc={energy: {"center": center, "sigma": sigma, "window": [lo, hi]}
                                       for energy, (center, sigma, lo, hi) in _XRAY_PEAK_GUIDES[payload].items()},
            crystal_ec_fit="piecewise_odr",
        )
    profile["reading_basis"] = {
        "payload": payload,
        "waveform_bytes": 560,
        "hk_bytes": 106 if payload == "10B" else 139,
        "physical_channels": [0, 1, 2, 3],
        "waveform_samples": 256,
        "amplitude": "data_max - data_base/4",
        "temperature": "signed(raw/256) degC" if payload == "10B" else "raw/100 - 273.15 degC",
        "bias": "grid10_current_drop" if payload == "10B" else "grid11_current_drop",
        "source_backgrounds": source_backgrounds,
    }
    xml = profile["xml"]["event"]
    xml_text = xml["text"] or Path(xml["source_path"]).read_text(encoding="utf-8")
    audit = {"payload": payload, "raw_root": str(root), "counts": {
        kind: sum(row["kind"] == kind for row in rows) for kind in ("tb", "xray", "source", "background")},
        "xml_sha256": hashlib.sha256(xml_text.encode()).hexdigest(),
        "source_backgrounds": source_backgrounds, "manifest": rows}
    return profile, audit
