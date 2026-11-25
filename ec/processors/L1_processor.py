"""能量标定(EC)处理 - L1层处理器。"""

import hashlib
import re
from collections.abc import Iterable
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from ...common.spectral_models import compton_enabled, unsupported_spectral_model
from ...common.utils import (
    DataLayout,
    get_timestamp,
    read_json,
    read_parquet,
    read_parquet_metadata,
    validated_events,
    write_json,
    write_parquet,
)
from ...config.payload_config import PayloadConfig


class ECL1Processor:
    """EC L1层处理器 - 温偏矫正。"""

    REF_TEMP = 25.0
    REF_BIAS = 28.5

    def __init__(self, payload_name: str, product_root: Path, *, response_payload: str | None = None, response_config: dict | None = None,
                 analysis_contract: str | None = None, analysis_config: dict | None = None,
                 processing_profile_sha256: str | None = None):
        self.payload_name = payload_name
        self.response_payload = response_payload or payload_name
        self.response_config = response_config or {}
        self.processing_profile_sha256 = processing_profile_sha256
        self.uncorrected_channels = (
            (3,) if compton_enabled(self.response_payload, 3, self.response_config)
            and self.response_config.get("plastic_tb_correction") == "uncorrected" else ()
        )
        self.layout = DataLayout(product_root, payload_name)
        self.analysis_contract = analysis_contract
        bundle = analysis_config or {}
        self.analysis_config = bundle.get("ec_l1", bundle)
        reference = self.analysis_config.get("shared", {}).get("ref", {})
        self.REF_TEMP = float(reference.get("temp_C", self.REF_TEMP))
        self.REF_BIAS = float(reference.get("bias_V", self.REF_BIAS))

    def process(
        self,
        config: PayloadConfig,
        tb_l2_json_path: Path,
        only_stems: Iterable[str] | None = None,
    ) -> dict[str, Any]:
        results: dict[str, Any] = {
            "payload": self.payload_name,
            "layer": "EC_L1",
            "timestamp": get_timestamp(),
            "tb_corrfile": str(tb_l2_json_path.name),
            "n_processed": 0,
            "outputs": [],
            "errors": [],
            "skipped_channels": [
                {"channel": ch, "reason": reason}
                for ch in range(4)
                if (reason := unsupported_spectral_model(self.response_payload, ch, self.response_config))
            ],
        }

        tb_params = self._load_tb_params(tb_l2_json_path)
        tb_params_used = {
            str(ch): {
                "G0": float(p["G0"]),
                "k": float(p["k"]),
                "V0": float(p["V0"]),
                "b": float(p["b"]),
                "c": float(p["c"]),
            }
            for ch, p in tb_params.items()
        }
        binding = {
            "tb_model": str(Path(tb_l2_json_path).resolve()),
            "tb_model_sha256": hashlib.sha256(Path(tb_l2_json_path).read_bytes()).hexdigest(),
            "channel_models": tb_params_used,
            "ref_temp_C": self.REF_TEMP, "ref_bias_V": self.REF_BIAS,
            "mode": "role_mean_constant" if self.analysis_contract else "legacy_event_conditions",
            "mapping": "constant" if self.analysis_contract else "legacy",
            "analysis_contract": self.analysis_contract,
        }
        if self.uncorrected_channels:
            binding["uncorrected_channels"] = list(self.uncorrected_channels)
            results["uncorrected_channels"] = list(self.uncorrected_channels)

        parquet_dir = self.layout.get_ec_l0_dir() / "parquet"
        if not parquet_dir.exists():
            raise ValueError(f"L0 parquet directory not found: {parquet_dir}")

        src_re = re.compile(r"^src_(?P<name>.+)_(?P<min>\d+(?:\.\d+)?)m\.l0\.parquet$")
        bkg_re = re.compile(r"^src_bkg_(?P<min>\d+(?:\.\d+)?)m\.l0\.parquet$")

        source_spec_map: dict[str, list[Any]] = {}
        configured_sources = self.response_config.get("enabled") is True
        source_backgrounds = self.response_config.get("source_backgrounds", {}) if configured_sources else {}
        selected = set(only_stems) if only_stems is not None else None
        for spec in config.source_specs:
            source_spec_map.setdefault(spec.name, []).append(spec)

        def is_background(path):
            return bool(bkg_re.fullmatch(path.name)) or bool((self.analysis_contract or configured_sources) and path.name.startswith("src_bkg_"))
        choices = []
        needs_background = selected is None or any(stem.startswith("src_") for stem in selected)
        if needs_background:
            candidates = [pf for pf in sorted(parquet_dir.glob("src_bkg_*.l0.parquet")) if is_background(pf)]
            explicit = [pf for pf in candidates if selected is not None and pf.name.removesuffix(".l0.parquet") in selected]
            if configured_sources:
                required = {background for source, background in source_backgrounds.items()
                            if selected is None or source in selected}
                choices = [pf for pf in candidates if pf.name.removesuffix(".l0.parquet") in required or pf in explicit]
            else:
                configured = ([] if self.analysis_contract else [pf for pf in candidates
                              if f"{float(bkg_re.fullmatch(pf.name).group('min')):g}" == f"{float(config.bkg_exposure_minutes):g}"])
                choices = explicit or configured or candidates
            if len(choices) > 1 and not configured_sources:
                raise ValueError("Multiple EC backgrounds found; select one background exposure before correction")

        corrected_backgrounds = set()
        for bkg_path in choices:
            bkg_stem = bkg_path.name.removesuffix(".l0.parquet")
            try:
                df_bkg, input_quality = validated_events(self._read_input(bkg_path))
                df_bkg = self._with_conditions(df_bkg, bkg_path)
                bkg_df_corrected = self._apply_correction(df_bkg, tb_params)
                acquisition = self._l0_acquisition(bkg_path)
                match = bkg_re.fullmatch(bkg_path.name)
                duration = float(match.group("min")) if match and not self.analysis_contract else None
                if duration is not None and f"{duration:g}" == f"{float(config.bkg_exposure_minutes):g}":
                    duration = config.bkg_exposure_minutes
                duration = acquisition.get("observation", {}).get("exposure_minutes", duration)
                bkg_out_path = self.layout.get_ec_l1_parquet(f"{bkg_stem}_corr.l1.parquet")
                write_parquet(bkg_out_path, bkg_df_corrected,
                              metadata={"tb_corrfile": str(tb_l2_json_path.name),
                                        **binding,
                                        "tb_params_used": tb_params_used,
                                        "exposure_minutes": duration,
                                        "conditions": df_bkg.attrs.get("native_conditions"),
                                        "acquisition": acquisition},
                              meta_key="tb_correction", schema_metadata={"acquisition": acquisition,
                                                                          "input_quality": input_quality})
                results["outputs"].append({"stem": bkg_stem, "data_type": "source_bkg",
                                           "n_pulses": int(len(bkg_df_corrected)),
                                           "input_quality": input_quality,
                                           "parquet": bkg_out_path.name, "acquisition": acquisition})
                results["n_processed"] += 1
                corrected_backgrounds.add(bkg_stem)
                print(f"EC L1: bkg {bkg_stem}_corr ({len(bkg_df_corrected)} pulses)")
            except Exception as exc:
                results["errors"].append({"file": str(bkg_path), "error": str(exc)})
                print(f"Error: bkg {bkg_stem} - {exc}")

        for parquet_file in sorted(parquet_dir.glob("*.l0.parquet")):
            if is_background(parquet_file):
                continue
            stem = parquet_file.stem.replace(".l0", "")
            if selected is not None and stem not in selected:
                continue

            src_match = src_re.match(parquet_file.name)
            observation = read_parquet_metadata(parquet_file, "acquisition").get("observation", {})
            native_source = observation.get("source_name", observation.get("source")) if self.analysis_contract or configured_sources else None
            if src_match or native_source:
                source_name = native_source or src_match.group("name")
                source_candidates = source_spec_map.get(source_name, [])
                spec = (source_candidates[0] if self.analysis_contract and len(source_candidates) == 1 else
                        next((candidate for candidate in source_candidates
                             if candidate.exposure_minutes is not None
                             and (observation.get("exposure_minutes") if configured_sources else src_match and src_match.group("min")) is not None
                             and f"{float(candidate.exposure_minutes):g}" == f"{float(observation['exposure_minutes'] if configured_sources else src_match.group('min')):g}"), None))
                if spec is None and len(source_candidates) == 1:
                    spec = source_candidates[0]
                if spec is None:
                    results["errors"].append({"file": parquet_file.name, "error": f"Unknown source {source_name}; configure its peak energies before correction"})
                    print(f"Error: unknown source {source_name}, configure its peak energies")
                    continue
                data_type = "source"
            else:
                if parquet_file.name.startswith("src_"):
                    results["errors"].append({"file": parquet_file.name, "error": "Invalid canonical source filename"})
                    continue
                data_type = "xray"
                spec = None

            try:
                df_l0, input_quality = validated_events(self._read_input(parquet_file))
                source_background = source_backgrounds.get(stem) if configured_sources and spec is not None else None
                if configured_sources and spec is not None:
                    if source_background not in corrected_backgrounds:
                        raise ValueError(f"Source {stem} requires its mapped background {source_background}")
                    channels = observation.get("channels")
                    if channels is not None:
                        df_l0 = df_l0[df_l0["channel"].isin(channels)].copy()
                df_l0 = self._with_conditions(df_l0, parquet_file)
                df_l1 = self._apply_correction(df_l0, tb_params)
                acquisition = self._l0_acquisition(parquet_file)

                file_metadata = {
                    **binding,
                    "tb_corrfile": str(tb_l2_json_path.name),
                    "tb_params_used": tb_params_used,
                    "acquisition": acquisition,
                    "input_quality": input_quality,
                    "conditions": df_l0.attrs.get("native_conditions"),
                }
                if spec is not None:
                    file_metadata["source_name"] = spec.name
                    file_metadata["peak_energies_keV"] = list(spec.peak_energies_keV)
                    if configured_sources:
                        file_metadata["background_stem"] = source_background
                    duration = float(src_match.group("min")) if src_match and not self.analysis_contract else None
                    if duration is not None and f"{duration:g}" == f"{float(spec.exposure_minutes):g}":
                        duration = spec.exposure_minutes
                    file_metadata["exposure_minutes"] = acquisition.get("observation", {}).get("exposure_minutes", duration)
                elif acquisition.get("observation", {}).get("energy_keV") is not None:
                    file_metadata["energy_keV"] = float(acquisition["observation"]["energy_keV"])

                parquet_out = self.layout.get_ec_l1_parquet(f"{stem}_corr.l1.parquet")
                write_parquet(parquet_out, df_l1, metadata=file_metadata, meta_key="tb_correction",
                              schema_metadata={"acquisition": acquisition, "input_quality": input_quality})

                results["outputs"].append({
                    "stem": stem,
                    "data_type": data_type,
                    "n_pulses": int(len(df_l1)),
                    "parquet": parquet_out.name,
                    "acquisition": acquisition,
                    "input_quality": input_quality,
                })
                results["n_processed"] += 1
                print(f"EC L1: {stem} ({len(df_l1)} pulses, type={data_type})")
            except Exception as exc:
                results["errors"].append({"file": parquet_file.name, "error": str(exc)})
                print(f"Error: {parquet_file.name} - {exc}")

        write_json(self.layout.get_ec_l1_json("L1_manifest.json"), results)
        return results

    def _read_input(self, path):
        if self.analysis_contract:
            from ...common.native_time import read_analysis_events
            return read_analysis_events(path)
        return read_parquet(path)

    def _with_conditions(self, frame, path):
        if not self.analysis_contract:
            return frame
        from ...common.native_time import apply_conditions
        native = read_parquet_metadata(path, "native")
        if not native:
            native = read_parquet_metadata(path, "acquisition").get("native", {})
        acquisition = read_parquet_metadata(path, "acquisition")
        observation = acquisition.get("observation", {})
        source = observation.get("source_name", observation.get("source"))
        kind = "source" if source else "xray"
        key = source if kind == "source" else f"{float(observation.get('energy_keV') or 0):g}"
        entry = self.analysis_config.get(kind, {}).get(key, {})
        target = float(entry.get("selection", {}).get("hk_bias", observation.get("bias") or self.REF_BIAS))
        if path.name.startswith("src_bkg_"):
            targets = {float(value["background_selection"]["hk_bias"])
                       for family in ("source", "xray") for value in self.analysis_config.get(family, {}).values()
                       if value.get("background_selection", {}).get("hk_bias") is not None}
            if len(targets) > 1:
                raise ValueError("Shared background has conflicting HK selections; configure a distinct background analysis")
            target = next(iter(targets), observation.get("bias") or self.REF_BIAS)
        shared = self.analysis_config.get("shared", {})
        tolerance = float(shared.get("conditions", shared.get("selection", {})).get("tolerance_V", .3))
        frame, conditions = apply_conditions(frame, native, target_bias=target, tolerance=tolerance)
        frame.attrs["native_conditions"] = conditions
        return frame

    def _l0_acquisition(self, path: Path) -> dict[str, Any]:
        """Keep the exact decoder revision and L0 input behind corrected data."""
        digest = hashlib.sha256()
        with path.open("rb") as handle:
            for chunk in iter(lambda: handle.read(1024 * 1024), b""):
                digest.update(chunk)
        return {
            **read_parquet_metadata(path, "acquisition"),
            "l0_file": path.name, "l0_sha256": digest.hexdigest(),
            **({"processing_profile_sha256": self.processing_profile_sha256} if self.processing_profile_sha256 else {}),
        }

    def _load_tb_params(self, tb_l2_json_path: Path) -> dict[int, dict[str, float]]:
        raw = read_json(tb_l2_json_path)
        if isinstance(raw, dict):
            rows = raw.get("fit_params", raw)
        else:
            rows = raw
        if not isinstance(rows, list):
            raise ValueError(f"Invalid TB L2 json format: {tb_l2_json_path}")

        out: dict[int, dict[str, float]] = {}
        required = set(range(4)) - set(self.uncorrected_channels)
        required = {ch for ch in required if not unsupported_spectral_model(self.response_payload, ch, self.response_config)}
        for i, row in enumerate(rows):
            if not isinstance(row, dict):
                continue
            ch = int(row["channel"]) if "channel" in row else i
            if ch not in required:
                continue
            G0 = float(row.get("G0", 0.0))
            if G0 == 0.0:
                continue
            out[ch] = {
                "G0": G0,
                "V0": float(row["V0"]),
                "k": float(row.get("k", 0.0215)),
                "b": float(row["b"]),
                "c": float(row["c"]),
            }
        if set(out) != required:
            raise ValueError(f"Incomplete TB parameters in {tb_l2_json_path}")
        return out

    def _gain_temp_bias_model(
        self,
        temp: np.ndarray,
        bias: np.ndarray,
        params: dict[str, float],
    ) -> np.ndarray:
        k = params["k"]
        return (
            params["G0"]
            * (bias - k * temp - params["V0"]) ** 2
            * (-(temp**2) + params["b"] * temp + params["c"])
        )

    def _apply_correction(self, df: pd.DataFrame, tb_params: dict[int, dict[str, float]]) -> pd.DataFrame:
        out = df.copy()

        ch_arr = out["channel"].to_numpy(dtype=int)
        temp_arr = out["temp"].to_numpy(dtype=float)
        bias_arr = out["bias"].to_numpy(dtype=float)
        amp_arr = out["amp"].to_numpy(dtype=float)
        amp_corr = np.full_like(amp_arr, np.nan, dtype=float)

        for ch in range(4):
            if unsupported_spectral_model(self.response_payload, ch, self.response_config):
                continue
            mask = ch_arr == ch
            if not np.any(mask):
                continue
            if ch in self.uncorrected_channels:
                amp_corr[mask] = amp_arr[mask]
                continue
            params = tb_params[ch]
            current_gain = self._gain_temp_bias_model(temp_arr[mask], bias_arr[mask], params)
            if (self.analysis_contract or (ch == 3 and self.response_config.get("plastic_tb_correction") == "gain_surface")) and (
                not np.isfinite(current_gain).all() or np.any(current_gain <= 0)
            ):
                raise ValueError(f"CH{ch}: TB response is non-finite or non-positive at measured conditions")
            current_gain = np.maximum(current_gain, 1e-12)
            ref_gain = self._gain_temp_bias_model(
                np.full(np.count_nonzero(mask), self.REF_TEMP, dtype=float),
                np.full(np.count_nonzero(mask), self.REF_BIAS, dtype=float),
                params,
            )
            corr = ref_gain / current_gain
            amp_corr[mask] = amp_arr[mask] * corr

        out["amp_corr"] = amp_corr

        valid = np.isfinite(out["amp_corr"])
        if not self.analysis_contract:
            valid &= out["amp_corr"] > 0
        out = out[valid].reset_index(drop=True)
        return out
