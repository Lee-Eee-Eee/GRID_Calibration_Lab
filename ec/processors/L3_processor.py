"""能量标定(EC)处理 - L3层处理器。"""

import copy
from collections import Counter
import re
from pathlib import Path
from typing import Any, Dict, List, Optional

import lmfit
import matplotlib.pyplot as plt
import numpy as np
from lmfit.models import QuadraticModel
from scipy import odr

from ...common.fit_policy import quality_warnings, unavailable_fit
from ...common.utils import DataLayout, get_timestamp, read_json, write_json
from ...workbench.ec_peaks import normalize_peak_sets

MIN_RSQUARED = 0.7
MAX_CENTER_RELERR = 0.15
MAX_RESOLUTION = 50.0


def res_fit(E, a, b, c, *, physical=False):
    """Resolution model: R(E) = sqrt(a*E + b*E^2 + c) / E"""
    variance = a * E + b * E**2 + c
    return np.sqrt(np.where(variance >= 0, variance, np.nan) if physical else np.abs(variance)) / E


def _empty_channel_result(channel: int) -> Dict[str, Any]:
    """Keep unavailable fits explicit and compliant with the documented schema."""
    result: Dict[str, Any] = {"channel": channel}
    for name in ("EC_low", "EC_high", "resolution_low", "resolution_high"):
        result[name] = None
        result[f"{name}_err"] = [None, None, None]
    return result


def _number(value):
    """A damaged optional record must not stop the other channels."""
    try:
        return float(value)
    except (TypeError, ValueError):
        return float("nan")


class ECL3Processor:
    """EC L3层处理器 - 能量标定与分辨率拟合。每个通道独立。"""

    def __init__(self, payload_name: str, product_root: Path, *, response_payload: str | None = None, response_config: dict | None = None,
                 analysis_contract: str | None = None, analysis_config: dict | None = None):
        self.payload_name = payload_name
        self.response_payload = response_payload or payload_name
        self.response_config = response_config or {}
        self.layout = DataLayout(product_root, payload_name)
        self.analysis_contract = analysis_contract
        self.analysis_config = analysis_config or {}

    def process(self, ec_l2_dir: Path, config: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
        from ...common.spectral_models import unsupported_spectral_model
        cfg = config or {}
        self.analysis_contract = cfg.get("analysis_contract", self.analysis_contract)
        bundle = cfg.get("payload_contract_config", self.analysis_config)
        self.analysis_config = bundle.get("ec_l2", bundle)
        peak_sets = normalize_peak_sets(cfg.get("ec_peak_sets", {}))
        e_cut = float(cfg.get("energy_split_low", 50.2))
        crystal_odr = self.response_config.get("crystal_ec_fit") == "piecewise_odr"

        results: Dict[str, Any] = {
            "payload": self.payload_name,
            "layer": "EC_L3",
            "timestamp": get_timestamp(),
            "energy_split": e_cut,
            "calibration_params": {},
            "output_json": None,
            "output_figures": [],
            "errors": [],
            "warnings": [],
            "quality_policy": "warning_only",
            "fit_weight_fallbacks": [],
            "excluded_points": sorted(set(cfg.get("ec_excluded", []))),
            "ec_peak_sets": peak_sets,
            "inactive_points": [],
            "analysis_contract": self.analysis_contract,
            "channels_updated": [],
            "channels_reused": [],
        }

        try:
            fit_data_all = self._collect_l2_results(ec_l2_dir)
            active = []
            for row in fit_data_all:
                selected = peak_sets.get(self._energy_key(row))
                if selected is not None and not any(
                    np.isclose(row.get("gamma_energy_keV", row["E"]), line["energy_keV"], rtol=1e-10, atol=1e-8) for line in selected["lines"]
                ):
                    results["inactive_points"].append(self._point_id(row))
                else:
                    active.append(row)
            fit_data_all = active
            excluded = set(cfg.get("ec_excluded", []))
            fit_data_all = [row for row in fit_data_all if self._point_id(row) not in excluded]
            if not fit_data_all:
                raise ValueError("No L2 fit data collected")
            requested = set(range(4)) if cfg.get("fit_channels") is None else set(cfg["fit_channels"])
            if not requested or any(isinstance(ch, bool) or ch not in range(4) for ch in requested):
                raise ValueError("fit_channels must contain physical channels 0–3")
            previous, previous_meta, previous_source = self._previous_models() if cfg.get("fit_channels") is not None else ({}, {}, None)
            reused = {ch: row for ch, row in previous.items() if ch not in requested
                      and not unsupported_spectral_model(self.response_payload, ch, self.response_config)}
            if reused and crystal_odr:
                results["energy_split"] = float(previous_meta.get("energy_split") or 49.)
                results["energy_split_high"] = float(previous_meta.get("energy_split_high") or 55.)
                results["band_fits"] = {str(ch): copy.deepcopy((previous_meta.get("band_fits") or {}).get(str(ch), {}))
                                        for ch in reused}
            recomputed = {ch for ch in range(4) if ch not in reused
                          and not unsupported_spectral_model(self.response_payload, ch, self.response_config)}
            if self.analysis_contract and recomputed:
                self._validate_native_bindings([row for row in fit_data_all if row["channel"] in recomputed], results)
                if reused:
                    results["reference_by_channel"] = {
                        str(ch): copy.deepcopy((previous_meta.get("reference_by_channel") or {}).get(
                            str(ch), previous_meta.get("reference"))) if ch in reused else copy.deepcopy(results["reference"])
                        for ch in range(4) if not unsupported_spectral_model(self.response_payload, ch, self.response_config)
                    }
                    retained = [row for row in (previous_meta.get("inputs") or []) if row.get("channel") in reused]
                    results["inputs"] = retained + results.get("inputs", [])
                    results["band_fits"] = {str(ch): copy.deepcopy((previous_meta.get("band_fits") or {}).get(str(ch), {}))
                                           for ch in reused}

            ts = get_timestamp()

            for ch in range(4):
                if unsupported_spectral_model(self.response_payload, ch, self.response_config):
                    results["calibration_params"][str(ch)] = _empty_channel_result(ch)
                    continue
                if ch in reused:
                    results["calibration_params"][str(ch)] = copy.deepcopy(reused[ch])
                    results["channels_reused"].append(ch)
                    continue
                ch_data_raw = [d for d in fit_data_all if d["channel"] == ch]
                if not ch_data_raw:
                    results["calibration_params"][str(ch)] = _empty_channel_result(ch)
                    results["errors"].append(f"Channel {ch}: no L2 points available")
                    continue

                ch_data = self._filter_quality(ch_data_raw)
                if not ch_data:
                    print(f"⚠ EC L3 ch{ch}: no finite usable L2 parameters")
                    results["calibration_params"][str(ch)] = _empty_channel_result(ch)
                    results["errors"].append(f"Channel {ch}: no finite usable L2 parameters")
                    continue

                deposited = (not self.analysis_contract and ch == 3
                             and self.response_config.get("plastic_tb_correction") == "gain_surface")
                if deposited:
                    ch_data = [row for row in ch_data if self._deposited_anchor(row)]
                ch_data = self._filter_monotonic(ch_data)
                for row in ch_data:
                    if row.get("quality_warnings"):
                        results["warnings"].append(
                            f"Channel {ch}, {row['E']:g} keV: {'; '.join(row['quality_warnings'])}; retained for fitting"
                        )

                n_raw = len(ch_data_raw)
                n_kept = len(ch_data)
                if n_kept < n_raw:
                    print(f"  EC L3 ch{ch}: {n_kept}/{n_raw} points have usable parameters")

                try:
                    if self.analysis_contract:
                        self._fit_channel_native(ch, ch_data, ts, cfg, results)
                    elif crystal_odr and ch < 3:
                        self._fit_crystal_odr(ch, ch_data, ts, results)
                    elif ch == 3 and self.response_config.get("plastic_tb_correction") == "uncorrected":
                        self._fit_plastic_high(ch, ch_data, ch_data_raw, ts, results)
                    elif deposited:
                        if not any(row.get("deposition_anchor") for row in ch_data):
                            raise ValueError("CH3 needs an independently identified low-energy photopeak to fit the full EC range")
                        if not any(row.get("fit_mode") == "compton_kn" for row in ch_data):
                            raise ValueError("CH3 needs a high-energy Compton edge to fit the full EC range")
                        spectrum_rows = [row for row in active if row["channel"] == ch]
                        self._fit_channel(ch, ch_data, spectrum_rows, ts, e_cut, results)
                    else:
                        self._fit_channel(ch, ch_data, ch_data_raw, ts, e_cut, results)
                    results["channels_updated"].append(ch)
                except Exception as exc:
                    results["calibration_params"].setdefault(str(ch), _empty_channel_result(ch))
                    results["errors"].append(f"Channel {ch}: {exc}")
                    print(f"⚠ EC L3 ch{ch}: {exc}; continuing other channels")

            out_json = self.layout.get_ec_l3_json(f"{ts}_{self.payload_name}_EC.l3.json")
            write_json(
                out_json,
                {
                    "timestamp": ts,
                    "payload": self.payload_name,
                    "energy_split": results["energy_split"],
                    "calibration_params": results["calibration_params"],
                    "analysis_contract": self.analysis_contract,
                    "energy_split_high": results.get("energy_split_high"),
                    "resolution_unit": "fraction" if self.analysis_contract else "percent",
                    "resolution_coefficient_order": "aE2+bE+c" if self.analysis_contract else "aE+bE2+c",
                },
            )
            results["output_json"] = out_json.name
            if reused:
                results["reused_from"] = previous_source
            if self.analysis_contract:
                from ...common.cali_contract import publish_l2
                results["canonical"] = publish_l2(
                    self.layout.product_root, self.payload_name, "ec",
                    [results["calibration_params"].get(str(ch)) for ch in range(4)],
                    {"config": cfg, "reference": results.get("reference"),
                     "band_fits": results.get("band_fits"), "inputs": results.get("inputs"),
                     "reference_by_channel": results.get("reference_by_channel"),
                     "channels_updated": results["channels_updated"], "channels_reused": results["channels_reused"],
                     "reused_from": results.get("reused_from"),
                     "fit": {"energy": "ODR fixed energy anchors; E=f(ADC)",
                             "resolution": "direct R=sqrt(aE2+bE+c)/E", "scale_covar": False},
                     "status": "partial" if results["errors"] else "ready"},
                    figures={name: self.layout.get_ec_l3_dir() / "figures" / name for name in results["output_figures"]},
                )
            print(f"✓ EC L3: calibration generated ({out_json.name})")

        except Exception as exc:
            results["errors"].append(str(exc))
            print(f"✗ Error in L3: {exc}")
            import traceback
            traceback.print_exc()

        write_json(self.layout.get_ec_l3_json("L3_manifest.json"), results)
        return results

    def _previous_models(self):
        """Load seeded aggregate coefficients without changing their values."""
        directory = self.layout.get_ec_l3_dir() / "json"
        manifest = {}
        if (directory / "L3_manifest.json").is_file():
            try:
                manifest = read_json(directory / "L3_manifest.json")
            except (OSError, ValueError):
                pass
        candidates = list(reversed(sorted(directory.glob("*_EC.l3.json"))))
        preferred = directory / str(manifest.get("output_json") or "")
        if preferred.is_file():
            candidates.insert(0, preferred)
        for path in candidates:
            try:
                value = read_json(path)
                if not isinstance(value, dict) or not isinstance(value.get("calibration_params"), dict):
                    continue
                if bool(value.get("analysis_contract")) != bool(self.analysis_contract):
                    continue
                models = {}
                for channel, row in value["calibration_params"].items():
                    if not isinstance(row, dict):
                        continue
                    ch = int(channel)
                    if ch not in range(4):
                        continue
                    bands = ("low", "high") if self.analysis_contract else ("low",)
                    names = [name for band in bands for name in (f"EC_{band}", f"resolution_{band}")]
                    if not all(isinstance(row.get(name), list) and len(row[name]) == 3
                               and all(np.isfinite(_number(item)) for item in row[name]) for name in names):
                        continue
                    models[ch] = copy.deepcopy(row)
                if not models:
                    continue
                metadata = copy.deepcopy(manifest)
                if value.get("contract_meta") and Path(value["contract_meta"]).is_file():
                    metadata = {**metadata, **read_json(Path(value["contract_meta"]))}
                return models, metadata, str(path)
            except (OSError, ValueError, TypeError):
                continue
        return {}, {}, None

    def _validate_native_bindings(self, rows, results):
        import hashlib
        bindings = []
        for row in rows:
            binding = row.get("signal_tb_correction") or {}
            path, expected = binding.get("tb_model"), binding.get("tb_model_sha256")
            if not path or not expected:
                raise ValueError("New EC model needs the explicit TB model and hash from every L1 point")
            if hashlib.sha256(Path(path).read_bytes()).hexdigest() != expected:
                raise ValueError(f"TB model bytes changed: {path}")
            bindings.append((str(Path(path).resolve()), expected, binding.get("ref_temp_C"), binding.get("ref_bias_V")))
            background = row.get("background_tb_correction") or {}
            if background.get("tb_model_sha256") != expected:
                raise ValueError("Primary and background use different TB models")
        if len(set(bindings)) != 1:
            raise ValueError("EC input points use different TB models or reference conditions")
        results["reference"] = {"tb_model": bindings[0][0], "tb_model_sha256": bindings[0][1],
                                "ref_temp_C": bindings[0][2], "ref_bias_V": bindings[0][3]}
        results["inputs"] = [{"file": row["file"], "channel": row["channel"], "energy_keV": row["E"]} for row in rows]

    def _fit_channel_native(self, ch, rows, timestamp, cfg, results):
        fit_config = self.analysis_config.get("fit", {})
        low = float(cfg.get("energy_split_low", fit_config.get("split_low_keV", 51)))
        high = float(cfg.get("energy_split_high", fit_config.get("split_high_keV", 55)))
        if low >= high:
            raise ValueError("Energy split must leave an explicit low/high boundary interval")
        results.update(energy_split=low, energy_split_high=high)
        record = _empty_channel_result(ch)
        record.update(analysis_contract=self.analysis_contract, resolution_unit="fraction",
                      resolution_coefficient_order="aE2+bE+c", energy_model="E=f(ADC)")
        diagnostics = results.setdefault("band_fits", {}).setdefault(str(ch), {})
        for band, points in (("low", [p for p in rows if p["E"] < low]),
                             ("high", [p for p in rows if p["E"] >= high])):
            if len(points) < 4:
                results["errors"].append(f"Channel {ch} {band}: at least four points are required")
                diagnostics[band] = {"status": "insufficient_points", "points": len(points)}
                continue
            energies = np.asarray([p["E"] for p in points])
            centers = np.asarray([p["center"] for p in points])
            errors = self._effective_errors(points, "center_err", results)
            resolution = np.asarray([p["resolution"] for p in points]) / 100
            res_error = self._effective_errors(points, "resolution_err", results) / 100
            energy_fit = self._fit_energy_odr(centers, energies, errors)
            res_fit = self._fit_resolution_direct(energies, resolution, res_error)
            record[f"EC_{band}"], record[f"EC_{band}_err"] = energy_fit["coefficients"], energy_fit["coefficient_err"]
            record[f"resolution_{band}"], record[f"resolution_{band}_err"] = res_fit["coefficients"], res_fit["coefficient_err"]
            diagnostics[band] = {"energy_fit": energy_fit, "resolution_fit": res_fit,
                                 "used": [self._point_id(p) for p in points]}
        results["calibration_params"][str(ch)] = record
        path = self.layout.get_ec_l3_json(f"{timestamp}_{self.payload_name}_ec_coef_ch{ch}.l3.json")
        write_json(path, record)
        for quantity in ("energy", "resolution"):
            name = f"{timestamp}_{self.payload_name}_{quantity}_fit_ch{ch}.l3.png"
            self._plot_native_model(ch, rows, record, low, high, quantity, self.layout.get_ec_l3_figure(name))
            results["output_figures"].append(name)

    def _fit_crystal_odr(self, channel, rows, timestamp, results):
        """Fit the reviewed crystal bands without reinterpreting the input spectra."""
        self._fit_channel_native(channel, rows, timestamp, {
            "energy_split_low": 49., "energy_split_high": 55.,
        }, results)
        record = results["calibration_params"][str(channel)]
        anchors = []
        for row in rows:
            energy = row["E"]
            band = "low" if energy < results["energy_split"] else "high" if energy >= results["energy_split_high"] else None
            if band is None or not record[f"EC_{band}"]:
                continue
            anchors.append({
                "point_id": self._point_id(row), "energy_keV": energy, "center_ADC": row["center"],
                "residual_keV": float(energy - np.polyval(record[f"EC_{band}"], row["center"])),
            })
        energy = np.asarray([point["energy_keV"] for point in anchors])
        total = float(np.sum((energy - np.mean(energy))**2)) if anchors else 0.
        ss_res = sum(point["residual_keV"]**2 for point in anchors)
        record.update(calibration_model="piecewise_odr", energy_quantity="photon_keV",
                      n_points=len(anchors), calibration_points=anchors,
                      rsquared=1 - ss_res / total if total else None)
        write_json(self.layout.get_ec_l3_json(f"{timestamp}_{self.payload_name}_ec_coef_ch{channel}.l3.json"), record)

    @staticmethod
    def _inverse_energy(parameters, energy):
        a, b, c = parameters
        root = np.sqrt(b * b + 4 * a * (energy - c))
        return 2 * (energy - c) / (b + root) if b >= 0 else (-b + root) / (2 * a)

    @classmethod
    def _fit_energy_odr(cls, center, energy, center_std):
        """Fit fixed energy anchors against measured ADC via a monotone inverse."""
        center, energy, center_std = (np.asarray(value, dtype=float) for value in (center, energy, center_std))
        if len(center) < 4 or not np.isfinite([center, energy, center_std]).all() or np.any(center_std <= 0):
            raise ValueError("Energy ODR requires four finite points with positive ADC uncertainty")
        adc_scale, energy_scale = float(max(center)), float(max(energy))
        adc, anchors = center / adc_scale, energy / energy_scale
        data = odr.RealData(anchors, adc, sy=center_std / adc_scale, fix=np.zeros(len(anchors), dtype=int))
        def jacobian(parameters, x):
            value = cls._inverse_energy(parameters, x)
            return -np.asarray([value**2, value, np.ones_like(value)]) / (2 * parameters[0] * value + parameters[1])
        def coordinate_jacobian(parameters, x):
            value = cls._inverse_energy(parameters, x)
            return 1 / (2 * parameters[0] * value + parameters[1])
        model = odr.Model(cls._inverse_energy, fjacb=jacobian, fjacd=coordinate_jacobian)
        solver = odr.ODR(data, model, beta0=np.polyfit(adc, anchors, 2, w=1 / center_std),
                         maxit=500, partol=1e-10, sstol=1e-10, sclb=np.ones(3))
        solver.set_job(deriv=3)
        fit = solver.run()
        if fit.info not in (1, 2, 3) or not np.isfinite(fit.cov_beta).all():
            raise ValueError(f"Energy ODR failed: {fit.stopreason}")
        adjusted = cls._inverse_energy(fit.beta, anchors)
        if (not np.array_equal(fit.xplus, anchors) or
                np.any(2 * fit.beta[0] * np.concatenate([adc, adjusted]) + fit.beta[1] <= 0)):
            raise ValueError("Energy ODR changed an anchor or found a non-increasing response")
        factors = np.asarray([energy_scale / adc_scale**2, energy_scale / adc_scale, energy_scale])
        covariance = fit.cov_beta * np.outer(factors, factors)
        delta = (adjusted - adc) * adc_scale
        return {"coefficients": (fit.beta * factors).tolist(),
                "coefficient_err": np.sqrt(np.diag(covariance)).tolist(), "covariance": covariance.tolist(),
                "fixed_energy_keV": energy.tolist(), "adjusted_center_ADC": (adjusted * adc_scale).tolist(),
                "adc_delta": delta.tolist(), "center_std_ADC": center_std.tolist(),
                "ndf": len(center) - 3, "redchi": float(np.sum((delta / center_std)**2) / (len(center) - 3)),
                "solver": "scipy.odr", "scale_covar": False, "odr_info": int(fit.info),
                "odr_stopreason": list(fit.stopreason)}

    @staticmethod
    def _fit_resolution_direct(energy, resolution, uncertainty):
        energy, resolution, uncertainty = (np.asarray(value, dtype=float) for value in (energy, resolution, uncertainty))
        if len(energy) < 4 or np.any(uncertainty <= 0) or not np.isfinite([energy, resolution, uncertainty]).all():
            raise ValueError("Resolution model requires four finite points and positive uncertainty")
        scale = float(max(energy))
        x = energy / scale
        square = (resolution * x)**2
        square_error = 2 * x**2 * resolution * uncertainty
        initial = np.polyfit(x, square, 2, w=1 / square_error)
        if np.any(np.polyval(initial, x) <= 0):
            initial = np.asarray([float(np.mean(resolution))**2, 0, 0])
        def value(x, a, b, c):
            return np.sqrt(a * x**2 + b * x + c) / x
        model = lmfit.Model(value)
        fit = model.fit(resolution, model.make_params(a=initial[0], b=initial[1], c=initial[2]),
                        x=x, weights=1 / uncertainty, scale_covar=False, max_nfev=20000)
        if not fit.success or fit.covar is None or not np.isfinite(fit.covar).all():
            raise ValueError("Resolution fit has no finite covariance")
        factors = np.asarray([1., scale, scale**2])
        coefficients = np.asarray([fit.params[name].value for name in ("a", "b", "c")]) * factors
        if np.any(np.polyval(coefficients, energy) <= 0):
            raise ValueError("Resolution model has a non-positive radicand at measured energies")
        return {"coefficients": coefficients.tolist(), "coefficient_err": (np.sqrt(np.diag(fit.covar)) * factors).tolist(),
                "redchi": float(fit.redchi), "ndf": int(fit.nfree), "scale_covar": False}

    def _plot_native_model(self, channel, rows, record, low, high, quantity, path):
        path.parent.mkdir(parents=True, exist_ok=True)
        fig, ax = plt.subplots(figsize=(8, 5), constrained_layout=True)
        energies, centers = np.asarray([p["E"] for p in rows]), np.asarray([p["center"] for p in rows])
        uncertainty_key = "center_err" if quantity == "energy" else "resolution_err"
        errors = np.asarray([_number(p.get(uncertainty_key)) for p in rows])
        errors = np.where(np.isfinite(errors) & (errors > 0), errors, 0.)
        if quantity == "energy":
            ax.errorbar(centers, energies, xerr=errors, fmt="o", markersize=3)
        else:
            ax.errorbar(energies, [p["resolution"] for p in rows], yerr=errors, fmt="o", markersize=3)
        for band, keep in (("low", energies < low), ("high", energies >= high)):
            coef = record[f"EC_{band}" if quantity == "energy" else f"resolution_{band}"]
            if coef is None or not np.any(keep):
                continue
            observed = centers[keep] if quantity == "energy" else energies[keep]
            x = np.geomspace(observed.min(), observed.max(), 200)
            y = np.polyval(coef, x)
            if quantity == "resolution":
                y = 100 * np.sqrt(np.where(y > 0, y, np.nan)) / x
            ax.plot(x, np.where(y > 0, y, np.nan), label=band)
        ax.set_xscale("log", nonpositive="mask")
        ax.set_yscale("log", nonpositive="mask")
        ax.margins(0.07)
        ax.grid(True, which="major", color="#dce4ec", linewidth=0.6)
        ax.set_xlabel("ADC" if quantity == "energy" else "Energy (keV)")
        ax.set_ylabel("Energy (keV)" if quantity == "energy" else "Resolution (%)")
        ax.set_title(f"{self.payload_name} CH{channel}")
        ax.legend()
        fig.savefig(path, dpi=150)
        plt.close(fig)

    def _fit_plastic_high(self, ch, ch_data, ch_data_raw, ts, results):
        from lmfit.models import LinearModel

        edges = [row for row in ch_data if row.get("fit_mode") == "compton_kn"]
        groups = Counter(row["file"] for row in edges)
        if len(groups) < 2:
            raise ValueError("Plastic high-energy calibration needs at least two independent source spectra")
        adc = np.array([row["center"] for row in edges])
        energy = np.array([row["E"] for row in edges])
        weights = [1 / np.sqrt(groups[row["file"]]) for row in edges]
        line = LinearModel()
        fit = line.fit(energy, line.guess(energy, x=adc), x=adc, weights=weights)
        slope, intercept = [float(fit.params[name].value) for name in ("slope", "intercept")]
        if slope <= 0 or np.ptp(energy) <= 0:
            raise ValueError("Plastic high-energy calibration is not increasing")
        residual = energy - fit.best_fit
        points = [{"energy_keV": float(row["E"]), "center_ADC": float(row["center"]),
                   "gamma_energy_keV": row["gamma_energy_keV"], "point_id": self._point_id(row),
                   "residual_keV": float(error), "source_group": row["file"]}
                  for row, error in zip(edges, residual, strict=True)]
        params = _empty_channel_result(ch)
        correction = self.response_config.get("plastic_tb_correction") or "gain_surface"
        params.update(EC_high=[0., slope, intercept], calibration_model="compton_edges_linear",
                      energy_quantity="electron_deposited_keV", correction=correction,
                      energy_domain_keV=[float(energy.min()), float(energy.max())],
                      adc_domain=[float(adc.min()), float(adc.max())],
                      n_points=len(edges), n_source_spectra=len(groups), calibration_points=points,
                      rsquared=1 - float(np.sum(residual**2) / np.sum((energy - energy.mean())**2)),
                      residual_rms_keV=float(np.sqrt(np.mean(residual**2))))
        results["calibration_params"][str(ch)] = params
        if correction == "uncorrected":
            results["warnings"].append(f"CH{ch}: high-energy Compton calibration uses uncorrected ADC")
        figure = self.layout.get_ec_l3_figure(f"{ts}_{self.payload_name}_ecfit_ch{ch}.l3.png")
        self._plot_ec_fit(ch, edges, ch_data_raw, fit, 0., figure)
        results["output_figures"].append(figure.name)
        write_json(self.layout.get_ec_l3_json(f"{ts}_{self.payload_name}_ec_coef_ch{ch}.l3.json"), params)

    def _fit_channel(self, ch, ch_data, ch_data_raw, ts, e_cut, results):
        # Error vectors remain part of the schema even when a segment
        # has too few points and its coefficient vector is null.
        ch_result = _empty_channel_result(ch)

        energies = np.array([d["E"] for d in ch_data], dtype=float)
        centers = np.array([d["center"] for d in ch_data], dtype=float)
        center_errs = self._effective_errors(ch_data, "center_err", results)
        edge_groups = Counter(row["file"] for row in ch_data if row.get("fit_mode") == "compton_kn")
        if edge_groups:
            center_errs *= np.sqrt([edge_groups.get(row["file"], 1) for row in ch_data])
        resolution_errs = self._effective_errors(ch_data, "resolution_err", results)

        if len(ch_data) >= 3:
            all_ec_result, ch_result["EC_low"], ch_result["EC_low_err"] = self._fit_monotone_energy(
                centers, energies, center_errs,
            )
            ch_result["EC_high"] = ch_result["EC_low"]
            ch_result["EC_high_err"] = ch_result["EC_low_err"]
        else:
            ch_result["EC_low"] = None
            ch_result["EC_high"] = None
            all_ec_result = None

        resolutions = np.array([d["resolution"] for d in ch_data], dtype=float)

        low = np.asarray([row.get("fit_mode") != "compton_kn" for row in ch_data]) if edge_groups else energies <= e_cut
        if edge_groups:
            ch_result["resolution_support_keV"] = {}
            ch_result["resolution_observable"] = {"low": "photopeak_fwhm", "high": "compton_edge_broadening"}
        for band, selection in (("low", low), ("high", ~low)):
            selected = energies[selection]
            if len(np.unique(selected)) < 3:
                continue
            resolution_fit = self._fit_resolution_weighted(
                selected, resolutions[selection], resolution_errs[selection], physical=bool(edge_groups),
            )
            ch_result[f"resolution_{band}"] = [resolution_fit.params[name].value for name in "abc"]
            ch_result[f"resolution_{band}_err"] = [resolution_fit.params[name].stderr or 0. for name in "abc"]
            if edge_groups:
                ch_result["resolution_support_keV"][band] = [float(selected.min()), float(selected.max())]

        if all_ec_result is not None:
            predicted = np.polyval(ch_result["EC_low"], centers)
            total = float(np.sum((energies - energies.mean())**2))
            ch_result["rsquared"] = 1 - float(np.sum((energies - predicted)**2)) / total if total > 0 else None
            ch_result["n_points"] = len(ch_data)
            ch_result["energy_quantity"] = "electron_deposited_keV" if any(row.get("fit_mode") == "compton_kn" for row in ch_data) else "photon_keV"
            if edge_groups:
                ch_result.update(calibration_model="deposited_energy", correction="gain_surface",
                                 adc_domain=[float(min(centers)), float(max(centers))],
                                 energy_domain_keV=[float(min(energies)), float(max(energies))],
                                 source_holdout=self._source_holdout(ch_data, centers, energies, center_errs, edge_groups))
            ch_result["calibration_points"] = [
                {"energy_keV": float(row["E"]), "center_ADC": float(row["center"]),
                 "center_std_ADC": float(row["center_err"]), "point_id": self._point_id(row),
                 "gamma_energy_keV": row.get("gamma_energy_keV"), "feature": row.get("feature", "photopeak"),
                 "residual_keV": float(row["E"] - np.polyval(ch_result["EC_low"], row["center"]))}
                for row in ch_data
            ]
        results["calibration_params"][str(ch)] = ch_result

        ec_fig_path = self.layout.get_ec_l3_figure(f"{ts}_{self.payload_name}_ecfit_ch{ch}.l3.png")
        self._plot_ec_fit(ch, ch_data, ch_data_raw, all_ec_result, e_cut, ec_fig_path)
        results["output_figures"].append(ec_fig_path.name)

        res_fig_path = self.layout.get_ec_l3_figure(f"{ts}_{self.payload_name}_resolution_fit_ch{ch}.l3.png")
        self._plot_resolution_fit(
            ch, ch_data,
            ch_result.get("resolution_low"), ch_result.get("resolution_high"),
            e_cut, res_fig_path, ch_result.get("resolution_support_keV"),
        )
        results["output_figures"].append(res_fig_path.name)

        ch_json_path = self.layout.get_ec_l3_json(f"{ts}_{self.payload_name}_ec_coef_ch{ch}.l3.json")
        write_json(ch_json_path, ch_result)

    def _fit_monotone_energy(self, centers, energies, center_errs):
        model = self._fit_quadratic_weighted(centers, energies, center_errs)
        slope = 2 * model.params["a"].value * np.array([centers.min(), centers.max()]) + model.params["b"].value
        if np.any(slope <= 0):
            from lmfit.models import LinearModel

            linear = LinearModel()
            model = linear.fit(energies, linear.guess(energies, x=centers), x=centers, weights=1. / center_errs)
            keys = ("slope", "intercept")
            return model, [0., *(model.params[key].value for key in keys)], [0., *(model.params[key].stderr or 0. for key in keys)]
        keys = ("a", "b", "c")
        return model, [model.params[key].value for key in keys], [model.params[key].stderr or 0. for key in keys]

    def _source_holdout(self, rows, centers, energies, errors, edge_groups):
        diagnostics = []
        for source in sorted(edge_groups):
            held = np.asarray([row["file"] == source for row in rows])
            if np.count_nonzero(~held) < 3:
                continue
            try:
                _, coefficients, _ = self._fit_monotone_energy(centers[~held], energies[~held], errors[~held])
            except (ValueError, RuntimeError):
                continue
            residuals = energies[held] - np.polyval(coefficients, centers[held])
            diagnostics.append({"source": self._energy_key({"file": source}),
                                "max_abs_keV": float(np.max(np.abs(residuals))),
                                "points": [{"point_id": self._point_id(row), "residual_keV": float(residual)}
                                           for row, residual in zip((row for row, keep in zip(rows, held) if keep),
                                                                    residuals, strict=True)]})
        return diagnostics


    # ------------------------------------------------------------------ #
    # Data collection & quality filtering
    # ------------------------------------------------------------------ #

    def _point_id(self, row: dict[str, Any]) -> str:
        stem = self._energy_key(row)
        return f"{self.payload_name}:ec:{stem}:{int(row['channel'])}:{float(row.get('gamma_energy_keV', row['E'])):g}"

    @staticmethod
    def _energy_key(row):
        stem = str(row.get("file", ""))
        if stem.endswith("_l2_fit_results"):
            return stem.removesuffix("_l2_fit_results")
        return stem.removesuffix(".l2").removesuffix("_fit_results")

    def _collect_l2_results(self, ec_l2_dir: Path) -> List[Dict[str, Any]]:
        json_dir = ec_l2_dir / "json"
        if not json_dir.exists():
            raise ValueError(f"L2 json directory not found: {json_dir}")

        rows: List[Dict[str, Any]] = []
        candidate_files = list(json_dir.glob("*_fit_results.l2.json"))
        if not candidate_files:
            candidate_files = [
                fp for fp in json_dir.glob("*_l2_fit_results.json")
                if not re.search(r"_ch\d+_l2_fit_results\.json$", fp.name)
            ]

        for fp in sorted(candidate_files):
            data = read_json(fp)

            if isinstance(data, list):
                for rec in data:
                    if not isinstance(rec, dict):
                        continue
                    rows.append({
                        "E": _number(rec.get("E")),
                        **{key: rec[key] for key in ("gamma_energy_keV", "edge_energy_keV", "fit_mode", "feature", "deposition_anchor") if key in rec},
                        "center": _number(rec.get("center")),
                        "center_err": _number(rec.get("center_err")),
                        "sigma": _number(rec.get("sigma")),
                        "sigma_err": _number(rec.get("sigma_err")),
                        "resolution": _number(rec.get("resolution")),
                        "resolution_err": _number(rec.get("resolution_err")),
                        "FWHM": _number(rec.get("fwhm", rec.get("FWHM"))),
                        "channel": int(rec.get("channel", 0)),
                        "source": str(rec.get("source", "x")) if rec.get("source") in ("x", "xray", "src") else "x",
                        "rsquared": _number(rec.get("rsquared")),
                        "fit_quality": rec.get("fit_quality", {}),
                        "placeholder": rec.get("placeholder", False),
                        "fit_performed": rec.get("fit_performed", True),
                        "signal_tb_correction": rec.get("signal_tb_correction"),
                        "background_tb_correction": rec.get("background_tb_correction"),
                        "analysis_contract": rec.get("analysis_contract"),
                        "file": fp.stem,
                    })
                continue

            energy_key = data.get("energy", fp.stem)
            is_source = str(energy_key).startswith("src_")
            for ch_str, ch_dict in data.get("channels", {}).items():
                rows.append({
                    "E": _number(ch_dict.get("E")),
                    "center": _number(ch_dict.get("center")),
                    "center_err": _number(ch_dict.get("center_err")),
                    "sigma": _number(ch_dict.get("sigma")),
                    "sigma_err": _number(ch_dict.get("sigma_err")),
                    "resolution": _number(ch_dict.get("resolution")),
                    "resolution_err": _number(ch_dict.get("resolution_err")),
                    "FWHM": _number(ch_dict.get("FWHM")),
                    "channel": int(ch_str),
                    "source": "src" if is_source else "x",
                    "rsquared": _number(ch_dict.get("rsquared")),
                    "fit_quality": ch_dict.get("fit_quality", {}),
                    "placeholder": ch_dict.get("placeholder", False),
                    "fit_performed": ch_dict.get("fit_performed", True),
                    "file": fp.stem,
                })

        for r in rows:
            r["source"] = "src" if r["source"] in ("src",) else "x"
        return sorted(rows, key=lambda x: x["E"])

    @staticmethod
    def usable_record(record: dict[str, Any]) -> bool:
        """Only missing/nonnumeric fit inputs prevent numerical aggregation."""
        if unavailable_fit(record):
            return False
        return all(np.isfinite(value := _number(record.get(key))) and value > 0
                   for key in ("E", "center", "sigma", "resolution"))

    @staticmethod
    def quality_reasons(record: dict[str, Any]) -> list[str]:
        """Saved quality diagnostics are annotations, never vetoes."""
        reasons = quality_warnings(record)
        r2 = _number(record.get("rsquared"))
        if not np.isfinite(r2) or r2 < MIN_RSQUARED:
            reasons.append(f"R² < {MIN_RSQUARED}" if np.isfinite(r2) else "R² is missing")
        center, ce = _number(record.get("center")), _number(record.get("center_err"))
        if not np.isfinite(center) or center <= 0:
            reasons.append("center is missing or non-positive")
        if not np.isfinite(ce) or ce <= 0:
            reasons.append("center_err is missing or non-positive")
        elif center > 0 and ce / center > MAX_CENTER_RELERR:
            reasons.append(f"center relative error > {MAX_CENTER_RELERR:.0%}")
        sigma, se = _number(record.get("sigma")), _number(record.get("sigma_err"))
        if not np.isfinite(sigma) or sigma <= 0:
            reasons.append("sigma is missing or non-positive")
        if not np.isfinite(se) or se <= 0:
            reasons.append("sigma_err is missing or non-positive")
        elif sigma > 0 and se / sigma > 2:
            reasons.append("sigma relative error > 200%")
        resolution, re_ = _number(record.get("resolution")), _number(record.get("resolution_err"))
        if not np.isfinite(resolution) or resolution <= 0 or resolution > MAX_RESOLUTION:
            reasons.append(f"resolution outside (0, {MAX_RESOLUTION}] %")
        if not np.isfinite(re_) or re_ <= 0:
            reasons.append("resolution_err is missing or non-positive")
        return list(dict.fromkeys(reasons))

    @staticmethod
    def _filter_quality(rows: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
        """Retain every numerically usable point and annotate possible problems."""
        retained = []
        for row in rows:
            row["quality_warnings"] = ECL3Processor.quality_reasons(row)
            row["quality_suspect"] = bool(row["quality_warnings"])
            if ECL3Processor.usable_record(row):
                retained.append(row)
        return retained

    @staticmethod
    def _deposited_anchor(row: dict[str, Any]) -> bool:
        return row.get("deposition_anchor") is True or row.get("fit_mode") == "compton_kn"

    @staticmethod
    def _filter_monotonic(rows: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
        if len(rows) < 2:
            return rows
        sorted_rows = sorted(rows, key=lambda d: d["E"])
        for i in range(1, len(sorted_rows)):
            if sorted_rows[i]["center"] <= sorted_rows[i - 1]["center"] * 0.99:
                warnings = sorted_rows[i].setdefault("quality_warnings", [])
                if "non-monotonic center" not in warnings:
                    warnings.append("non-monotonic center")
                sorted_rows[i]["quality_suspect"] = True
        return sorted_rows

    @staticmethod
    def _filter_adc_proximity(rows: List[Dict[str, Any]], adc_tol: float = 0.05, energy_ratio_min: float = 1.5) -> List[Dict[str, Any]]:
        if len(rows) < 2:
            return rows
        sorted_rows = sorted(rows, key=lambda d: d["center"])
        groups: List[List[Dict[str, Any]]] = []
        for r in sorted_rows:
            if groups and abs(r["center"] - groups[-1][-1]["center"]) / max(groups[-1][-1]["center"], 1.0) < adc_tol:
                groups[-1].append(r)
            else:
                groups.append([r])
        result = []
        for grp in groups:
            if len(grp) == 1:
                result.append(grp[0])
                continue
            energies = [g["E"] for g in grp]
            e_max = max(energies)
            e_min = max(min(energies), 0.01)
            if e_max / e_min < energy_ratio_min:
                result.extend(grp)
                continue
            for point in grp:
                warnings = point.setdefault("quality_warnings", [])
                if "ADC proximity of distinct energy lines" not in warnings:
                    warnings.append("ADC proximity of distinct energy lines")
                point["quality_suspect"] = True
            result.extend(grp)
        return sorted(result, key=lambda d: d["E"])

    # ------------------------------------------------------------------ #
    # Fitting
    # ------------------------------------------------------------------ #

    @staticmethod
    def _effective_errors(rows, field, results):
        """Fallback weights are derived fit inputs, never measured errors."""
        values = np.asarray([_number(row.get(field)) for row in rows])
        valid = np.isfinite(values) & (values > 0)
        fallback = float(np.median(values[valid])) if np.any(valid) else 1.
        source = "median_positive_error" if np.any(valid) else "unit_weight"
        for row, available in zip(rows, valid, strict=True):
            if not available:
                results["fit_weight_fallbacks"].append({
                    "channel": row["channel"], "E": row["E"], "file": row.get("file"),
                    "field": field, "source": source, "effective_uncertainty": fallback,
                })
        return np.where(valid, values, fallback)

    def _fit_quadratic_weighted(self, x: list, y: list, yerr: list) -> lmfit.model.ModelResult:
        """Weighted quadratic fit: y = a*x^2 + b*x + c, weighted by 1/yerr."""
        mod = QuadraticModel()
        x_arr = np.array(x, dtype=float)
        y_arr = np.array(y, dtype=float)
        w_arr = np.array(yerr, dtype=float)
        valid = np.isfinite(w_arr) & (w_arr > 0)
        w_arr = np.where(valid, w_arr, np.median(w_arr[valid]) if np.any(valid) else 1.0)
        params = mod.guess(y_arr, x=x_arr)
        return mod.fit(y_arr, params, x=x_arr, weights=1.0 / w_arr)

    def _fit_resolution_weighted(
        self, energies: list, resolutions: list, res_errs: list, *, physical=False,
    ) -> lmfit.model.ModelResult:
        """Weighted resolution fit: R(E) = sqrt(a*E + b*E^2 + c) / E"""
        def resolution(E, a, b, c):
            return res_fit(E, a, b, c, physical=physical)

        mod = lmfit.Model(resolution)
        E = np.array(energies, dtype=float)
        R = np.array(resolutions, dtype=float)
        W = np.array(res_errs, dtype=float)
        valid = np.isfinite(W) & (W > 0)
        if np.any(valid):
            floor = np.nanmedian(W[valid])
            W = np.where(valid, W, floor)
        else:
            W = np.ones_like(W)
        R_var = np.var(R)
        E_var = np.var(E)
        a0 = R_var * E_var * 1e-4 if E_var > 0 else 1.0
        params = mod.make_params(a=a0, b=0.0, c=max(a0 * np.mean(E), 1.0))
        if physical:
            # Photon statistics, proportional broadening and electronic noise
            # add non-negative contributions to the variance.
            for param in params.values():
                param.set(min=0.)
            params["b"].set(value=float(np.mean(R)**2) / 3.)
        return mod.fit(R, params, E=E, weights=1.0 / W)

    # ------------------------------------------------------------------ #
    # Plotting
    # ------------------------------------------------------------------ #

    def _plot_ec_fit(
        self,
        ch: int,
        ch_data: List[Dict[str, Any]],
        ch_data_raw: List[Dict[str, Any]],
        ec_result: Optional[lmfit.model.ModelResult],
        e_cut: float,
        fig_path: Path,
    ) -> None:
        fig_path.parent.mkdir(parents=True, exist_ok=True)
        from matplotlib import gridspec
        deposited = any(row.get("fit_mode") == "compton_kn" for row in ch_data)
        gs = gridspec.GridSpec(2, 1, hspace=0.36 if deposited else 0.2, height_ratios=[4, 1.4])
        fig = plt.figure(figsize=(12, 8))
        ax = fig.add_subplot(gs[0])

        unused = [row for row in ch_data_raw if row not in ch_data]
        unavailable = [row for row in unused if self._deposited_anchor(row) and self.usable_record(row)] if deposited else unused
        if unavailable:
            ax.scatter(
                [d["center"] for d in unavailable], [d["E"] for d in unavailable],
                marker="x", c="#9a6700" if deposited else "lightgray", s=30, zorder=2,
                label="Excluded anchor" if deposited else "missing fit inputs",
            )

        if deposited:
            x_pts = [d for d in ch_data if d.get("fit_mode") != "compton_kn"]
            src_pts = [d for d in ch_data if d.get("fit_mode") == "compton_kn"]
        else:
            x_pts = [d for d in ch_data if d["source"] == "x"]
            src_pts = [d for d in ch_data if d["source"] == "src"]

        if x_pts:
            ax.errorbar(
                [d["center"] for d in x_pts], [d["E"] for d in x_pts],
                xerr=[value if np.isfinite(value := _number(d.get("center_err"))) and value > 0 else 0 for d in x_pts],
                fmt="s", mfc="white", ms=6, elinewidth=1, capsize=3,
                barsabove=True, zorder=1, label="Photopeak" if deposited else f"x CH{ch}",
            )
        if src_pts:
            ax.errorbar(
                [d["center"] for d in src_pts], [d["E"] for d in src_pts],
                xerr=[value if np.isfinite(value := _number(d.get("center_err"))) and value > 0 else 0 for d in src_pts],
                fmt="^", mfc="white", ms=6, elinewidth=1, capsize=3,
                barsabove=True, zorder=1, label="Source Compton edge" if deposited else f"source CH{ch}",
            )

        suspect = [point for point in ch_data if point.get("quality_suspect")]
        if suspect:
            ax.scatter([point["center"] for point in suspect], [point["E"] for point in suspect],
                       marker="o", facecolors="none", edgecolors="#a87824", s=90, zorder=4,
                       label="Quality warning")

        r2 = 0.0
        all_centers = np.asarray([d["center"] for d in ch_data])
        all_E = np.asarray([d["E"] for d in ch_data])

        if ec_result is not None and len(all_centers) > 0:
            adc_fit = np.geomspace(np.min(all_centers), np.max(all_centers), 200)
            e_fit = ec_result.eval(x=adc_fit)
            ax.plot(adc_fit, e_fit, color="#b54b37" if deposited else "red", lw=1.6, label="Energy fit")
            e_pred = ec_result.eval(x=all_centers)
            ss_res = np.sum((all_E - e_pred) ** 2)
            ss_tot = np.sum((all_E - np.mean(all_E)) ** 2)
            r2 = 1 - ss_res / ss_tot if ss_tot > 0 else 0

        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("ADC")
        ax.set_ylabel("Deposited energy (keV)" if deposited else "Energy (keV)")
        count = f"{len(ch_data)} anchors" if deposited else f"R²={r2:.4f}, {len(ch_data)}/{len(ch_data_raw)} pts"
        ax.set_title(f"{self.payload_name} CH{ch} Energy Calibration · {count}")
        ax.legend(fontsize=8, loc="upper left")
        ax.grid(True, which="both", ls="--", lw=0.5)

        ax_res = fig.add_subplot(gs[1])
        if deposited and ec_result is not None and len(all_centers):
            residual = all_E - e_pred
            ax_res.axhline(0, color="#8995a1", lw=0.8)
            ax_res.scatter(all_E, residual, c="#2457a7", s=20, zorder=2, label="Fitted anchor")
            ax_res.set(xscale="log", xlabel="Reference deposited energy (keV)", ylabel="Reference − fit (keV)")
            ax_res.set_title(f"Fitted anchors · max |residual| {max(abs(residual)):.2f} keV", loc="left", fontsize=10)
            ax_res.grid(True, which="major", color="#dfe5eb", lw=0.6)
        else:
            ax_res.axis("off")
        fig.subplots_adjust(left=0.12, right=0.97, bottom=0.09 if deposited else 0.06, top=0.93)
        plt.savefig(fig_path, dpi=150)
        plt.close(fig)

    def _plot_resolution_fit(
        self,
        ch: int,
        ch_data: List[Dict[str, Any]],
        res_low_params: Optional[list],
        res_high_params: Optional[list],
        e_cut: float,
        fig_path: Path,
        support: Optional[dict] = None,
    ) -> None:
        fig_path.parent.mkdir(parents=True, exist_ok=True)
        from matplotlib import gridspec
        gs = gridspec.GridSpec(2, 1, wspace=0.5, hspace=0.2, height_ratios=[4, 1])
        fig = plt.figure(figsize=(12, 8))
        ax = fig.add_subplot(gs[0])

        if support is not None:
            x_pts = [d for d in ch_data if d.get("fit_mode") != "compton_kn"]
            src_pts = [d for d in ch_data if d.get("fit_mode") == "compton_kn"]
        else:
            x_pts = [d for d in ch_data if d["source"] == "x"]
            src_pts = [d for d in ch_data if d["source"] == "src"]

        if x_pts:
            ax.errorbar(
                [d["E"] for d in x_pts], [d["resolution"] for d in x_pts],
                yerr=[value if np.isfinite(value := _number(d.get("resolution_err"))) and value > 0 else 0 for d in x_pts],
                fmt="s", mfc="white", ms=6, elinewidth=1, capsize=3,
                barsabove=True, zorder=1, label="Photopeak FWHM" if support is not None else f"x CH{ch}",
            )
        if src_pts:
            ax.errorbar(
                [d["E"] for d in src_pts], [d["resolution"] for d in src_pts],
                yerr=[value if np.isfinite(value := _number(d.get("resolution_err"))) and value > 0 else 0 for d in src_pts],
                fmt="^", mfc="white", ms=6, elinewidth=1, capsize=3,
                barsabove=True, zorder=0, label="Compton edge broadening" if support is not None else f"source CH{ch}",
            )

        suspect = [point for point in ch_data if point.get("quality_suspect")]
        if suspect:
            ax.scatter([point["E"] for point in suspect], [point["resolution"] for point in suspect],
                       marker="o", facecolors="none", edgecolors="#a87824", s=90, zorder=4,
                       label="review: included in fit")

        all_E = np.array([d["E"] for d in ch_data])
        for energies, params, style, band in (
            (all_E[all_E <= e_cut], res_low_params, "r--", "low"),
            (all_E[all_E > e_cut], res_high_params, "g--", "high"),
        ):
            if support is not None:
                energies = np.asarray(support.get(band, []))
            if params is None or not len(energies):
                continue
            evaluation = np.geomspace(energies.min(), energies.max(), 100)
            ax.plot(evaluation, res_fit(evaluation, *params, physical=support is not None), style,
                    label=f"{energies.min():g}–{energies.max():g} keV")

        if support is None:
            ax.axvline(e_cut, color="gray", ls="--", lw=0.5)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("Energy (keV)")
        ax.set_ylabel("Resolution (%)")
        ax.set_title(f"{self.payload_name} CH{ch} Resolution")
        ax.legend(fontsize=8, loc="upper left")
        ax.grid(True, which="both", ls="--", lw=0.5)

        ax_res = fig.add_subplot(gs[1])
        ax_res.axis("off")
        fig.subplots_adjust(left=0.12, right=0.97, bottom=0.06, top=0.93)
        plt.savefig(fig_path, dpi=150)
        plt.close(fig)
