"""Re-export TB L2 figures from the saved model and its original included points."""

import argparse
from pathlib import Path

import numpy as np

from ..common.utils import read_json
from ..tb.processors.L2_processor import TBL2Processor, evaluate_gain, relative_residual_percent


def render_saved_figures(model_path: Path, tb_root: Path, output: Path) -> dict:
    manifest = read_json(model_path.with_name("L2_manifest.json"))
    if manifest["output_json"] != model_path.name:
        raise ValueError(f"The TB manifest does not describe {model_path.name}")
    payload = manifest["payload"]
    models = read_json(model_path)
    fit_params = manifest["fit_params"]
    included = set(manifest["included_points"])
    plastic_gain = {"method": "spectral_alignment"} if fit_params[3] and "anchor_adc" in fit_params[3] else {}
    fitter = TBL2Processor(payload, output, plastic_gain=plastic_gain)
    points = {
        f"{payload}:{row['file']}:{row['channel']}": row
        for row in fitter._collect_fit_data(tb_root / "L1", tb_root / "L0")
    }
    if missing := included.difference(points):
        raise ValueError(f"Missing saved TB input points: {', '.join(sorted(missing))}")

    prepared = []
    for channel, params in enumerate(fit_params):
        if params is None:
            continue
        if any(params[key] != models[channel][key] for key in ("G0", "k", "V0", "b", "c")):
            raise ValueError(f"TB coefficients disagree with the manifest for CH{channel}")
        rows = [row for key, row in points.items() if key in included and row["channel"] == channel]
        if len(rows) != params["n_points"]:
            raise ValueError(f"Saved TB point count disagrees with the manifest for CH{channel}")
        temperatures, biases, measured = np.array([(row["temp"], row["bias"], row["gain"]) for row in rows]).T
        predicted = evaluate_gain(temperatures, biases, params)
        residuals = relative_residual_percent(measured, predicted)
        if not np.isclose(np.abs(residuals).mean(), params["mape_percent"], rtol=1e-7, atol=1e-9):
            raise ValueError(f"TB inputs and saved residuals disagree for CH{channel}")
        prepared.append((channel, params, rows, float(np.abs(residuals).max())))

    figures = {}
    for channel, params, rows, maximum in prepared:
        filename = f"{model_path.name.split('_', 1)[0]}_temp_bias_fit_ch{channel}.png"
        destination = output / filename
        fitter._plot_channel_fit(rows, params, destination, channel)
        figures[filename] = {"path": destination, "points": len(rows), "max_abs_percent": maximum}
    return figures


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", type=Path, help="Saved TB L2 JSON beside its L2_manifest.json")
    parser.add_argument("tb_root", type=Path, help="TB product directory containing the matching L0 and L1 inputs")
    parser.add_argument("output", type=Path, help="Independent output directory for the re-exported PNGs")
    args = parser.parse_args()
    for figure in render_saved_figures(args.model, args.tb_root, args.output).values():
        print(f"{figure['path']}  N={figure['points']}  max |relative residual|={figure['max_abs_percent']:.3f}%")


if __name__ == "__main__":
    main()
