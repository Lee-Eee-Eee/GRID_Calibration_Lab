import json

import pytest
from matplotlib.figure import Figure

from calibration_lib.tb.processors.L2_processor import evaluate_gain
from calibration_lib.tools.render_tb_l2 import render_saved_figures


def test_saved_tb_model_reexports_only_original_points_as_percent(tmp_path, monkeypatch):
    root = tmp_path / "tb"
    l1 = root / "L1/json"
    l2 = root / "L2/json"
    for folder in (root / "L0/parquet", l1, l2):
        folder.mkdir(parents=True)

    model = {"G0": 1.0, "k": 0.02, "V0": 24.0, "b": 22.0, "c": 2000.0}
    model_path = l2 / "2611261811_11B_TB.l2.json"
    model_path.write_text(json.dumps([model, None, None, None]))
    conditions = [(-10, 27, -3), (-10, 28, 1), (20, 27, 2), (20, 28, 4), (30, 27, 50)]
    for index, (temperature, bias, residual) in enumerate(conditions):
        predicted = evaluate_gain(temperature, bias, model)
        center = predicted / (1 - residual / 100)
        (l1 / f"{index}_fit_results.l1.json").write_text(json.dumps([
            {"channel": 0, "temp": temperature, "bias": bias, "center": center}
        ]))
    manifest = {
        "payload": "11B",
        "output_json": model_path.name,
        "fit_params": [{**model, "n_points": 4, "mape_percent": 2.5}, None, None, None],
        "included_points": [f"11B:{index}:0" for index in range(4)],
    }
    (l2 / "L2_manifest.json").write_text(json.dumps(manifest))

    original_savefig = Figure.savefig

    def check_colorscale(figure, *args, **kwargs):
        _, residual, colorbar = figure.axes
        assert residual.collections[-1].get_array().tolist() == pytest.approx([-3, 1, 2, 4])
        assert colorbar.get_ylabel() == "(Measured - fitted) / measured (%)"
        return original_savefig(figure, *args, **kwargs)

    monkeypatch.setattr(Figure, "savefig", check_colorscale)
    output = tmp_path / "review"
    result = render_saved_figures(model_path, root, output)
    figure = result["2611261811_temp_bias_fit_ch0.png"]
    assert figure["points"] == 4
    assert figure["max_abs_percent"] == pytest.approx(4)
    assert figure["path"].read_bytes().startswith(b"\x89PNG\r\n\x1a\n")

    changed = l1 / "0_fit_results.l1.json"
    rows = json.loads(changed.read_text())
    rows[0]["center"] *= 1.1
    changed.write_text(json.dumps(rows))
    with pytest.raises(ValueError, match="inputs and saved residuals disagree"):
        render_saved_figures(model_path, root, tmp_path / "changed")
