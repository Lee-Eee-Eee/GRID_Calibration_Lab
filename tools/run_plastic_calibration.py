"""Run indexed plastic-scintillator calibration through the Workbench processors."""

from __future__ import annotations

import argparse
import hashlib
import json
import time
from pathlib import Path

from ..workbench.plastic_presets import build_plastic_profile
from ..workbench.server import workspace_lock
from ..workbench.service import Workbench

LAYERS = ("TB_L0", "TB_L1", "TB_L2", "EC_L0", "EC_L1", "EC_L2", "EC_L3")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, required=True)
    parser.add_argument("--payload", choices=("10B", "11B"), required=True)
    parser.add_argument("--raw-root", type=Path, required=True)
    parser.add_argument("--shared-root", type=Path)
    parser.add_argument("--run-id")
    parser.add_argument("--tb-package", type=Path)
    parser.add_argument("--full-ec", action="store_true", help="Use the reviewed CH3 TB reference and mixed EC anchors")
    parser.add_argument("--refresh-preset", action="store_true")
    parser.add_argument("--continue-partial", action="store_true")
    parser.add_argument("--layers", nargs="+", choices=LAYERS, default=LAYERS)
    args = parser.parse_args()
    workspace = args.workspace.expanduser().resolve()
    workspace.mkdir(parents=True, exist_ok=True)
    with workspace_lock(workspace):
        run_layers(args, Workbench(workspace))


def run_layers(args, workbench):
    try:
        if args.run_id:
            run_id = args.run_id
            state = workbench.read(run_id)
            if state["payload"] != args.payload:
                raise ValueError(f"Task {run_id} belongs to {state['payload']}")
            if args.refresh_preset:
                profile, index = build_plastic_profile(args.payload, args.raw_root, shared_root=args.shared_root,
                                                       full_ec=args.full_ec)
                reference = state.get("acquisition_preset") or {}
                workbench.save_acquisition_preset(run_id, {
                    "preset_id": reference.get("id"), "profile": profile,
                    "name": f"{args.payload} 塑闪与晶体", "reason": "更新标定输入和塑闪预设",
                })
                (workbench.root(run_id) / "input-index.json").write_text(
                    json.dumps(index, ensure_ascii=False, indent=2), encoding="utf-8")
        else:
            profile, index = build_plastic_profile(args.payload, args.raw_root, shared_root=args.shared_root,
                                                   full_ec=args.full_ec)
            dataset = next(row for row in workbench.scan_datasets(raw_dir=str(args.raw_root))["datasets"]
                           if Path(row["raw_dir"]).resolve() == args.raw_root.resolve())
            preset = workbench.register_acquisition_preset({
                "name": f"{args.payload} 塑闪与晶体", "payload": args.payload,
                "profile": profile, "reason": "按原始采集身份、物理通道与源本底配对建立索引",
            })
            run = workbench.create(args.payload, name=f"{args.payload} · 塑闪完整标定",
                                   dataset_id=dataset["id"], preset_id=preset["reference"]["id"])
            run_id = run["id"]
            (workbench.root(run_id) / "input-index.json").write_text(
                json.dumps(index, ensure_ascii=False, indent=2), encoding="utf-8")
        root = workbench.root(run_id)
        if args.tb_package:
            workbench.select_tb(run_id, path=str(args.tb_package.resolve()))
        report_path = root / "calibration-review.json"
        report = json.loads(report_path.read_text(encoding="utf-8")) if report_path.exists() else {
            "payload": args.payload, "run_id": run_id, "jobs": [],
        }
        package = Path(__file__).resolve().parents[1]
        fingerprint = hashlib.sha256()
        for path in sorted(package.rglob("*.py")):
            if ".venv" not in path.parts:
                fingerprint.update(path.relative_to(package).as_posix().encode())
                fingerprint.update(path.read_bytes())
        report["code_sha256"] = fingerprint.hexdigest()
        print(json.dumps({"run_id": run_id, "workspace": str(workbench.workspace)}), flush=True)
        for layer in args.layers:
            if layer == "EC_L1" and not (state := workbench.read(run_id)).get("selected_tb") and state.get("tb_version"):
                package = state["tb_version"]
                matches = [version for version in workbench.tb_versions(run_id)["versions"]
                           if version["sha256"] == package["sha256"]]
                if matches:
                    workbench.select_tb(run_id, version_id=matches[0]["id"])
            spec = {"layer": layer, "representative": False}
            if layer == "TB_L1":
                spec["automatic_window"] = True
            job = workbench.submit(run_id, spec)
            while job["status"] in ("queued", "running"):
                time.sleep(.5)
                job = workbench.job(run_id, job["id"])
            report["jobs"].append({key: job.get(key) for key in ("id", "layer", "status", "error", "result")})
            report_path.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
            print(json.dumps({key: job.get(key) for key in ("id", "layer", "status", "error")}), flush=True)
            if job["status"] != "succeeded" and not (args.continue_partial and job["status"] == "partial"):
                raise SystemExit(2)
    finally:
        workbench.close()


if __name__ == "__main__":
    main()
