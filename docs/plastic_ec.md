# 10B 与 11B 塑闪高能 EC

10B 和 11B 的 CH3 为塑料闪烁体。新预设按每次采集记录事件、HK、物理通道、曝光和对应本底。200 keV 及以上的 CH3 放射源 γ 能线使用康普顿谱模型。TB 仍用原有处理流程。当前两颗载荷的 TB 包提供 CH0–2 温偏系数，CH3 本轮使用实测 ADC，同时记录未作温偏校正。

| 载荷 | 事件与 HK | 索引 | 放射源与本底采集 |
| --- | --- | --- | --- |
| 10B | WF560／HK106，脉冲幅度 `data_max-data_base/4`，温度采用有符号 raw/256，偏压按负载电流修正 | TB 64，X 射线 80 | Cs137 073／075，Co60 077／078，Na22 085／086，Am241 089／090 |
| 11B | WF560／HK139，温度 `raw/100−273.15`，偏压 `V_raw/1000−499×I_raw×10⁻⁶` | 共享元数据确认 TB 54，X 射线 88 | 1 月 19 日的 Cs137 063／064、Na22 067／068、Co60 069／070、Am241 071／072，前者为 CH0–2，后者为 CH3，共用本底 062 |

源与本底按各自物理通道的 SCI 100 MHz 计数器跨度换算到 `counts/(s·ADC)`。拟合使用展宽后的 Klein–Nishina 反冲电子谱，加局部线性连续谱。每条 γ 能线保留原 γ 能量作为选点身份，电子端点的沉积能量用于刻度。双线共享同一增益，刻度时每份源谱具有相同的总权重。CH3 线性刻度只覆盖所用康普顿边的道址范围，输出包括点数、源谱数、R² 和能量残差。

在 GRID 的独立个人工作区运行，`--shared-root` 用于 11B 的 TB 文件配对索引。

```bash
python -m calibration_lib.tools.run_plastic_calibration \
  --workspace ~/calibration-workbench/reviews/plastic/workspace11 \
  --payload 11B --raw-root /lime/GRID/calibration/cali_data/raw/11B/raw_data \
  --shared-root /lime/GRID/calibration/cali_data/11B \
  --layers TB_L0 TB_L1 TB_L2 EC_L0 EC_L1
```

打开该工作区的工作台，在 EC 源谱编辑器核对 γ 能线、谱文件、物理通道和窗口。完成源谱核对后，从 EC 拟合层运行全量拟合，再生成 EC 刻度。11B Co60 的 CH3 初次拟合可用 4000–7400 ADC 作为复核窗。若程序停在某一层，可用 `--run-id` 与 `--layers` 从该层继续。任务目录中的 `input-index.json`、`calibration-review.json` 和各作业日志保存本次使用的文件与结果。

方法参考 [Compton Edge Convolutional Model and Algorithm for Energy-channel Calibration](https://arxiv.org/abs/2404.06950) 和 [Temperature quenching in LAB based liquid scintillator](https://doi.org/10.1140/epjc/s10052-017-5484-3)。
