# 10B 与 11B 塑闪标定

10B 和 11B 的 CH3 为塑料闪烁体。最终 TB 参数包保存四通道的 `G0, k, V0, b, c`，EC 沿用同载荷 GAGG 通道的刻度及分辨率 JSON。CH3 的区别在于谱上如何取点。

| 载荷 | 事件与 HK | 工况索引 | 放射源与本底 |
| --- | --- | --- | --- |
| 10B | WF560／HK106，幅度 `data_max-data_base/4`，温度为有符号 raw/256，按负载电流修正偏压 | TB 64，X 射线采集 80 份 | Cs137 073／075，Co60 077／078，Na22 085／086，Am241 089／090 |
| 11B | WF560／HK139，温度 `raw/100−273.15`，偏压 `V_raw/1000−499×I_raw×10⁻⁶` | TB 54（共享元数据配对），X 射线采集 88 份 | Cs137 063／064、Na22 067／068、Co60 069／070、Am241 071／072，各对分别为 CH0–2 与 CH3，公共本底 062 |

## 如何取点

- **TB** 将每个 CH3 工况谱与同一批次的参考谱比较，拟合 ADC 方向的缩放。10B 的参考为 `138_observe_20C_285`（1000–2300 ADC），11B 为 `022_Cs_20_28.5_observe`（1800–3200 ADC）。同工况 CH0 峰位用于确定搜索区间，缩放系数由 CH3 实测谱决定。该系数进入现有五参数曲面；11B 使用最小化最大相对偏差目标。TB 谱形参考只定义相对响应。
- **EC 低能** 使用已确认的 X 射线光电峰。每个照射谱从同能量、下一照射工况中抽取同物理通道作为本底。预设提供已核对的 CH3 低能峰初值，由本次校正结果换算到拟合道址。其余候选仍可看谱。
- **EC 高能** 对 CH3 的 200 keV 及以上 γ 能线，用高斯展宽的 Klein–Nishina 反冲电子谱拟合。源与本底按各自 SCI 100 MHz 曝光换算到 `counts/(s·ADC)`。一张谱中的两条线共享增益，按电子端点沉积能量入刻度，按原入射 γ 能线选点。两个区域的锚点使用同一个单调的 ADC–沉积能量多项式。

康普顿方法见 [Compton Edge Convolutional Model and Algorithm for Energy-channel Calibration](https://arxiv.org/abs/2404.06950)。

## 服务器实跑

| 载荷 | 试算 | CH3 TB 最大拟合偏差 | CH3 TB 留一最大偏差 | CH3 EC 锚点与整体 R² |
| --- | --- | ---: | ---: | --- |
| 10B | `20261125-182145-6e839e7c0083` | 3.14% | 5.89% | 6 光电峰、4 康普顿边，0.99977 |
| 11B | `20261125-182158-aa161524b375` | 3.18% | 5.98% | 11 光电峰、5 康普顿边，0.99982 |

10B 的低能锚点最大残差 0.65 keV，高能端点 18.30 keV。11B 分别为 1.21 和 18.67 keV。锚点覆盖 10B 的 20–45 keV 与 11B 的 20–55 keV，下一共同锚点是 340.67 keV。10B Cs137 在完整拟合中与 Na22、Co60 的响应趋势偏离，已在本任务屏蔽，含该点的对照作业 `96de32a071e3` 保留。11B 的 90 keV CH2 在改用同物理通道本底后，自动峰位为 469.15 ADC，谱拟合 R² 为 0.9932。11B 的 `028_Cs_30_26.5_observe / CH3` 有较大谱形差异，谱和质量标记均可在工作台查看。

## 复跑与查阅

在 GRID 个人工作区用 `--full-ec` 生成带参考谱与锚点的预设，先算出 TB 包并完成 EC 温偏校正。11B 的 TB 文件配对来自 `--shared-root`。

```bash
python -m calibration_lib.tools.run_plastic_calibration \
  --workspace ~/calibration-workbench/reviews/plastic/workspace11 \
  --payload 11B --raw-root /lime/GRID/calibration/cali_data/raw/11B/raw_data \
  --shared-root /lime/GRID/calibration/cali_data/11B --full-ec \
  --layers TB_L0 TB_L1 TB_L2 EC_L0 EC_L1
```

按 [服务器部署](server_workbench.md) 打开该工作区，选择 CH3。进入 **TB → 曲面拟合**，点击曲面或残差点查看工况谱，打开“参数比较”查看最大拟合偏差和留一偏差。进入 **EC → 温偏校正** 可核对 TB 版本。在 **EC → 能线峰拟合** 检查低能光电峰及 Co60 的两条 γ 能线，必要时用拖窗局部重算。11B Co60 的未校正 ADC 初窗为 4000–7400，校正后的初窗按该文件的 CH3 增益比换算。最后运行 **EC → 能量标定**，查看统一刻度、残差及“四通道 EC”汇总文件。

继续已有试算时用 `--run-id` 和 `--layers` 指定起始层。任务目录的 `input-index.json`、`calibration-review.json`（CLI 启动的试算）及各作业日志记录输入、版本和结果。
