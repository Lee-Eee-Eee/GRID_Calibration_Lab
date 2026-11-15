# AGENTS.md

## 工作台开发与验收

- 按 [PLAN.md](PLAN.md) 选择当前任务，先确认输入、输出、涉及层级和验收用例。改动与验收结果一起更新任务状态；设计尚未确定的行为先保留可复现现象，待负责人确认后实施。
- 工作台入口在 `workbench/server.py`，界面在 `workbench/static/`，TB/EC 计算在 `tb/`、`ec/`。沿用现有处理器、数据契约和版本记录；改动窗口、依赖或产物格式时，同时核对消费该结果的下游。
- 以原始数据和共享 `products` 为只读输入。试算在独立工作区运行，配置、日志和产物写到该工作区的 `runs/`。浏览器回归使用独立临时工作区和端口；保留正在运行的成员服务与历史试算。
- 对来源或重算的改动，测试至少核对任务、文件、物理通道和输入版本。改动单通道时检查未选通道；失败检查同时区分最新尝试、待修改窗口和旧成功结果。
  - 切换到另一任务的同名 TB L0 时，选用温偏和峰位可区分的样例。重开后核对保存的来源任务、版本和通道范围，再对照质量图工况与取谱响应的实际输入路径、温偏和峰位。原样引用的文件可比较 SHA-256。点 ID、文件名和通道只能确认逻辑工况。
- 从仓库根目录按 [测试说明](tests/README.md) 运行对应检查。纯前端改动先跑 `node --test tests/frontend/*.test.cjs`；跨页面、HTTP 和保存重开的行为按说明启用浏览器用例。记录实际命令、提交、结果和样例来源；历史结果、自动测试及本人操作分别登记。
- 修改启动、配置或操作方式时，同步更新 [README.md](README.md) 或 [教程源码](docs/wiki/README.md) 中受影响的步骤。发布 Wiki 时分别核对代码仓库和 Wiki 的提交与入口。

## 规则使用记录

- 2026-11-15 · 在 `5df5377` 上复核跨任务输入。依照共享数据只读与独立试算规则，用 `tests/test_tb_first_fit.py` 的 `l0()` 在临时工作区生成两份同名 Parquet，通过独立端口的 `POST /layer-inputs` 仅绑定 CH2。依照输入版本规则，重开后分别读取 `/layer-inputs`、`/l1-overview` 和 `/spectrum`。`10B:case:2` 的质量图仍为 22 °C、28 V，取谱返回所选版本的 42 °C、29.2 V，最高计数 bin 从 2193 ADC 变为 4191 ADC。已核对返回文件摘要与所选输入一致，CH0 响应和两份输入摘要均与绑定前相同。换源时的质量图归属留待确认。

## Git 协作约定

本仓库使用两个远程：

- `origin`：`https://github.com/Lee-Eee-Eee/GRID_Calibration_Lab.git`
- `tsinghua`：`git@git.tsinghua.edu.cn:litao24/GRID_Calibration_Lab.git`（SSH 认证；项目页面：`https://git.tsinghua.edu.cn/litao24/GRID_Calibration_Lab`）

用户说“push”时，默认将**当前本地分支**以同名分支分别推送到 `origin` 和 `tsinghua`。

1. 先检查当前分支、已有改动和两个远程的最新历史。远端同名分支存在时，确认其提交已包含在本地待推送历史中；有远端独有提交时先核对并整合。远端没有同名分支时可以新建。
2. 分别执行普通推送，使用明确的同名 refspec：`git push origin HEAD:refs/heads/<当前分支>` 和 `git push tsinghua HEAD:refs/heads/<当前分支>`。不强推，不顺带推送其他分支或标签。
3. 保留已有上游关系，不使用 `-u` / `--set-upstream`，不修改 `branch.*.remote` 或 `branch.*.merge`。
4. 每端推送后，分别用 `git ls-remote --heads <远程> refs/heads/<当前分支>` 核对目标提交编号与本地 `HEAD` 相同。最终逐项报告两个远程的结果；只有两端都验证一致才算双远程同步完成。
5. 提交时只暂存本次任务文件，保留其他已有改动和未跟踪文件。

默认仍仅在本地提交；用户要求“push”时执行上述双远程同步。
