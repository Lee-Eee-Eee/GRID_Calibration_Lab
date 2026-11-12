# 服务器安装与浏览器连接

在 GRID 服务器上运行 Python 服务和计算，通过 SSH 转发在自己的电脑上打开浏览器。每位成员使用自己的服务器账号、虚拟环境和工作区，读取服务器上的共享数据。

下文 `grid` 是本机配置的 SSH 别名，指向本人的 GRID 服务器账号。在本地终端登录：

```bash
ssh grid
```

## 1. 在个人目录安装

在服务器终端执行。项目要求 Python 3.10 或更新版本，成员可使用 Python 3.11。下面的 GitLab SSH 地址需要**执行克隆命令的环境**能访问该仓库。若代码已检出到个人目录，可从建立虚拟环境和安装开始。

```bash
LAB_HOME="$HOME/calibration-workbench"
mkdir -p "$LAB_HOME/src" "$LAB_HOME/workspace"
git clone --branch feat/calibration-workbench \
  git@git.tsinghua.edu.cn:litao24/GRID_Calibration_Lab.git \
  "$LAB_HOME/src/calibration_lib"
python3 -m venv "$LAB_HOME/.venv"
"$LAB_HOME/.venv/bin/python" -m pip install "$LAB_HOME/src/calibration_lib[workbench]"
```

安装包名为 `grid-calibration-lib`，导入名为 `calibration_lib`。`[workbench]` 安装浏览器绘图所需的 Plotly。用下面两条命令核对安装位置和启动参数。

```bash
"$LAB_HOME/.venv/bin/python" -c "import calibration_lib; print(calibration_lib.__file__)"
"$LAB_HOME/.venv/bin/python" -m calibration_lib.workbench.server --help
```

输出应位于自己的 `$HOME/calibration-workbench/.venv/` 下。

服务器未配置 GitLab 仓库访问时，可在有访问权限的机器构建 wheel，再上传到服务器的个人目录安装。 [wheel 安装方式](../server_workbench.md)

## 2. 登记共享数据

14B / 15B 的共享根目录为 `/lime/GRID/calibration/cali_data`。准备命令读取其 `raw/14B`、`raw/15B` 和对应产品目录。在启动个人服务前执行：

```bash
"$LAB_HOME/.venv/bin/python" -m calibration_lib.tools.server_workspace \
  --workspace "$LAB_HOME/workspace" \
  --data-root /lime/GRID/calibration/cali_data \
  --create-runs
```

命令在个人工作区建立 `raw` 和 `shared-products` 软链接，登记默认目录与 14B / 15B 读取预设。`--create-runs` 同时创建可在浏览器打开的任务。再次执行时使用已有的匹配预设与任务。若在界面中手动建任务，可省去 `--create-runs`。

目录关系如下：

```text
~/calibration-workbench/
├── src/calibration_lib/        # 个人代码检出
├── .venv/                     # 个人 Python 环境
└── workspace/
    ├── raw -> /lime/GRID/calibration/cali_data/raw
    ├── shared-products -> /lime/GRID/calibration/cali_data
    └── runs/
        ├── datasets.json
        ├── _presets/          # 可复用读取预设及版本
        ├── _index/            # 数据、试算和产品关联
        └── <run_id>/          # 每份试算的配置、任务与结果
```

原始事件留在服务器，任务、修订和新产品写入个人 `workspace/runs/`。其他载荷或单独的数据目录可通过界面登记。 [数据与读取预设](Data-and-Presets.md)

## 3. 启动个人服务

为服务选择服务器上的空闲端口，下面以 **18780** 为例。希望退出 SSH 后服务继续运行时，先在服务器建立个人 `tmux` 会话。

```bash
tmux new -s grid-calibration
```

在该会话内执行启动命令：

```bash
LAB_HOME="$HOME/calibration-workbench"
LAB_PORT=18780
"$LAB_HOME/.venv/bin/python" -m calibration_lib.workbench.server \
  --workspace "$LAB_HOME/workspace" --port "$LAB_PORT"
```

终端会打印监听地址和工作区路径。使用 `tmux` 时，按 `Ctrl+B` 再按 `D` 分离会话，以后用 `tmux attach -t grid-calibration` 返回。也可以在普通 SSH 终端中直接启动并保持该终端连接。

每个工作区使用一个服务进程。若端口被其他服务占用，选择新的 `LAB_PORT`。若这个工作区已有个人服务，使用它的监听端口建立转发。

## 4. 在本地建立 SSH 转发

在自己的电脑上另开终端，建立转发：

```bash
ssh -N -L 127.0.0.1:18780:127.0.0.1:18780 -o ExitOnForwardFailure=yes -o ServerAliveInterval=20 grid
```

保持该终端打开，在浏览器访问 `http://127.0.0.1:18780/`。如需检查隧道与服务，可在同一地址打开 `/api/health`，应得到 `{"status":"ok"}`。

`-L` 的前两项是本地监听地址和端口，后两项是服务器侧的目标地址和服务端口。例如服务启动时使用 18766，本地端口可单独选为 28765：

```bash
ssh -N -L 127.0.0.1:28765:127.0.0.1:18766 -o ExitOnForwardFailure=yes -o ServerAliveInterval=20 grid
```

此时浏览器打开 `http://127.0.0.1:28765/`。转发断开后可以重建隧道，并打开同一服务和任务。

## 5. 开始操作与日常更新

进入界面后，先选择载荷和任务。使用自己的数据时，打开顶部 **选择数据 / 产品**，登记目录并核对读取预设。 [数据与读取预设](Data-and-Presets.md)

更新版本时，在自己的服务完成当前任务后退出服务，再在服务器执行：

```bash
LAB_HOME="$HOME/calibration-workbench"
git -C "$LAB_HOME/src/calibration_lib" pull --ff-only
git -C "$LAB_HOME/src/calibration_lib" rev-parse --short HEAD
"$LAB_HOME/.venv/bin/python" -m pip install --upgrade "$LAB_HOME/src/calibration_lib[workbench]"
```

上述命令适用于按第 1 节克隆并跟踪开发分支的检出。记下打印的提交编号，再以同一 `--workspace` 和端口启动个人服务。

若只需重建个人目录索引，可执行：

```bash
LAB_HOME="$HOME/calibration-workbench"
"$LAB_HOME/.venv/bin/python" -m calibration_lib.tools.server_workspace \
  --workspace "$LAB_HOME/workspace" --refresh-index
```

该命令从个人状态文件重建数据来源与任务的关联。开发检查和独立浏览器回归的命令见 [测试说明](../../tests/README.md)。

[数据与读取预设](Data-and-Presets.md) · [TB 标定](TB-Calibration.md) · [EC 标定](EC-Calibration.md)
