# 工作台教程

[清华 GitLab Wiki](https://git.tsinghua.edu.cn/litao24/GRID_Calibration_Lab/-/wikis/home) · [项目首页](../../README.md)

| 页面 | 内容 |
| --- | --- |
| [教程首页](Home.md) | 阅读顺序、首次跑通、数据 / 预设 / 任务 / TB 包的关系 |
| [安装与连接](Server-Setup.md) | 个人服务器环境、共享目录软链接、服务、SSH 转发和更新 |
| [数据与预设](Data-and-Presets.md) | 目录、载荷、XML、换算、文件规则、四份 YAML 与版本复用 |
| [分层输入与结果复用](Layer-Inputs.md) | 三类来源、局部输入、采用结果与依赖更新 |
| [TB 温偏标定](TB-Calibration.md) | 解包、通道、拖窗、局部拟合、曲面、三维残差与屏蔽恢复 |
| [EC 能量标定](EC-Calibration.md) | 选择 TB 包、校正、多峰、Co60 联合拟合、刻度和分辨率 |
| [复核与结果](Review-and-Results.md) | 保存、比较、JSON / 图预览、运行记录及重开恢复 |
| [常见问题](Troubleshooting.md) | 连接、配对、CRC、窗口、拟合与依赖排查 |

## 维护教程

本目录保存 Wiki 的 Markdown 源文件，随实现一同审查和提交。成员使用的清华 GitLab Wiki 有独立仓库。

```bash
git clone git@git.tsinghua.edu.cn:litao24/GRID_Calibration_Lab.wiki.git ../GRID_Calibration_Lab.wiki
```

将八篇正文和侧栏复制到 Wiki 检出目录。GitLab 首页使用 `home.md`，侧栏使用 `_sidebar.md`，其余正文保留原文件名。Wiki 页面链接使用发布后的路径，例如 `Layer-Inputs` 或 `home`。指向代码仓库的文档和图片在发布时改为 GitLab 的 `/-/blob/<branch>/` 和 `/-/raw/<branch>/` 链接。源码索引 `README.md` 和 GitHub 专用 `_Footer.md` 留在代码仓库。

提交并推送 Wiki 的默认分支。发布后从 Wiki Git 仓库读取远端提交，核对页面、标题锚点和项目内链接。

新增或修改按钮说明时，核对实际 UI 标签；修改安装说明时，在新个人目录验证命令；更新 Co60 等科学配置时，写明适用的数据、模型与版本创建方法。
