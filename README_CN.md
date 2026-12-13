# NormCouple-Tx：从公开数据复现论文 3

[English README](README.md) · [表与图的数值来源](OUTPUT_MAP.md) · [复现与验证范围](VALIDATION.md)

这套代码对应现稿的 5 张主图、5 张补图、图形摘要及补表 S1–S23。V3.0.1 是基础流程的归档，不包含本次新增的事件定位。V2.2.2 是使用旧编号的上游依赖。

**本次投稿图件**：原五阶段先产生基础结果，随后按 [06_events](06_events/README.md) 完成第六阶段。基础流程的 Figure 2 和图形摘要是中间产物；请使用下方带 `--event-source` 的命令生成投稿版。`events` 指第六阶段的输出目录。若只想复核补表和重画新图，可用投稿补充文件 3 单独提供的 `figure_inputs`；GitHub 代码目录不含已拟合结果。

按顺序运行：下载数据 → 处理计数和参考 → 拟合与模拟 → 导出数值表 → 作图。程序不需要主稿、投稿 Excel 或任何现成图。标签中的基因数、跨阈值数、误差和区间来自同一次分析输出；缺少结果时停止。预设基因清单、样本注释和研究参数是输入，不是实验结果。

**先试一条完整路线：**

```bash
bash environment/setup.sh "$HOME/nct-envs" core
export NCT_ENVS="$HOME/nct-envs"
work="$HOME/nct-blood-flow"
bash run.sh doctor --track blood --track flow
bash run.sh all --work "$work" --track blood --track flow
"$NCT_ENVS/audit/bin/python" -B tests/compare_run.py "$work"
```

**服务器全量运行：** 用 Linux，工作目录放在代码目录外。参考库重建本身至少需要约 35 GB；完整基准、原始数据和拟合结果还要额外空间。已有符合版本的环境不必重装。

```bash
bash environment/setup.sh "$HOME/nct-full-envs" full
export NCT_ENVS="$HOME/nct-full-envs"
# 改为服务器已有、版本匹配的研究 R 库（主库在前，MuSiC 补充库在后）。
export NCT_BANK_R_LIBS="/data/R_library:/data/music_library"
export NCT_VOOM_LIBS="$NCT_BANK_R_LIBS"
work="$HOME/nct-full-run"
bash run.sh doctor
bash run.sh all --work "$work" --workers 12
bash run.sh combine-figures --work "$work"
"$NCT_ENVS/audit/bin/python" -B tests/compare_run.py "$work" --full
```

安装脚本创建独立基础环境，不会自动装齐历史研究库里的 MEAD、MuSiC、DESeq2 等专用包。全量运行需要 R 4.4.2 和 4.5.3 的不同配置；如采用自有解释器，见 `run.sh` 中的环境变量。不要以相近版本代替，也不要把小规模软件检查当作正式研究结果。

- 下载链接和原始文件 SHA-256：`01_download/sources.json`。用 `bash run.sh catalog` 可以按分析线列出；本地若有同一公开文件，用 `--mirror 目录`。
- 若旧数据散落在服务器子目录，给 `download` 或 `all` 加 `--cache-root 旧数据根目录`（可重复）。同时识别代码中的文件名和原始发布名，只复用 SHA-256 完全相同的原始对象，来源记入新工作目录的 `raw/acquisition.json`。预先盘点可运行 `python 01_download/cache.py --cache-root 旧目录 --output cache_report.json`，该命令不下载、不改旧文件。已准备好全部原始对象和固定版本上游代码时，用 `--offline` 禁止下载。
- 全量验收用 `tests/compare_run.py 工作目录 --full`：八条分析线、voom、edgeR、五张主图、五张补图和图形摘要缺一项都不会通过。只查已完成的子集时不要加 `--full`。
- 五个阶段对应 `01_download` 到 `05_figures`。无 `--track` 时全跑八条分析线，包含 voom 和 edgeR。只跑皮层/血液时，用 `--with-voom` / `--with-edger` 显式包含对应分支。voom 使用 R 4.5.3 的 `NCT_VOOM_LIBS`；若独立 edgeR 核查需要额外包，可用 `NCT_EDGER_LIBS` 指定 R 4.4.2 的库，勿混用。
- 数值表在工作目录的 `tables/<分析线>/`；每个目录有记录原始结果路径和行数的索引。图在 `figures/`，全量合图在 `paper_outputs/`。复现输出和中间大矩阵不上传到 GitHub。

已有完整运行结果（含皮层 voom）时，可单独重绘全部 11 张图。将 `NCT_PLOT_PYTHON` 设为绘图解释器（Matplotlib 3.10.1、NumPy 2.2.6、SciPy 1.15.3）并运行：

```bash
"$NCT_PLOT_PYTHON" -B 05_figures/draw.py artwork "$work/results" "$work/artwork" --verify-seals --event-source "$events/source"
```

该命令核对输入文件哈希以及皮层设计与拟合的对应关系，不读现成图、稿件或投稿 Excel。输出包括 PDF、PNG 及数值 CSV。线性网格的首次观测分歧不是精确跨越时间；ASCL1 的清单是一组达到最小数目的同行替换，不代表唯一解。
- `paper_outputs/endpoint_peer_comparison.csv` 按六组端点拟合统计：只换目标基因原始 p 值是否足以复现其跨阈值。汇总行是事件数，不是去重基因数。已有验收通过的拟合，可单独运行 `python -B 04_export/tables.py "$work/results" "$work/endpoint_peer_comparison.csv"`，不必重跑模型。
