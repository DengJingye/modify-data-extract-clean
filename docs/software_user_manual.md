# 单分子修饰区随机序列与电信号对齐提取软件使用手册

## 第一章 软件概述

单分子修饰区随机序列与电信号对齐提取软件是一款面向长读长单分子测序数据的命令行分析工具。软件用于在测序 read 中定位固定锚点 A 与固定锚点 B 之间的目标 insert 区域，提取“14 nt 随机序列 + 修饰区域 + 14 nt 随机序列”，并同步输出该区域对应的 movetable 片段和解码后的 CCF5 电信号片段。

软件主要服务于单分子修饰检测、随机序列质控、信号片段建模和后续机器学习数据集构建等场景。软件不包含 GUI 图形界面，用户通过 Linux 终端命令提供输入路径、输出路径、锚点错配阈值、修饰区域序列和批量处理参数，程序自动完成数据读取、区域定位、信号切片、结果导出和合理性验证。

## 第二章 软件功能

### 2.1 锚点定位

软件在每条 read 上使用滑窗 Hamming 匹配固定锚点 A 与固定锚点 B。默认情况下，锚点 A 允许 3 个错配，锚点 B 允许 5 个错配。软件同时支持正向 A...B 结构和反向互补结构，并优先选择错配总数更少、insert 长度更合理的候选区域。

### 2.2 insert 区域提取

锚点定位完成后，软件仅输出固定锚点之间的 insert 区域，不输出固定 A/B 锚点本身。默认目标结构为左侧 14 nt randomer、中间修饰区域和右侧 14 nt randomer。用户可以通过 `--modified-region` 指定期望修饰区域，例如 `CG`。

### 2.3 movetable 与电信号对齐

软件通过 read ID 将序列 BAM、movetable BAM 和 CCF5 信号文件中的记录对应起来。随后读取 movetable BAM 中的 `MV` 标签，将 read 上的碱基坐标转换为 move 坐标，再根据 CCF5 信号长度估计每个 move 对应的采样点数，最终截取与 insert 区域对应的电信号片段。

### 2.4 批量处理

软件支持对一个目录下的全部 `*.ccf5` 文件进行批量处理。批量模式下，每个 stem 单独生成一个输出目录，并在总输出目录下生成 `batch_run_report.json`，记录成功处理的 tile、缺失输入文件的 tile 和整体运行情况。

### 2.5 结果汇总与合理性验证

软件提供批量结果统计功能，可统计每个 BAM tile 的扫描 read 数、成功提取 read 数和提取比例，并生成质控图。软件还提供目标 C 位点 MM/ML 标签验证功能，用于检查提取出的中心 C 是否能在原始 BAM 的 `MM:Z:C+m` 和 `ML:B:C` 标签中找到对应修饰分数。

## 第三章 系统结构

系统总体结构见 `docs/assets/system_architecture.png`。

软件由五个主要模块组成：命令行入口模块、锚点匹配模块、信号读取模块、核心提取模块和结果验证模块。命令行入口负责解析用户参数；锚点匹配模块负责定位固定锚点和 insert 区域；信号读取模块负责 BAM、MV 标签和 CCF5 信号读取；核心提取模块负责生成 JSONL、FASTA、TSV 和运行报告；结果验证模块负责批量统计和 MM/ML 合理性验证。

## 第四章 安装部署

### 4.1 运行环境

软件基于 Linux 操作系统环境开发和运行，建议使用 Python 3.9 及以上版本。软件依赖 `numpy`、`pysam` 和 `tqdm`。若需要生成质控图，还需要安装 `matplotlib`。

软件不依赖数据库、Web 服务或 GPU，可在普通 Linux 服务器、高性能计算节点或本地 Linux 开发环境中运行。

### 4.2 安装方法

进入项目目录后执行：

```bash
python3 -m pip install -e .
```

安装完成后可使用以下命令查看帮助：

```bash
extract-randomer-region --help
summarize-extract-task --help
validate-insert-c-ml --help
```

### 4.3 pyccf5 配置

CCF5 信号读取依赖外部提供的 `pyccf5`。运行时需要通过 `--pyccf5-path` 指定可导入 `pyccf5` 的本地目录。

## 第五章 运行说明

本软件采用命令行方式运行，不包含 GUI 图形化交互界面。用户无需通过窗口、按钮或菜单进行操作，只需在 Linux 终端中指定输入文件路径、输出目录、锚点错配阈值、修饰区域序列和批量运行参数。程序根据这些参数自动调用各子模块，依次完成 read 扫描、锚点定位、insert 过滤、movetable 对齐、电信号解码、结果写出和统计报告生成。

单个 tile 运行示例：

```bash
extract-randomer-region \
  --stem SAMPLE_TILE \
  --out-root /path/to/5mC_CG_OUT \
  --signal-dir /path/to/5mC_CG \
  --pyccf5-path /path/to/pyccf5 \
  --out-dir output/SAMPLE_TILE \
  --max-reads 0 \
  --max-matches 0 \
  --modified-region CG
```

批量运行示例：

```bash
extract-randomer-region \
  --all-stems \
  --out-root /path/to/5mC_CG_OUT \
  --signal-dir /path/to/5mC_CG \
  --pyccf5-path /path/to/pyccf5 \
  --out-dir output/batch_all_tiles \
  --max-reads 0 \
  --max-matches 0 \
  --modified-region CG
```

也可以使用脚本模板：

```bash
OUT_ROOT=/path/to/5mC_CG_OUT \
SIG_DIR=/path/to/5mC_CG \
PYCCF5=/path/to/pyccf5 \
OUT_DIR=/path/to/output/batch_all_tiles \
LOG=/path/to/output/extract_task.log \
bash scripts/run_batch_insert_only_nohup.sh
```

运行流程见 `docs/assets/processing_workflow.png`。

## 第六章 输入数据

软件默认使用同一 stem 对应三类输入文件：

```text
{out_root}/5mC/bam/{stem}.bam
{out_root}/MOVETABLE/{stem}.bam
{signal_dir}/{stem}.ccf5
```

其中序列 BAM 用于读取 read 序列和 MM/ML 修饰标签；movetable BAM 用于读取 `MV` 标签并建立 read 碱基坐标到 move 坐标的映射；CCF5 文件用于读取原始电信号并解码为物理信号值。

## 第七章 输出结果

单个 stem 输出目录主要包含以下文件：

`records.jsonl`：主结果文件。每行包含一条 read 的 `read_id`、提取出的 insert 序列、对应电信号片段和 movetable 片段。

`matched_reads.tsv`：记录每条匹配 read 的锚点错配数、insert 起止坐标、randomer 序列、修饰区域、信号切片长度和运行状态。

`insert_sequences.fasta`：以 FASTA 格式保存提取出的 insert 序列。

`slice_manifest.tsv`：切片清单文件，便于结果追踪和人工核对。

`run_report.json`：记录运行参数、输入文件、扫描 read 数、匹配 read 数和成功写出 read 数。

批量运行时，总输出目录还会生成 `batch_run_report.json`，记录所有 stem 的处理结果。

## 第八章 结果合理性验证

### 8.1 批量提取比例统计

批量运行完成后，可执行：

```bash
summarize-extract-task \
  --input output/batch_all_tiles/batch_run_report.json \
  --out-dir output/extract_task_stats
```

该命令生成每个 BAM tile 的统计表、总体汇总 JSON 和提取比例分布图，用于判断不同 tile 的提取比例是否稳定。

### 8.2 目标 C 位点 MM/ML 验证

对于 `14 nt + CG + 14 nt` 的 insert，目标 C 位于 insert 内偏移 14 的位置。验证命令如下：

```bash
validate-insert-c-ml \
  --bam /path/to/5mC_CG_OUT/5mC/bam/SAMPLE_TILE.bam \
  --matched-tsv output/batch_all_tiles/SAMPLE_TILE/matched_reads.tsv \
  --out-dir output/batch_all_tiles/SAMPLE_TILE/ml_stats \
  --target-offset-in-insert 14 \
  --ml-threshold 200
```

验证逻辑见 `docs/assets/result_validation.png`。

需要注意的是，`MM:Z:C+m` 标签中的 delta 是按照 C 碱基序号跳转，而不是按照全序列碱基位置跳转；`ML:B:C` 分数仅对应 MM 标签中列出的 C+m 位点。验证程序会输出 `target_c_ordinal` 和 `target_ml_index`，方便确认目标 C 是 read 中第几个 C，以及对应第几个 ML 分数。

代表性测试结果如下：

```text
matched reads: 786
BAM records found: 786
target C found in MM/ML: 786/786
ML > 200: 638/786
high-confidence fraction: 81.17%
ML mean: 220.46
ML median: 251.5
```

该结果说明，提取出的目标 C 位点均能在原始 BAM 的 MM/ML 标签中找到对应记录，且高置信 ML 分数占比较高，支持提取区域与原始修饰信号的一致性。

## 第九章 常见问题

### 9.1 为什么没有图形界面

本软件定位于单分子测序数据的批量处理和可重复计算场景，主要运行在 Linux 服务器和高性能计算平台。命令行方式更适合自动化管线、批量任务和长期复现实验。

### 9.2 为什么 records.jsonl 不包含固定锚点

固定锚点只用于定位目标 insert。下游分析关注的是随机序列、修饰区域和对应信号，因此主结果仅输出 insert 区域，避免固定序列干扰后续建模。

### 9.3 批量运行时部分 stem 被跳过怎么办

查看 `batch_run_report.json` 中的 `skipped` 字段。通常原因是某个 stem 缺少序列 BAM、movetable BAM 或 CCF5 文件。

### 9.4 如何判断结果是否合理

建议同时查看三类结果：第一，`run_report.json` 中的扫描 read 数和成功写出 read 数；第二，`summarize-extract-task` 生成的提取比例分布；第三，`validate-insert-c-ml` 生成的目标 C 位点 ML 分数统计。
