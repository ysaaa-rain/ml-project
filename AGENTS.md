# Repository instructions

## 当前研究架构与核心入口

本项目为多物种细菌启动子调控模式发现系统，采用严格防泄漏的冻结数据集与双对照基准评测流水线：

- **冻结数据源**：`data/processed/pr01_02_data_v2/`
  - TJU 六物种 81 bp（相对 TSS `[-60, +20]`）为主序列源，按 `leakage_group` 同源簇严格隔离 Discovery、Development 与 Holdout，配套 `natural_control` 与保二核苷酸配对 `dinucleotide_null` 双负对照。
  - RegulonDB *E. coli* 提供 $\sigma$ 因子特异性子集与 250 条（242 独立簇）非重叠外部验证集。官方 GFF3 `Sequence` 字段本身为转录方向，不得再对负链记录做二次反向互补。
  - DBTBS *B. subtilis* 提供基于 `NC_000964.2` 校准的 $\sigma$ 因子子集及与 RegulonDB 合计 462 个精确投影 `-10` / `-35` 真实坐标，用于机制注释与坐标恢复评估。
  - *E. coli* 定量表达强度数据集（`E_coli.txt` 50 bp `[-50, -1]`）剔除与 TJU Discovery 重叠样本后保留 11,353 条，用于启动子功能活性关联。
- **主实验代码**：[`experiments/pa_dualcnn_benchmark/`](experiments/pa_dualcnn_benchmark/)（`model.py`、`run_benchmark.py`、`run_extended_experiments.py`、`run_audit_followup.py`、`run_exp3_and_logos.py`）。
- **权威文档与结果入口**：
  - 项目总览：[`README.md`](README.md)
  - 方法与完整结果详解：[`reports/实验方法与结果详解.md`](reports/实验方法与结果详解.md)
  - 数据构建与 $\sigma$ 分组统计口径：[`docs/数据构建与划分说明.md`](docs/数据构建与划分说明.md)
  - 实验原始表与图表：[`results/motif/pa_dualcnn_benchmark/`](results/motif/pa_dualcnn_benchmark/)

## 统一实验与发布约束

1. **实验 2 口径一致性**：所有单次 Holdout AUROC 均以仅由 Discovery 排定的 Rank-1 基序为准（`RegulonDB Sigma32` = `0.849`、5 折 CV `0.902 ± 0.057`；`DBTBS SigE` = `0.901`、5 折 CV `0.886 ± 0.062`）。纳入条件为总正样本数 `>= 20`（等价于 Discovery `>= 14`），所有 Holdout 显著性与 AUROC 均以 `leakage_group` 独立簇为单位计算（如 `Sigma38` 为 16 条序列 / 15 个独立簇）。
2. **数据与信息隔离**：所有训练、阈值校准与特征排序仅限 Discovery 分区完成，不得使用验证集、测试集或外部集重发现与调参。
3. **公共仓库发布边界**：不得将受限来源的原始或逐位点序列（`*_other_disc.fasta`、`sites.tsv`、`sequences.tsv`）与二进制模型权重（`*.pt`）提交至 GitHub 公共分支。同步远端前核查 `git status` 并确保临时目录零残留。

## PowerPoint default workflow

For any task that creates, edits, redoes, polishes, lays out, reproduces, or visually reviews PowerPoint, PPT, PPTX, slides, or decks, default to loading and following `$ppt-quality-loop`.

Unless the user explicitly requests file-only output or explicitly declines visual review, when PowerPoint MCP is available do not declare PowerPoint work complete without real PowerPoint screenshot visual verification.
