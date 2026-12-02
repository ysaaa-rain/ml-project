# motif 实验输出目录说明

本目录保存各模型在冻结防泄漏数据集上的正式聚合结果、位置先验、评估表与出版级图表。原始 FASTA 序列、二进制权重文件（`.pt`）、包含受限来源序列的逐位点扫描文本及中间 HTML/XML 文件均由仓库过滤规则留在本地，不纳入公开结果集。

## 目录结构索引

### 1. [`pa_dualcnn_benchmark/`](pa_dualcnn_benchmark/)（核心基准与完整结论输出）
- **文字汇总文档**：
  - [`summary.md`](pa_dualcnn_benchmark/summary.md)：实验 1–4 核心数据表与 24 个双验证基序摘要
  - [`extended_summary.md`](pa_dualcnn_benchmark/extended_summary.md)：实验 5、实验 6 与探索性调控语法建模数据摘要
  - [`audit_followup_summary.md`](pa_dualcnn_benchmark/audit_followup_summary.md)：7 方法参数公平性敏感性、大肠杆菌召回归因、8 组小众 $\sigma$ 5 折交叉验证、实验 5 生物学标杆、调控语法 6 档权衡及漏检解剖
- **实验 1–4 主表**：`main_table1_six_species.tsv`、`main_table1_six_species_all_runs.tsv`、`main_table2_rq1_known_novel.tsv`、`main_table3_rq2_sigma.tsv`、`main_table4_rq3_transfer.tsv`、`per_motif_holdout_dev_tests.tsv`、`pa_dualcnn_verified_motifs.tsv`、`rq1_tomtom_cosine_matches.tsv`、`rq2_sigma_spacers.tsv`、`rq2_sigma_logo_manifest.tsv`、`rq3_cross_species_matrix.tsv`、`exp3_model_component_ablation.tsv`、`exp3_four_step_ablation.tsv`
- **实验 5 / 6 / 调控语法扩展表**：`exp5_strength_method_comparison.tsv`、`exp5_strength_per_motif.tsv`、`exp6_cooccurrence_six_species.tsv`、`exp6_cooccurrence_summary.tsv`、`exp6_sigma_combinations.tsv`、`exp_grammar_rules.tsv`、`exp_grammar_holdout.tsv`、`exp_grammar_external.tsv`、`exp_grammar_strength_tiers.tsv`
- **公平性审计与深入诊断表**：`audit1_*.tsv`、`audit2_*.tsv`、`audit3_*.tsv`、`audit4_*.tsv` 共 13 份全量明细表
- **图表目录 (`figures/`)**：`fig1_six_species_benchmark.png` 至 `fig9_exp3_four_step_ablation.png`（含 `fig3b_rq2_sigma_logos.png` 总览与 `figures/sigma_logos/` 下 10 张逐 $\sigma$ 组 Rank-1/Rank-2 序列 Logo，均 300 DPI）
- **TJU 公开基序权重**：`pa_dualcnn/tjupan_*/seed_*/` 下的 `motifs.meme`、`position_priors.json`、`decisions.json` 与 `cnn_shift/tjupan_*/seed_*/motifs.meme`

### 2. [`tju_streme_v2_20261008/`](tju_streme_v2_20261008/)
- TJU 六物种在 `natural_control` 与 `dinucleotide_null` 双背景下的标准化 `STREME` 基线输出、`streme.txt` 矩阵与 `run_manifest.json` 校验清单。
