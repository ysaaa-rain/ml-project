# PR01-02：多物种细菌启动子调控模式发现

本项目围绕多物种细菌启动子的调控基序发现、$\sigma$ 因子特异性识别、跨库泛化及表达强度关联展开研究，提出面向转录起始位点坐标与前向链约束的双对照位置感知卷积网络 `PA-DualCNN`，并在防同源泄漏基准上完成与传统生物信息学工具及序列表示模型的系统对比。

---

## 一、核心文档与结果导航

| 类别 | 文件与目录 | 内容说明 |
| :--- | :--- | :--- |
| **实验方法与完整结论** | [`reports/实验方法与结果详解.md`](reports/实验方法与结果详解.md) | `PA-DualCNN` 原理、7 种方法参数核验、实验 1–6 及探索项全文解析与配图说明 |
| **数据集与防泄漏说明** | [`docs/数据构建与划分说明.md`](docs/数据构建与划分说明.md) | 六物种 TJU、RegulonDB、DBTBS 与表达强度数据集的构建口径、同源隔离与 $\sigma$ 目录清单 |
| **主评测汇总数据** | [`results/motif/pa_dualcnn_benchmark/summary.md`](results/motif/pa_dualcnn_benchmark/summary.md) | 实验 1–4 核心汇总表与 24 个双验证基序列表（`main_table1..4.tsv`） |
| **功能强弱与语法汇总** | [`results/motif/pa_dualcnn_benchmark/extended_summary.md`](results/motif/pa_dualcnn_benchmark/extended_summary.md) | 实验 5 强度关联、实验 6 共现间距、形式化调控语法汇总表 |
| **公平性与稳健性审计表** | [`results/motif/pa_dualcnn_benchmark/audit_followup_summary.md`](results/motif/pa_dualcnn_benchmark/audit_followup_summary.md) | 7 方法控制敏感性、大肠杆菌召回剖析、8 组小众 $\sigma$ 5 折 CV、教科书天花板对照与 6 档语法权衡表 |
| **完整可视化图表** | [`results/motif/pa_dualcnn_benchmark/figures/`](results/motif/pa_dualcnn_benchmark/figures/) | `fig1` 至 `fig9`（含 `fig3b` 全 10 组 $\sigma$ 序列 Logo 与 `sigma_logos/` 单图） |
| **文档与数据目录** | [`docs/README.md`](docs/README.md) · [`results/motif/README.md`](results/motif/README.md) | 文档资产、底层哈希审计证据及实验输出目录索引 |

---

## 二、核心实验架构与关键发现

### 1. 数据基础与防泄漏标准
- **多物种主序列集**：覆盖 *B. subtilis*、*A. baumannii*、*B. japonicum*、*C. diphtheriae*、*E. coli* 与 *S. aureus* 共 6 个物种，统一标准化为相对转录起始位点 TSS 的 `[-60, +20]` 81 bp 序列。所有发现集、验证集、留出测试集（Discovery / Development / Holdout）均按近同源簇（`leakage_group`）严格隔离，实现零同源簇泄漏。
- **独立验证与机制注解集**：RegulonDB *E. coli*（含 5 组 $\sigma$ 子集与 250 条与 TJU 训练集零重叠的独立外部启动子）、DBTBS *B. subtilis*（含 5 组 $\sigma$ 子集与 462 个投影至 81 bp 窗口的实证 `-10` / `-35` 位点坐标），以及 11,353 条与训练集零重叠的大肠杆菌 50 bp `[-50, -1]` 定量表达强度启动子。
- **双对照体系**：所有基序训练、排序和统计检验均同时对照天然非启动子（`natural_control`）与保二核苷酸频次的配对随机序列（`dinucleotide_null`），剥离 AT/GC 组成偏差。

### 2. 主要横向性能对比（TJU 六物种 Holdout 均值 & 跨数据集外部验证）

| 方法 | 六物种 Holdout `AUROC_nat` | **六物种 Holdout `AUROC_shuf`** | **六物种 `Dual_AUROC`** | 核心区 (`[-45,-1]`) 命中率 | *B. subtilis* `-10` 坐标召回 (`TOP5` / `ALL`) | *E. coli* 外部 250 `Ext_Dual_AUROC` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`PA-DualCNN (PA)`** | **0.816** | **0.687** | **0.752** | **88.1%** | **70.2%** / **74.3%** | **0.748** |
| `CNN_SHIFT` | 0.762 | 0.544 | 0.653 | 71.8% | 22.0% / 31.2% | 0.650 |
| `PA-DualCNN (PWM)` | 0.719 | 0.559 | 0.639 | 69.5% | 33.0% / 34.9% | 0.637 |
| `STREME` | 0.757 | 0.519 | 0.638 | 64.3% | 15.1% / 20.6% | 0.673 |
| `ONEHOT` | 0.693 | 0.535 | 0.614 | 65.6% | 15.1% / 16.1% | 0.615 |
| `MEME` | 0.686 | 0.541 | 0.614 | 63.7% | 14.2% / 18.8% | 0.658 |
| `PROKBERT` | 0.683 | 0.509 | 0.596 | 56.8% | 1.4% / 2.8% | 0.657 |

### 3. 核心结论摘要
1. **高纯度去偏置基序发现与坐标定位**：引入前向单链约束与六区 TSS 空间金字塔池化后，`PA-DualCNN (PA)` 将抗打乱区分度 `AUROC_shuf` 从消融版 `0.559` 提高至 `0.687`，精确聚焦核心调控区（`88.1%`），并还原 *B. subtilis*（SD 序列 `AAGGAGG`、UP 元件 `CATTTATTTT`）及高 GC *B. japonicum* 专属 `-35` 元件（`TTGWCGWKGD`）。
2. **$\sigma$ 因子特异性稳健识别**：一对多专一模型在 10 个纳入 $\sigma$ 组中精准还原各因子特有结合区带（如 $\sigma^{54}$ `CTGGCAYG` `-23.5 bp`、$\sigma^{24}$ `GAACTT` `-31.5 bp` / `GTCTGA` `-9.5 bp`、`SigB` `KGGGAA` `-13.5 bp`），全部 8 个小众 $\sigma$ 组在严格 5 折同源簇隔离交叉验证中均高于 `STREME_Diff`（均值提升 `+0.084` 至 `+0.259`）。
3. **跨库一致泛化与高 GC 分化**：迁移至 RegulonDB 250 条独立外部启动子时，仅 `PA-DualCNN (PA)` 保持 `Ext_AUROC_shuf = 0.673`（基线 `0.510–0.556`）；6×6 跨物种矩阵清晰区分低/中 GC 物种间的通用调控迁移与高 GC 物种 *B. japonicum* 的特异性结构分支。
4. **表达强度对标与可调控语法闭环**：在 11,353 条去重叠启动子上，控制 GC 含量后 `PA-DualCNN (PA + Pair/Spacing)` 达到 `+0.0968` 偏相关（$p = 4.6 \times 10^{-25}$），高于教科书双盒参照（`+0.0296`）与 RegulonDB 实测标杆（`+0.0753`），最高与最低 5% 启动子表达强度相差 `1.99×`。基于学得基序与间距构造的调控语法提供 `T1`（覆盖 `97.1%`）至 `T5`（外部精确率 `95.6%`、天然富集 `21.70×`）的 6 档可控阈值梯度，未命中样本解剖表明其中多数源自原生缺 `-35` 盒的核心/延伸 `-10` 启动子与备选 $\sigma$ 启动子。

---

## 三、仓库结构与复现指南

### 1. 仓库目录组织

```text
ml-pro/
├── preprocessing/                    # 冻结 v2 数据构建与防泄漏划分管线
├── experiments/
│   ├── pa_dualcnn_benchmark/         # 核心模型、实验 1-6 与公平性审计完整源码
│   ├── pr01_02_embedding_v2/         # One-hot / ProkBERT / CNN_SHIFT 基线实现
│   └── ...
├── results/motif/
│   ├── pa_dualcnn_benchmark/         # 全部终期 TSV 汇总表、Markdown 摘要、TJU PWM 与 fig1-fig8
│   └── tju_streme_v2_20261008/       # STREME 六物种双背景基线结果
├── reports/
│   └── 实验方法与结果详解.md         # 系统实验方法与完整实证结果文档
├── docs/
│   ├── README.md                     # 文档与证据目录索引
│   ├── 数据构建与划分说明.md         # 序列坐标系、划分与 sigma 目录完整统计口径
│   ├── data_audit_evidence_20261005/ # 原始数据哈希与泄漏审计 JSON 证据
│   ├── evidence/M1M2_20261007/       # M1/M2 基础描述性统计表
│   ├── 会议纪要/                     # 小组历次会议纪要原件
│   └── 参考资料/                     # 课题相关参考文本与论文 PDF
└── tests/                            # 管线与数据处理单元测试套件
```

### 2. 核心命令

```bash
# 运行实验 1-4 主评测流水线（生成 main_table1..4 及 fig1-fig4）
python -m experiments.pa_dualcnn_benchmark.run_benchmark

# 运行实验 5、实验 6 与调控语法建模（生成 exp5/6/grammar 表及 fig5-fig6）
python -m experiments.pa_dualcnn_benchmark.run_extended_experiments

# 运行参数公平性敏感性验证、5 折簇隔离 CV、生物学天花板对照及 6 档语法梯度扫描（生成 audit* 表及 fig7-fig8）
python -m experiments.pa_dualcnn_benchmark.run_audit_followup

# 生成实验 3 模型三阶/四步消融表与 RQ2 全部 10 组 σ 因子序列 Logo（生成 exp3_*、rq2_sigma_logo_manifest.tsv、fig3b、sigma_logos/ 与 fig9）
python -m experiments.pa_dualcnn_benchmark.run_exp3_and_logos

# 运行核心单元与数据一致性测试
python -m pytest -q
```
