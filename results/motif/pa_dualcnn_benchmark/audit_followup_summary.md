# 定向公平性审计与补强分析报告 (Modules 1-4)

耗时: 359.5 s | 数据基准: 冻结 v2 防泄漏划分 | 无新增无关模型

## 1. 实验 1-4 参数公平性审计与大肠杆菌召回率诊断
### 1A. 7 个对比方法全参数对照表
| method | paradigm | common_split_window | common_eval_protocol | discovery_control | configured_width | actual_width_range | extraction_cap | actual_raw_pool_mean_range | actual_dedup_pool_mean_range | scanning_strand | positional_constraint | training_optimization |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| MEME | Classic generative EM (zoops, mhg) | Frozen v2 Discovery/Dev/Holdout (0 cluster leak); 81bp [-60,+20] | Discovery dual_margin rank; cos0.85 dedup; TOP5 Holdout; Discovery q90/q95 thr | natural_control | minw=5, maxw=15 | 5-15 bp | nmotifs=10 | 10.0 [10-10] | 9.5 [9-10] | Double (+/-) | None (full 81bp) | No neural weights |
| STREME | Classic suffix-tree (Fisher) | Frozen v2 Discovery/Dev/Holdout (0 cluster leak); 81bp [-60,+20] | Discovery dual_margin rank; cos0.85 dedup; TOP5 Holdout; Discovery q90/q95 thr | natural_control | minw=5, maxw=15 | 5-15 bp | nmotifs=10, thresh=0.05 | 10.0 [10-10] | 9.3 [8-10] | Double (+/-) | None (full 81bp) | No neural weights |
| ONEHOT | 4xW linear window + k-means | Frozen v2 Discovery/Dev/Holdout (0 cluster leak); 81bp [-60,+20] | Discovery dual_margin rank; cos0.85 dedup; TOP5 Holdout; Discovery q90/q95 thr | natural_control | W=10 fixed (windows=[6..16]) | 10-10 bp | k=24 clusters, min_sup=20 | 24.0 [24-24] | 14.8 [8-21] | Double (+/-) | None (full 81bp) | PCA-24 + k-means (s20261005/06) |
| PROKBERT | ProkBERT-mini L6 + k-means | Frozen v2 Discovery/Dev/Holdout (0 cluster leak); 81bp [-60,+20] | Discovery dual_margin rank; cos0.85 dedup; TOP5 Holdout; Discovery q90/q95 thr | natural_control | W=10 fixed (windows=[6..16]) | 10-10 bp | k=24 clusters, min_sup=20 | 18.4 [12-22] | 8.8 [4-12] | Double (+/-) | None (full 81bp) | PCA-24 + k-means (s20261005/06) |
| CNN_SHIFT | LocalCNN (24 filters) + IC shift | Frozen v2 Discovery/Dev/Holdout (0 cluster leak); 81bp [-60,+20] | Discovery dual_margin rank; cos0.85 dedup; TOP5 Holdout; Discovery q90/q95 thr | natural_control | K=12 fixed, shift in [-2,2] | 12-12 bp | 24 filters, q90 act, min_sup=10 | 22.3 [13-24] | 18.9 [8-24] | Double (+/-) | None (full 81bp) | 80 epochs, bs=64, lr=5e-3 (s20261005/06) |
| PA-DualCNN (PWM) | PADualCNN ablation (no pos/strand prior) | Frozen v2 Discovery/Dev/Holdout (0 cluster leak); 81bp [-60,+20] | Discovery dual_margin rank; cos0.85 dedup; TOP5 Holdout; Discovery q90/q95 thr | natural_control + dinuc_null | kernels (8,10), IC trim [6,10] | 6-10 bp | 32 filters, q90, min_sup=20, cos0.88 | 22.4 [16-27] | 21.3 [15-27] | Double (+/-) | None (ablation) | 40 epochs, bs=64, lr=3e-3, L1=1e-4 |
| PA-DualCNN (PA) | PADualCNN full (6-zone + forward + prior) | Frozen v2 Discovery/Dev/Holdout (0 cluster leak); 81bp [-60,+20] | Discovery dual_margin rank; cos0.85 dedup; TOP5 Holdout; Discovery q90/q95 thr | natural_control + dinuc_null | kernels (8,10), IC trim [6,10] | 6-10 bp | 32 filters, q90, min_sup=20, cos0.88 | 22.4 [16-27] | 21.3 [15-27] | Forward (+ only) | Discovery [pos_min, pos_max] | 40 epochs, bs=64, lr=3e-3, L1=1e-4 |

### 1B. 控制变量公平性重跑敏感性对照 (TJU 六物种 Holdout TOP5 均值 + RQ2 nmotifs=15 核查)
| variant_group | method_variant | strand | pos_rate | nat_rate | pos_minus_nat | shuf_rate | pos_minus_shuf | auroc_nat | auroc_shuf | dual_auroc | core_zone_frac_hits |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Original Protocol | MEME [Original] | double (+/-) | 0.683 | 0.373 | 0.310 | 0.626 | 0.056 | 0.686 | 0.541 | 0.614 | 0.637 |
| Strand Ablation (Forward +) | MEME [Forward-Only] | forward (+) | 0.664 | 0.394 | 0.270 | 0.641 | 0.022 | 0.676 | 0.526 | 0.601 | 0.666 |
| Original Protocol | STREME [Original] | double (+/-) | 0.785 | 0.408 | 0.376 | 0.761 | 0.024 | 0.757 | 0.519 | 0.638 | 0.643 |
| Strand Ablation (Forward +) | STREME [Forward-Only] | forward (+) | 0.740 | 0.380 | 0.360 | 0.731 | 0.009 | 0.735 | 0.508 | 0.621 | 0.654 |
| Original Protocol | ONEHOT [Original] | double (+/-) | 0.657 | 0.380 | 0.277 | 0.591 | 0.066 | 0.682 | 0.543 | 0.612 | 0.642 |
| Strand Ablation (Forward +) | ONEHOT [Forward-Only] | forward (+) | 0.669 | 0.395 | 0.274 | 0.596 | 0.073 | 0.690 | 0.560 | 0.625 | 0.642 |
| Original Protocol | PROKBERT [Original] | double (+/-) | 0.579 | 0.317 | 0.262 | 0.550 | 0.028 | 0.690 | 0.514 | 0.602 | 0.573 |
| Strand Ablation (Forward +) | PROKBERT [Forward-Only] | forward (+) | 0.609 | 0.313 | 0.296 | 0.626 | -0.018 | 0.700 | 0.498 | 0.599 | 0.601 |
| Original Protocol | CNN_SHIFT [Original] | double (+/-) | 0.788 | 0.413 | 0.375 | 0.732 | 0.056 | 0.757 | 0.552 | 0.655 | 0.716 |
| Strand Ablation (Forward +) | CNN_SHIFT [Forward-Only] | forward (+) | 0.790 | 0.404 | 0.386 | 0.738 | 0.052 | 0.770 | 0.558 | 0.664 | 0.720 |
| Original Protocol | PA-DualCNN (PWM) [Original] | double (+/-) | 0.717 | 0.363 | 0.354 | 0.644 | 0.073 | 0.722 | 0.558 | 0.640 | 0.688 |
| Strand Ablation (Forward +) | PA-DualCNN (PWM) [Forward-Only] | forward (+) | 0.774 | 0.391 | 0.382 | 0.682 | 0.091 | 0.767 | 0.593 | 0.680 | 0.727 |
| Original Protocol | PA-DualCNN (PA) [Original] | forward (+) | 0.826 | 0.378 | 0.449 | 0.617 | 0.210 | 0.809 | 0.692 | 0.750 | 0.876 |
| Control Match (Dinuc / Dual) | MEME (Dinuc-Null, ds=+/-) | double (+/-) | 0.580 | 0.374 | 0.205 | 0.477 | 0.102 | 0.622 | 0.566 | 0.594 | 0.631 |
| Control Match (Dinuc / Dual) | STREME (Dinuc-Null, ds=+/-) | double (+/-) | 0.659 | 0.417 | 0.242 | 0.538 | 0.120 | 0.665 | 0.590 | 0.628 | 0.661 |
| Control Match (Dinuc / Dual) | STREME (Dual-Control, ds=+/-) | double (+/-) | 0.749 | 0.413 | 0.336 | 0.663 | 0.086 | 0.731 | 0.577 | 0.654 | 0.658 |
| Control Match (Dinuc / Dual) | MEME (Dinuc-Null, fwd=+) | forward (+) | 0.542 | 0.360 | 0.182 | 0.487 | 0.054 | 0.617 | 0.542 | 0.579 | 0.624 |
| Control Match (Dinuc / Dual) | STREME (Dinuc-Null, fwd=+) | forward (+) | 0.649 | 0.402 | 0.247 | 0.558 | 0.091 | 0.664 | 0.577 | 0.621 | 0.645 |
| Control Match (Dinuc / Dual) | STREME (Dual-Control, fwd=+) | forward (+) | 0.704 | 0.403 | 0.301 | 0.662 | 0.042 | 0.710 | 0.540 | 0.625 | 0.641 |
| RQ2 Sigma Cap Check (10-sigma mean AUROC) | STREME_Diff (nmotifs=5 original) -> PA-DualCNN ref | forward (+) | nan | nan | nan | nan | nan | 0.608 | 0.597 | 0.808 | -0.012 |

### 1C. E. coli (RegulonDB 46位点) vs B. subtilis (DBTBS 416位点) 生物学与坐标特征差异
| species | species_short | source_ref | element_type | n_sites | tss_center_median | tss_center_iqr | tss_center_std | tss_center_range | mean_mismatches_vs_canon | frac_exact_canon | frac_le1_mismatch | frac_ge3_mismatch | ref_pwm_total_ic_bits |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| tjupan_escherichia_coli | E. coli | RegulonDB | minus10 | 26 | -9.500 | 2.000 | 2.437 | [-16.5, -6.5] | 1.923 | 0.038 | 0.385 | 0.269 | 3.989 |
| tjupan_escherichia_coli | E. coli | RegulonDB | minus35 | 20 | -33.000 | 4.250 | 3.045 | [-38.5, -28.5] | 2.750 | 0.000 | 0.100 | 0.600 | 2.845 |
| tjupan_bacillus_subtilis | B. subtilis | DBTBS | minus10 | 218 | -9.500 | 1.000 | 1.015 | [-12.5, -5.5] | 1.248 | 0.170 | 0.642 | 0.055 | 6.423 |
| tjupan_bacillus_subtilis | B. subtilis | DBTBS | minus35 | 198 | -32.500 | 2.000 | 1.295 | [-35.5, -28.5] | 1.955 | 0.101 | 0.338 | 0.323 | 4.287 |

### 1D. PA-DualCNN (PA) 跨容差梯度 (-10/-35 坐标召回率变化) 与 E. coli 漏检归因
| species | species_short | budget | method | tol_bp | recall_minus10 | recall_minus10_at_q90 | recall_minus35 | core_recall | precision | coord_f1 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| tjupan_escherichia_coli | E. coli | TOP5 | PA-DualCNN (PA) | 0 | 0.308 | 0.615 | 0.000 | 0.174 | 0.786 | 0.285 |
| tjupan_escherichia_coli | E. coli | TOP5 | PA-DualCNN (PA) | 2 | 0.308 | 0.654 | 0.000 | 0.174 | 0.786 | 0.285 |
| tjupan_escherichia_coli | E. coli | TOP5 | PA-DualCNN (PA) | 5 | 0.308 | 0.692 | 0.000 | 0.174 | 0.786 | 0.285 |
| tjupan_escherichia_coli | E. coli | TOP5 | PA-DualCNN (PA) | 8 | 0.346 | 0.769 | 0.000 | 0.196 | 0.857 | 0.319 |
| tjupan_escherichia_coli | E. coli | ALL | PA-DualCNN (PA) | 0 | 0.385 | 0.692 | 0.350 | 0.370 | 0.564 | 0.447 |
| tjupan_escherichia_coli | E. coli | ALL | PA-DualCNN (PA) | 2 | 0.538 | 0.846 | 0.350 | 0.457 | 0.692 | 0.550 |
| tjupan_escherichia_coli | E. coli | ALL | PA-DualCNN (PA) | 5 | 0.577 | 0.885 | 0.450 | 0.522 | 0.795 | 0.630 |
| tjupan_escherichia_coli | E. coli | ALL | PA-DualCNN (PA) | 8 | 0.577 | 0.923 | 0.450 | 0.522 | 0.846 | 0.645 |
| tjupan_bacillus_subtilis | B. subtilis | TOP5 | PA-DualCNN (PA) | 0 | 0.702 | 0.940 | 0.040 | 0.387 | 0.700 | 0.499 |
| tjupan_bacillus_subtilis | B. subtilis | TOP5 | PA-DualCNN (PA) | 2 | 0.711 | 0.950 | 0.045 | 0.394 | 0.741 | 0.515 |
| tjupan_bacillus_subtilis | B. subtilis | TOP5 | PA-DualCNN (PA) | 5 | 0.725 | 0.959 | 0.071 | 0.413 | 0.785 | 0.542 |
| tjupan_bacillus_subtilis | B. subtilis | TOP5 | PA-DualCNN (PA) | 8 | 0.743 | 0.959 | 0.096 | 0.435 | 0.830 | 0.571 |

| species | species_short | budget | total_minus10_sites | hit_tol0 | missed_tol0 | missed_outside_candidate_windows | missed_filtered_by_q95_but_hit_q90 | missed_recovered_within_5bp_tol | missed_with_ge3_mismatches_vs_TATAAT |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| tjupan_escherichia_coli | E. coli | TOP5 | 26 | 8 | 18 | 0 | 8 | 0 | 6 |
| tjupan_escherichia_coli | E. coli | ALL | 26 | 10 | 16 | 0 | 8 | 2 | 6 |
| tjupan_bacillus_subtilis | B. subtilis | TOP5 | 218 | 153 | 65 | 0 | 52 | 1 | 10 |
| tjupan_bacillus_subtilis | B. subtilis | ALL | 218 | 162 | 56 | 0 | 46 | 2 | 10 |

## 2. 实验 2 完整 σ 因子样本清单与小样本 5 折群组隔离交叉验证
### 2A. RegulonDB (6 组) 与 DBTBS (13 组) 全部目录样本量清单
| source | sigma | disc_pos | dev_pos | hold_pos | total_pos | unique_clusters | disc_other_neg | hold_other_neg | in_table3_rq2 | in_exp6_combo | status_note |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| regulondb_ecoli | Sigma24 | 45 | 8 | 13 | 66 | 66 | 715.000 | 202.000 | True | True | Included in both Table 3 RQ2 & Exp 6 combination analysis |
| regulondb_ecoli | Sigma28 | 10 | 1 | 1 | 12 | 12 | nan | nan | False | False | Excluded: Total n=12 (<20) & Discovery n=10 (<=10) |
| regulondb_ecoli | Sigma32 | 34 | 5 | 13 | 52 | 52 | 726.000 | 202.000 | True | True | Included in both Table 3 RQ2 & Exp 6 combination analysis |
| regulondb_ecoli | Sigma38 | 84 | 10 | 16 | 110 | 109 | 676.000 | 199.000 | True | True | Included in both Table 3 RQ2 & Exp 6 combination analysis |
| regulondb_ecoli | Sigma54 | 14 | 1 | 6 | 21 | 21 | 746.000 | 209.000 | True | True | Included in both Table 3 RQ2 & Exp 6 combination analysis |
| regulondb_ecoli | Sigma70 | 583 | 67 | 167 | 817 | 792 | 177.000 | 48.000 | True | True | Included in both Table 3 RQ2 & Exp 6 combination analysis |
| dbtbs_bsub | SigA | 163 | 24 | 62 | 249 | 246 | 86.000 | 20.000 | True | True | Included in both Table 3 RQ2 & Exp 6 combination analysis |
| dbtbs_bsub | SigB | 22 | 3 | 4 | 29 | 29 | 227.000 | 78.000 | True | True | Included in both Table 3 RQ2 & Exp 6 combination analysis |
| dbtbs_bsub | SigD | 5 | 3 | 1 | 9 | 9 | nan | nan | False | False | Excluded: Total n=9 (<20) & Discovery n=5 (<=10) |
| dbtbs_bsub | SigE | 22 | 2 | 9 | 33 | 33 | 227.000 | 73.000 | True | True | Included in both Table 3 RQ2 & Exp 6 combination analysis |
| dbtbs_bsub | SigF | 7 | 0 | 1 | 8 | 8 | nan | nan | False | False | Excluded: Total n=8 (<20) & Discovery n=7 (<=10) |
| dbtbs_bsub | SigG | 24 | 1 | 4 | 29 | 29 | 225.000 | 78.000 | True | False | In Table 3 RQ2; omitted from Exp 6 combination table due to tiny Holdout (n=4) & single-split non-sig |
| dbtbs_bsub | SigH | 10 | 1 | 6 | 17 | 17 | nan | nan | False | False | Excluded: Total n=17 (<20) & Discovery n=10 (<=10) |
| dbtbs_bsub | SigI | 1 | 0 | 0 | 1 | 1 | nan | nan | False | False | Excluded: Total n=1 (<20) & Discovery n=1 (<=10) |
| dbtbs_bsub | SigK | 18 | 3 | 3 | 24 | 24 | 231.000 | 79.000 | True | False | In Table 3 RQ2; omitted from Exp 6 combination table due to tiny Holdout (n=3) & single-split non-sig |
| dbtbs_bsub | SigL | 2 | 1 | 0 | 3 | 3 | nan | nan | False | False | Excluded: Total n=3 (<20) & Discovery n=2 (<=10) |
| dbtbs_bsub | SigM | 1 | 0 | 0 | 1 | 1 | nan | nan | False | False | Excluded: Total n=1 (<20) & Discovery n=1 (<=10) |
| dbtbs_bsub | SigW | 10 | 0 | 2 | 12 | 12 | nan | nan | False | False | Excluded: Total n=12 (<20) & Discovery n=10 (<=10) |
| dbtbs_bsub | SigX | 4 | 0 | 1 | 5 | 5 | nan | nan | False | False | Excluded: Total n=5 (<20) & Discovery n=4 (<=10) |

### 2B. 8 个小众 σ 分组 (Holdout n < 20) 严格 5 折同源簇隔离 CV
| source | sigma | total_pos_n | total_pos_clusters | orig_holdout_n | single_split_pa_auroc | single_split_streme_auroc | cv5_pa_mean_auroc | cv5_pa_std_auroc | cv5_pa_min_auroc | cv5_pa_max_auroc | cv5_streme_mean_auroc | cv5_streme_std_auroc | cv5_gain_pa_minus_streme |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| regulondb_ecoli | Sigma38 | 110 | 109 | 15 | 0.664 | 0.562 | 0.613 | 0.082 | 0.505 | 0.709 | 0.529 | 0.080 | 0.084 |
| regulondb_ecoli | Sigma32 | 52 | 52 | 13 | 0.849 | 0.601 | 0.902 | 0.057 | 0.852 | 0.976 | 0.643 | 0.120 | 0.259 |
| regulondb_ecoli | Sigma24 | 66 | 66 | 13 | 0.861 | 0.798 | 0.839 | 0.029 | 0.802 | 0.881 | 0.721 | 0.079 | 0.118 |
| regulondb_ecoli | Sigma54 | 21 | 21 | 6 | 0.970 | 0.490 | 0.953 | 0.052 | 0.872 | 0.996 | 0.712 | 0.286 | 0.241 |
| dbtbs_bsub | SigB | 29 | 29 | 4 | 0.976 | 0.830 | 0.957 | 0.030 | 0.933 | 0.999 | 0.737 | 0.080 | 0.219 |
| dbtbs_bsub | SigE | 33 | 33 | 9 | 0.901 | 0.388 | 0.886 | 0.062 | 0.784 | 0.942 | 0.710 | 0.091 | 0.176 |
| dbtbs_bsub | SigG | 29 | 29 | 4 | 0.633 | 0.670 | 0.666 | 0.111 | 0.488 | 0.765 | 0.549 | 0.095 | 0.117 |
| dbtbs_bsub | SigK | 24 | 24 | 3 | 0.646 | 0.481 | 0.800 | 0.036 | 0.768 | 0.840 | 0.608 | 0.239 | 0.192 |

## 3. 实验 5（启动子强度关联）深化分析 (11,353 条去重叠 E. coli 启动子)
### 3A. 生物学理论标杆 vs 各方法 5 折 CV 岭回归联合打分 (GC 校正偏 Spearman)
| method | feature_mode | n_features | n_promoters | spearman_rho | spearman_p | partial_rho_gc | partial_p_gc | hit_rate | hit_vs_miss_fold | top10_median | bot10_median | top10_vs_bot10_fold | top10_vs_bot10_mwu_p |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Textbook Consensus (-10 TATAAT) | Single Bio Box (TSS-Window) | 1 | 11353 | 0.0546 | 0.0000 | 0.0213 | 0.0233 | 0.4758 | 1.1090 | 143.7550 | 124.9900 | 1.1501 | 0.0009 |
| Textbook (-10 TATAAT, Full-50bp ds) | Unpositioned Bio Box | 1 | 11353 | 0.0660 | 0.0000 | 0.0108 | 0.2502 | 0.3167 | 1.0812 | 163.0900 | 115.7100 | 1.4095 | 0.0000 |
| Textbook Consensus (-35 TTGACA) | Single Bio Box (TSS-Window) | 1 | 11353 | 0.0692 | 0.0000 | 0.0346 | 0.0002 | 0.1229 | 1.2457 | 163.0900 | 114.9500 | 1.4188 | 0.0000 |
| RegulonDB Curated (-10) | Single Bio Box (TSS-Window) | 1 | 11353 | 0.0985 | 0.0000 | 0.0798 | 0.0000 | 0.6536 | 1.2102 | 170.9000 | 120.2500 | 1.4212 | 0.0000 |
| RegulonDB Curated (-35) | Single Bio Box (TSS-Window) | 1 | 11353 | 0.0561 | 0.0000 | 0.0323 | 0.0006 | 0.1608 | 1.1363 | 146.5300 | 120.1750 | 1.2193 | 0.0004 |
| Textbook (-35 + -10 + Spacer) | Bio Joint + Spacer (5-fold CV) | 6 | 11353 | 0.0599 | 0.0000 | 0.0296 | 0.0016 | 0.0256 | 1.6646 | 178.9850 | 118.8300 | 1.5062 | 0.0000 |
| RegulonDB Curated (-35 + -10 + Spacer) | Bio Joint + Spacer (5-fold CV) | 6 | 11353 | 0.1018 | 0.0000 | 0.0753 | 0.0000 | 0.0515 | 1.2615 | 178.8300 | 116.3600 | 1.5369 | 0.0000 |
| MEME | Top-5 z_max (untrained) | 5 | 11353 | 0.0640 | 0.0000 | 0.0074 | 0.4329 | 0.6138 | 1.2049 | 153.5200 | 110.1550 | 1.3937 | 0.0000 |
| MEME | Top-5 Ridge (5-fold CV) | 5 | 11353 | 0.0964 | 0.0000 | 0.0185 | 0.0493 | 0.6138 | 1.2049 | 159.2550 | 108.0550 | 1.4738 | 0.0000 |
| MEME | All-10 Ridge (5-fold CV) | 10 | 11353 | 0.1134 | 0.0000 | 0.0415 | 0.0000 | nan | nan | 158.9950 | 114.6500 | 1.3868 | 0.0000 |
| STREME | Top-5 z_max (untrained) | 5 | 11353 | 0.0958 | 0.0000 | 0.0473 | 0.0000 | 0.7177 | 1.1848 | 176.0700 | 112.5900 | 1.5638 | 0.0000 |
| STREME | Top-5 Ridge (5-fold CV) | 5 | 11353 | 0.1319 | 0.0000 | 0.0681 | 0.0000 | 0.7177 | 1.1848 | 181.1600 | 109.1400 | 1.6599 | 0.0000 |
| STREME | All-10 Ridge (5-fold CV) | 10 | 11353 | 0.1442 | 0.0000 | 0.0847 | 0.0000 | nan | nan | 175.3700 | 107.9900 | 1.6239 | 0.0000 |
| ONEHOT | Top-5 z_max (untrained) | 5 | 11353 | 0.0518 | 0.0000 | -0.0119 | 0.2057 | 0.5416 | 1.1591 | 152.3200 | 119.2800 | 1.2770 | 0.0000 |
| ONEHOT | Top-5 Ridge (5-fold CV) | 5 | 11353 | 0.0850 | 0.0000 | 0.0105 | 0.2645 | 0.5416 | 1.1591 | 176.3050 | 111.8900 | 1.5757 | 0.0000 |
| ONEHOT | All-18 Ridge (5-fold CV) | 18 | 11353 | 0.1312 | 0.0000 | 0.0720 | 0.0000 | nan | nan | 180.4000 | 103.1600 | 1.7487 | 0.0000 |
| PROKBERT | Top-5 z_max (untrained) | 5 | 11353 | 0.0882 | 0.0000 | 0.0089 | 0.3438 | 0.5206 | 1.2118 | 156.3500 | 110.1200 | 1.4198 | 0.0000 |
| PROKBERT | Top-5 Ridge (5-fold CV) | 5 | 11353 | 0.0998 | 0.0000 | 0.0208 | 0.0265 | 0.5206 | 1.2118 | 162.6750 | 111.6050 | 1.4576 | 0.0000 |
| PROKBERT | All-9 Ridge (5-fold CV) | 9 | 11353 | 0.1081 | 0.0000 | 0.0247 | 0.0084 | nan | nan | 168.3700 | 111.9450 | 1.5040 | 0.0000 |
| CNN_SHIFT | Top-5 z_max (untrained) | 5 | 11353 | 0.1003 | 0.0000 | 0.0386 | 0.0000 | 0.6474 | 1.2217 | 172.3500 | 106.1100 | 1.6243 | 0.0000 |
| CNN_SHIFT | Top-5 Ridge (5-fold CV) | 5 | 11353 | 0.1213 | 0.0000 | 0.0425 | 0.0000 | 0.6474 | 1.2217 | 180.4000 | 102.1300 | 1.7664 | 0.0000 |
| CNN_SHIFT | All-24 Ridge (5-fold CV) | 24 | 11353 | 0.1577 | 0.0000 | 0.0973 | 0.0000 | nan | nan | 193.4550 | 105.9900 | 1.8252 | 0.0000 |
| PA-DualCNN (PWM) | Top-5 z_max (untrained) | 5 | 11353 | 0.0772 | 0.0000 | 0.0395 | 0.0000 | 0.7104 | 1.2182 | 134.5850 | 107.3600 | 1.2536 | 0.0000 |
| PA-DualCNN (PWM) | Top-5 Ridge (5-fold CV) | 5 | 11353 | 0.1122 | 0.0000 | 0.0668 | 0.0000 | 0.7104 | 1.2182 | 173.1450 | 111.6900 | 1.5502 | 0.0000 |
| PA-DualCNN (PWM) | All-26 Ridge (5-fold CV) | 26 | 11353 | 0.1424 | 0.0000 | 0.0904 | 0.0000 | nan | nan | 186.4100 | 101.7650 | 1.8318 | 0.0000 |
| PA-DualCNN (PA) | Top-5 z_max (untrained) | 5 | 11353 | 0.0899 | 0.0000 | 0.0685 | 0.0000 | 0.8568 | 1.1134 | 180.1900 | 120.2600 | 1.4983 | 0.0000 |
| PA-DualCNN (PA) | Top-5 Ridge (5-fold CV) | 5 | 11353 | 0.1096 | 0.0000 | 0.0798 | 0.0000 | 0.8568 | 1.1134 | 178.7750 | 114.3500 | 1.5634 | 0.0000 |
| PA-DualCNN (PA) | All-21 Ridge (5-fold CV) | 21 | 11353 | 0.1354 | 0.0000 | 0.0930 | 0.0000 | nan | nan | 191.0100 | 110.1750 | 1.7337 | 0.0000 |
| PA-DualCNN (PA + Pair/Spacing) | All + Pair/Spacing Ridge (5-fold CV) | 35 | 11353 | 0.1376 | 0.0000 | 0.0968 | 0.0000 | 0.0197 | 1.0172 | 197.3950 | 107.8850 | 1.8297 | 0.0000 |

### 3B. 双元件协同与头尾分位表达强度分层
| grouping | stratum | n_promoters | median_strength | iqr_strength | fold_vs_ref | mwu_p_vs_ref |
| --- | --- | --- | --- | --- | --- | --- |
| PA-DualCNN CV Score: Top 10% vs Bot 10% | High (top 10%) | 1136 | 197.395 | 569.950 | 1.830 | 0.000 |
| PA-DualCNN CV Score: Top 10% vs Bot 10% | Low (bot 10%) | 1136 | 107.885 | 182.215 | 1.000 | 1.000 |
| PA-DualCNN CV Score: Top 5% vs Bot 5% | High (top 5%) | 568 | 212.750 | 711.677 | 1.989 | 0.000 |
| PA-DualCNN CV Score: Top 5% vs Bot 5% | Low (bot 5%) | 568 | 106.965 | 182.010 | 1.000 | 1.000 |
| PA-DualCNN CV Score: Q4 (Top 25%) vs Q1 (Bot 25%) | High (top 25%) | 2839 | 168.370 | 445.675 | 1.507 | 0.000 |
| PA-DualCNN CV Score: Q4 (Top 25%) vs Q1 (Bot 25%) | Low (bot 25%) | 2839 | 111.690 | 191.150 | 1.000 | 1.000 |
| PA-DualCNN Dual-Box (TTGVCTGWAG + TATACT) [KW p=5.31e-14] | Neither (-35=0, -10=0) | 3555 | 115.170 | 207.520 | 1.000 | 1.000 |
| PA-DualCNN Dual-Box (TTGVCTGWAG + TATACT) [KW p=5.31e-14] | -35 Only | 492 | 127.720 | 248.458 | 1.109 | 0.061 |
| PA-DualCNN Dual-Box (TTGVCTGWAG + TATACT) [KW p=5.31e-14] | -10 Only | 6961 | 140.000 | 293.360 | 1.216 | 0.000 |
| PA-DualCNN Dual-Box (TTGVCTGWAG + TATACT) [KW p=5.31e-14] | Both (-35 & -10, valid spacer) | 345 | 150.040 | 299.140 | 1.303 | 0.000 |
| Textbook Dual-Box (TTGACA + TATAAT) [KW p=2.09e-16] | Neither (-35=0, -10=0) | 5189 | 122.600 | 229.210 | 1.000 | 1.000 |
| Textbook Dual-Box (TTGACA + TATAAT) [KW p=2.09e-16] | -35 Only | 762 | 144.895 | 321.235 | 1.182 | 0.001 |
| Textbook Dual-Box (TTGACA + TATAAT) [KW p=2.09e-16] | -10 Only | 5000 | 134.190 | 276.018 | 1.095 | 0.000 |
| Textbook Dual-Box (TTGACA + TATAAT) [KW p=2.09e-16] | Both (-35 & -10, valid spacer) | 402 | 211.990 | 842.005 | 1.729 | 0.000 |

### 3C. 81 nt [-60,+20] vs 50 nt [-50,-1] 窗口对齐与截断影响核查
| audit_part | item | tss_bounds | status_or_metric | value_1 | value_2 | note |
| --- | --- | --- | --- | --- | --- | --- |
| Motif Window Coverage (26 E. coli PA-DualCNN) | Rank1_PA_F00_Z4_-10_TATACT | [-20, 0] (w=6) | Partially clipped at [-60,-51] or [+1,+20] | -8.500 | nan | Zone=Z4_-10; in TOP5=True |
| Motif Window Coverage (26 E. coli PA-DualCNN) | Rank2_PA_F05_Z4_-10_HRATAAAA | [-24, 2] (w=8) | Partially clipped at [-60,-51] or [+1,+20] | -9.500 | nan | Zone=Z4_-10; in TOP5=True |
| Motif Window Coverage (26 E. coli PA-DualCNN) | Rank3_PA_F13_Z4_-10_CTGRTATA | [-23, -1] (w=8) | Partially clipped at [-60,-51] or [+1,+20] | -11.500 | nan | Zone=Z4_-10; in TOP5=True |
| Motif Window Coverage (26 E. coli PA-DualCNN) | Rank4_PA_F22_Z4_-10_TTDAGTDAAC | [-23, 0] (w=10) | Partially clipped at [-60,-51] or [+1,+20] | -6.500 | nan | Zone=Z4_-10; in TOP5=True |
| Motif Window Coverage (26 E. coli PA-DualCNN) | Rank5_PA_F11_Z1_UP_ATTAAAT | [-58, -33] (w=7) | Partially clipped at [-60,-51] or [+1,+20] | -42.500 | nan | Zone=Z1_UP; in TOP5=True |
| Motif Window Coverage (26 E. coli PA-DualCNN) | Rank6_PA_F24_Z4_-10_ATCATACCAA | [-24, 1] (w=10) | Partially clipped at [-60,-51] or [+1,+20] | -8.500 | nan | Zone=Z4_-10; in TOP5=False |
| Motif Window Coverage (26 E. coli PA-DualCNN) | Rank7_PA_F20_Z1_UP_GATAYAMTTT | [-60, -34] (w=10) | Partially clipped at [-60,-51] or [+1,+20] | -41.500 | nan | Zone=Z1_UP; in TOP5=False |
| Motif Window Coverage (26 E. coli PA-DualCNN) | Rank8_PA_F26_Z2_-35_TTGVCTGWAG | [-49, -22] (w=10) | Fully inside [-50,-1] | -30.500 | nan | Zone=Z2_-35; in TOP5=False |
| Motif Window Coverage (26 E. coli PA-DualCNN) | Rank9_PA_F02_Z6_DS_ATRACCAG | [-5, 12] (w=8) | Excluded (outside [-50,-1]) | 8.500 | nan | Zone=Z6_DS; in TOP5=False |
| Motif Window Coverage (26 E. coli PA-DualCNN) | Rank10_PA_F01_Z6_DS_ACAKGAAC | [-4, 12] (w=8) | Excluded (outside [-50,-1]) | 7.500 | nan | Zone=Z6_DS; in TOP5=False |
| Motif Window Coverage (26 E. coli PA-DualCNN) | Rank11_PA_F18_Z4_-10_ABGACYCAA | [-23, 3] (w=9) | Partially clipped at [-60,-51] or [+1,+20] | -4.000 | nan | Zone=Z4_-10; in TOP5=False |
| Motif Window Coverage (26 E. coli PA-DualCNN) | Rank12_PA_F28_Z3_-24_TKGGCTGTCA | [-37, -12] (w=10) | Fully inside [-50,-1] | -21.500 | nan | Zone=Z3_-24; in TOP5=False |
| Motif Window Coverage (26 E. coli PA-DualCNN) | Rank13_PA_F12_Z3_-24_CTGGTTG | [-36, -13] (w=7) | Fully inside [-50,-1] | -22.000 | nan | Zone=Z3_-24; in TOP5=False |
| Motif Window Coverage (26 E. coli PA-DualCNN) | Rank14_PA_F30_Z1_UP_GTSBACSAGS | [-59, -34] (w=10) | Partially clipped at [-60,-51] or [+1,+20] | -42.500 | nan | Zone=Z1_UP; in TOP5=False |
| Motif Window Coverage (26 E. coli PA-DualCNN) | Rank15_PA_F16_Z3_-24_CCGCVRTTD | [-35, -9] (w=9) | Fully inside [-50,-1] | -17.000 | nan | Zone=Z3_-24; in TOP5=False |
| Motif Window Coverage (26 E. coli PA-DualCNN) | Rank16_PA_F29_Z2_-35_GYCCGTGGCG | [-49, -20] (w=10) | Fully inside [-50,-1] | -31.000 | nan | Zone=Z2_-35; in TOP5=False |
| Motif Window Coverage (26 E. coli PA-DualCNN) | Rank17_PA_F10_Z1_UP_TCCGGADA | [-60, -35] (w=8) | Partially clipped at [-60,-51] or [+1,+20] | -44.500 | nan | Zone=Z1_UP; in TOP5=False |
| Motif Window Coverage (26 E. coli PA-DualCNN) | Rank18_PA_F08_Z6_DS_AGGWGMWC | [-4, 12] (w=8) | Excluded (outside [-50,-1]) | 9.500 | nan | Zone=Z6_DS; in TOP5=False |
| Motif Window Coverage (26 E. coli PA-DualCNN) | Rank19_PA_F06_Z1_UP_AGATKASC | [-60, -34] (w=8) | Partially clipped at [-60,-51] or [+1,+20] | -43.500 | nan | Zone=Z1_UP; in TOP5=False |
| Motif Window Coverage (26 E. coli PA-DualCNN) | Rank20_PA_F15_Z5_TSS_CAAATGGA | [-11, 12] (w=8) | Partially clipped at [-60,-51] or [+1,+20] | 4.500 | nan | Zone=Z5_TSS; in TOP5=False |
| Motif Window Coverage (26 E. coli PA-DualCNN) | Rank21_PA_F17_Z6_DS_TDDCCGTGC | [-3, 11] (w=9) | Excluded (outside [-50,-1]) | 8.000 | nan | Zone=Z6_DS; in TOP5=False |
| Motif Window Coverage (26 E. coli PA-DualCNN) | Rank22_PA_F14_Z5_TSS_TBCAACCR | [-12, 12] (w=8) | Partially clipped at [-60,-51] or [+1,+20] | 4.500 | nan | Zone=Z5_TSS; in TOP5=False |
| Motif Window Coverage (26 E. coli PA-DualCNN) | Rank23_PA_F27_Z6_DS_TAGGTGMTRC | [-5, 10] (w=10) | Excluded (outside [-50,-1]) | 8.500 | nan | Zone=Z6_DS; in TOP5=False |
| Motif Window Coverage (26 E. coli PA-DualCNN) | Rank24_PA_F21_Z1_UP_GGCGDSGGTG | [-60, -35] (w=10) | Partially clipped at [-60,-51] or [+1,+20] | -41.500 | nan | Zone=Z1_UP; in TOP5=False |
| Motif Window Coverage (26 E. coli PA-DualCNN) | Rank25_PA_F09_Z4_-10_VGCVAACC | [-26, 2] (w=8) | Partially clipped at [-60,-51] or [+1,+20] | -8.500 | nan | Zone=Z4_-10; in TOP5=False |
| Motif Window Coverage (26 E. coli PA-DualCNN) | Rank26_PA_F23_Z1_UP_GCRTGKGCBC | [-60, -37] (w=10) | Partially clipped at [-60,-51] or [+1,+20] | -44.500 | nan | Zone=Z1_UP; in TOP5=False |
| Holdout 81nt vs 50nt Ablation | TJU E. coli Holdout full 81nt [-60,+20] TOP5 | [-60, +20] | AUROC_nat / AUROC_shuf / Dual_AUROC | 0.724 | 0.588 | Dual_AUROC=0.656; inside=5, clipped=16, excluded=5 |
| Holdout 81nt vs 50nt Ablation | TJU E. coli Holdout truncated 50nt [-50,-1] TOP5 | [-50, -1] | AUROC_nat / AUROC_shuf / Dual_AUROC | 0.728 | 0.590 | Dual_AUROC=0.659; Dual_AUROC drop=-0.003 |
| 50nt Mapped vs 81nt BG-Padded Check | 11,353 Strength Promoters TOP5-applicable | [-50,-1] -> index [10:60] in 81nt | Spearman(mapped50, padded81) & partial_rho_gc | 0.939 | 0.078 | mapped50 partial_rho_gc=0.0685 (p=2.7e-13) vs bg_padded81 partial_rho_gc=0.0777 (p=1.2e-16) |

## 4. 探索项（调控语法建模）6 档松紧度梯度扫描与 RegulonDB 250 未命中解析
### 4A. 6 档规则精确率-覆盖率权衡表 (TJU 6 物种 Holdout 均值 & RegulonDB 250 外部集)
| cohort | tier | coverage_pos | nat_fp_rate | shuf_fp_rate | fold_vs_nat | fold_vs_shuf | prec_vs_nat | prec_vs_shuf | f1_vs_nat |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| TJU_6Species_Holdout_Mean | T1_Loose_Single (Top5, q80) | 0.928 | 0.623 | 0.814 | 1.496 | 1.141 | 0.598 | 0.533 | 0.727 |
| TJU_6Species_Holdout_Mean | T2_Standard_Single (Top3, q90) | 0.743 | 0.244 | 0.472 | 3.071 | 1.578 | 0.748 | 0.607 | 0.741 |
| TJU_6Species_Holdout_Mean | T3_Strict_Single (Top3, q95) | 0.592 | 0.126 | 0.298 | 4.836 | 2.007 | 0.815 | 0.655 | 0.678 |
| TJU_6Species_Holdout_Mean | T4_Relaxed_Pair (Top3 pairs, q85, gap±3bp) | 0.326 | 0.033 | 0.137 | 10.366 | 2.483 | 0.902 | 0.689 | 0.468 |
| TJU_6Species_Holdout_Mean | T5_Standard_Pair (Top3 pairs, q90, gap[p10,p90]) | 0.202 | 0.014 | 0.062 | 17.179 | 3.433 | 0.931 | 0.741 | 0.321 |
| TJU_6Species_Holdout_Mean | T6_Strict_Pair (Top3 pairs, q95, gap[p25,p75]) | 0.073 | 0.003 | 0.019 | 157.043 | 3.741 | 0.955 | 0.748 | 0.131 |
| RegulonDB_250_External | T1_Loose_Single (Top5, q80) | 0.971 | 0.635 | 0.868 | 1.530 | 1.119 | 0.605 | 0.528 | 0.745 |
| RegulonDB_250_External | T2_Standard_Single (Top3, q90) | 0.748 | 0.261 | 0.434 | 2.869 | 1.724 | 0.742 | 0.633 | 0.745 |
| RegulonDB_250_External | T3_Strict_Single (Top3, q95) | 0.566 | 0.130 | 0.302 | 4.342 | 1.876 | 0.813 | 0.652 | 0.667 |
| RegulonDB_250_External | T4_Relaxed_Pair (Top3 pairs, q85, gap±3bp) | 0.388 | 0.034 | 0.157 | 11.396 | 2.473 | 0.920 | 0.712 | 0.546 |
| RegulonDB_250_External | T5_Standard_Pair (Top3 pairs, q90, gap[p10,p90]) | 0.248 | 0.011 | 0.083 | 21.698 | 2.998 | 0.956 | 0.750 | 0.394 |
| RegulonDB_250_External | T6_Strict_Pair (Top3 pairs, q95, gap[p25,p75]) | 0.066 | 0.006 | 0.037 | 11.484 | 1.776 | 0.921 | 0.640 | 0.123 |

### 4B. RegulonDB 250 严格语法命中 vs 未命中样本的 σ 构成与生物学归因
| analysis_section | category | hit_count | hit_pct | missed_count | missed_pct | total_250_count | fisher_p_diff | note |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Part A: Sigma Composition (Hit vs Missed) | Any Sigma70 (pure or dual) | 40 | 0.645 | 100 | 0.532 | 140 | 0.141 | Hit N=62 (24.8%), Missed N=188 (75.2%) |
| Part A: Sigma Composition (Hit vs Missed) | Pure Sigma70 only | 35 | 0.565 | 88 | 0.468 | 123 | 0.241 | Hit N=62 (24.8%), Missed N=188 (75.2%) |
| Part A: Sigma Composition (Hit vs Missed) | Pure Alternative Non-Sigma70 (38/24/32/54) | 8 | 0.129 | 21 | 0.112 | 29 | 0.819 | Hit N=62 (24.8%), Missed N=188 (75.2%) |
| Part A: Sigma Composition (Hit vs Missed) | Unknown Sigma annotation | 14 | 0.226 | 67 | 0.356 | 81 | 0.062 | Hit N=62 (24.8%), Missed N=188 (75.2%) |
| Part B: Mutually Exclusive Missed Dissection | 1. Confirmed Alternative Non-Sigma70 (38/24/32/54) | 0 | 0.000 | 21 | 0.112 | 21 | nan | Biologically lacks canonical Sigma70 -35/-10 pair |
| Part B: Mutually Exclusive Missed Dissection | 2. Unannotated / Unknown Sigma promoters | 0 | 0.000 | 67 | 0.356 | 67 | nan | Unannotated in RegulonDB; 40 carry core -10 hit alone |
| Part B: Mutually Exclusive Missed Dissection | 3. Sigma70: Both boxes hit q90, filtered by strict spacing/order | 0 | 0.000 | 6 | 0.032 | 6 | nan | Upstream+Downstream >q90 but spacer outside strict Discovery [p10,p90] |
| Part B: Mutually Exclusive Missed Dissection | 4. Sigma70: Core -10 / Extended -10 only (lacks -35/UP pair) | 0 | 0.000 | 71 | 0.378 | 71 | nan | Single -10 active without canonical -35; TGn motif present in 29/71 |
| Part B: Mutually Exclusive Missed Dissection | 5. Sigma70: Sub-threshold motifs recovered by Relaxed T1/T4 | 0 | 0.000 | 22 | 0.117 | 22 | nan | Recovered when loosening threshold q85/q80 or spacing ±3bp |
| Part B: Mutually Exclusive Missed Dissection | 6. Sigma70: Weak / degenerate / non-canonical initiation | 0 | 0.000 | 1 | 0.005 | 1 | nan | Weak degenerate sites or factor-dependent initiation even below q80 |

## 5. 实验 2 口径统一核查说明

1. **单次 Holdout AUROC 唯一主口径（Discovery Rank-1）**：
   - `main_table3_rq2_sigma.tsv` 与 `audit2_sigma_5fold_cv.tsv` 在所有 σ 组中均严格采纳仅由 Discovery 排定的 **Rank-1** motif 指标，严禁按 Holdout 表现反选 Rank-2：
     - `RegulonDB Sigma32`：Rank-1 (`PA_F24_Z4_-10`, `RTCMCCAT`, `-13.5 bp`) 单次 Holdout AUROC = **`0.849`** (`bh_q = 6.23e-7`)，5 折 CV = **`0.902 ± 0.057`**（Rank-2 `TCVCCAC` 单次为 `0.909`，仅作补充共现元件展示，不作主单指标）；
     - `DBTBS SigE`：Rank-1 (`PA_F16_Z3_-24`, `YTCATACA`, `-11.5 bp`) 单次 Holdout AUROC = **`0.901`** (`bh_q = 2.33e-3`)，5 折 CV = **`0.886 ± 0.062`**（早先初版记录 `0.819` 来自未升级一对多二分类前的旧多分类实验，已彻底淘汰）。
2. **Holdout 正样本“序列条数 vs 独立同源簇数”口径区分**：
   - `audit2_sigma_inventory.tsv` 的 `hold_pos` 统计原始 FASTA **序列条数**；`main_table3_rq2_sigma.tsv` 的 `hold_n` 与 `audit2_sigma_5fold_cv.tsv` 的 `orig_holdout_n` 统计经 `leakage_group` 去重后的**独立同源簇数**（统计检验单位）：
     - `RegulonDB Sigma38` Holdout 含 **16 条**序列，其中 `regulondb_ecoli_core_ee7dbcfd4b8a8bf8` 与 `regulondb_ecoli_core_d01ffe297ac9832c` 同属簇 `regulondb_ecoli_core_d01ffe297ac9832c`，故独立同源簇为 **15 簇**（即正式文本统一写为 `16 条 / 15 簇`）。
     - 同理 `Sigma70` 为 `167 条 / 164 簇`，`SigA` 为 `62 条 / 61 簇`，其余 7 个 σ 组均为 1:1。
3. **10 个纳入组与 9 个排除组的统一量化准入门槛**：
   - 严格准入规则：**总正样本数 `>= 20`（且等价于 `Discovery 训练集 >= 14`）**。
   - 10 个纳入组全部满足 `total_pos >= 21` 且 `disc_pos >= 14`（门槛边界：`Sigma54` 总 21 / Disc 14；`SigK` 总 24 / Disc 18）；
   - 9 个排除组均 `total_pos <= 17` 且 `disc_pos <= 10`（其中 `SigH` 虽 Holdout 有 6 条，但总样本仅 17 条、Discovery 仅 10 条，无法稳定训练一对多深度模型，故按统一门槛排除；而入选后 Holdout 偏小的 `SigK` (`n=3`) 等通过 5 折同源簇隔离交叉验证补足稳健性证明）。
