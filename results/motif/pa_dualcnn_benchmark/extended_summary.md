# Extended v2 Experiments Summary (Exp 5, Exp 6, Regulatory Grammar)

Non-overlapping E. coli strength promoters: 11353 retained (531 excluded due to overlap with TJU E. coli Discovery).

## Experiment 5: Promoter Strength Association (Method Comparison on Non-Overlapping E. coli 50-nt Promoters)
| method | hit_rate | spearman_rho | partial_rho_gc | partial_p_gc | median_diff_log10 | fold_change_linear | top10_vs_bot10_fold | mwu_p |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| MEME | 0.614 | 0.064 | 0.007 | 0.433 | 0.081 | 1.205 | 1.394 | 0.000 |
| STREME | 0.718 | 0.096 | 0.047 | 0.000 | 0.074 | 1.185 | 1.564 | 0.000 |
| ONEHOT | 0.542 | 0.052 | -0.012 | 0.206 | 0.064 | 1.159 | 1.277 | 0.000 |
| PROKBERT | 0.521 | 0.088 | 0.009 | 0.344 | 0.083 | 1.212 | 1.420 | 0.000 |
| CNN_SHIFT | 0.647 | 0.100 | 0.039 | 0.000 | 0.087 | 1.222 | 1.624 | 0.000 |
| PA-DualCNN (PWM) | 0.710 | 0.077 | 0.040 | 0.000 | 0.086 | 1.218 | 1.254 | 0.000 |
| PA-DualCNN (PA) | 0.857 | 0.090 | 0.069 | 0.000 | 0.047 | 1.113 | 1.498 | 0.000 |

### Experiment 5 Top Per-Motif Hits (PA-DualCNN PA vs Baselines)
| rank | consensus | zone | tss_peak_disc | hit_rate | spearman_rho | partial_rho_gc | bh_q_gc | fold_change | mwu_bh_q |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | TATACT | Z4_-10 | -8.500 | 0.644 | 0.106 | 0.092 | 0.000 | 1.200 | 0.000 |
| 2 | HRATAAAA | Z4_-10 | -9.500 | 0.311 | 0.003 | -0.031 | 0.004 | 0.983 | 0.538 |
| 3 | CTGRTATA | Z4_-10 | -11.500 | 0.316 | 0.046 | 0.036 | 0.001 | 1.140 | 0.000 |
| 4 | TTDAGTDAAC | Z4_-10 | -6.500 | 0.316 | 0.020 | -0.016 | 0.145 | 1.016 | 0.479 |
| 5 | ATTAAAT | Z1_UP | -42.500 | 0.153 | 0.045 | -0.007 | 0.512 | 1.105 | 0.000 |
| 6 | ATCATACCAA | Z4_-10 | -8.500 | 0.202 | 0.000 | -0.023 | 0.029 | 1.040 | 0.164 |
| 7 | GATAYAMTTT | Z1_UP | -41.500 | 0.167 | 0.087 | 0.036 | 0.001 | 1.204 | 0.000 |
| 8 | TTGVCTGWAG | Z2_-35 | -30.500 | 0.114 | 0.021 | 0.024 | 0.024 | 1.046 | 0.254 |

## Experiment 6: Six-Species Holdout Motif Combinatorial Co-occurrence Summary
| species | species_short | tested_pairs | dual_sig_pairs | cross_zone_dual_sig | top_pair | pos_co_rate | nat_co_rate | shuf_co_rate | pos_minus_shuf | order_frac | gap_median_bp |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| tjupan_bacillus_subtilis | B. subtilis | 28 | 25 | 18 | TTTTTTTG (Z2_-35) + KGGTATAATA (Z4_-10) | 0.291 | 0.012 | 0.047 | 0.243 | 0.889 | 18.000 |
| tjupan_baumannii | A. baumannii | 28 | 5 | 4 | TTATGATA (Z3_-24) + GBTAWAAT (Z4_-10) | 0.132 | 0.011 | 0.036 | 0.095 | 0.529 | 6.000 |
| tjupan_bradyrhizobium | B. japonicum | 28 | 4 | 2 | TTGWCGWKGD (Z2_-35) + HACBGKTTGA (Z4_-10) | 0.088 | 0.010 | 0.032 | 0.056 | 0.976 | 11.000 |
| tjupan_diphtheria | C. diphtheriae | 28 | 23 | 13 | TTTGGGATA (Z3_-24) + GSTASRVT (Z4_-10) | 0.307 | 0.009 | 0.062 | 0.245 | 0.239 | 5.000 |
| tjupan_escherichia_coli | E. coli | 28 | 4 | 1 | TTGVCTGWAG (Z2_-35) + TTDAGTDAAC (Z4_-10) | 0.032 | 0.006 | 0.003 | 0.029 | 1.000 | 16.500 |
| tjupan_staphylococcus | S. aureus | 28 | 9 | 8 | ATGATATAAT (Z3_-24) + CTATASTA (Z4_-10) | 0.169 | 0.004 | 0.075 | 0.094 | 0.268 | 11.500 |

### Experiment 6B: Sigma-Factor Combinatorial Specificity (Holdout)
| source | sigma | rule_origin | upstream_motif | downstream_motif | target_co_rate | other_co_rate | fold_enrichment | bh_q | gap_median_bp |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| regulondb_ecoli | Sigma70 | Sigma70 | CTTTHTTG (Z2_-35) | GGTADAAT (Z4_-10) | 0.049 | 0.000 | 49.780 | 0.157 | 13.500 |
| regulondb_ecoli | Sigma38 | Sigma38 | CCRCGTTT (Z3_-24) | GGCGCTAY (Z3_-24) | 0.067 | 0.005 | 11.089 | 0.157 | 9.000 |
| regulondb_ecoli | Sigma32 | Sigma32 | TTGAAA (Z2_-35) | TCVCCAC (Z4_-10) | 0.231 | 0.005 | 37.982 | 0.003 | 13.000 |
| regulondb_ecoli | Sigma24 | Sigma24 | GAACTT (Z2_-35) | GTCTGA (Z4_-10) | 0.308 | 0.005 | 50.588 | 0.000 | 23.000 |
| regulondb_ecoli | Sigma54 | Sigma54 | CTGGCAYG (Z3_-24) | TCRCSMGG (Z4_-10) | 0.000 | 0.025 | 0.039 | 1.000 | nan |
| dbtbs_bsub | SigA | SigA | TTGACA (Z2_-35) | GKTATAAT (Z4_-10) | 0.197 | 0.000 | 197.721 | 0.157 | 15.000 |
| dbtbs_bsub | SigB | SigB | ATCAHA (Z1_UP) | KGGGAA (Z3_-24) | 0.250 | 0.014 | 16.421 | 0.157 | 36.000 |
| dbtbs_bsub | SigE | SigE | ATTCCT (Z3_-24) | YTCATACA (Z3_-24) | 0.333 | 0.015 | 20.405 | 0.013 | 7.500 |

## Exploratory Item: Regulatory Grammar Validation (6-Species Holdout Means)
| grammar_level | pos_sat_rate | nat_sat_rate | shuf_sat_rate | fold_vs_nat | fold_vs_shuf | prec_vs_nat | prec_vs_shuf |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Core_Positional_Grammar | 0.743 | 0.244 | 0.472 | 3.071 | 1.578 | 0.748 | 0.607 |
| Pair_Spacing_Grammar | 0.202 | 0.014 | 0.062 | 17.179 | 3.433 | 0.931 | 0.741 |
| Unconstrained_PWM | 0.568 | 0.244 | 0.447 | 2.302 | 1.352 | 0.690 | 0.568 |

### Regulatory Grammar External Validation (RegulonDB 250 Non-Overlapping Promoters)
| grammar_level | ext_pos_sat_rate | tju_nat_sat_rate | ext_shuf_sat_rate | fold_vs_nat | fold_vs_shuf | prec_vs_nat | prec_vs_shuf | p_nat | p_shuf |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Unconstrained_PWM | 0.599 | 0.227 | 0.488 | 2.643 | 1.229 | 0.726 | 0.551 | 0.000 | 0.008 |
| Core_Positional_Grammar | 0.748 | 0.261 | 0.434 | 2.869 | 1.724 | 0.742 | 0.633 | 0.000 | 0.000 |
| Pair_Spacing_Grammar | 0.248 | 0.011 | 0.083 | 21.698 | 2.998 | 0.956 | 0.750 | 0.000 | 0.000 |

### Regulatory Grammar Functional Activity Tiers (Non-Overlapping E. coli Strength Promoters)
| grammar_tier | n_promoters | median_strength | mean_log10_strength | median_log10_strength | fold_vs_tier0_median | mwu_p_vs_tier0 | kruskal_wallis_p |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Tier 0 (0 Rules) | 1626 | 120.125 | 2.197 | 2.080 | 1.000 | 1.000 | 0.000 |
| Tier 1 (1 Rule) | 3399 | 124.390 | 2.233 | 2.095 | 1.036 | 0.008 | 0.000 |
| Tier 2 (>=2 Rules) | 6328 | 139.275 | 2.286 | 2.144 | 1.159 | 0.000 | 0.000 |
