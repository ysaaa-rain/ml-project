# PA-DualCNN Benchmark Summary

Elapsed: 141.2 s | Holdout/External leakage: 0 groups | Projected known sites: 462/462

## Table 1: Mean Holdout Performance Across All 6 TJU Species
| method | pos_rate | nat_rate | pos_minus_nat | shuf_rate | pos_minus_shuf | auroc_nat | auroc_shuf | dual_auroc | core_zone_frac_hits | verified_motifs |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| CNN_SHIFT | 0.788 | 0.421 | 0.368 | 0.747 | 0.042 | 0.762 | 0.544 | 0.653 | 0.718 | 1.000 |
| MEME | 0.683 | 0.373 | 0.310 | 0.626 | 0.056 | 0.686 | 0.541 | 0.614 | 0.637 | 0.833 |
| ONEHOT | 0.674 | 0.377 | 0.297 | 0.622 | 0.052 | 0.693 | 0.535 | 0.614 | 0.656 | 0.750 |
| PA-DualCNN (PA) | 0.835 | 0.390 | 0.444 | 0.633 | 0.202 | 0.816 | 0.687 | 0.752 | 0.881 | 3.833 |
| PA-DualCNN (PWM) | 0.709 | 0.379 | 0.329 | 0.633 | 0.075 | 0.719 | 0.559 | 0.639 | 0.695 | 1.000 |
| PROKBERT | 0.577 | 0.319 | 0.258 | 0.560 | 0.016 | 0.683 | 0.509 | 0.596 | 0.568 | 0.500 |
| STREME | 0.785 | 0.408 | 0.376 | 0.761 | 0.024 | 0.757 | 0.519 | 0.638 | 0.643 | 1.167 |

## Table 2: RQ1 Known-Element Coordinate Recovery (All 462 Curated Sites, TOP5 & ALL)
| species | method | recall_minus10 | recall_minus35 | core_recall | precision | coord_f1 | in_core_window_rate | best_tomtom_target | best_tomtom_q | best_ref_cosine |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| tjupan_escherichia_coli | MEME | 0.038 | 0.050 | 0.043 | 0.200 | 0.071 | 0.700 | ecoli_Sigma70_minus10 | 0.512 | 0.852 |
| tjupan_escherichia_coli | STREME | 0.115 | 0.000 | 0.065 | 0.429 | 0.113 | 1.000 | ecoli_Sigma70_minus10 | 0.091 | 0.924 |
| tjupan_escherichia_coli | ONEHOT | 0.000 | 0.100 | 0.043 | 0.500 | 0.080 | 0.625 | ecoli_Sigma70_minus35 | 0.941 | 0.797 |
| tjupan_escherichia_coli | PROKBERT | 0.038 | 0.150 | 0.087 | 0.400 | 0.143 | 0.600 | none | 1.000 | 0.583 |
| tjupan_escherichia_coli | CNN_SHIFT | 0.038 | 0.050 | 0.043 | 0.400 | 0.078 | 0.800 | ecoli_Sigma70_minus10 | 0.880 | 0.775 |
| tjupan_escherichia_coli | PA-DualCNN (PWM) | 0.115 | 0.000 | 0.065 | 0.500 | 0.115 | 0.750 | ecoli_Sigma70_minus10 | 0.027 | 0.952 |
| tjupan_escherichia_coli | PA-DualCNN (PA) | 0.308 | 0.000 | 0.174 | 0.786 | 0.285 | 1.000 | ecoli_Sigma70_minus10 | 0.027 | 0.952 |
| tjupan_bacillus_subtilis | MEME | 0.142 | 0.040 | 0.094 | 0.341 | 0.147 | 0.593 | bsub_SigA_minus10 | 0.005 | 0.962 |
| tjupan_bacillus_subtilis | STREME | 0.151 | 0.051 | 0.103 | 0.374 | 0.162 | 0.617 | bsub_SigA_minus10 | 0.000 | 0.981 |
| tjupan_bacillus_subtilis | ONEHOT | 0.151 | 0.025 | 0.091 | 0.516 | 0.155 | 0.725 | bsub_SigA_minus10 | 0.014 | 0.961 |
| tjupan_bacillus_subtilis | PROKBERT | 0.014 | 0.005 | 0.010 | 0.069 | 0.017 | 0.397 | bsub_SigA_minus10 | 0.883 | 0.652 |
| tjupan_bacillus_subtilis | CNN_SHIFT | 0.220 | 0.035 | 0.132 | 0.570 | 0.215 | 0.746 | bsub_SigA_minus10 | 0.078 | 0.913 |
| tjupan_bacillus_subtilis | PA-DualCNN (PWM) | 0.330 | 0.045 | 0.195 | 0.578 | 0.291 | 0.758 | bsub_SigA_minus10 | 0.005 | 0.987 |
| tjupan_bacillus_subtilis | PA-DualCNN (PA) | 0.702 | 0.040 | 0.387 | 0.700 | 0.499 | 0.820 | bsub_SigA_minus10 | 0.005 | 0.987 |

### Table 2B: RQ1 Known-Element Coordinate Recovery (ALL Discovery-Retained Non-Redundant Motifs)
| species | method | n_motifs_evaluated | recall_minus10 | recall_minus35 | core_recall | precision | coord_f1 | in_core_window_rate |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| tjupan_escherichia_coli | MEME | 10 | 0.038 | 0.050 | 0.043 | 0.125 | 0.065 | 0.625 |
| tjupan_escherichia_coli | STREME | 10 | 0.154 | 0.150 | 0.152 | 0.412 | 0.222 | 0.765 |
| tjupan_escherichia_coli | ONEHOT | 18 | 0.115 | 0.250 | 0.174 | 0.333 | 0.229 | 0.639 |
| tjupan_escherichia_coli | PROKBERT | 9 | 0.038 | 0.200 | 0.109 | 0.333 | 0.164 | 0.533 |
| tjupan_escherichia_coli | CNN_SHIFT | 24 | 0.346 | 0.200 | 0.283 | 0.395 | 0.329 | 0.684 |
| tjupan_escherichia_coli | PA-DualCNN (PWM) | 26 | 0.231 | 0.200 | 0.217 | 0.423 | 0.287 | 0.731 |
| tjupan_escherichia_coli | PA-DualCNN (PA) | 26 | 0.385 | 0.350 | 0.370 | 0.564 | 0.447 | 0.872 |
| tjupan_bacillus_subtilis | MEME | 10 | 0.188 | 0.061 | 0.127 | 0.328 | 0.183 | 0.571 |
| tjupan_bacillus_subtilis | STREME | 9 | 0.206 | 0.056 | 0.135 | 0.319 | 0.189 | 0.601 |
| tjupan_bacillus_subtilis | ONEHOT | 13 | 0.161 | 0.071 | 0.118 | 0.304 | 0.170 | 0.603 |
| tjupan_bacillus_subtilis | PROKBERT | 8 | 0.028 | 0.010 | 0.019 | 0.082 | 0.031 | 0.433 |
| tjupan_bacillus_subtilis | CNN_SHIFT | 11 | 0.312 | 0.111 | 0.216 | 0.507 | 0.303 | 0.697 |
| tjupan_bacillus_subtilis | PA-DualCNN (PWM) | 17 | 0.349 | 0.106 | 0.233 | 0.376 | 0.288 | 0.634 |
| tjupan_bacillus_subtilis | PA-DualCNN (PA) | 17 | 0.743 | 0.253 | 0.510 | 0.527 | 0.518 | 0.724 |

## Table 3: RQ2 RegulonDB Sigma-Factor Specificity (Holdout Top-1 per Sigma)
| sigma | method | consensus | zone | hold_target_rate | hold_other_rate | fold_enrichment | auroc_vs_other | bh_q | tss_peak_median |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Sigma70 | STREME_Diff | GTCAAC | full | 0.232 | 0.152 | 1.519 | 0.532 | 0.339 | -19.500 |
| Sigma70 | PA-DualCNN | GGTADAAT | Z4_-10 | 0.360 | 0.109 | 3.289 | 0.730 | 0.002 | -10.500 |
| Sigma38 | STREME_Diff | AAAACCAC | full | 0.067 | 0.087 | 0.771 | 0.562 | 0.858 | 7.500 |
| Sigma38 | PA-DualCNN | GGCGCTAY | Z3_-24 | 0.200 | 0.107 | 1.859 | 0.664 | 0.408 | -13.500 |
| Sigma32 | STREME_Diff | GGCTTGAAA | full | 0.385 | 0.112 | 3.405 | 0.601 | 0.041 | -33.000 |
| Sigma32 | PA-DualCNN | RTCMCCAT | Z4_-10 | 0.692 | 0.051 | 13.328 | 0.849 | 0.000 | -13.500 |
| Sigma24 | STREME_Diff | GAACTWW | full | 0.538 | 0.077 | 6.958 | 0.798 | 0.000 | -30.000 |
| Sigma24 | PA-DualCNN | GAACTT | Z2_-35 | 0.615 | 0.112 | 5.443 | 0.861 | 0.000 | -31.500 |
| Sigma54 | STREME_Diff | TAAATCAA | full | 0.167 | 0.074 | 2.250 | 0.490 | 0.611 | -48.500 |
| Sigma54 | PA-DualCNN | CTGGCAYG | Z3_-24 | 0.833 | 0.103 | 8.027 | 0.970 | 0.001 | -23.500 |

## Table 4: RQ3 External Validation (TJU E. coli -> RegulonDB 250 Non-Overlapping Promoters)
| method | ext_pos_rate | tju_nat_rate | ext_pos_minus_nat | ext_shuf_rate | ext_pos_minus_shuf | ext_auroc_nat | ext_auroc_shuf | ext_dual_auroc | ext_core_zone_frac |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| MEME | 0.744 | 0.314 | 0.429 | 0.764 | -0.021 | 0.761 | 0.556 | 0.658 | 0.622 |
| STREME | 0.822 | 0.314 | 0.508 | 0.798 | 0.025 | 0.813 | 0.533 | 0.673 | 0.678 |
| ONEHOT | 0.665 | 0.317 | 0.348 | 0.640 | 0.025 | 0.721 | 0.510 | 0.615 | 0.596 |
| PROKBERT | 0.711 | 0.261 | 0.450 | 0.628 | 0.083 | 0.794 | 0.520 | 0.657 | 0.576 |
| CNN_SHIFT | 0.789 | 0.425 | 0.364 | 0.777 | 0.012 | 0.772 | 0.527 | 0.650 | 0.634 |
| PA-DualCNN (PWM) | 0.715 | 0.351 | 0.364 | 0.628 | 0.087 | 0.731 | 0.544 | 0.637 | 0.676 |
| PA-DualCNN (PA) | 0.851 | 0.380 | 0.472 | 0.645 | 0.207 | 0.823 | 0.673 | 0.748 | 0.854 |

## Dual-Verified Holdout Motifs (PA-DualCNN PA, seed 20261005): 24 motifs across 6 species
| species | candidate | consensus | width | pos_rate | nat_rate | shuf_rate | q_nat | q_shuf | tss_peak_median |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| tjupan_bacillus_subtilis | PA_F25_Z4_-10 | KGGTATAATA | 10 | 0.777 | 0.110 | 0.230 | 0.000 | 0.000 | -10.500 |
| tjupan_bacillus_subtilis | PA_F03_Z4_-10 | TAYTATAA | 8 | 0.716 | 0.098 | 0.399 | 0.000 | 0.000 | -8.000 |
| tjupan_bacillus_subtilis | PA_F02_Z6_DS | AAGGAGG | 7 | 0.257 | 0.087 | 0.054 | 0.000 | 0.000 | 11.000 |
| tjupan_bacillus_subtilis | PA_F12_Z2_-35 | TTTTTTTG | 8 | 0.365 | 0.110 | 0.236 | 0.000 | 0.009 | -36.000 |
| tjupan_bacillus_subtilis | PA_F22_Z4_-10 | ADTAGTAAAG | 10 | 0.304 | 0.092 | 0.169 | 0.000 | 0.011 | -6.500 |
| tjupan_bacillus_subtilis | PA_F27_Z6_DS | ARRGGAGGAD | 10 | 0.223 | 0.121 | 0.081 | 0.019 | 0.002 | 9.500 |
| tjupan_bacillus_subtilis | PA_F20_Z1_UP | CATTTATTTT | 10 | 0.365 | 0.127 | 0.257 | 0.000 | 0.034 | -40.500 |
| tjupan_bacillus_subtilis | PA_F09_Z4_-10 | GGTACWAA | 8 | 0.304 | 0.058 | 0.155 | 0.000 | 0.004 | -8.500 |
| tjupan_bacillus_subtilis | PA_F29_Z2_-35 | CCWTTTTKC | 9 | 0.230 | 0.092 | 0.074 | 0.001 | 0.000 | -30.000 |
| tjupan_bacillus_subtilis | PA_F08_Z6_DS | RGGGAGRT | 8 | 0.189 | 0.098 | 0.034 | 0.023 | 0.000 | 6.500 |
| tjupan_baumannii | PA_F00_Z4_-10 | GBTAWAAT | 8 | 0.475 | 0.100 | 0.227 | 0.000 | 0.000 | -10.500 |
| tjupan_bradyrhizobium | PA_F31_Z2_-35 | ADGTAAYCG | 9 | 0.302 | 0.090 | 0.216 | 0.000 | 0.022 | -30.500 |
| tjupan_bradyrhizobium | PA_F26_Z2_-35 | TTGWCGWKGD | 10 | 0.271 | 0.088 | 0.144 | 0.000 | 0.000 | -31.000 |
| tjupan_bradyrhizobium | PA_F10_Z1_UP | GCCGGHGA | 8 | 0.130 | 0.075 | 0.074 | 0.015 | 0.026 | -44.000 |
| tjupan_diphtheria | PA_F31_Z4_-10 | GSTASRVT | 8 | 0.890 | 0.070 | 0.221 | 0.000 | 0.000 | -11.500 |
| tjupan_diphtheria | PA_F05_Z4_-10 | KGTAGBCT | 8 | 0.493 | 0.120 | 0.245 | 0.000 | 0.000 | -10.500 |
| tjupan_diphtheria | PA_F06_Z4_-10 | ABVATGG | 7 | 0.345 | 0.094 | 0.124 | 0.000 | 0.000 | -8.000 |
| tjupan_diphtheria | PA_F20_Z4_-10 | TRTGGTGDA | 9 | 0.328 | 0.067 | 0.221 | 0.000 | 0.007 | -9.000 |
| tjupan_diphtheria | PA_F22_Z5_TSS | GBTATGAA | 8 | 0.307 | 0.091 | 0.138 | 0.000 | 0.000 | 0.500 |
| tjupan_diphtheria | PA_F24_Z4_-10 | AVTGTGGAG | 9 | 0.276 | 0.117 | 0.134 | 0.000 | 0.000 | -8.000 |
| tjupan_diphtheria | PA_F26_Z3_-24 | TTTGGGATA | 9 | 0.341 | 0.102 | 0.197 | 0.000 | 0.001 | -16.000 |
| tjupan_escherichia_coli | PA_F00_Z4_-10 | TATACT | 6 | 0.395 | 0.102 | 0.239 | 0.000 | 0.000 | -8.500 |
| tjupan_escherichia_coli | PA_F13_Z4_-10 | CTGRTATA | 8 | 0.210 | 0.105 | 0.111 | 0.001 | 0.010 | -10.500 |
| tjupan_staphylococcus | PA_F25_Z3_-24 | ATGATATAAT | 10 | 0.587 | 0.061 | 0.309 | 0.000 | 0.000 | -13.000 |
