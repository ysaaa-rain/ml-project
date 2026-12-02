"""Targeted fairness audit & strengthening analyses (Modules 1-4) for PA-DualCNN benchmark."""
from __future__ import annotations

import csv
import json
import math
import shutil
import subprocess
import time
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import torch
from scipy.stats import binomtest, fisher_exact, kruskal, mannwhitneyu, spearmanr
from sklearn.linear_model import Ridge
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import KFold
from sklearn.preprocessing import StandardScaler

from ..pr01_02_embedding_v2.audit import fasta
from ..pr01_02_embedding_v2.discovery import background, bh, group_presence, write_meme
from .model import (
    ZONES,
    encode_dna_matrix,
    extract_pa_dualcnn_motifs,
    pwm_ic_per_col,
    scan_pwm_batch,
    train_pa_dualcnn_binary,
)
from .run_benchmark import (
    BSUB_CNN_DIR,
    EMB_RUNS,
    MEME_BIN,
    MEME_DIR,
    OUT,
    REF_DIR,
    ROOT,
    SEEDS,
    SPECIES,
    SPECIES_SHORT,
    STREME_DIR,
    V2,
    compute_group_rates,
    compute_group_auroc,
    dedup_ranked_motifs,
    df_to_md,
    evaluate_method_on_split,
    load_reference_projections,
    load_tju_split,
    pwm_consensus,
    rank_and_calibrate_on_discovery,
    read_meme_unique,
)
from .run_extended_experiments import load_nonoverlapping_ecoli_strength, partial_spearman_gc

SCRATCH_DIR = ROOT / "tmp/audit_followup_scratch"

plt.rcParams["font.sans-serif"] = ["Arial Unicode MS", "Heiti SC", "PingFang SC", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False


def consensus_to_pwm(consensus: str, p_main: float = 0.85) -> np.ndarray:
    """Create a canonical 4-column PWM from a DNA consensus string."""
    p_other = (1.0 - p_main) / 3.0
    base_idx = {"A": 0, "C": 1, "G": 2, "T": 3}
    mat = np.full((len(consensus), 4), p_other, dtype=np.float64)
    for i, ch in enumerate(consensus.upper()):
        if ch in base_idx:
            mat[i, base_idx[ch]] = p_main
        else:
            mat[i, :] = 0.25
    return mat


def load_all_tju_data() -> dict:
    return {
        sp: {split: load_tju_split(sp, split) for split in ("discovery", "development", "holdout")}
        for sp in SPECIES
    }


def load_existing_method_pools(tju_data: dict) -> Tuple[dict, dict]:
    """Assemble existing method pools and Discovery rankings identically to run_benchmark.py."""
    method_pools = {}
    for sp in SPECIES:
        method_pools[(sp, "MEME", "20261005")] = (
            read_meme_unique(MEME_DIR / f"{sp}__overall__natural_control__meme/discovery/meme.txt"),
            True,
            None,
        )
        method_pools[(sp, "STREME", "existing")] = (
            read_meme_unique(STREME_DIR / sp / "natural/streme.txt"),
            True,
            None,
        )
        for seed in SEEDS:
            method_pools[(sp, "ONEHOT", str(seed))] = (
                read_meme_unique(EMB_RUNS / f"{sp}__onehot__L6W10__s{seed}/motifs.meme"),
                True,
                None,
            )
            method_pools[(sp, "PROKBERT", str(seed))] = (
                read_meme_unique(EMB_RUNS / f"{sp}__prokbert__L6W10__s{seed}/motifs.meme"),
                True,
                None,
            )
            cnn_path = (
                BSUB_CNN_DIR / f"seed_{seed}/SHIFT/motifs.meme"
                if sp == "tjupan_bacillus_subtilis" and (BSUB_CNN_DIR / f"seed_{seed}/SHIFT/motifs.meme").exists()
                else OUT / "cnn_shift" / sp / f"seed_{seed}/motifs.meme"
            )
            method_pools[(sp, "CNN_SHIFT", str(seed))] = (read_meme_unique(cnn_path), True, None)
            pa_dir = OUT / "pa_dualcnn" / sp / f"seed_{seed}"
            pa_m = read_meme_unique(pa_dir / "motifs.meme")
            pa_pr = json.loads((pa_dir / "position_priors.json").read_text(encoding="utf-8"))
            method_pools[(sp, "PA-DualCNN (PWM)", str(seed))] = (pa_m, True, None)
            method_pools[(sp, "PA-DualCNN (PA)", str(seed))] = (pa_m, False, pa_pr)

    method_rankings = {}
    for (sp, method, seed), (motifs, ds, priors) in method_pools.items():
        disc_pos, disc_nat, disc_shuf, disc_mix = tju_data[sp]["discovery"]
        bg = background(disc_nat.sequence.tolist())
        method_rankings[(sp, method, seed)] = rank_and_calibrate_on_discovery(
            motifs, disc_pos, disc_nat, disc_shuf, disc_mix, bg, double_strand=ds, priors=priors
        )
    return method_pools, method_rankings


# ==============================================================================
# MODULE 1: Exp 1-4 Parameter Fairness Audit & E. coli vs B. subtilis Recall
# ==============================================================================

def run_module1_fairness_and_recall(
    tju_data: dict,
    method_pools: dict,
    method_rankings: dict,
) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    print("[Module 1] Running parameter fairness audit & E. coli recall diagnosis...", flush=True)

    # 1A. Build parameter comparison table from actual extracted pools & manifests
    methods_meta = [
        ("MEME", "20261005", "Classic generative EM (zoops, mhg)", "natural_control", "minw=5, maxw=15", "nmotifs=10", "Double (+/-)", "None (full 81bp)", "No neural weights"),
        ("STREME", "existing", "Classic suffix-tree (Fisher)", "natural_control", "minw=5, maxw=15", "nmotifs=10, thresh=0.05", "Double (+/-)", "None (full 81bp)", "No neural weights"),
        ("ONEHOT", "both", "4xW linear window + k-means", "natural_control", "W=10 fixed (windows=[6..16])", "k=24 clusters, min_sup=20", "Double (+/-)", "None (full 81bp)", "PCA-24 + k-means (s20261005/06)"),
        ("PROKBERT", "both", "ProkBERT-mini L6 + k-means", "natural_control", "W=10 fixed (windows=[6..16])", "k=24 clusters, min_sup=20", "Double (+/-)", "None (full 81bp)", "PCA-24 + k-means (s20261005/06)"),
        ("CNN_SHIFT", "both", "LocalCNN (24 filters) + IC shift", "natural_control", "K=12 fixed, shift in [-2,2]", "24 filters, q90 act, min_sup=10", "Double (+/-)", "None (full 81bp)", "80 epochs, bs=64, lr=5e-3 (s20261005/06)"),
        ("PA-DualCNN (PWM)", "both", "PADualCNN ablation (no pos/strand prior)", "natural_control + dinuc_null", "kernels (8,10), IC trim [6,10]", "32 filters, q90, min_sup=20, cos0.88", "Double (+/-)", "None (ablation)", "40 epochs, bs=64, lr=3e-3, L1=1e-4"),
        ("PA-DualCNN (PA)", "both", "PADualCNN full (6-zone + forward + prior)", "natural_control + dinuc_null", "kernels (8,10), IC trim [6,10]", "32 filters, q90, min_sup=20, cos0.88", "Forward (+ only)", "Discovery [pos_min, pos_max]", "40 epochs, bs=64, lr=3e-3, L1=1e-4"),
    ]

    param_rows = []
    for m, s_mode, paradigm, bg_ctrl, w_cfg, budget_cfg, strand_mode, pos_prior, train_cfg in methods_meta:
        seeds_use = [s_mode] if s_mode in ("20261005", "existing") else [str(s) for s in SEEDS]
        widths, raw_cnts, dedup_cnts = [], [], []
        for sp in SPECIES:
            for sd in seeds_use:
                mots, _, _ = method_pools[(sp, m, sd)]
                rnk = method_rankings[(sp, m, sd)]
                dd = dedup_ranked_motifs(rnk, mots, cosine_gate=0.85)
                raw_cnts.append(len(mots))
                dedup_cnts.append(len(dd))
                widths.extend(len(v) for v in mots.values())
        param_rows.append(
            {
                "method": m,
                "paradigm": paradigm,
                "common_split_window": "Frozen v2 Discovery/Dev/Holdout (0 cluster leak); 81bp [-60,+20]",
                "common_eval_protocol": "Discovery dual_margin rank; cos0.85 dedup; TOP5 Holdout; Discovery q90/q95 thr",
                "discovery_control": bg_ctrl,
                "configured_width": w_cfg,
                "actual_width_range": f"{min(widths)}-{max(widths)} bp",
                "extraction_cap": budget_cfg,
                "actual_raw_pool_mean_range": f"{np.mean(raw_cnts):.1f} [{min(raw_cnts)}-{max(raw_cnts)}]",
                "actual_dedup_pool_mean_range": f"{np.mean(dedup_cnts):.1f} [{min(dedup_cnts)}-{max(dedup_cnts)}]",
                "scanning_strand": strand_mode,
                "positional_constraint": pos_prior,
                "training_optimization": train_cfg,
            }
        )
    params_df = pd.DataFrame(param_rows)

    # 1B. Fairness sensitivity checks on all 6 TJU Holdout splits:
    # (1) Existing MEME dinucleotide_null (ds=True, ds=False)
    # (2) Existing STREME dinucleotide_null (ds=True, ds=False)
    # (3) Fresh STREME dual_control (nat + dinuc concatenated) (ds=True, ds=False)
    # (4) Existing 5 baselines & PA-DualCNN (PWM) restricted to Forward strand only (ds=False)
    streme_dual_dir = SCRATCH_DIR / "streme_dual"
    streme_dual_dir.mkdir(parents=True, exist_ok=True)

    sens_runs = []

    def eval_pool_six_species(label: str, variant_group: str, pool_by_sp: Dict[str, Tuple[Dict[str, np.ndarray], bool, dict | None]]) -> None:
        rows_sp = []
        for sp in SPECIES:
            motifs, ds, priors = pool_by_sp[sp]
            disc_pos, disc_nat, disc_shuf, disc_mix = tju_data[sp]["discovery"]
            hold_pos, hold_nat, hold_shuf, hold_mix = tju_data[sp]["holdout"]
            bg = background(disc_nat.sequence.tolist())
            ranked = rank_and_calibrate_on_discovery(
                motifs, disc_pos, disc_nat, disc_shuf, disc_mix, bg, double_strand=ds, priors=priors
            )
            srow, _ = evaluate_method_on_split(
                sp, label, "fair_check", "holdout", motifs, ranked, hold_pos, hold_nat, hold_shuf, hold_mix, bg, double_strand=ds
            )
            rows_sp.append(srow)
        sp_df = pd.DataFrame(rows_sp)
        sens_runs.append(
            {
                "variant_group": variant_group,
                "method_variant": label,
                "strand": "double (+/-)" if next(iter(pool_by_sp.values()))[1] else "forward (+)",
                "pos_rate": float(sp_df["pos_rate"].mean()),
                "nat_rate": float(sp_df["nat_rate"].mean()),
                "pos_minus_nat": float(sp_df["pos_minus_nat"].mean()),
                "shuf_rate": float(sp_df["shuf_rate"].mean()),
                "pos_minus_shuf": float(sp_df["pos_minus_shuf"].mean()),
                "auroc_nat": float(sp_df["auroc_nat"].mean()),
                "auroc_shuf": float(sp_df["auroc_shuf"].mean()),
                "dual_auroc": float(sp_df["dual_auroc"].mean()),
                "core_zone_frac_hits": float(sp_df["core_zone_frac_hits"].mean()),
            }
        )

    # Run fresh STREME dual_control across 6 species
    streme_dual_motifs = {}
    for sp in SPECIES:
        sp_dir = V2 / sp / "main"
        dual_neg_fa = streme_dual_dir / f"{sp}_dual_neg.fasta"
        nat_txt = (sp_dir / "discovery.natural_control.fasta").read_text(encoding="utf-8")
        shf_txt = (sp_dir / "discovery.dinucleotide_null.fasta").read_text(encoding="utf-8")
        dual_neg_fa.write_text(nat_txt.rstrip() + "\n" + shf_txt.rstrip() + "\n", encoding="utf-8")
        oc_dir = streme_dual_dir / sp
        if not (oc_dir / "streme.txt").exists():
            subprocess.run(
                [
                    str(MEME_BIN / "streme"),
                    "--dna",
                    "--order",
                    "2",
                    "--minw",
                    "5",
                    "--maxw",
                    "15",
                    "--thresh",
                    "0.05",
                    "--nmotifs",
                    "10",
                    "--seed",
                    "20261005",
                    "--p",
                    str(sp_dir / "discovery.positive.fasta"),
                    "--n",
                    str(dual_neg_fa),
                    "--oc",
                    str(oc_dir),
                ],
                check=True,
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL,
            )
        streme_dual_motifs[sp] = read_meme_unique(oc_dir / "streme.txt")

    # Main reference rows from Table 1 (seed 20261005 / existing)
    for base_m, s_key in [
        ("MEME", "20261005"),
        ("STREME", "existing"),
        ("ONEHOT", "20261005"),
        ("PROKBERT", "20261005"),
        ("CNN_SHIFT", "20261005"),
        ("PA-DualCNN (PWM)", "20261005"),
        ("PA-DualCNN (PA)", "20261005"),
    ]:
        eval_pool_six_species(
            f"{base_m} [Original]",
            "Original Protocol",
            {sp: method_pools[(sp, base_m, s_key)] for sp in SPECIES},
        )
        if base_m != "PA-DualCNN (PA)":
            eval_pool_six_species(
                f"{base_m} [Forward-Only]",
                "Strand Ablation (Forward +)",
                {sp: (method_pools[(sp, base_m, s_key)][0], False, None) for sp in SPECIES},
            )

    for ds_flag, ds_tag in [(True, "ds=+/-"), (False, "fwd=+")]:
        eval_pool_six_species(
            f"MEME (Dinuc-Null, {ds_tag})",
            "Control Match (Dinuc / Dual)",
            {sp: (read_meme_unique(MEME_DIR / f"{sp}__overall__dinucleotide_null__meme/discovery/meme.txt"), ds_flag, None) for sp in SPECIES},
        )
        eval_pool_six_species(
            f"STREME (Dinuc-Null, {ds_tag})",
            "Control Match (Dinuc / Dual)",
            {sp: (read_meme_unique(STREME_DIR / sp / "dinucleotide/streme.txt"), ds_flag, None) for sp in SPECIES},
        )
        eval_pool_six_species(
            f"STREME (Dual-Control, {ds_tag})",
            "Control Match (Dinuc / Dual)",
            {sp: (streme_dual_motifs[sp], ds_flag, None) for sp in SPECIES},
        )

    # Also test PA-DualCNN (PA) with natural-only or matched width/motif budget check:
    # Check RQ2 STREME_Diff with nmotifs=15 (removing the nmotifs=5 cap)
    sigma_s15_dir = SCRATCH_DIR / "sigma_streme15"
    sigma_s15_dir.mkdir(parents=True, exist_ok=True)
    rq2_cap_aucs_5, rq2_cap_aucs_15 = [], []
    existing_rq2 = pd.read_csv(OUT / "main_table3_rq2_sigma.tsv", sep="\t")
    for source, sigmas in [
        ("regulondb_ecoli", ["Sigma70", "Sigma38", "Sigma32", "Sigma24", "Sigma54"]),
        ("dbtbs_bsub", ["SigA", "SigB", "SigE", "SigG", "SigK"]),
    ]:
        base = V2 / source / "core/sigma"
        master = pd.read_csv(V2 / source / "core/sequence_master.tsv", sep="\t").set_index("sequence_id")
        disc_dfs, hold_dfs = {}, {}
        for sig in sigmas:
            dp = dict(fasta(base / sig / "discovery.positive.fasta"))
            hp = dict(fasta(base / sig / "holdout.positive.fasta"))
            disc_dfs[sig] = pd.DataFrame([{"sequence_id": k, "sequence": v, "leakage_group": master.loc[k, "leakage_group"]} for k, v in sorted(dp.items())])
            hold_dfs[sig] = pd.DataFrame([{"sequence_id": k, "sequence": v, "leakage_group": master.loc[k, "leakage_group"]} for k, v in sorted(hp.items())])
        bg_all = background([s for df in disc_dfs.values() for s in df.sequence.tolist()])
        for sig in sigmas:
            other_disc_df = pd.concat([disc_dfs[s] for s in sigmas if s != sig], ignore_index=True)
            other_hold_df = pd.concat([hold_dfs[s] for s in sigmas if s != sig], ignore_index=True)
            other_fa = sigma_s15_dir / f"{source}_{sig}_other.fasta"
            other_fa.write_text("\n".join(f">{r.sequence_id}\n{r.sequence}" for r in other_disc_df.itertuples()) + "\n", encoding="utf-8")
            oc = sigma_s15_dir / source / sig
            oc.parent.mkdir(parents=True, exist_ok=True)
            if not (oc / "streme.txt").exists():
                subprocess.run(
                    [
                        str(MEME_BIN / "streme"), "--dna", "--minw", "6", "--maxw", "12", "--nmotifs", "15",
                        "--seed", "20261005", "--p", str(base / sig / "discovery.positive.fasta"),
                        "--n", str(other_fa), "--oc", str(oc),
                    ],
                    check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                )
            st15 = read_meme_unique(oc / "streme.txt")
            enc_td = encode_dna_matrix(disc_dfs[sig].sequence.tolist())
            enc_od = encode_dna_matrix(other_disc_df.sequence.tolist())
            best_m = (-1e9, None)
            for mn, pwm in st15.items():
                sd, _, _ = scan_pwm_batch(enc_td, pwm, bg_all, double_strand=False)
                so, _, _ = scan_pwm_batch(enc_od, pwm, bg_all, double_strand=False)
                thr = float(np.quantile(so, 0.90, method="higher"))
                margin = float((sd > thr).mean() - (so > thr).mean())
                if margin > best_m[0]:
                    best_m = (margin, pwm)
            pwm15 = best_m[1]
            st_h, _, _ = scan_pwm_batch(encode_dna_matrix(hold_dfs[sig].sequence.tolist()), pwm15, bg_all, double_strand=False)
            so_h, _, _ = scan_pwm_batch(encode_dna_matrix(other_hold_df.sequence.tolist()), pwm15, bg_all, double_strand=False)
            auc15 = float(roc_auc_score(np.concatenate([np.ones(len(st_h)), np.zeros(len(so_h))]), np.concatenate([st_h, so_h])))
            row5 = existing_rq2[(existing_rq2.source == source) & (existing_rq2.sigma == sig) & (existing_rq2.method == "STREME_Diff") & (existing_rq2["rank"] == 1)]
            auc5 = float(row5["auroc_vs_other"].iloc[0])
            rq2_cap_aucs_5.append(auc5)
            rq2_cap_aucs_15.append(auc15)

    # Append RQ2 STREME_Diff nmotifs=15 summary note into sensitivity df as separate group
    pa_rq2_10 = existing_rq2[(existing_rq2.method == "PA-DualCNN") & (existing_rq2["rank"] == 1)]["auroc_vs_other"].to_numpy()
    sens_runs.append(
        {
            "variant_group": "RQ2 Sigma Cap Check (10-sigma mean AUROC)",
            "method_variant": "STREME_Diff (nmotifs=5 original) -> PA-DualCNN ref",
            "strand": "forward (+)",
            "pos_rate": np.nan, "nat_rate": np.nan, "pos_minus_nat": np.nan, "shuf_rate": np.nan, "pos_minus_shuf": np.nan,
            "auroc_nat": float(np.mean(rq2_cap_aucs_5)),
            "auroc_shuf": float(np.mean(rq2_cap_aucs_15)),
            "dual_auroc": float(np.mean(pa_rq2_10)),
            "core_zone_frac_hits": float(np.mean(rq2_cap_aucs_15) - np.mean(rq2_cap_aucs_5)),
        }
    )
    sens_df = pd.DataFrame(sens_runs)

    # 1C. E. coli vs B. subtilis 462-site characteristics & tolerance sweep
    proj_df, _ = load_reference_projections()
    ref_sites_raw = pd.read_csv(REF_DIR / "reference_sites.tsv", sep="\t")
    ref_pwms = read_meme_unique(REF_DIR / "reference_library_v1.meme")

    canon_box = {"minus10": "TATAAT", "minus35": "TTGACA"}
    site_char_rows = []
    for sp, src, ref_prefix in [
        ("tjupan_escherichia_coli", "RegulonDB", "ecoli_Sigma70"),
        ("tjupan_bacillus_subtilis", "DBTBS", "bsub_SigA"),
    ]:
        for et in ["minus10", "minus35"]:
            sub_p = proj_df[(proj_df.species == sp) & (proj_df.element_type == et)]
            sub_raw = ref_sites_raw[(ref_sites_raw.source == src) & (ref_sites_raw.element_type == et)]
            ctrs = (sub_p["start1"] + sub_p["stop1"]) / 2.0 - 61.0
            tgt = canon_box[et]
            mismatches = [sum(a != b for a, b in zip(str(s).upper(), tgt)) for s in sub_raw["sequence"]]
            rpwm = ref_pwms[f"{ref_prefix}_{et}"]
            total_ic = float(np.sum(rpwm * np.log2(np.maximum(rpwm, 1e-12) / 0.25)))
            site_char_rows.append(
                {
                    "species": sp,
                    "species_short": SPECIES_SHORT[sp],
                    "source_ref": src,
                    "element_type": et,
                    "n_sites": len(sub_p),
                    "tss_center_median": float(ctrs.median()),
                    "tss_center_iqr": float(ctrs.quantile(0.75) - ctrs.quantile(0.25)),
                    "tss_center_std": float(ctrs.std()),
                    "tss_center_range": f"[{ctrs.min():.1f}, {ctrs.max():.1f}]",
                    "mean_mismatches_vs_canon": float(np.mean(mismatches)),
                    "frac_exact_canon": float(np.mean([m == 0 for m in mismatches])),
                    "frac_le1_mismatch": float(np.mean([m <= 1 for m in mismatches])),
                    "frac_ge3_mismatch": float(np.mean([m >= 3 for m in mismatches])),
                    "ref_pwm_total_ic_bits": total_ic,
                }
            )
    site_char_df = pd.DataFrame(site_char_rows)

    # Tolerance sweep tol in (0, 2, 5, 8) across all 7 methods + PA-DualCNN miss attribution
    tol_rows = []
    miss_rows = []
    for sp, src in [("tjupan_escherichia_coli", "RegulonDB"), ("tjupan_bacillus_subtilis", "DBTBS")]:
        _, disc_nat, _, _ = tju_data[sp]["discovery"]
        bg = background(disc_nat.sequence.tolist())
        sub_proj = proj_df[proj_df.species == sp].copy()
        ann_seqs = sub_proj[["sequence_id", "seq", "split"]].drop_duplicates("sequence_id").sort_values("sequence_id").reset_index(drop=True)
        enc_ann = encode_dna_matrix(ann_seqs.seq.tolist())

        # Attach ground truth sequence strings from reference_sites for mismatch counting
        sub_raw = ref_sites_raw[ref_sites_raw.source == src]
        sites_by_type = defaultdict(lambda: defaultdict(list))
        for r in sub_proj.itertuples():
            site_seq = r.seq[r.start1 - 1 : r.stop1]
            sites_by_type[r.element_type][r.sequence_id].append((r.start1, r.stop1, site_seq))

        for (m_sp, method, seed), (motifs, ds, _) in method_pools.items():
            if m_sp != sp or seed not in ("existing", "20261005"):
                continue
            ranked = method_rankings[(m_sp, method, seed)]
            deduped = dedup_ranked_motifs(ranked, motifs, cosine_gate=0.85)
            top5 = deduped[:5] if len(deduped) >= 5 else ranked[:5]

            for budget_name, cand_list in [("TOP5", top5), ("ALL", deduped)]:
                # Precompute predictions once at thr_shuf_q95 & thr_nat_q90
                preds_q95 = defaultdict(list)
                preds_q90 = defaultdict(list)
                for item in cand_list:
                    pwm = motifs[item["candidate"]]
                    scores, starts, _ = scan_pwm_batch(enc_ann, pwm, bg, double_strand=ds, start_bounds=item["bounds"])
                    for idx, (sc, st) in enumerate(zip(scores, starts)):
                        sid = ann_seqs.sequence_id.iloc[idx]
                        s1, e1 = int(st) + 1, int(st) + len(pwm)
                        if sc > item["thr_shuf_q95"]:
                            preds_q95[sid].append((s1, e1, item["candidate"], item["bounds"]))
                        if sc > item["thr_nat_q90"]:
                            preds_q90[sid].append((s1, e1, item["candidate"], item["bounds"]))

                for tol in (0, 2, 5, 8):
                    def count_hits(btype: str, pred_dict: dict) -> Tuple[int, int]:
                        h, t = 0, 0
                        for sid, boxes in sites_by_type[btype].items():
                            ps = pred_dict.get(sid, [])
                            for bs, be, _ in boxes:
                                t += 1
                                if any(min(pe, be + tol) - max(p1, bs - tol) + 1 >= 3 for p1, pe, _, _ in ps):
                                    h += 1
                        return h, t

                    h10, t10 = count_hits("minus10", preds_q95)
                    h35, t35 = count_hits("minus35", preds_q95)
                    h10_q90, _ = count_hits("minus10", preds_q90)
                    tot_p, tp_p = 0, 0
                    for sid, ps in preds_q95.items():
                        all_b = sites_by_type["minus10"].get(sid, []) + sites_by_type["minus35"].get(sid, [])
                        for p1, pe, _, _ in ps:
                            tot_p += 1
                            if any(min(pe, be + tol) - max(p1, bs - tol) + 1 >= 3 for bs, be, _ in all_b):
                                tp_p += 1
                    rec10 = h10 / t10 if t10 else 0.0
                    rec35 = h35 / t35 if t35 else 0.0
                    core_rec = (h10 + h35) / (t10 + t35) if (t10 + t35) else 0.0
                    prec = tp_p / tot_p if tot_p else 0.0
                    f1 = 2 * prec * core_rec / (prec + core_rec) if (prec + core_rec) else 0.0
                    tol_rows.append(
                        {
                            "species": sp,
                            "species_short": SPECIES_SHORT[sp],
                            "budget": budget_name,
                            "method": method,
                            "tol_bp": tol,
                            "recall_minus10": rec10,
                            "recall_minus10_at_q90": h10_q90 / t10 if t10 else 0.0,
                            "recall_minus35": rec35,
                            "core_recall": core_rec,
                            "precision": prec,
                            "coord_f1": f1,
                        }
                    )

                # Detailed miss attribution for PA-DualCNN (PA) -10 sites
                if method == "PA-DualCNN (PA)":
                    n_total = 0
                    n_hit_tol0 = 0
                    n_missed = 0
                    m_outside_window = 0
                    m_subthresh_q90_recovered = 0
                    m_nearby_within_5bp = 0
                    m_degenerate_ge3mm = 0
                    for sid, boxes in sites_by_type["minus10"].items():
                        ps95 = preds_q95.get(sid, [])
                        ps90 = preds_q90.get(sid, [])
                        seq_full = ann_seqs.loc[ann_seqs.sequence_id == sid, "seq"].iloc[0]
                        for bs, be, sseq in boxes:
                            n_total += 1
                            if any(min(pe, be) - max(p1, bs) + 1 >= 3 for p1, pe, _, _ in ps95):
                                n_hit_tol0 += 1
                                continue
                            n_missed += 1
                            mm = sum(a != b for a, b in zip(sseq, "TATAAT"))
                            if mm >= 3:
                                m_degenerate_ge3mm += 1
                            # Check whether any candidate window covers [bs-1, be-1] in 0-based start
                            covers = False
                            for item in cand_list:
                                bnd = item["bounds"]
                                if bnd is None or (bnd[0] <= (be - 3) and (bs - 1) <= bnd[1] + item["width"] - 1):
                                    covers = True
                                    break
                            if not covers:
                                m_outside_window += 1
                            elif any(min(pe, be) - max(p1, bs) + 1 >= 3 for p1, pe, _, _ in ps90):
                                m_subthresh_q90_recovered += 1
                            elif any(min(pe, be + 5) - max(p1, bs - 5) + 1 >= 3 for p1, pe, _, _ in ps95):
                                m_nearby_within_5bp += 1
                    miss_rows.append(
                        {
                            "species": sp,
                            "species_short": SPECIES_SHORT[sp],
                            "budget": budget_name,
                            "total_minus10_sites": n_total,
                            "hit_tol0": n_hit_tol0,
                            "missed_tol0": n_missed,
                            "missed_outside_candidate_windows": m_outside_window,
                            "missed_filtered_by_q95_but_hit_q90": m_subthresh_q90_recovered,
                            "missed_recovered_within_5bp_tol": m_nearby_within_5bp,
                            "missed_with_ge3_mismatches_vs_TATAAT": m_degenerate_ge3mm,
                        }
                    )

    tol_df = pd.DataFrame(tol_rows)
    miss_df = pd.DataFrame(miss_rows)
    return params_df, sens_df, site_char_df, tol_df, miss_df


# ==============================================================================
# MODULE 2: Exp 2 Complete Inventory & 5-Fold Cluster-Isolated CV for Minor Sigmas
# ==============================================================================

def run_module2_sigma_audit_and_cv() -> Tuple[pd.DataFrame, pd.DataFrame]:
    print("[Module 2] Auditing full sigma inventory & running 5-fold cluster-isolated CV...", flush=True)
    existing_rq2 = pd.read_csv(OUT / "main_table3_rq2_sigma.tsv", sep="\t")
    existing_exp6 = pd.read_csv(OUT / "exp6_sigma_combinations.tsv", sep="\t")
    included_rq2 = set(zip(existing_rq2.source, existing_rq2.sigma))
    included_exp6 = set(zip(existing_exp6.source, existing_exp6.sigma))

    # 2A. Complete inventory of all directories under regulondb_ecoli & dbtbs_bsub
    inv_rows = []
    source_configs = [
        ("regulondb_ecoli", ["Sigma70", "Sigma38", "Sigma32", "Sigma24", "Sigma54"]),
        ("dbtbs_bsub", ["SigA", "SigB", "SigE", "SigG", "SigK"]),
    ]
    for source, core_list in source_configs:
        base = V2 / source / "core/sigma"
        master = pd.read_csv(V2 / source / "core/sequence_master.tsv", sep="\t").set_index("sequence_id")
        all_sigs = sorted(p.name for p in base.iterdir() if p.is_dir())
        # Pre-read core group sizes for "other" calculation
        core_counts = {}
        for sig in core_list:
            core_counts[sig] = {
                sp: sum(1 for ln in (base / sig / f"{sp}.positive.fasta").read_text().splitlines() if ln.startswith(">"))
                for sp in ("discovery", "development", "holdout")
            }

        for sig in all_sigs:
            cnt = {}
            sids_all = []
            for sp in ("discovery", "development", "holdout"):
                fa = base / sig / f"{sp}.positive.fasta"
                if fa.exists():
                    recs = fasta(fa)
                    cnt[sp] = len(recs)
                    sids_all.extend(k for k, _ in recs)
                else:
                    cnt[sp] = 0
            n_clusters = int(master.loc[sids_all, "leakage_group"].nunique()) if sids_all else 0
            disc_other = sum(core_counts[s]["discovery"] for s in core_list if s != sig) if sig in core_list else np.nan
            hold_other = sum(core_counts[s]["holdout"] for s in core_list if s != sig) if sig in core_list else np.nan
            in_rq2 = (source, sig) in included_rq2
            in_exp6 = (source, sig) in included_exp6
            if sig not in core_list:
                reason = f"Excluded: Total n={sum(cnt.values())} (<20) & Discovery n={cnt['discovery']} (<=10)"
            elif in_rq2 and not in_exp6:
                reason = f"In Table 3 RQ2; omitted from Exp 6 combination table due to tiny Holdout (n={cnt['holdout']}) & single-split non-sig"
            else:
                reason = "Included in both Table 3 RQ2 & Exp 6 combination analysis"
            inv_rows.append(
                {
                    "source": source,
                    "sigma": sig,
                    "disc_pos": cnt["discovery"],
                    "dev_pos": cnt["development"],
                    "hold_pos": cnt["holdout"],
                    "total_pos": sum(cnt.values()),
                    "unique_clusters": n_clusters,
                    "disc_other_neg": disc_other,
                    "hold_other_neg": hold_other,
                    "in_table3_rq2": in_rq2,
                    "in_exp6_combo": in_exp6,
                    "status_note": reason,
                }
            )
    inv_df = pd.DataFrame(inv_rows)

    # 2B. 5-Fold Cluster-Isolated CV for all 8 minor sigma groups (hold_pos < 20)
    minor_targets = [
        ("regulondb_ecoli", "Sigma38"),
        ("regulondb_ecoli", "Sigma32"),
        ("regulondb_ecoli", "Sigma24"),
        ("regulondb_ecoli", "Sigma54"),
        ("dbtbs_bsub", "SigB"),
        ("dbtbs_bsub", "SigE"),
        ("dbtbs_bsub", "SigG"),
        ("dbtbs_bsub", "SigK"),
    ]
    cv_streme_dir = SCRATCH_DIR / "cv_streme"
    cv_streme_dir.mkdir(parents=True, exist_ok=True)
    cv_rows = []

    for source, target_sig in minor_targets:
        sig_pool = ["Sigma70", "Sigma38", "Sigma32", "Sigma24", "Sigma54"] if source == "regulondb_ecoli" else ["SigA", "SigB", "SigE", "SigG", "SigK"]
        base = V2 / source / "core/sigma"
        master = pd.read_csv(V2 / source / "core/sequence_master.tsv", sep="\t").set_index("sequence_id")

        # Load combined discovery + development + holdout per sigma with paired dinuc null
        all_by_sig = {}
        for sig in sig_pool:
            recs_df = []
            for sp in ("discovery", "development", "holdout"):
                pos_recs = fasta(base / sig / f"{sp}.positive.fasta")
                shf_recs = dict(fasta(base / sig / f"{sp}.dinucleotide_null.fasta"))
                for sid, seq in pos_recs:
                    recs_df.append(
                        {
                            "sequence_id": sid,
                            "sequence": seq,
                            "shuf_sequence": shf_recs.get(f"{sid}__dinucleotide_null") or shf_recs[sid],
                            "leakage_group": master.loc[sid, "leakage_group"],
                        }
                    )
            all_by_sig[sig] = pd.DataFrame(recs_df).drop_duplicates("sequence_id").reset_index(drop=True)

        pos_df = all_by_sig[target_sig].copy()
        pos_sids = set(pos_df["sequence_id"])
        neg_df = pd.concat([all_by_sig[s] for s in sig_pool if s != target_sig], ignore_index=True)
        neg_df = neg_df[~neg_df["sequence_id"].isin(pos_sids)].drop_duplicates("sequence_id").reset_index(drop=True)

        # Deterministic cluster-balanced 5-fold assignment by cluster size
        def assign_group_folds(df: pd.DataFrame, k: int = 5) -> Dict[str, int]:
            grp_counts = df.groupby("leakage_group").size().sort_values(ascending=False)
            fold_loads = [0] * k
            grp_fold = {}
            for grp, cnt in grp_counts.items():
                f_idx = min(range(k), key=lambda f: (fold_loads[f], f))
                grp_fold[grp] = f_idx
                fold_loads[f_idx] += int(cnt)
            return grp_fold

        pos_grp_fold = assign_group_folds(pos_df, 5)
        neg_grp_fold = assign_group_folds(neg_df, 5)
        pos_df["fold"] = pos_df["leakage_group"].map(pos_grp_fold)
        neg_df["fold"] = neg_df["leakage_group"].map(neg_grp_fold)

        fold_pa_aucs, fold_st_aucs = [], []
        for f_val in range(5):
            va_pos = pos_df[pos_df.fold == f_val].reset_index(drop=True)
            tr_pos = pos_df[pos_df.fold != f_val].reset_index(drop=True)
            va_pos_groups = set(va_pos["leakage_group"])
            tr_pos_groups = set(tr_pos["leakage_group"])

            # Strictly exclude any cluster overlap between train/val across target & other
            va_neg = neg_df[(neg_df.fold == f_val) & (~neg_df["leakage_group"].isin(va_pos_groups)) & (~neg_df["leakage_group"].isin(tr_pos_groups))].reset_index(drop=True)
            tr_neg = neg_df[(neg_df.fold != f_val) & (~neg_df["leakage_group"].isin(va_pos_groups))].reset_index(drop=True)

            bg_tr = background(tr_pos.sequence.tolist() + tr_neg.sequence.tolist())

            # 1. PA-DualCNN one-vs-rest
            model, _ = train_pa_dualcnn_binary(
                tr_pos.sequence.tolist(),
                tr_neg.sequence.tolist(),
                tr_pos.shuf_sequence.tolist(),
                seed=20261005,
                epochs=50,
                kernels=(6, 8),
            )
            min_sup = max(4, min(20, int(0.25 * len(tr_pos))))
            pa_motifs, pa_priors, _ = extract_pa_dualcnn_motifs(
                model, tr_pos, tr_neg, tr_pos.shuf_sequence.tolist(),
                class_index=0, min_support=min_sup, act_quantile=0.90, ic_threshold=0.20, dedup_cosine=0.88,
            )
            if pa_motifs:
                enc_tp = encode_dna_matrix(tr_pos.sequence.tolist())
                enc_tn = encode_dna_matrix(tr_neg.sequence.tolist())
                best_score = (-1e9, None, None)
                for mn, pwm in pa_motifs.items():
                    bnd = (pa_priors[mn]["pos_min"] + 60, pa_priors[mn]["pos_max"] + 60)
                    sp_t, _, _ = scan_pwm_batch(enc_tp, pwm, bg_tr, double_strand=False, start_bounds=bnd)
                    sn_t, _, _ = scan_pwm_batch(enc_tn, pwm, bg_tr, double_strand=False, start_bounds=bnd)
                    thr = float(np.quantile(sn_t, 0.90, method="higher"))
                    mg = float((sp_t > thr).mean() - (sn_t > thr).mean())
                    if mg > best_score[0]:
                        best_score = (mg, pwm, bnd)
                _, best_pwm, best_bnd = best_score
                vp, _, _ = scan_pwm_batch(encode_dna_matrix(va_pos.sequence.tolist()), best_pwm, bg_tr, double_strand=False, start_bounds=best_bnd)
                vn, _, _ = scan_pwm_batch(encode_dna_matrix(va_neg.sequence.tolist()), best_pwm, bg_tr, double_strand=False, start_bounds=best_bnd)
                pa_auc = float(roc_auc_score(np.concatenate([np.ones(len(vp)), np.zeros(len(vn))]), np.concatenate([vp, vn])))
            else:
                pa_auc = 0.5
            fold_pa_aucs.append(pa_auc)

            # 2. STREME_Diff on exact same fold split
            fdir = cv_streme_dir / f"{source}_{target_sig}_f{f_val}"
            fdir.mkdir(parents=True, exist_ok=True)
            p_fa = fdir / "pos.fasta"
            n_fa = fdir / "neg.fasta"
            p_fa.write_text("\n".join(f">{r.sequence_id}\n{r.sequence}" for r in tr_pos.itertuples()) + "\n", encoding="utf-8")
            n_fa.write_text("\n".join(f">{r.sequence_id}\n{r.sequence}" for r in tr_neg.itertuples()) + "\n", encoding="utf-8")
            oc_f = fdir / "out"
            if not (oc_f / "streme.txt").exists():
                subprocess.run(
                    [
                        str(MEME_BIN / "streme"), "--dna", "--minw", "6", "--maxw", "12", "--nmotifs", "5",
                        "--seed", "20261005", "--p", str(p_fa), "--n", str(n_fa), "--oc", str(oc_f),
                    ],
                    check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                )
            st_m = read_meme_unique(oc_f / "streme.txt")
            if st_m:
                enc_tp = encode_dna_matrix(tr_pos.sequence.tolist())
                enc_tn = encode_dna_matrix(tr_neg.sequence.tolist())
                best_s = (-1e9, None)
                for mn, pwm in st_m.items():
                    sp_t, _, _ = scan_pwm_batch(enc_tp, pwm, bg_tr, double_strand=False)
                    sn_t, _, _ = scan_pwm_batch(enc_tn, pwm, bg_tr, double_strand=False)
                    thr = float(np.quantile(sn_t, 0.90, method="higher"))
                    mg = float((sp_t > thr).mean() - (sn_t > thr).mean())
                    if mg > best_s[0]:
                        best_s = (mg, pwm)
                vp, _, _ = scan_pwm_batch(encode_dna_matrix(va_pos.sequence.tolist()), best_s[1], bg_tr, double_strand=False)
                vn, _, _ = scan_pwm_batch(encode_dna_matrix(va_neg.sequence.tolist()), best_s[1], bg_tr, double_strand=False)
                st_auc = float(roc_auc_score(np.concatenate([np.ones(len(vp)), np.zeros(len(vn))]), np.concatenate([vp, vn])))
            else:
                st_auc = 0.5
            fold_st_aucs.append(st_auc)

        pa_row1 = existing_rq2[(existing_rq2.source == source) & (existing_rq2.sigma == target_sig) & (existing_rq2.method == "PA-DualCNN") & (existing_rq2["rank"] == 1)]
        st_row1 = existing_rq2[(existing_rq2.source == source) & (existing_rq2.sigma == target_sig) & (existing_rq2.method == "STREME_Diff") & (existing_rq2["rank"] == 1)]
        single_pa = float(pa_row1["auroc_vs_other"].iloc[0])
        single_st = float(st_row1["auroc_vs_other"].iloc[0])
        hold_n = int(pa_row1["hold_n"].iloc[0])

        cv_rows.append(
            {
                "source": source,
                "sigma": target_sig,
                "total_pos_n": len(pos_df),
                "total_pos_clusters": int(pos_df["leakage_group"].nunique()),
                "orig_holdout_n": hold_n,
                "single_split_pa_auroc": single_pa,
                "single_split_streme_auroc": single_st,
                "cv5_pa_mean_auroc": float(np.mean(fold_pa_aucs)),
                "cv5_pa_std_auroc": float(np.std(fold_pa_aucs, ddof=1)),
                "cv5_pa_min_auroc": float(np.min(fold_pa_aucs)),
                "cv5_pa_max_auroc": float(np.max(fold_pa_aucs)),
                "cv5_streme_mean_auroc": float(np.mean(fold_st_aucs)),
                "cv5_streme_std_auroc": float(np.std(fold_st_aucs, ddof=1)),
                "cv5_gain_pa_minus_streme": float(np.mean(fold_pa_aucs) - np.mean(fold_st_aucs)),
            }
        )
        print(
            f"  [CV5] {source}/{target_sig:8s}: PA={np.mean(fold_pa_aucs):.3f}±{np.std(fold_pa_aucs, ddof=1):.3f} | STREME={np.mean(fold_st_aucs):.3f}±{np.std(fold_st_aucs, ddof=1):.3f}",
            flush=True,
        )

    return inv_df, pd.DataFrame(cv_rows)


# ==============================================================================
# MODULE 3: Exp 5 Biological Ceiling, Multi-Element Ridge CV, Stratification & Window Alignment
# ==============================================================================

def run_module3_exp5_deepening(
    tju_data: dict,
    method_pools: dict,
    method_rankings: dict,
) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    print("[Module 3] Running Exp 5 deepening (textbook ceiling, CV joint scoring, stratification, window alignment)...", flush=True)
    sp = "tjupan_escherichia_coli"
    disc_pos, disc_nat, disc_shuf, _ = tju_data[sp]["discovery"]
    hold_pos, hold_nat, hold_shuf, hold_mix = tju_data[sp]["holdout"]
    bg = background(disc_nat.sequence.tolist())

    str_df, excluded_n = load_nonoverlapping_ecoli_strength(disc_pos.sequence.tolist(), disc_nat.sequence.tolist())
    enc_str = encode_dna_matrix(str_df.sequence.tolist())
    disc_nat_50 = [s[10:60] for s in disc_nat.sequence.tolist()]
    enc_nat_50 = encode_dna_matrix(disc_nat_50)
    y_log = str_df.log10_strength.to_numpy()
    lin_str = str_df.strength.to_numpy()
    gc_arr = str_df.gc.to_numpy()

    # Build canonical textbook & curated RegulonDB PWMs
    ref_pwms = read_meme_unique(REF_DIR / "reference_library_v1.meme")
    canon_m10 = consensus_to_pwm("TATAAT", 0.85)
    canon_m35 = consensus_to_pwm("TTGACA", 0.85)
    cur_m10 = ref_pwms["ecoli_Sigma70_minus10"]
    cur_m35 = ref_pwms["ecoli_Sigma70_minus35"]

    # Helper to compute 5-fold CV Ridge out-of-fold score + summary row
    kf = KFold(n_splits=5, shuffle=True, random_state=20261005)

    def summarize_score_vec(method_label: str, score_type: str, n_feats: int, score_vec: np.ndarray, binary_hit: np.ndarray | None = None) -> dict:
        raw_r, raw_p, part_r, part_p = partial_spearman_gc(score_vec, y_log, gc_arr)
        q10, q90 = np.quantile(score_vec, [0.10, 0.90])
        top10_med = float(np.median(lin_str[score_vec >= q90]))
        bot10_med = float(np.median(lin_str[score_vec <= q10]))
        _, p_tb10 = mannwhitneyu(lin_str[score_vec >= q90], lin_str[score_vec <= q10], alternative="two-sided")
        if binary_hit is not None and binary_hit.sum() >= 10 and (~binary_hit).sum() >= 10:
            hit_med = float(np.median(lin_str[binary_hit]))
            miss_med = float(np.median(lin_str[~binary_hit]))
            hit_fold = hit_med / max(miss_med, 1e-6)
            hit_rate = float(binary_hit.mean())
        else:
            hit_fold = np.nan
            hit_rate = np.nan
        return {
            "method": method_label,
            "feature_mode": score_type,
            "n_features": n_feats,
            "n_promoters": len(str_df),
            "spearman_rho": raw_r,
            "spearman_p": raw_p,
            "partial_rho_gc": part_r,
            "partial_p_gc": part_p,
            "hit_rate": hit_rate,
            "hit_vs_miss_fold": hit_fold,
            "top10_median": top10_med,
            "bot10_median": bot10_med,
            "top10_vs_bot10_fold": top10_med / max(bot10_med, 1e-6),
            "top10_vs_bot10_mwu_p": float(p_tb10),
        }

    def ridge_cv_predict(X: np.ndarray, alpha: float = 100.0) -> np.ndarray:
        oof = np.zeros(len(X), dtype=np.float64)
        for tr_i, va_i in kf.split(X):
            sc = StandardScaler()
            Xtr = sc.fit_transform(X[tr_i])
            Xva = sc.transform(X[va_i])
            reg = Ridge(alpha=alpha)
            reg.fit(Xtr, y_log[tr_i])
            oof[va_i] = reg.predict(Xva)
        return oof

    deep_rows = []

    # 3A. Biological ceiling benchmarks (Textbook TATAAT/TTGACA & RegulonDB Curated)
    # 50-nt coords: TSS is at index 50, so -10 start (0-based) expected around [-18, -8] -> [32, 42]; -35 around [-42, -30] -> [8, 20]
    bio_specs = [
        ("Textbook Consensus (-10 TATAAT)", canon_m10, False, (32, 42)),
        ("Textbook Consensus (-35 TTGACA)", canon_m35, False, (8, 20)),
        ("RegulonDB Curated (-10)", cur_m10, False, (32, 42)),
        ("RegulonDB Curated (-35)", cur_m35, False, (8, 20)),
    ]
    bio_scans = {}
    for b_label, pwm, ds, bnd in bio_specs:
        sc_s, st_s, _ = scan_pwm_batch(enc_str, pwm, bg, double_strand=ds, start_bounds=bnd)
        sc_n50, _, _ = scan_pwm_batch(enc_nat_50, pwm, bg, double_strand=ds, start_bounds=bnd)
        thr50 = float(np.quantile(sc_n50, 0.90, method="higher"))
        mu50 = float(np.mean(sc_n50))
        sd50 = float(max(np.std(sc_n50), 1e-6))
        bio_scans[b_label] = (sc_s, st_s, (sc_s - mu50) / sd50, sc_s > thr50)
        deep_rows.append(summarize_score_vec(b_label, "Single Bio Box (TSS-Window)", 1, sc_s, sc_s > thr50))

        # Also check full 50-nt ds=True for Textbook -10 as unpositioned reference
        if "Textbook" in b_label and "-10" in b_label:
            sc_full, _, _ = scan_pwm_batch(enc_str, pwm, bg, double_strand=True, start_bounds=None)
            sc_nf, _, _ = scan_pwm_batch(enc_nat_50, pwm, bg, double_strand=True, start_bounds=None)
            thrf = float(np.quantile(sc_nf, 0.90, method="higher"))
            deep_rows.append(summarize_score_vec("Textbook (-10 TATAAT, Full-50bp ds)", "Unpositioned Bio Box", 1, sc_full, sc_full > thrf))

    # Pairwise joint Ridge CV for Textbook & RegulonDB Curated (-35 + -10 + Spacer)
    for pair_name, u_key, d_key in [
        ("Textbook (-35 + -10 + Spacer)", "Textbook Consensus (-35 TTGACA)", "Textbook Consensus (-10 TATAAT)"),
        ("RegulonDB Curated (-35 + -10 + Spacer)", "RegulonDB Curated (-35)", "RegulonDB Curated (-10)"),
    ]:
        _, st_u, zu, hu = bio_scans[u_key]
        _, st_d, zd, hd = bio_scans[d_key]
        gaps = st_d - (st_u + 6)
        valid_gap = ((gaps >= 15) & (gaps <= 19)).astype(float)
        both_opt = (hu & hd & (gaps >= 15) & (gaps <= 19)).astype(float)
        gap_dist = -np.abs(gaps - 17.0)
        X_bio = np.column_stack([zu, zd, zu + zd, both_opt, valid_gap, gap_dist])
        oof_bio = ridge_cv_predict(X_bio, alpha=50.0)
        deep_rows.append(summarize_score_vec(pair_name, "Bio Joint + Spacer (5-fold CV)", X_bio.shape[1], oof_bio, hu & hd & (gaps >= 15) & (gaps <= 19)))

    # 3B. Multi-element 5-fold CV Ridge scoring across all 7 ML/bioinfo methods
    pa_motifs, pa_ds, pa_priors = method_pools[(sp, "PA-DualCNN (PA)", "20261005")]
    best_ec_pa_score = None
    pa_box_features = {}

    for m_name in ["MEME", "STREME", "ONEHOT", "PROKBERT", "CNN_SHIFT", "PA-DualCNN (PWM)", "PA-DualCNN (PA)"]:
        s_key = "existing" if m_name == "STREME" else "20261005"
        motifs, ds, priors = method_pools[(sp, m_name, s_key)]
        deduped = dedup_ranked_motifs(method_rankings[(sp, m_name, s_key)], motifs, cosine_gate=0.85)
        feats_top5, feats_all = [], []
        zmax_5 = np.full(len(str_df), -1e9)
        hit_5 = np.zeros(len(str_df), dtype=bool)
        for item in deduped:
            w = item["width"]
            if item["bounds"] is not None:
                pmin = priors[item["candidate"]]["pos_min"]
                pmax = priors[item["candidate"]]["pos_max"]
                if pmin > -w or pmax < -50:
                    continue
                b50 = (max(0, pmin + 50), min(50 - w, pmax + 50))
            else:
                b50 = None
            sc_s, st_s, _ = scan_pwm_batch(enc_str, motifs[item["candidate"]], bg, double_strand=ds, start_bounds=b50)
            sc_n50, _, _ = scan_pwm_batch(enc_nat_50, motifs[item["candidate"]], bg, double_strand=ds, start_bounds=b50)
            mu50 = float(np.mean(sc_n50))
            sd50 = float(max(np.std(sc_n50), 1e-6))
            thr50 = float(np.quantile(sc_n50, 0.90, method="higher"))
            z_vec = (sc_s - mu50) / sd50
            feats_all.append(z_vec)
            if len(feats_top5) < 5:
                feats_top5.append(z_vec)
                zmax_5 = np.maximum(zmax_5, z_vec)
                hit_5 |= sc_s > thr50
            if m_name == "PA-DualCNN (PA)":
                pa_box_features[item["candidate"]] = (z_vec, sc_s > thr50, st_s, w, priors[item["candidate"]])

        deep_rows.append(summarize_score_vec(m_name, "Top-5 z_max (untrained)", min(5, len(feats_top5)), zmax_5, hit_5))
        if len(feats_top5) >= 1:
            X5 = np.column_stack(feats_top5)
            oof5 = ridge_cv_predict(X5, alpha=100.0)
            deep_rows.append(summarize_score_vec(m_name, "Top-5 Ridge (5-fold CV)", X5.shape[1], oof5, hit_5))
        if len(feats_all) > len(feats_top5):
            Xa = np.column_stack(feats_all)
            oofa = ridge_cv_predict(Xa, alpha=100.0)
            deep_rows.append(summarize_score_vec(m_name, f"All-{Xa.shape[1]} Ridge (5-fold CV)", Xa.shape[1], oofa))

        if m_name == "PA-DualCNN (PA)":
            # Construct explicit pair/spacing features from Discovery-learned Z4_-10 and Z2_-35 / Z1_UP elements
            m10_cands = [k for k, v in pa_box_features.items() if v[4]["primary_zone"] == "Z4_-10"]
            m35_cands = [k for k, v in pa_box_features.items() if v[4]["primary_zone"] in ("Z2_-35", "Z1_UP")]
            extra_feats = []
            # Rank-1 -10 element and best Z2_-35 element
            z10, h10, st10, w10, _ = pa_box_features[m10_cands[0]]
            # Prefer Z2_-35 first for canonical spacer
            z2_cands = [k for k in m35_cands if pa_box_features[k][4]["primary_zone"] == "Z2_-35"]
            u_key = z2_cands[0] if z2_cands else m35_cands[0]
            zu, hu, stu, wu, _ = pa_box_features[u_key]
            gaps = st10 - (stu + wu)
            opt_gap = ((gaps >= 14) & (gaps <= 20)).astype(float)
            both_pa = (h10 & hu & (gaps >= 14) & (gaps <= 20)).astype(float)
            gap_pen = -np.abs(gaps - 17.0)
            # Also pair top 2 -10 elements x all -35/UP elements continuous synergy
            syn_list = [opt_gap, both_pa, gap_pen, z10 + zu, h10.astype(float), hu.astype(float)]
            for k10 in m10_cands[:2]:
                for k35 in m35_cands[:2]:
                    z_a, _, _, _, _ = pa_box_features[k10]
                    z_b, _, _, _, _ = pa_box_features[k35]
                    syn_list.append(z_a + z_b)
                    syn_list.append(np.minimum(z_a, z_b))
            X_full = np.column_stack(feats_all + syn_list)
            oof_full = ridge_cv_predict(X_full, alpha=200.0)
            deep_rows.append(
                summarize_score_vec(
                    "PA-DualCNN (PA + Pair/Spacing)",
                    "All + Pair/Spacing Ridge (5-fold CV)",
                    X_full.shape[1],
                    oof_full,
                    h10 & hu & (gaps >= 14) & (gaps <= 20),
                )
            )
            best_ec_pa_score = oof_full

    exp5_deep_df = pd.DataFrame(deep_rows)

    # 3C. Stratification & Dual-Box Synergy Analysis
    strat_rows = []
    # Extreme quantiles on PA-DualCNN (PA + Pair/Spacing) CV score
    for label, lo_q, hi_q in [
        ("PA-DualCNN CV Score: Top 10% vs Bot 10%", 0.10, 0.90),
        ("PA-DualCNN CV Score: Top 5% vs Bot 5%", 0.05, 0.95),
        ("PA-DualCNN CV Score: Q4 (Top 25%) vs Q1 (Bot 25%)", 0.25, 0.75),
    ]:
        ql, qh = np.quantile(best_ec_pa_score, [lo_q, hi_q])
        hi_v = lin_str[best_ec_pa_score >= qh]
        lo_v = lin_str[best_ec_pa_score <= ql]
        _, p_m = mannwhitneyu(hi_v, lo_v, alternative="two-sided")
        strat_rows.append(
            {
                "grouping": label,
                "stratum": f"High (top {int(round((1-hi_q)*100))}%)",
                "n_promoters": len(hi_v),
                "median_strength": float(np.median(hi_v)),
                "iqr_strength": float(np.percentile(hi_v, 75) - np.percentile(hi_v, 25)),
                "fold_vs_ref": float(np.median(hi_v) / max(np.median(lo_v), 1e-6)),
                "mwu_p_vs_ref": float(p_m),
            }
        )
        strat_rows.append(
            {
                "grouping": label,
                "stratum": f"Low (bot {int(round(lo_q*100))}%)",
                "n_promoters": len(lo_v),
                "median_strength": float(np.median(lo_v)),
                "iqr_strength": float(np.percentile(lo_v, 75) - np.percentile(lo_v, 25)),
                "fold_vs_ref": 1.0,
                "mwu_p_vs_ref": 1.0,
            }
        )

    # Dual-box biological synergy: PA-DualCNN (-10 TATACT vs Z2_-35) AND Textbook (-10 TATAAT vs -35 TTGACA)
    m10_main = [k for k, v in pa_box_features.items() if v[4]["primary_zone"] == "Z4_-10"][0]
    m35_main = [k for k, v in pa_box_features.items() if v[4]["primary_zone"] == "Z2_-35"][0]
    _, h_pa10, st_pa10, w_pa10, _ = pa_box_features[m10_main]
    _, h_pa35, st_pa35, w_pa35, _ = pa_box_features[m35_main]
    gaps_pa = st_pa10 - (st_pa35 + w_pa35)
    valid_pa_gap = (gaps_pa >= 12) & (gaps_pa <= 22)

    _, st_tb10, _, h_tb10 = bio_scans["Textbook Consensus (-10 TATAAT)"]
    _, st_tb35, _, h_tb35 = bio_scans["Textbook Consensus (-35 TTGACA)"]
    gaps_tb = st_tb10 - (st_tb35 + 6)
    valid_tb_gap = (gaps_tb >= 14) & (gaps_tb <= 20)

    for g_name, h10_b, h35_b, v_gap in [
        (f"PA-DualCNN Dual-Box ({pwm_consensus(pa_motifs[m35_main])} + {pwm_consensus(pa_motifs[m10_main])})", h_pa10, h_pa35, valid_pa_gap),
        ("Textbook Dual-Box (TTGACA + TATAAT)", h_tb10, h_tb35, valid_tb_gap),
    ]:
        both_m = h10_b & h35_b & v_gap
        only10_m = h10_b & ~both_m
        only35_m = h35_b & ~h10_b & ~both_m
        neither_m = (~h10_b) & (~h35_b)
        ref_vals = lin_str[neither_m]
        ref_med = float(np.median(ref_vals))
        kw_p = float(kruskal(lin_str[neither_m], lin_str[only35_m], lin_str[only10_m], lin_str[both_m]).pvalue)
        for s_name, mask in [
            ("Neither (-35=0, -10=0)", neither_m),
            ("-35 Only", only35_m),
            ("-10 Only", only10_m),
            ("Both (-35 & -10, valid spacer)", both_m),
        ]:
            vals = lin_str[mask]
            _, pv = mannwhitneyu(vals, ref_vals, alternative="greater") if s_name != "Neither (-35=0, -10=0)" and len(vals) >= 5 else (0.0, 1.0)
            strat_rows.append(
                {
                    "grouping": f"{g_name} [KW p={kw_p:.2e}]",
                    "stratum": s_name,
                    "n_promoters": int(mask.sum()),
                    "median_strength": float(np.median(vals)),
                    "iqr_strength": float(np.percentile(vals, 75) - np.percentile(vals, 25)),
                    "fold_vs_ref": float(np.median(vals) / max(ref_med, 1e-6)),
                    "mwu_p_vs_ref": float(pv),
                }
            )
    strat_df = pd.DataFrame(strat_rows)

    # 3D. Window Alignment Audit (81nt [-60,+20] vs 50nt [-50,-1])
    ranked_pa = dedup_ranked_motifs(method_rankings[(sp, "PA-DualCNN (PA)", "20261005")], pa_motifs, cosine_gate=0.85)
    win_rows = []
    # Part 1: Classify every PA-DualCNN motif
    n_inside, n_clipped, n_excluded = 0, 0, 0
    for rk_i, it in enumerate(ranked_pa, 1):
        nm = it["candidate"]
        pr = pa_priors[nm]
        w = it["width"]
        pmin, pmax = pr["pos_min"], pr["pos_max"]
        if pmax < -50 or pmin > -w:
            status = "Excluded (outside [-50,-1])"
            n_excluded += 1
        elif pmin >= -50 and pmax <= -w:
            status = "Fully inside [-50,-1]"
            n_inside += 1
        else:
            status = "Partially clipped at [-60,-51] or [+1,+20]"
            n_clipped += 1
        win_rows.append(
            {
                "audit_part": "Motif Window Coverage (26 E. coli PA-DualCNN)",
                "item": f"Rank{rk_i}_{nm}_{it['consensus']}",
                "tss_bounds": f"[{pmin}, {pmax}] (w={w})",
                "status_or_metric": status,
                "value_1": float(pr["tss_median"]),
                "value_2": np.nan,
                "note": f"Zone={pr['primary_zone']}; in TOP5={rk_i <= 5}",
            }
        )

    # Part 2: Quantify 81-nt -> 50-nt truncation loss on TJU E. coli Holdout
    enc_hp_81 = encode_dna_matrix(hold_pos.sequence.tolist())
    enc_hn_81 = encode_dna_matrix(hold_nat.sequence.tolist())
    enc_hs_81 = encode_dna_matrix(hold_shuf)
    enc_hp_50 = encode_dna_matrix([s[10:60] for s in hold_pos.sequence.tolist()])
    enc_hn_50 = encode_dna_matrix([s[10:60] for s in hold_nat.sequence.tolist()])
    enc_hs_50 = encode_dna_matrix([s[10:60] for s in hold_shuf])

    top5_ec = ranked_pa[:5]
    zp81 = np.full(len(hold_pos), -1e9); zn81 = np.full(len(hold_nat), -1e9); zs81 = np.full(len(hold_pos), -1e9)
    for it in top5_ec:
        pwm = pa_motifs[it["candidate"]]
        sp_s, _, _ = scan_pwm_batch(enc_hp_81, pwm, bg, False, it["bounds"])
        sn_s, _, _ = scan_pwm_batch(enc_hn_81, pwm, bg, False, it["bounds"])
        ss_s, _, _ = scan_pwm_batch(enc_hs_81, pwm, bg, False, it["bounds"])
        zp81 = np.maximum(zp81, (sp_s - it["mu_nat"]) / it["sd_nat"])
        zn81 = np.maximum(zn81, (sn_s - it["mu_nat"]) / it["sd_nat"])
        zs81 = np.maximum(zs81, (ss_s - it["mu_nat"]) / it["sd_nat"])
    auc_n81, auc_s81 = compute_group_auroc(hold_pos, hold_nat, zp81, zn81, zs81, hold_mix)

    zp50 = np.full(len(hold_pos), -1e9); zn50 = np.full(len(hold_nat), -1e9); zs50 = np.full(len(hold_pos), -1e9)
    used50 = 0
    for it in ranked_pa:
        pr = pa_priors[it["candidate"]]
        w = it["width"]
        if pr["pos_min"] > -w or pr["pos_max"] < -50:
            continue
        b50 = (max(0, pr["pos_min"] + 50), min(50 - w, pr["pos_max"] + 50))
        sp_s, _, _ = scan_pwm_batch(enc_hp_50, pa_motifs[it["candidate"]], bg, False, b50)
        sn_n50, _, _ = scan_pwm_batch(enc_nat_50, pa_motifs[it["candidate"]], bg, False, b50)
        sn_h50, _, _ = scan_pwm_batch(enc_hn_50, pa_motifs[it["candidate"]], bg, False, b50)
        ss_h50, _, _ = scan_pwm_batch(enc_hs_50, pa_motifs[it["candidate"]], bg, False, b50)
        mu50 = float(np.mean(sn_n50)); sd50 = float(max(np.std(sn_n50), 1e-6))
        zp50 = np.maximum(zp50, (sp_s - mu50) / sd50)
        zn50 = np.maximum(zn50, (sn_h50 - mu50) / sd50)
        zs50 = np.maximum(zs50, (ss_h50 - mu50) / sd50)
        used50 += 1
        if used50 >= 5:
            break
    auc_n50, auc_s50 = compute_group_auroc(hold_pos, hold_nat, zp50, zn50, zs50, hold_mix)

    win_rows.append({
        "audit_part": "Holdout 81nt vs 50nt Ablation",
        "item": "TJU E. coli Holdout full 81nt [-60,+20] TOP5",
        "tss_bounds": "[-60, +20]",
        "status_or_metric": "AUROC_nat / AUROC_shuf / Dual_AUROC",
        "value_1": auc_n81, "value_2": auc_s81,
        "note": f"Dual_AUROC={0.5*(auc_n81+auc_s81):.3f}; inside={n_inside}, clipped={n_clipped}, excluded={n_excluded}",
    })
    win_rows.append({
        "audit_part": "Holdout 81nt vs 50nt Ablation",
        "item": "TJU E. coli Holdout truncated 50nt [-50,-1] TOP5",
        "tss_bounds": "[-50, -1]",
        "status_or_metric": "AUROC_nat / AUROC_shuf / Dual_AUROC",
        "value_1": auc_n50, "value_2": auc_s50,
        "note": f"Dual_AUROC={0.5*(auc_n50+auc_s50):.3f}; Dual_AUROC drop={0.5*(auc_n81+auc_s81)-0.5*(auc_n50+auc_s50):+.3f}",
    })

    # Part 3: Compare direct 50-nt coordinate mapping vs bg-padded 81-nt scanning on 11,353 strength seqs
    rng = np.random.default_rng(20261005)
    bases = np.array(["A", "C", "G", "T"])
    up_pad = ["".join(rng.choice(bases, size=10, p=bg)) for _ in range(len(str_df))]
    dn_pad = ["".join(rng.choice(bases, size=21, p=bg)) for _ in range(len(str_df))]
    padded_81 = [u + s + d for u, s, d in zip(up_pad, str_df.sequence.tolist(), dn_pad)]
    enc_pad81 = encode_dna_matrix(padded_81)
    z_map50 = np.full(len(str_df), -1e9)
    z_pad81 = np.full(len(str_df), -1e9)
    cnt_used = 0
    for it in ranked_pa:
        pr = pa_priors[it["candidate"]]
        w = it["width"]
        if pr["pos_min"] > -w or pr["pos_max"] < -50:
            continue
        b50 = (max(0, pr["pos_min"] + 50), min(50 - w, pr["pos_max"] + 50))
        sc50, _, _ = scan_pwm_batch(enc_str, pa_motifs[it["candidate"]], bg, False, b50)
        scn50, _, _ = scan_pwm_batch(enc_nat_50, pa_motifs[it["candidate"]], bg, False, b50)
        z_map50 = np.maximum(z_map50, (sc50 - scn50.mean()) / max(scn50.std(), 1e-6))

        sc81, _, _ = scan_pwm_batch(enc_pad81, pa_motifs[it["candidate"]], bg, False, it["bounds"])
        z_pad81 = np.maximum(z_pad81, (sc81 - it["mu_nat"]) / it["sd_nat"])
        cnt_used += 1
        if cnt_used >= 5:
            break
    corr_map_vs_pad = float(spearmanr(z_map50, z_pad81).statistic)
    _, _, rho_map50, p_map50 = partial_spearman_gc(z_map50, y_log, gc_arr)
    _, _, rho_pad81, p_pad81 = partial_spearman_gc(z_pad81, y_log, gc_arr)
    win_rows.append({
        "audit_part": "50nt Mapped vs 81nt BG-Padded Check",
        "item": "11,353 Strength Promoters TOP5-applicable",
        "tss_bounds": "[-50,-1] -> index [10:60] in 81nt",
        "status_or_metric": "Spearman(mapped50, padded81) & partial_rho_gc",
        "value_1": corr_map_vs_pad,
        "value_2": rho_pad81,
        "note": f"mapped50 partial_rho_gc={rho_map50:.4f} (p={p_map50:.1e}) vs bg_padded81 partial_rho_gc={rho_pad81:.4f} (p={p_pad81:.1e})",
    })

    return exp5_deep_df, strat_df, pd.DataFrame(win_rows), str_df


# ==============================================================================
# MODULE 4: Regulatory Grammar 6-Tier Sweep & RegulonDB 250 Miss Dissection
# ==============================================================================

def run_module4_grammar_sweep_and_dissection(
    tju_data: dict,
    method_pools: dict,
    method_rankings: dict,
) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    print("[Module 4] Running 6-tier regulatory grammar sweep & RegulonDB 250 miss dissection...", flush=True)

    # Reconstruct frozen Discovery rules identically to run_extended_experiments.py
    species_rules = {}
    for sp in SPECIES:
        motifs, _, priors = method_pools[(sp, "PA-DualCNN (PA)", "20261005")]
        ranked = method_rankings[(sp, "PA-DualCNN (PA)", "20261005")]
        deduped = dedup_ranked_motifs(ranked, motifs, cosine_gate=0.85)
        disc_pos, disc_nat, disc_shuf, _ = tju_data[sp]["discovery"]
        bg = background(disc_nat.sequence.tolist())

        enc_dp = encode_dna_matrix(disc_pos.sequence.tolist())
        enc_dn = encode_dna_matrix(disc_nat.sequence.tolist())
        enc_ds = encode_dna_matrix(disc_shuf)

        # Store multi-quantile Discovery thresholds on nat_control
        thrs_by_cand = {}
        disc_scans = {}
        for item in deduped[:8]:
            nm = item["candidate"]
            pwm = motifs[nm]
            sp_d, st_d, _ = scan_pwm_batch(enc_dp, pwm, bg, double_strand=False, start_bounds=item["bounds"])
            sn_d, _, _ = scan_pwm_batch(enc_dn, pwm, bg, double_strand=False, start_bounds=item["bounds"])
            ss_d, _, _ = scan_pwm_batch(enc_ds, pwm, bg, double_strand=False, start_bounds=item["bounds"])
            thrs_by_cand[nm] = {
                0.80: float(np.quantile(sn_d, 0.80, method="higher")),
                0.85: float(np.quantile(sn_d, 0.85, method="higher")),
                0.90: float(item["thr_nat_q90"]),
                0.95: float(np.quantile(sn_d, 0.95, method="higher")),
            }
            disc_scans[nm] = (sp_d > item["thr_nat_q90"], st_d, ss_d > item["thr_nat_q90"], item)

        pair_cands = []
        for it_a, it_b in combinations(deduped[:8], 2):
            na, nb = it_a["candidate"], it_b["candidate"]
            if priors[na]["primary_zone"] == priors[nb]["primary_zone"]:
                continue
            if priors[na]["tss_median"] > priors[nb]["tss_median"]:
                na, nb = nb, na
                it_a, it_b = it_b, it_a
            ha, sta, hsa, _ = disc_scans[na]
            hb, stb, hsb, _ = disc_scans[nb]
            co_d = ha & hb
            co_sd = hsa & hsb
            wa = it_a["width"]
            gaps_d = [int(stb[i]) - (int(sta[i]) + wa) for i in np.flatnonzero(co_d) if int(stb[i]) >= int(sta[i]) + wa]
            if len(gaps_d) < 5:
                continue
            g_p10 = max(0, int(np.floor(np.percentile(gaps_d, 10))))
            g_p25 = max(0, int(np.floor(np.percentile(gaps_d, 25))))
            g_p75 = int(np.ceil(np.percentile(gaps_d, 75)))
            g_p90 = int(np.ceil(np.percentile(gaps_d, 90)))
            exc = float(co_d.mean() - co_sd.mean())
            pair_cands.append((exc, len(gaps_d), it_a, it_b, g_p10, g_p90, g_p25, g_p75))
        pair_cands.sort(key=lambda x: (-x[0], -x[1]))

        species_rules[sp] = {
            "deduped": deduped,
            "single5": deduped[:5],
            "single3": deduped[:3],
            "pairs3": pair_cands[:3],
            "thrs": thrs_by_cand,
            "motifs": motifs,
            "priors": priors,
            "bg": bg,
        }

    tiers = [
        ("T1_Loose_Single (Top5, q80)", "single", 5, 0.80, "none"),
        ("T2_Standard_Single (Top3, q90)", "single", 3, 0.90, "none"),
        ("T3_Strict_Single (Top3, q95)", "single", 3, 0.95, "none"),
        ("T4_Relaxed_Pair (Top3 pairs, q85, gap±3bp)", "pair", 3, 0.85, "relaxed3"),
        ("T5_Standard_Pair (Top3 pairs, q90, gap[p10,p90])", "pair", 3, 0.90, "std"),
        ("T6_Strict_Pair (Top3 pairs, q95, gap[p25,p75])", "pair", 3, 0.95, "tight"),
    ]

    def eval_tier_mask(sp_rule: dict, seq_enc: np.ndarray, tier_tuple: tuple) -> np.ndarray:
        _, kind, topk, q_thr, gap_mode = tier_tuple
        n = len(seq_enc)
        hit = np.zeros(n, dtype=bool)
        if kind == "single":
            cands = sp_rule["deduped"][:topk]
            for it in cands:
                nm = it["candidate"]
                sc, _, _ = scan_pwm_batch(seq_enc, sp_rule["motifs"][nm], sp_rule["bg"], False, it["bounds"])
                hit |= sc > sp_rule["thrs"][nm][q_thr]
            return hit
        for _, _, it_a, it_b, g10, g90, g25, g75 in sp_rule["pairs3"]:
            na, nb = it_a["candidate"], it_b["candidate"]
            wa = it_a["width"]
            if gap_mode == "relaxed3":
                lo, hi = max(0, g10 - 3), g90 + 3
            elif gap_mode == "std":
                lo, hi = g10, g90
            else:
                lo, hi = g25, g75
            sa, sta, _ = scan_pwm_batch(seq_enc, sp_rule["motifs"][na], sp_rule["bg"], False, it_a["bounds"])
            sb, stb, _ = scan_pwm_batch(seq_enc, sp_rule["motifs"][nb], sp_rule["bg"], False, it_b["bounds"])
            gap = stb - (sta + wa)
            hit |= (sa > sp_rule["thrs"][na][q_thr]) & (sb > sp_rule["thrs"][nb][q_thr]) & (gap >= lo) & (gap <= hi)
        return hit

    sweep_rows = []
    # Evaluate on TJU 6-species Holdout
    holdout_tier_sp_rows = []
    for sp in SPECIES:
        hold_pos, hold_nat, hold_shuf, mixed = tju_data[sp]["holdout"]
        enc_hp = encode_dna_matrix(hold_pos.sequence.tolist())
        enc_hn = encode_dna_matrix(hold_nat.sequence.tolist())
        enc_hs = encode_dna_matrix(hold_shuf)
        sp_rule = species_rules[sp]
        for t_tup in tiers:
            hp = eval_tier_mask(sp_rule, enc_hp, t_tup)
            hn = eval_tier_mask(sp_rule, enc_hn, t_tup)
            hs = eval_tier_mask(sp_rule, enc_hs, t_tup)
            rates = compute_group_rates(hold_pos, hold_nat, hp, hn, hs, mixed)
            prec_nat = rates["pos_rate"] / max(rates["pos_rate"] + rates["nat_rate"], 1e-9)
            prec_shuf = rates["pair_pos_rate"] / max(rates["pair_pos_rate"] + rates["shuf_rate"], 1e-9)
            f1_nat = 2 * prec_nat * rates["pos_rate"] / max(prec_nat + rates["pos_rate"], 1e-9)
            holdout_tier_sp_rows.append(
                {
                    "cohort": f"TJU_{SPECIES_SHORT[sp]}",
                    "tier": t_tup[0],
                    "coverage_pos": rates["pos_rate"],
                    "nat_fp_rate": rates["nat_rate"],
                    "shuf_fp_rate": rates["shuf_rate"],
                    "fold_vs_nat": (rates["pos_rate"] + 1e-4) / (rates["nat_rate"] + 1e-4),
                    "fold_vs_shuf": (rates["pair_pos_rate"] + 1e-4) / (rates["shuf_rate"] + 1e-4),
                    "prec_vs_nat": prec_nat,
                    "prec_vs_shuf": prec_shuf,
                    "f1_vs_nat": f1_nat,
                }
            )
    hold_sp_df = pd.DataFrame(holdout_tier_sp_rows)
    hold_mean = hold_sp_df.groupby("tier", as_index=False, sort=False).mean(numeric_only=True)
    hold_mean.insert(0, "cohort", "TJU_6Species_Holdout_Mean")

    # Evaluate on RegulonDB 250 External
    ext_dir = V2 / "regulondb_ecoli/core"
    ext_pos_recs = fasta(ext_dir / "external_validation.positive.fasta")
    ext_shf_recs = dict(fasta(ext_dir / "external_validation.dinucleotide_null.fasta"))
    ext_master = pd.read_csv(ext_dir / "sequence_master.tsv", sep="\t").set_index("sequence_id")
    ext_pos_df = pd.DataFrame([{"sequence_id": k, "sequence": v, "leakage_group": ext_master.loc[k, "leakage_group"]} for k, v in ext_pos_recs])
    ext_shuf_seqs = [ext_shf_recs[f"{k}__dinucleotide_null"] for k in ext_pos_df.sequence_id]

    _, ec_hold_nat, _, _ = tju_data["tjupan_escherichia_coli"]["holdout"]
    enc_ext_p = encode_dna_matrix(ext_pos_df.sequence.tolist())
    enc_ext_s = encode_dna_matrix(ext_shuf_seqs)
    enc_ec_hn = encode_dna_matrix(ec_hold_nat.sequence.tolist())
    ec_rule = species_rules["tjupan_escherichia_coli"]

    ext_tier_masks = {}
    ext_rows = []
    for t_tup in tiers:
        hp = eval_tier_mask(ec_rule, enc_ext_p, t_tup)
        hn = eval_tier_mask(ec_rule, enc_ec_hn, t_tup)
        hs = eval_tier_mask(ec_rule, enc_ext_s, t_tup)
        ext_tier_masks[t_tup[0]] = hp
        rates = compute_group_rates(ext_pos_df, ec_hold_nat, hp, hn, hs, set())
        prec_nat = rates["pos_rate"] / max(rates["pos_rate"] + rates["nat_rate"], 1e-9)
        prec_shuf = rates["pair_pos_rate"] / max(rates["pair_pos_rate"] + rates["shuf_rate"], 1e-9)
        f1_nat = 2 * prec_nat * rates["pos_rate"] / max(prec_nat + rates["pos_rate"], 1e-9)
        ext_rows.append(
            {
                "cohort": "RegulonDB_250_External",
                "tier": t_tup[0],
                "coverage_pos": rates["pos_rate"],
                "nat_fp_rate": rates["nat_rate"],
                "shuf_fp_rate": rates["shuf_rate"],
                "fold_vs_nat": (rates["pos_rate"] + 1e-4) / (rates["nat_rate"] + 1e-4),
                "fold_vs_shuf": (rates["pair_pos_rate"] + 1e-4) / (rates["shuf_rate"] + 1e-4),
                "prec_vs_nat": prec_nat,
                "prec_vs_shuf": prec_shuf,
                "f1_vs_nat": f1_nat,
            }
        )
    sweep_df = pd.concat([hold_mean, pd.DataFrame(ext_rows)], ignore_index=True)

    # 4B. RegulonDB 250 Strict-Grammar (T5) Miss Dissection
    hit_t5 = ext_tier_masks["T5_Standard_Pair (Top3 pairs, q90, gap[p10,p90])"]
    hit_t1 = ext_tier_masks["T1_Loose_Single (Top5, q80)"]
    hit_t4 = ext_tier_masks["T4_Relaxed_Pair (Top3 pairs, q85, gap±3bp)"]
    hit_t2 = ext_tier_masks["T2_Standard_Single (Top3, q90)"]

    # Check if any of the 3 top pairs satisfy BOTH motifs > q90 (without gap/order filter)
    both_no_gap_hit = np.zeros(len(ext_pos_df), dtype=bool)
    up_only_or_down_m10_hit = np.zeros(len(ext_pos_df), dtype=bool)
    m10_hit_t5_cands = np.zeros(len(ext_pos_df), dtype=bool)
    for _, _, it_a, it_b, g10, g90, _, _ in ec_rule["pairs3"]:
        na, nb = it_a["candidate"], it_b["candidate"]
        sa, _, _ = scan_pwm_batch(enc_ext_p, ec_rule["motifs"][na], ec_rule["bg"], False, it_a["bounds"])
        sb, _, _ = scan_pwm_batch(enc_ext_p, ec_rule["motifs"][nb], ec_rule["bg"], False, it_b["bounds"])
        ha = sa > ec_rule["thrs"][na][0.90]
        hb = sb > ec_rule["thrs"][nb][0.90]
        both_no_gap_hit |= (ha & hb)
        m10_hit_t5_cands |= hb  # downstream motif in Z4_-10

    # Check canonical TGn extended -10 signature around TSS[-18, -11] (0-based 42..49) in raw sequence
    has_tgn_ext10 = np.array(["TG" in s[42:50] for s in ext_pos_df.sequence.tolist()], dtype=bool)

    sa_df = pd.read_csv(ext_dir / "sigma_associations.tsv", sep="\t")
    sa_ext = sa_df[sa_df["sequence_id"].isin(ext_pos_df["sequence_id"])]
    sig_sets = sa_ext.groupby("sequence_id")["sigma_raw"].apply(lambda x: sorted(set(x))).to_dict()

    sigma_cats = []
    has_sigma70 = []
    pure_alt = []
    is_unknown = []
    for sid in ext_pos_df.sequence_id:
        sset = sig_sets.get(sid, ["unknown"])
        s70 = "Sigma70" in sset
        unk = sset == ["unknown"]
        p_alt = (not s70) and (not unk)
        has_sigma70.append(s70)
        is_unknown.append(unk)
        pure_alt.append(p_alt)
        if s70 and len(sset) == 1:
            sigma_cats.append("Sigma70_only")
        elif s70:
            sigma_cats.append("Sigma70+Alt_dual")
        elif unk:
            sigma_cats.append("Unknown_sigma")
        else:
            sigma_cats.append("Pure_Alt_Sigma(" + "/".join(sset) + ")")

    ext_pos_df["strict_hit_T5"] = hit_t5
    ext_pos_df["sigma_cat"] = sigma_cats
    ext_pos_df["has_sigma70"] = has_sigma70
    ext_pos_df["pure_alt_sigma"] = pure_alt
    ext_pos_df["unknown_sigma"] = is_unknown

    # Sigma composition comparison: Strict_Hit vs Strict_Missed
    miss_rows = []
    n_hit = int(hit_t5.sum())
    n_miss = int((~hit_t5).sum())
    for grp_label, mask in [
        ("Any Sigma70 (pure or dual)", np.array(has_sigma70)),
        ("Pure Sigma70 only", ext_pos_df.sigma_cat.to_numpy() == "Sigma70_only"),
        ("Pure Alternative Non-Sigma70 (38/24/32/54)", np.array(pure_alt)),
        ("Unknown Sigma annotation", np.array(is_unknown)),
    ]:
        h_cnt = int((hit_t5 & mask).sum())
        m_cnt = int((~hit_t5 & mask).sum())
        _, p_enr = fisher_exact([[h_cnt, n_hit - h_cnt], [m_cnt, n_miss - m_cnt]], alternative="two-sided")
        miss_rows.append(
            {
                "analysis_section": "Part A: Sigma Composition (Hit vs Missed)",
                "category": grp_label,
                "hit_count": h_cnt,
                "hit_pct": h_cnt / max(n_hit, 1),
                "missed_count": m_cnt,
                "missed_pct": m_cnt / max(n_miss, 1),
                "total_250_count": h_cnt + m_cnt,
                "fisher_p_diff": float(p_enr),
                "note": f"Hit N={n_hit} ({n_hit/250:.1%}), Missed N={n_miss} ({n_miss/250:.1%})",
            }
        )

    # Hierarchical mutually-exclusive breakdown of the Missed promoters (~188)
    missed = ~hit_t5
    r1_alt = missed & np.array(pure_alt)
    r2_unk = missed & (~np.array(pure_alt)) & np.array(is_unknown)
    rem_s70 = missed & (~r1_alt) & (~r2_unk)  # Missed confirmed Sigma70 promoters
    r3_spacing_filtered = rem_s70 & both_no_gap_hit
    rem_s70_b = rem_s70 & (~r3_spacing_filtered)
    r4_minus10_or_ext10 = rem_s70_b & (m10_hit_t5_cands | hit_t2)
    rem_s70_c = rem_s70_b & (~r4_minus10_or_ext10)
    r5_relaxed_recoverable = rem_s70_c & (hit_t4 | hit_t1)
    r6_weak_degenerate = rem_s70_c & (~r5_relaxed_recoverable)

    for cat_name, m_arr, note_txt in [
        ("1. Confirmed Alternative Non-Sigma70 (38/24/32/54)", r1_alt, "Biologically lacks canonical Sigma70 -35/-10 pair"),
        ("2. Unannotated / Unknown Sigma promoters", r2_unk, f"Unannotated in RegulonDB; {(r2_unk & hit_t2).sum()} carry core -10 hit alone"),
        ("3. Sigma70: Both boxes hit q90, filtered by strict spacing/order", r3_spacing_filtered, "Upstream+Downstream >q90 but spacer outside strict Discovery [p10,p90]"),
        ("4. Sigma70: Core -10 / Extended -10 only (lacks -35/UP pair)", r4_minus10_or_ext10, f"Single -10 active without canonical -35; TGn motif present in {(r4_minus10_or_ext10 & has_tgn_ext10).sum()}/{r4_minus10_or_ext10.sum()}"),
        ("5. Sigma70: Sub-threshold motifs recovered by Relaxed T1/T4", r5_relaxed_recoverable, "Recovered when loosening threshold q85/q80 or spacing ±3bp"),
        ("6. Sigma70: Weak / degenerate / non-canonical initiation", r6_weak_degenerate, "Weak degenerate sites or factor-dependent initiation even below q80"),
    ]:
        cnt = int(m_arr.sum())
        miss_rows.append(
            {
                "analysis_section": "Part B: Mutually Exclusive Missed Dissection",
                "category": cat_name,
                "hit_count": 0,
                "hit_pct": 0.0,
                "missed_count": cnt,
                "missed_pct": cnt / max(n_miss, 1),
                "total_250_count": cnt,
                "fisher_p_diff": np.nan,
                "note": note_txt,
            }
        )

    assert int(r1_alt.sum() + r2_unk.sum() + r3_spacing_filtered.sum() + r4_minus10_or_ext10.sum() + r5_relaxed_recoverable.sum() + r6_weak_degenerate.sum()) == n_miss
    miss_df = pd.DataFrame(miss_rows)
    return sweep_df, hold_sp_df, miss_df


# ==============================================================================
# MODULE 5: Publication Figures (fig7 & fig8) & Summary Report
# ==============================================================================

def generate_audit_figures(
    exp5_deep_df: pd.DataFrame,
    strat_df: pd.DataFrame,
    sweep_df: pd.DataFrame,
    miss_df: pd.DataFrame,
) -> None:
    fig_dir = OUT / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)

    # Fig 7: Exp 5 Biological Ceiling + Multi-Element Ridge CV & Dual-Box Stratification
    fig, axes = plt.subplots(1, 2, figsize=(14.0, 5.4), dpi=300)

    # Left panel: Partial Spearman vs GC across methods (Top-5 / CV Ridge vs Textbook & Curated)
    plot_items = [
        ("PA-DualCNN (PA + Pair/Spacing)", "All + Pair/Spacing Ridge (5-fold CV)", "PA-DualCNN (PA+Pair CV)", "#D81B60"),
        ("PA-DualCNN (PA)", "Top-5 z_max (untrained)", "PA-DualCNN (PA Top5)", "#EC407A"),
        ("CNN_SHIFT", "Top-5 Ridge (5-fold CV)", "CNN_SHIFT (Top5 CV)", "#FFA726"),
        ("PA-DualCNN (PWM)", "Top-5 Ridge (5-fold CV)", "PA-DualCNN (PWM Top5 CV)", "#42A5F5"),
        ("STREME", "Top-5 Ridge (5-fold CV)", "STREME (Top5 CV)", "#26A69A"),
        ("MEME", "Top-5 Ridge (5-fold CV)", "MEME (Top5 CV)", "#5C6BC0"),
        ("PROKBERT", "Top-5 Ridge (5-fold CV)", "PROKBERT (Top5 CV)", "#9E9E9E"),
        ("ONEHOT", "Top-5 Ridge (5-fold CV)", "ONEHOT (Top5 CV)", "#8D6E63"),
        ("Textbook (-35 + -10 + Spacer)", "Bio Joint + Spacer (5-fold CV)", "教科书标准 (-35/-10+间距)", "#2E7D32"),
        ("RegulonDB Curated (-35 + -10 + Spacer)", "Bio Joint + Spacer (5-fold CV)", "RegulonDB标杆 (-35/-10+间距)", "#1B5E20"),
    ]
    labels, rhos, cols = [], [], []
    for m_l, f_m, disp, col in plot_items:
        sub = exp5_deep_df[(exp5_deep_df.method == m_l) & (exp5_deep_df.feature_mode == f_m)]
        if len(sub):
            labels.append(disp)
            rhos.append(float(sub["partial_rho_gc"].iloc[0]))
            cols.append(col)
    y_pos = np.arange(len(labels))[::-1]
    axes[0].barh(y_pos, rhos, color=cols, height=0.62, edgecolor="white")
    axes[0].axvline(0.0, color="#424242", linewidth=0.9)
    # Textbook single -10 reference vertical dashed line
    tb10_rho = float(exp5_deep_df[exp5_deep_df.method == "Textbook Consensus (-10 TATAAT)"]["partial_rho_gc"].iloc[0])
    axes[0].axvline(tb10_rho, color="#2E7D32", linestyle="--", linewidth=1.2, label=f"教科书单-10 TATAAT 参照 ({tb10_rho:.3f})")
    axes[0].set_yticks(y_pos)
    axes[0].set_yticklabels(labels, fontsize=8.8)
    axes[0].set_xlim(min(-0.02, min(rhos) - 0.025), max(rhos) + 0.036)
    axes[0].set_ylim(-1.15, len(labels) - 0.35)
    for y_i, rv in zip(y_pos, rhos):
        x_txt = max(rv + 0.0028, tb10_rho + 0.0025) if 0 <= rv <= tb10_rho else rv + (0.0028 if rv >= 0 else -0.0028)
        axes[0].text(
            x_txt,
            y_i,
            f"{rv:+.3f}",
            va="center",
            ha="left" if rv >= 0 else "right",
            fontsize=8.3,
            fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.12", facecolor="white", edgecolor="none", alpha=0.82),
        )
    axes[0].set_xlabel("GC 校正偏 Spearman 相关系数 (partial rho_gc)", fontsize=9.8)
    axes[0].set_title("实验 5：无监督方法 vs 教科书/RegulonDB 理论上限", fontsize=11, fontweight="bold")
    axes[0].legend(frameon=False, fontsize=8.2, loc="lower right")
    axes[0].grid(axis="x", alpha=0.25)
    axes[0].spines["top"].set_visible(False)
    axes[0].spines["right"].set_visible(False)

    # Right panel: Dual-Box Synergy & Top/Bot 10% Median Strength
    pa_box_str = strat_df[strat_df.grouping.str.startswith("PA-DualCNN Dual-Box")]
    order_str = [
        ("Neither (-35=0, -10=0)", "均未命中", "#B0BEC5"),
        ("-35 Only", "仅命中 -35", "#90CAF9"),
        ("-10 Only", "仅命中 -10", "#F48FB1"),
        ("Both (-35 & -10, valid spacer)", "双盒协同\n(合法间距)", "#D81B60"),
    ]
    meds = [float(pa_box_str[pa_box_str.stratum == k]["median_strength"].iloc[0]) for k, _, _ in order_str]
    ns = [int(pa_box_str[pa_box_str.stratum == k]["n_promoters"].iloc[0]) for k, _, _ in order_str]
    folds = [float(pa_box_str[pa_box_str.stratum == k]["fold_vs_ref"].iloc[0]) for k, _, _ in order_str]
    b_cols = [c for _, _, c in order_str]
    b_lbls = [l for _, l, _ in order_str]
    x_b = np.arange(len(b_lbls))
    axes[1].bar(x_b, meds, color=b_cols, width=0.55, edgecolor="white")
    for xi, mv, nv, fv in zip(x_b, meds, ns, folds):
        txt = f"{mv:.1f}\n(n={nv}, {fv:.2f}x)" if xi > 0 else f"{mv:.1f}\n(n={nv})"
        axes[1].text(xi, mv + 4.5, txt, ha="center", va="bottom", fontsize=8.3, fontweight="bold" if xi == 3 else "normal")
    axes[1].set_xticks(x_b)
    axes[1].set_xticklabels(b_lbls, fontsize=9.2)
    axes[1].set_ylim(0, max(meds) * 1.24)
    axes[1].set_ylabel("大肠杆菌实测表达强度中位数 (11,353 条去重叠启动子)", fontsize=9.8)
    axes[1].set_title("PA-DualCNN 双元件协同分层强度跃升", fontsize=11, fontweight="bold")
    axes[1].grid(axis="y", alpha=0.25)
    axes[1].spines["top"].set_visible(False)
    axes[1].spines["right"].set_visible(False)

    fig.tight_layout()
    fig.savefig(fig_dir / "fig7_exp5_strength_ceiling_and_stratification.png", dpi=300)
    plt.close(fig)

    # Fig 8: Regulatory Grammar Precision-Coverage Tradeoff & RegulonDB 250 Miss Dissection
    fig, axes = plt.subplots(1, 2, figsize=(14.2, 5.4), dpi=300)

    short_tags = ["T1 宽松单核", "T2 标准单核", "T3 严格单核", "T4 宽松双核", "T5 标准双核", "T6 极严双核"]
    # Explicit data-coordinate label placements with leader arrows to eliminate all curve/text overlap
    tju_label_xy = [(81, 56.5), (82, 77.5), (67, 84.5), (41, 86.2), (24, 88.2), (16, 98.2)]
    ext_label_xy = [(76, 65.5), (56, 70.0), (40, 77.0), (45, 95.8), (27, 99.0), (8, 86.5)]

    for coh, lbl, col, mk, label_coords in [
        ("TJU_6Species_Holdout_Mean", "TJU 6物种 Holdout 均值", "#1E88E5", "o", tju_label_xy),
        ("RegulonDB_250_External", "RegulonDB 250 外部集", "#D81B60", "s", ext_label_xy),
    ]:
        sub = sweep_df[sweep_df.cohort == coh]
        covs = sub["coverage_pos"].to_numpy() * 100.0
        precs = sub["prec_vs_nat"].to_numpy() * 100.0
        axes[0].plot(covs, precs, marker=mk, color=col, linewidth=2.2, markersize=6.5, label=lbl, zorder=3)
        for cx, py, tag, (tx, ty) in zip(covs, precs, short_tags, label_coords):
            axes[0].annotate(
                tag,
                xy=(cx, py),
                xytext=(tx, ty),
                textcoords="data",
                fontsize=7.7,
                color=col,
                ha="center",
                va="center",
                arrowprops=dict(arrowstyle="-", color=col, lw=0.75, alpha=0.75, shrinkA=2, shrinkB=4),
                bbox=dict(boxstyle="round,pad=0.14", facecolor="white", edgecolor="none", alpha=0.85),
                zorder=4,
            )
    axes[0].set_xlabel("正类覆盖率 / 语法满足率 (%)", fontsize=9.8)
    axes[0].set_ylabel("相对天然负类精确率 Prec_vs_Nat (%)", fontsize=9.8)
    axes[0].set_xlim(0, 106)
    axes[0].set_ylim(52, 102.5)
    axes[0].set_title("调控语法松紧度 6 档梯度：精确率-覆盖率权衡", fontsize=11, fontweight="bold")
    axes[0].legend(frameon=False, fontsize=8.8, loc="lower left")
    axes[0].grid(alpha=0.25)
    axes[0].spines["top"].set_visible(False)
    axes[0].spines["right"].set_visible(False)

    # Right panel: Mutually-exclusive breakdown of 188 Strict-Missed + 62 Strict-Hit promoters (stacked or horizontal bar)
    part_b = miss_df[miss_df.analysis_section.str.startswith("Part B")].copy()
    miss_labels = [
        "备选非σ70启动子\n(σ38/24/32/54)",
        "未注释/未知σ因子",
        "σ70 严格间距/顺序过滤\n(双盒均已过阈值)",
        "σ70 仅核心-10/延伸-10\n(天生缺-35盒)",
        "σ70 弱匹配\n(宽松规则可捞回)",
        "σ70 弱简并或依赖转录因子",
    ]
    counts = part_b["missed_count"].to_numpy()
    pcts = part_b["missed_pct"].to_numpy() * 100.0
    m_cols = ["#7E57C2", "#90A4AE", "#42A5F5", "#EC407A", "#FFA726", "#BCAAA4"]
    y_m = np.arange(len(miss_labels))[::-1]
    axes[1].barh(y_m, counts, color=m_cols, height=0.58, edgecolor="white")
    for yi, cnt, pc in zip(y_m, counts, pcts):
        axes[1].text(cnt + 1.2, yi, f"{cnt} 条 ({pc:.1f}%)", va="center", ha="left", fontsize=8.6)
    axes[1].set_yticks(y_m)
    axes[1].set_yticklabels(miss_labels, fontsize=8.6)
    axes[1].set_xlim(0, max(counts) * 1.32)
    axes[1].set_xlabel("RegulonDB 250 未命中样本数 (总未命中 188 条；严格命中 62 条中 σ70 占比极高)", fontsize=9.2)
    axes[1].set_title("严格语法未命中 (75.2%) 真实启动子的生物学构成剖析", fontsize=10.8, fontweight="bold")
    axes[1].grid(axis="x", alpha=0.25)
    axes[1].spines["top"].set_visible(False)
    axes[1].spines["right"].set_visible(False)

    fig.tight_layout()
    fig.savefig(fig_dir / "fig8_grammar_tradeoff_and_miss_dissection.png", dpi=300)
    plt.close(fig)


def main() -> None:
    t0 = time.monotonic()
    torch.set_num_threads(4)
    SCRATCH_DIR.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)

    tju_data = load_all_tju_data()
    method_pools, method_rankings = load_existing_method_pools(tju_data)

    # Module 1
    params_df, sens_df, site_char_df, tol_df, miss_attr_df = run_module1_fairness_and_recall(
        tju_data, method_pools, method_rankings
    )
    params_df.to_csv(OUT / "audit1_fairness_params.tsv", sep="\t", index=False)
    sens_df.to_csv(OUT / "audit1_fairness_sensitivity.tsv", sep="\t", index=False)
    site_char_df.to_csv(OUT / "audit1_site_characteristics.tsv", sep="\t", index=False)
    tol_df.to_csv(OUT / "audit1_ecoli_vs_bsub_recall_diagnosis.tsv", sep="\t", index=False)
    miss_attr_df.to_csv(OUT / "audit1_pa_miss_attribution.tsv", sep="\t", index=False)

    # Module 2
    inv_df, cv_df = run_module2_sigma_audit_and_cv()
    inv_df.to_csv(OUT / "audit2_sigma_inventory.tsv", sep="\t", index=False)
    cv_df.to_csv(OUT / "audit2_sigma_5fold_cv.tsv", sep="\t", index=False)

    # Module 3
    exp5_deep_df, strat_df, win_df, _ = run_module3_exp5_deepening(tju_data, method_pools, method_rankings)
    exp5_deep_df.to_csv(OUT / "audit3_exp5_deep_analysis.tsv", sep="\t", index=False)
    strat_df.to_csv(OUT / "audit3_exp5_box_stratification.tsv", sep="\t", index=False)
    win_df.to_csv(OUT / "audit3_exp5_window_alignment.tsv", sep="\t", index=False)

    # Module 4
    sweep_df, hold_sp_df, gram_miss_df = run_module4_grammar_sweep_and_dissection(
        tju_data, method_pools, method_rankings
    )
    sweep_df.to_csv(OUT / "audit4_grammar_strictness_sweep.tsv", sep="\t", index=False)
    hold_sp_df.to_csv(OUT / "audit4_grammar_holdout_per_species.tsv", sep="\t", index=False)
    gram_miss_df.to_csv(OUT / "audit4_regulondb250_miss_dissection.tsv", sep="\t", index=False)

    # Module 5: Figures & Markdown summary
    generate_audit_figures(exp5_deep_df, strat_df, sweep_df, gram_miss_df)

    tol_top5_ec_pa = tol_df[(tol_df.species == "tjupan_escherichia_coli") & (tol_df.budget == "TOP5") & (tol_df.method == "PA-DualCNN (PA)")]
    tol_top5_bs_pa = tol_df[(tol_df.species == "tjupan_bacillus_subtilis") & (tol_df.budget == "TOP5") & (tol_df.method == "PA-DualCNN (PA)")]
    tol_all_ec_pa = tol_df[(tol_df.species == "tjupan_escherichia_coli") & (tol_df.budget == "ALL") & (tol_df.method == "PA-DualCNN (PA)")]

    summary_lines = [
        "# 定向公平性审计与补强分析报告 (Modules 1-4)",
        "",
        f"耗时: {time.monotonic() - t0:.1f} s | 数据基准: 冻结 v2 防泄漏划分 | 无新增无关模型",
        "",
        "## 1. 实验 1-4 参数公平性审计与大肠杆菌召回率诊断",
        "### 1A. 7 个对比方法全参数对照表",
        df_to_md(params_df),
        "",
        "### 1B. 控制变量公平性重跑敏感性对照 (TJU 六物种 Holdout TOP5 均值 + RQ2 nmotifs=15 核查)",
        df_to_md(sens_df),
        "",
        "### 1C. E. coli (RegulonDB 46位点) vs B. subtilis (DBTBS 416位点) 生物学与坐标特征差异",
        df_to_md(site_char_df),
        "",
        "### 1D. PA-DualCNN (PA) 跨容差梯度 (-10/-35 坐标召回率变化) 与 E. coli 漏检归因",
        df_to_md(pd.concat([tol_top5_ec_pa, tol_all_ec_pa, tol_top5_bs_pa], ignore_index=True)),
        "",
        df_to_md(miss_attr_df),
        "",
        "## 2. 实验 2 完整 σ 因子样本清单与小样本 5 折群组隔离交叉验证",
        "### 2A. RegulonDB (6 组) 与 DBTBS (13 组) 全部目录样本量清单",
        df_to_md(inv_df),
        "",
        "### 2B. 8 个小众 σ 分组 (Holdout n < 20) 严格 5 折同源簇隔离 CV",
        df_to_md(cv_df),
        "",
        "## 3. 实验 5（启动子强度关联）深化分析 (11,353 条去重叠 E. coli 启动子)",
        "### 3A. 生物学理论标杆 vs 各方法 5 折 CV 岭回归联合打分 (GC 校正偏 Spearman)",
        df_to_md(exp5_deep_df, float_fmt=".4f"),
        "",
        "### 3B. 双元件协同与头尾分位表达强度分层",
        df_to_md(strat_df),
        "",
        "### 3C. 81 nt [-60,+20] vs 50 nt [-50,-1] 窗口对齐与截断影响核查",
        df_to_md(win_df),
        "",
        "## 4. 探索项（调控语法建模）6 档松紧度梯度扫描与 RegulonDB 250 未命中解析",
        "### 4A. 6 档规则精确率-覆盖率权衡表 (TJU 6 物种 Holdout 均值 & RegulonDB 250 外部集)",
        df_to_md(sweep_df),
        "",
        "### 4B. RegulonDB 250 严格语法命中 vs 未命中样本的 σ 构成与生物学归因",
        df_to_md(gram_miss_df),
    ]
    (OUT / "audit_followup_summary.md").write_text("\n".join(summary_lines) + "\n", encoding="utf-8")

    # Clean up transient scratch directory completely
    shutil.rmtree(SCRATCH_DIR, ignore_errors=True)
    print(f"AUDIT FOLLOWUP COMPLETED CLEANLY in {time.monotonic() - t0:.1f}s -> {OUT}", flush=True)


if __name__ == "__main__":
    main()
