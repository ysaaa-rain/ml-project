"""Extended v2 experiments: Exp 5 (Strength), Exp 6 (Combinatorial Co-occurrence), and Regulatory Grammar."""
from __future__ import annotations

import csv
import json
import math
from itertools import combinations
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import binomtest, fisher_exact, kruskal, mannwhitneyu, rankdata, spearmanr, t as student_t

from ..pr01_02_embedding_v2.audit import fasta
from ..pr01_02_embedding_v2.discovery import background, bh, group_presence
from .model import encode_dna_matrix, scan_pwm_batch
from .run_benchmark import (
    EMB_RUNS,
    MEME_DIR,
    OUT,
    SPECIES,
    SPECIES_SHORT,
    STREME_DIR,
    V2,
    compute_group_rates,
    dedup_ranked_motifs,
    df_to_md,
    load_tju_split,
    pwm_consensus,
    rank_and_calibrate_on_discovery,
    read_meme_unique,
)

ROOT = Path(__file__).resolve().parents[2]
STRENGTH_TXT = ROOT / "data/raw/tju_pan_promoter/strenth/data/supplementary/E_coli.txt"

plt.rcParams["font.sans-serif"] = ["Arial Unicode MS", "Heiti SC", "PingFang SC", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False


def revcomp(seq: str) -> str:
    trans = str.maketrans("ACGT", "TGCA")
    return seq.translate(trans)[::-1]


def partial_spearman_gc(x: np.ndarray, y: np.ndarray, gc: np.ndarray) -> Tuple[float, float, float, float]:
    """Raw Spearman and GC-rank-residualized partial Spearman correlation."""
    raw_rho, raw_p = spearmanr(x, y)
    if not np.isfinite(raw_rho):
        raw_rho, raw_p = 0.0, 1.0
    rx = rankdata(x).astype(float)
    ry = rankdata(y).astype(float)
    rg = rankdata(gc).astype(float)
    rg_c = rg - rg.mean()
    denom = float(np.dot(rg_c, rg_c))
    if denom > 0:
        rx_c = rx - rx.mean()
        ry_c = ry - ry.mean()
        rx_res = rx_c - (np.dot(rx_c, rg_c) / denom) * rg_c
        ry_res = ry_c - (np.dot(ry_c, rg_c) / denom) * rg_c
    else:
        rx_res, ry_res = rx - rx.mean(), ry - ry.mean()
    r_denom = float(np.linalg.norm(rx_res) * np.linalg.norm(ry_res))
    part_rho = float(np.dot(rx_res, ry_res) / r_denom) if r_denom > 0 else 0.0
    part_rho = max(-0.999999, min(0.999999, part_rho))
    df = max(len(x) - 3, 1)
    t_stat = part_rho * math.sqrt(df / max(1.0 - part_rho ** 2, 1e-12))
    part_p = float(2.0 * student_t.sf(abs(t_stat), df=df))
    return float(raw_rho), float(raw_p), part_rho, part_p


def load_nonoverlapping_ecoli_strength(disc_pos_seqs: Sequence[str], disc_nat_seqs: Sequence[str]) -> Tuple[pd.DataFrame, int]:
    """Load 11,884 50-nt E. coli strength promoters and exclude exact overlaps with TJU E. coli Discovery."""
    sub50 = set()
    for s in list(disc_pos_seqs) + list(disc_nat_seqs):
        s_up = s.upper()
        for strand_s in (s_up, revcomp(s_up)):
            for i in range(len(strand_s) - 50 + 1):
                sub50.add(strand_s[i : i + 50])

    kept = []
    excluded = 0
    with STRENGTH_TXT.open("r", encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        reader.fieldnames = [c.strip() for c in reader.fieldnames]
        for row in reader:
            seq = row["promoter"].strip().upper()
            val = float(row["strength"].strip())
            if seq in sub50:
                excluded += 1
                continue
            kept.append({"sequence": seq, "strength": val, "log10_strength": math.log10(val), "gc": (seq.count("G") + seq.count("C")) / 50.0})
    return pd.DataFrame(kept), excluded


def run_experiment5_strength(
    ecoli_pools: dict,
    ecoli_rankings: dict,
    disc_pos: pd.DataFrame,
    disc_nat: pd.DataFrame,
) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, int]:
    """Experiment 5 (v2): Promoter strength association across all 7 methods on non-overlapping E. coli 50-nt promoters."""
    str_df, excluded_n = load_nonoverlapping_ecoli_strength(disc_pos.sequence.tolist(), disc_nat.sequence.tolist())
    enc_str = encode_dna_matrix(str_df.sequence.tolist())
    # Use [-50, -1] slice (index 10..60) of TJU Discovery natural_control for length-matched threshold calibration
    disc_nat_50 = [s[10:60] for s in disc_nat.sequence.tolist()]
    enc_nat_50 = encode_dna_matrix(disc_nat_50)
    bg = background(disc_nat.sequence.tolist())

    y_log = str_df.log10_strength.to_numpy()
    gc_arr = str_df.gc.to_numpy()

    method_rows = []
    motif_rows = []

    for method, (motifs, ds, priors) in ecoli_pools.items():
        ranked = ecoli_rankings[method]
        deduped = dedup_ranked_motifs(ranked, motifs, cosine_gate=0.85)

        # Filter to upstream [-50, -1] applicable motifs for PA-DualCNN (PA); baselines cover full sequence
        applicable = []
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
            applicable.append((item, b50))

        top5_app = applicable[:5] if len(applicable) >= 5 else applicable
        z_max = np.full(len(str_df), -1e9)
        hit_any = np.zeros(len(str_df), dtype=bool)

        for rank_i, (item, b50) in enumerate(applicable, 1):
            name = item["candidate"]
            pwm = motifs[name]
            sc_s, _, _ = scan_pwm_batch(enc_str, pwm, bg, double_strand=ds, start_bounds=b50)
            sc_n50, _, _ = scan_pwm_batch(enc_nat_50, pwm, bg, double_strand=ds, start_bounds=b50)
            thr50 = float(np.quantile(sc_n50, 0.90, method="higher"))
            mu50 = float(np.mean(sc_n50))
            sd50 = float(max(np.std(sc_n50), 1e-6))

            if rank_i <= 5:
                z_max = np.maximum(z_max, (sc_s - mu50) / sd50)
                hit_any |= sc_s > thr50

            if method in ("PA-DualCNN (PA)", "MEME", "STREME", "CNN_SHIFT") and rank_i <= 10:
                raw_r, raw_p, part_r, part_p = partial_spearman_gc(sc_s, y_log, gc_arr)
                m_hit = sc_s > thr50
                if m_hit.sum() >= 10 and (~m_hit).sum() >= 10:
                    med_h = float(np.median(y_log[m_hit]))
                    med_m = float(np.median(y_log[~m_hit]))
                    _, mwu_p = mannwhitneyu(y_log[m_hit], y_log[~m_hit], alternative="two-sided")
                else:
                    med_h = med_m = float(np.median(y_log))
                    mwu_p = 1.0
                motif_rows.append(
                    {
                        "method": method,
                        "rank": rank_i,
                        "candidate": name,
                        "consensus": item["consensus"],
                        "zone": priors[name]["primary_zone"] if priors else "full",
                        "tss_peak_disc": priors[name]["tss_median"] if priors else float("nan"),
                        "hit_rate": float(m_hit.mean()),
                        "spearman_rho": raw_r,
                        "spearman_p": raw_p,
                        "partial_rho_gc": part_r,
                        "partial_p_gc": part_p,
                        "hit_median_log10": med_h,
                        "miss_median_log10": med_m,
                        "diff_log10": med_h - med_m,
                        "fold_change": 10 ** (med_h - med_m),
                        "mwu_p": float(mwu_p),
                    }
                )

        raw_r, raw_p, part_r, part_p = partial_spearman_gc(z_max, y_log, gc_arr)
        med_h = float(np.median(y_log[hit_any])) if hit_any.any() else float(np.median(y_log))
        med_m = float(np.median(y_log[~hit_any])) if (~hit_any).any() else float(np.median(y_log))
        _, mwu_p = mannwhitneyu(y_log[hit_any], y_log[~hit_any], alternative="two-sided") if (hit_any.sum() >= 10 and (~hit_any).sum() >= 10) else (0.0, 1.0)
        q10, q90 = np.quantile(z_max, [0.10, 0.90])
        top10_med = float(np.median(str_df.strength.to_numpy()[z_max >= q90]))
        bot10_med = float(np.median(str_df.strength.to_numpy()[z_max <= q10]))

        method_rows.append(
            {
                "method": method,
                "n_promoters": len(str_df),
                "excluded_overlap": excluded_n,
                "top_k_used": len(top5_app),
                "hit_rate": float(hit_any.mean()),
                "spearman_rho": raw_r,
                "spearman_p": raw_p,
                "partial_rho_gc": part_r,
                "partial_p_gc": part_p,
                "hit_median_log10": med_h,
                "miss_median_log10": med_m,
                "median_diff_log10": med_h - med_m,
                "fold_change_linear": 10 ** (med_h - med_m),
                "mwu_p": float(mwu_p),
                "top10_vs_bot10_fold": top10_med / max(bot10_med, 1e-6),
            }
        )

    m_df = pd.DataFrame(motif_rows)
    if len(m_df):
        m_df["bh_q_gc"] = bh(m_df["partial_p_gc"].to_numpy())
        m_df["mwu_bh_q"] = bh(m_df["mwu_p"].to_numpy())
    return pd.DataFrame(method_rows), m_df, str_df, excluded_n


def run_experiment6_cooccurrence(
    pa_pools: dict,
    pa_rankings: dict,
    tju_data: dict,
) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Experiment 6 (v2): Pairwise motif co-occurrence on 6-species Holdout + sigma combinatorial specificity."""
    pair_rows = []
    for sp in SPECIES:
        motifs, priors = pa_pools[sp]
        ranked = pa_rankings[sp]
        deduped = dedup_ranked_motifs(ranked, motifs, cosine_gate=0.85)[:8]

        _, disc_nat, _, _ = tju_data[sp]["discovery"]
        bg = background(disc_nat.sequence.tolist())
        hold_pos, hold_nat, hold_shuf, mixed = tju_data[sp]["holdout"]

        enc_p = encode_dna_matrix(hold_pos.sequence.tolist())
        enc_n = encode_dna_matrix(hold_nat.sequence.tolist())
        enc_s = encode_dna_matrix(hold_shuf)

        scans = {}
        for item in deduped:
            name = item["candidate"]
            pwm = motifs[name]
            sc_p, st_p, _ = scan_pwm_batch(enc_p, pwm, bg, double_strand=False, start_bounds=item["bounds"])
            sc_n, _, _ = scan_pwm_batch(enc_n, pwm, bg, double_strand=False, start_bounds=item["bounds"])
            sc_s, _, _ = scan_pwm_batch(enc_s, pwm, bg, double_strand=False, start_bounds=item["bounds"])
            thr = item["thr_nat_q90"]
            scans[name] = {
                "item": item,
                "prior": priors[name],
                "hp": sc_p > thr,
                "hn": sc_n > thr,
                "hs": sc_s > thr,
                "st_p": st_p,
            }

        for it_a, it_b in combinations(deduped, 2):
            na, nb = it_a["candidate"], it_b["candidate"]
            if priors[na]["tss_median"] > priors[nb]["tss_median"]:
                na, nb = nb, na
                it_a, it_b = it_b, it_a
            sa, sb = scans[na], scans[nb]
            co_p = sa["hp"] & sb["hp"]
            co_n = sa["hn"] & sb["hn"]
            co_s = sa["hs"] & sb["hs"]
            rates = compute_group_rates(hold_pos, hold_nat, co_p, co_n, co_s, mixed)
            _, p_nat = fisher_exact(
                [[rates["pos_hits"], rates["pos_groups"] - rates["pos_hits"]],
                 [rates["nat_hits"], rates["nat_groups"] - rates["nat_hits"]]],
                alternative="greater",
            )
            n_disc = rates["b_pos_only"] + rates["c_shuf_only"]
            p_shuf = float(binomtest(rates["b_pos_only"], n_disc, p=0.5, alternative="greater").pvalue) if n_disc > 0 else 1.0

            # Within-positive group dependence
            pg_a = group_presence(hold_pos, sa["hp"])
            pg_b = group_presence(hold_pos, sb["hp"])
            ab_11 = int((pg_a & pg_b).sum())
            ab_10 = int((pg_a & ~pg_b).sum())
            ab_01 = int((~pg_a & pg_b).sum())
            ab_00 = int((~pg_a & ~pg_b).sum())
            or_int, p_int = fisher_exact([[ab_11, ab_10], [ab_01, ab_00]], alternative="greater")

            co_idx = np.flatnonzero(co_p)
            if len(co_idx):
                wa = it_a["width"]
                ordered = [int(sb["st_p"][i]) >= int(sa["st_p"][i]) + wa for i in co_idx]
                order_frac = float(np.mean(ordered))
                gaps = [int(sb["st_p"][i]) - (int(sa["st_p"][i]) + wa) for i in co_idx if int(sb["st_p"][i]) >= int(sa["st_p"][i]) + wa]
                if not gaps:
                    gaps = [int(sb["st_p"][i]) - (int(sa["st_p"][i]) + wa) for i in co_idx]
                gap_med = float(np.median(gaps))
                gap_q25 = float(np.percentile(gaps, 25))
                gap_q75 = float(np.percentile(gaps, 75))
            else:
                order_frac = 0.0
                gap_med = gap_q25 = gap_q75 = float("nan")

            pair_rows.append(
                {
                    "species": sp,
                    "species_short": SPECIES_SHORT[sp],
                    "motif_A": na,
                    "consensus_A": it_a["consensus"],
                    "zone_A": sa["prior"]["primary_zone"],
                    "tss_A": sa["prior"]["tss_median"],
                    "motif_B": nb,
                    "consensus_B": it_b["consensus"],
                    "zone_B": sb["prior"]["primary_zone"],
                    "tss_B": sb["prior"]["tss_median"],
                    "cross_zone": sa["prior"]["primary_zone"] != sb["prior"]["primary_zone"],
                    "pos_co_rate": rates["pos_rate"],
                    "nat_co_rate": rates["nat_rate"],
                    "shuf_co_rate": rates["shuf_rate"],
                    "pos_minus_nat": rates["pos_minus_nat"],
                    "pos_minus_shuf": rates["pos_minus_shuf"],
                    "p_nat": float(p_nat),
                    "p_shuf": float(p_shuf),
                    "pos_internal_or": float(or_int),
                    "p_internal": float(p_int),
                    "order_A_before_B_frac": order_frac,
                    "gap_median_bp": gap_med,
                    "gap_q25": gap_q25,
                    "gap_q75": gap_q75,
                }
            )

    pairs_df = pd.DataFrame(pair_rows)
    pairs_df["q_nat"] = bh(pairs_df["p_nat"].to_numpy())
    pairs_df["q_shuf"] = bh(pairs_df["p_shuf"].to_numpy())
    pairs_df["dual_significant"] = (pairs_df["q_nat"] <= 0.05) & (pairs_df["q_shuf"] <= 0.05)

    sum_rows = []
    for sp in SPECIES:
        sub = pairs_df[pairs_df.species == sp]
        sig = sub[sub.dual_significant]
        cross_sig = sig[sig.cross_zone]
        best_pool = cross_sig if len(cross_sig) else (sub[sub.cross_zone] if len(sub[sub.cross_zone]) else sub)
        top = best_pool.sort_values(["pos_minus_shuf", "pos_minus_nat"], ascending=False).iloc[0]
        sum_rows.append(
            {
                "species": sp,
                "species_short": SPECIES_SHORT[sp],
                "tested_pairs": len(sub),
                "dual_sig_pairs": int(len(sig)),
                "cross_zone_dual_sig": int(len(cross_sig)),
                "top_pair": f"{top['consensus_A']} ({top['zone_A']}) + {top['consensus_B']} ({top['zone_B']})",
                "pos_co_rate": float(top["pos_co_rate"]),
                "nat_co_rate": float(top["nat_co_rate"]),
                "shuf_co_rate": float(top["shuf_co_rate"]),
                "pos_minus_shuf": float(top["pos_minus_shuf"]),
                "order_frac": float(top["order_A_before_B_frac"]),
                "gap_median_bp": float(top["gap_median_bp"]),
            }
        )

    # Part B2: Sigma-factor combinatorial specificity on RegulonDB & DBTBS Holdout
    sigma_combo_rows = []
    for source, sigmas in [
        ("regulondb_ecoli", ["Sigma70", "Sigma38", "Sigma32", "Sigma24", "Sigma54"]),
        ("dbtbs_bsub", ["SigA", "SigB", "SigE"]),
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

        # Also prepare canonical Sigma70 / SigA upstream (-35) and downstream (-10) motif check for Sigma38 comparison
        sig_motifs_cache = {}
        for sig in sigmas:
            sdir = OUT / "sigma_pa_dualcnn" / source / sig
            if (sdir / "motifs.meme").exists():
                sig_motifs_cache[sig] = (read_meme_unique(sdir / "motifs.meme"), json.loads((sdir / "position_priors.json").read_text(encoding="utf-8")))
            else:
                sig_motifs_cache[sig] = ({}, {})

        for sig in sigmas:
            motifs_s, priors_s = sig_motifs_cache[sig]
            # For Sigma38 (which lacks unique de novo motifs vs Sigma70), evaluate Sigma70's upstream+downstream pair to test depletion
            eval_source_sig = "Sigma70" if (sig == "Sigma38" and not motifs_s and "Sigma70" in sig_motifs_cache) else sig
            m_use, p_use = sig_motifs_cache[eval_source_sig]
            if len(m_use) < 2:
                continue
            other_disc = pd.concat([disc_dfs[s] for s in sigmas if s != sig], ignore_index=True)
            other_hold = pd.concat([hold_dfs[s] for s in sigmas if s != sig], ignore_index=True)

            # Pick best upstream (tss_median < -16) and best downstream (tss_median >= -16) motif on Discovery
            enc_td = encode_dna_matrix(disc_dfs[sig].sequence.tolist())
            enc_od = encode_dna_matrix(other_disc.sequence.tolist())
            ups, dns = [], []
            for mn, pwm in m_use.items():
                pr = p_use[mn]
                b = (pr["pos_min"] + 60, pr["pos_max"] + 60)
                sd, _, _ = scan_pwm_batch(enc_td, pwm, bg_all, double_strand=False, start_bounds=b)
                so, _, _ = scan_pwm_batch(enc_od, pwm, bg_all, double_strand=False, start_bounds=b)
                thr = float(np.quantile(so, 0.90, method="higher"))
                margin = float((sd > thr).mean() - (so > thr).mean())
                entry = (margin, mn, pwm, thr, b, pr)
                if pr["tss_median"] < -16.0:
                    ups.append(entry)
                else:
                    dns.append(entry)
            if not ups or not dns:
                # Fallback: take two distinct-zone motifs sorted by tss_median
                all_cands = sorted(ups + dns, key=lambda x: -x[0])
                if len(all_cands) < 2:
                    continue
                c1, c2 = all_cands[0], all_cands[1]
                if c1[5]["tss_median"] > c2[5]["tss_median"]:
                    c1, c2 = c2, c1
            else:
                c1 = max(ups, key=lambda x: x[0])
                c2 = max(dns, key=lambda x: x[0])

            _, un, upwm, uthr, ub, upr = c1
            _, dn, dpwm, dthr, db, dpr = c2
            enc_th = encode_dna_matrix(hold_dfs[sig].sequence.tolist())
            enc_oh = encode_dna_matrix(other_hold.sequence.tolist())
            su_t, pu_t, _ = scan_pwm_batch(enc_th, upwm, bg_all, double_strand=False, start_bounds=ub)
            sd_t, pd_t, _ = scan_pwm_batch(enc_th, dpwm, bg_all, double_strand=False, start_bounds=db)
            su_o, _, _ = scan_pwm_batch(enc_oh, upwm, bg_all, double_strand=False, start_bounds=ub)
            sd_o, _, _ = scan_pwm_batch(enc_oh, dpwm, bg_all, double_strand=False, start_bounds=db)

            co_t = (su_t > uthr) & (sd_t > dthr)
            co_o = (su_o > uthr) & (sd_o > dthr)
            pg = group_presence(hold_dfs[sig], co_t)
            og = group_presence(other_hold, co_o)
            ht, nt = int(pg.sum()), len(pg)
            ho, no = int(og.sum()), len(og)
            tr_h = ht / nt if nt else 0.0
            or_h = ho / no if no else 0.0
            alt = "less" if sig == "Sigma38" and eval_source_sig == "Sigma70" else "greater"
            _, p_val = fisher_exact([[ht, nt - ht], [ho, no - ho]], alternative=alt)

            gaps = [int(pd_t[i]) - (int(pu_t[i]) + len(upwm)) for i in np.flatnonzero(co_t) if pd_t[i] >= pu_t[i] + len(upwm)]
            sigma_combo_rows.append(
                {
                    "source": source,
                    "sigma": sig,
                    "rule_origin": eval_source_sig,
                    "upstream_motif": f"{pwm_consensus(upwm)} ({upr['primary_zone']})",
                    "downstream_motif": f"{pwm_consensus(dpwm)} ({dpr['primary_zone']})",
                    "target_co_rate": tr_h,
                    "other_co_rate": or_h,
                    "fold_enrichment": (tr_h + 1e-3) / (or_h + 1e-3),
                    "fisher_p": float(p_val),
                    "gap_median_bp": float(np.median(gaps)) if gaps else float("nan"),
                    "gap_iqr": float(np.percentile(gaps, 75) - np.percentile(gaps, 25)) if gaps else float("nan"),
                }
            )

    sc_df = pd.DataFrame(sigma_combo_rows)
    if len(sc_df):
        sc_df["bh_q"] = bh(sc_df["fisher_p"].to_numpy())
    return pairs_df, pd.DataFrame(sum_rows), sc_df


def run_regulatory_grammar(
    pa_pools: dict,
    pa_rankings: dict,
    tju_data: dict,
    str_df: pd.DataFrame,
) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Exploratory Item: Formal Discovery-derived Regulatory Grammar Rules & Multi-Cohort Validation."""
    rule_rows = []
    holdout_rows = []
    species_rules = {}

    for sp in SPECIES:
        motifs, priors = pa_pools[sp]
        ranked = pa_rankings[sp]
        deduped = dedup_ranked_motifs(ranked, motifs, cosine_gate=0.85)
        disc_pos, disc_nat, disc_shuf, _ = tju_data[sp]["discovery"]
        hold_pos, hold_nat, hold_shuf, mixed = tju_data[sp]["holdout"]
        bg = background(disc_nat.sequence.tolist())

        # Single-element core positional rules: top 3 Discovery motifs
        r_single = deduped[:3]
        for idx, item in enumerate(r_single, 1):
            nm = item["candidate"]
            pr = priors[nm]
            rule_rows.append(
                {
                    "species": sp,
                    "species_short": SPECIES_SHORT[sp],
                    "rule_type": "R_single",
                    "rule_id": f"{sp}_S{idx}",
                    "formula": f"FWD({item['consensus']}) in TSS[{pr['pos_min']}, {pr['pos_max']}] (score>{item['thr_nat_q90']:.2f})",
                    "gap_min": np.nan,
                    "gap_max": np.nan,
                }
            )

        # Pairwise spacing rules: top 3 cross-zone Discovery pairs with positive Discovery pos-shuf co-occurrence
        enc_dp = encode_dna_matrix(disc_pos.sequence.tolist())
        enc_ds = encode_dna_matrix(disc_shuf)
        disc_scans = {}
        for item in deduped[:8]:
            nm = item["candidate"]
            pwm = motifs[nm]
            sp_d, st_d, _ = scan_pwm_batch(enc_dp, pwm, bg, double_strand=False, start_bounds=item["bounds"])
            ss_d, _, _ = scan_pwm_batch(enc_ds, pwm, bg, double_strand=False, start_bounds=item["bounds"])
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
            g_lo = max(0, int(np.floor(np.percentile(gaps_d, 10))))
            g_hi = int(np.ceil(np.percentile(gaps_d, 90)))
            exc = float(co_d.mean() - co_sd.mean())
            pair_cands.append((exc, len(gaps_d), it_a, it_b, g_lo, g_hi))
        pair_cands.sort(key=lambda x: (-x[0], -x[1]))
        r_pairs = pair_cands[:3]

        for idx, (_, _, it_a, it_b, g_lo, g_hi) in enumerate(r_pairs, 1):
            pa, pb = priors[it_a["candidate"]], priors[it_b["candidate"]]
            rule_rows.append(
                {
                    "species": sp,
                    "species_short": SPECIES_SHORT[sp],
                    "rule_type": "R_pair",
                    "rule_id": f"{sp}_P{idx}",
                    "formula": f"{it_a['consensus']}[{pa['pos_min']},{pa['pos_max']}] -> gap[{g_lo},{g_hi}] -> {it_b['consensus']}[{pb['pos_min']},{pb['pos_max']}]",
                    "gap_min": g_lo,
                    "gap_max": g_hi,
                }
            )

        species_rules[sp] = {"single": r_single, "pairs": r_pairs, "motifs": motifs, "priors": priors, "bg": bg}

        # Evaluate 3 grammar levels on Holdout (Unconstrained vs Core Positional vs Pair Spacing)
        enc_hp = encode_dna_matrix(hold_pos.sequence.tolist())
        enc_hn = encode_dna_matrix(hold_nat.sequence.tolist())
        enc_hs = encode_dna_matrix(hold_shuf)

        def eval_grammar_set(seqs_enc: np.ndarray, mode: str) -> np.ndarray:
            n_seq = len(seqs_enc)
            if mode == "Unconstrained_PWM":
                hit = np.zeros(n_seq, dtype=bool)
                for it in r_single:
                    sc, _, _ = scan_pwm_batch(seqs_enc, motifs[it["candidate"]], bg, double_strand=True, start_bounds=None)
                    hit |= sc > it["thr_nat_q90"]
                return hit
            if mode == "Core_Positional_Grammar":
                hit = np.zeros(n_seq, dtype=bool)
                for it in r_single:
                    sc, _, _ = scan_pwm_batch(seqs_enc, motifs[it["candidate"]], bg, double_strand=False, start_bounds=it["bounds"])
                    hit |= sc > it["thr_nat_q90"]
                return hit
            hit = np.zeros(n_seq, dtype=bool)
            for _, _, it_a, it_b, g_lo, g_hi in r_pairs:
                wa = it_a["width"]
                sa, sta, _ = scan_pwm_batch(seqs_enc, motifs[it_a["candidate"]], bg, double_strand=False, start_bounds=it_a["bounds"])
                sb, stb, _ = scan_pwm_batch(seqs_enc, motifs[it_b["candidate"]], bg, double_strand=False, start_bounds=it_b["bounds"])
                gap = stb - (sta + wa)
                hit |= (sa > it_a["thr_nat_q90"]) & (sb > it_b["thr_nat_q90"]) & (gap >= g_lo) & (gap <= g_hi)
            return hit

        for mode in ["Unconstrained_PWM", "Core_Positional_Grammar", "Pair_Spacing_Grammar"]:
            # Note: for Unconstrained_PWM, calibrate full-81bp q90 threshold on Discovery nat so threshold scale matches mode
            if mode == "Unconstrained_PWM":
                enc_dn = encode_dna_matrix(disc_nat.sequence.tolist())
                full_thrs = {
                    it["candidate"]: float(np.quantile(scan_pwm_batch(enc_dn, motifs[it["candidate"]], bg, double_strand=True, start_bounds=None)[0], 0.90, method="higher"))
                    for it in r_single
                }
                hp = np.zeros(len(enc_hp), dtype=bool)
                hn = np.zeros(len(enc_hn), dtype=bool)
                hs = np.zeros(len(enc_hs), dtype=bool)
                for it in r_single:
                    t_full = full_thrs[it["candidate"]]
                    hp |= scan_pwm_batch(enc_hp, motifs[it["candidate"]], bg, double_strand=True, start_bounds=None)[0] > t_full
                    hn |= scan_pwm_batch(enc_hn, motifs[it["candidate"]], bg, double_strand=True, start_bounds=None)[0] > t_full
                    hs |= scan_pwm_batch(enc_hs, motifs[it["candidate"]], bg, double_strand=True, start_bounds=None)[0] > t_full
            else:
                hp = eval_grammar_set(enc_hp, mode)
                hn = eval_grammar_set(enc_hn, mode)
                hs = eval_grammar_set(enc_hs, mode)

            rates = compute_group_rates(hold_pos, hold_nat, hp, hn, hs, mixed)
            _, p_nat = fisher_exact(
                [[rates["pos_hits"], rates["pos_groups"] - rates["pos_hits"]],
                 [rates["nat_hits"], rates["nat_groups"] - rates["nat_hits"]]],
                alternative="greater",
            )
            n_disc = rates["b_pos_only"] + rates["c_shuf_only"]
            p_shuf = float(binomtest(rates["b_pos_only"], n_disc, p=0.5, alternative="greater").pvalue) if n_disc > 0 else 1.0
            holdout_rows.append(
                {
                    "species": sp,
                    "species_short": SPECIES_SHORT[sp],
                    "grammar_level": mode,
                    "pos_sat_rate": rates["pos_rate"],
                    "nat_sat_rate": rates["nat_rate"],
                    "shuf_sat_rate": rates["shuf_rate"],
                    "fold_vs_nat": (rates["pos_rate"] + 1e-4) / (rates["nat_rate"] + 1e-4),
                    "fold_vs_shuf": (rates["pair_pos_rate"] + 1e-4) / (rates["shuf_rate"] + 1e-4),
                    "prec_vs_nat": rates["pos_rate"] / max(rates["pos_rate"] + rates["nat_rate"], 1e-9),
                    "prec_vs_shuf": rates["pair_pos_rate"] / max(rates["pair_pos_rate"] + rates["shuf_rate"], 1e-9),
                    "p_nat": float(p_nat),
                    "p_shuf": float(p_shuf),
                }
            )

    # Validation 2: RegulonDB 250 strict non-overlapping external promoters using TJU E. coli frozen rules
    ext_dir = V2 / "regulondb_ecoli/core"
    ext_pos_recs = fasta(ext_dir / "external_validation.positive.fasta")
    ext_shf_recs = dict(fasta(ext_dir / "external_validation.dinucleotide_null.fasta"))
    ext_master = pd.read_csv(ext_dir / "sequence_master.tsv", sep="\t").set_index("sequence_id")
    ext_pos_df = pd.DataFrame([{"sequence_id": k, "sequence": v, "leakage_group": ext_master.loc[k, "leakage_group"]} for k, v in ext_pos_recs])
    ext_shuf_seqs = [ext_shf_recs[f"{k}__dinucleotide_null"] for k in ext_pos_df.sequence_id]

    ec_rules = species_rules["tjupan_escherichia_coli"]
    _, ec_disc_nat, _, _ = tju_data["tjupan_escherichia_coli"]["discovery"]
    _, ec_hold_nat, _, _ = tju_data["tjupan_escherichia_coli"]["holdout"]
    bg_ec = ec_rules["bg"]
    enc_ext_p = encode_dna_matrix(ext_pos_df.sequence.tolist())
    enc_ext_s = encode_dna_matrix(ext_shuf_seqs)
    enc_ec_hn = encode_dna_matrix(ec_hold_nat.sequence.tolist())
    enc_ec_dn = encode_dna_matrix(ec_disc_nat.sequence.tolist())

    ext_rows = []
    for mode in ["Unconstrained_PWM", "Core_Positional_Grammar", "Pair_Spacing_Grammar"]:
        if mode == "Unconstrained_PWM":
            full_thrs = {
                it["candidate"]: float(np.quantile(scan_pwm_batch(enc_ec_dn, ec_rules["motifs"][it["candidate"]], bg_ec, double_strand=True, start_bounds=None)[0], 0.90, method="higher"))
                for it in ec_rules["single"]
            }
            hp = np.zeros(len(enc_ext_p), dtype=bool)
            hs = np.zeros(len(enc_ext_s), dtype=bool)
            hn = np.zeros(len(enc_ec_hn), dtype=bool)
            for it in ec_rules["single"]:
                tf = full_thrs[it["candidate"]]
                hp |= scan_pwm_batch(enc_ext_p, ec_rules["motifs"][it["candidate"]], bg_ec, double_strand=True, start_bounds=None)[0] > tf
                hs |= scan_pwm_batch(enc_ext_s, ec_rules["motifs"][it["candidate"]], bg_ec, double_strand=True, start_bounds=None)[0] > tf
                hn |= scan_pwm_batch(enc_ec_hn, ec_rules["motifs"][it["candidate"]], bg_ec, double_strand=True, start_bounds=None)[0] > tf
        elif mode == "Core_Positional_Grammar":
            hp = np.zeros(len(enc_ext_p), dtype=bool)
            hs = np.zeros(len(enc_ext_s), dtype=bool)
            hn = np.zeros(len(enc_ec_hn), dtype=bool)
            for it in ec_rules["single"]:
                hp |= scan_pwm_batch(enc_ext_p, ec_rules["motifs"][it["candidate"]], bg_ec, double_strand=False, start_bounds=it["bounds"])[0] > it["thr_nat_q90"]
                hs |= scan_pwm_batch(enc_ext_s, ec_rules["motifs"][it["candidate"]], bg_ec, double_strand=False, start_bounds=it["bounds"])[0] > it["thr_nat_q90"]
                hn |= scan_pwm_batch(enc_ec_hn, ec_rules["motifs"][it["candidate"]], bg_ec, double_strand=False, start_bounds=it["bounds"])[0] > it["thr_nat_q90"]
        else:
            hp = np.zeros(len(enc_ext_p), dtype=bool)
            hs = np.zeros(len(enc_ext_s), dtype=bool)
            hn = np.zeros(len(enc_ec_hn), dtype=bool)
            for _, _, it_a, it_b, g_lo, g_hi in ec_rules["pairs"]:
                wa = it_a["width"]
                sa_p, sta_p, _ = scan_pwm_batch(enc_ext_p, ec_rules["motifs"][it_a["candidate"]], bg_ec, double_strand=False, start_bounds=it_a["bounds"])
                sb_p, stb_p, _ = scan_pwm_batch(enc_ext_p, ec_rules["motifs"][it_b["candidate"]], bg_ec, double_strand=False, start_bounds=it_b["bounds"])
                hp |= (sa_p > it_a["thr_nat_q90"]) & (sb_p > it_b["thr_nat_q90"]) & (stb_p - (sta_p + wa) >= g_lo) & (stb_p - (sta_p + wa) <= g_hi)

                sa_s, sta_s, _ = scan_pwm_batch(enc_ext_s, ec_rules["motifs"][it_a["candidate"]], bg_ec, double_strand=False, start_bounds=it_a["bounds"])
                sb_s, stb_s, _ = scan_pwm_batch(enc_ext_s, ec_rules["motifs"][it_b["candidate"]], bg_ec, double_strand=False, start_bounds=it_b["bounds"])
                hs |= (sa_s > it_a["thr_nat_q90"]) & (sb_s > it_b["thr_nat_q90"]) & (stb_s - (sta_s + wa) >= g_lo) & (stb_s - (sta_s + wa) <= g_hi)

                sa_n, sta_n, _ = scan_pwm_batch(enc_ec_hn, ec_rules["motifs"][it_a["candidate"]], bg_ec, double_strand=False, start_bounds=it_a["bounds"])
                sb_n, stb_n, _ = scan_pwm_batch(enc_ec_hn, ec_rules["motifs"][it_b["candidate"]], bg_ec, double_strand=False, start_bounds=it_b["bounds"])
                hn |= (sa_n > it_a["thr_nat_q90"]) & (sb_n > it_b["thr_nat_q90"]) & (stb_n - (sta_n + wa) >= g_lo) & (stb_n - (sta_n + wa) <= g_hi)

        rates = compute_group_rates(ext_pos_df, ec_hold_nat, hp, hn, hs, set())
        _, p_nat = fisher_exact(
            [[rates["pos_hits"], rates["pos_groups"] - rates["pos_hits"]],
             [rates["nat_hits"], rates["nat_groups"] - rates["nat_hits"]]],
            alternative="greater",
        )
        n_disc = rates["b_pos_only"] + rates["c_shuf_only"]
        p_shuf = float(binomtest(rates["b_pos_only"], n_disc, p=0.5, alternative="greater").pvalue) if n_disc > 0 else 1.0
        ext_rows.append(
            {
                "grammar_level": mode,
                "ext_pos_sat_rate": rates["pos_rate"],
                "tju_nat_sat_rate": rates["nat_rate"],
                "ext_shuf_sat_rate": rates["shuf_rate"],
                "fold_vs_nat": (rates["pos_rate"] + 1e-4) / (rates["nat_rate"] + 1e-4),
                "fold_vs_shuf": (rates["pair_pos_rate"] + 1e-4) / (rates["shuf_rate"] + 1e-4),
                "prec_vs_nat": rates["pos_rate"] / max(rates["pos_rate"] + rates["nat_rate"], 1e-9),
                "prec_vs_shuf": rates["pair_pos_rate"] / max(rates["pair_pos_rate"] + rates["shuf_rate"], 1e-9),
                "p_nat": float(p_nat),
                "p_shuf": float(p_shuf),
            }
        )

    # Validation 3: Functional activity validation across Regulatory Grammar tiers on non-overlapping E. coli strength promoters
    enc_str = encode_dna_matrix(str_df.sequence.tolist())
    disc_nat_50 = [s[10:60] for s in ec_disc_nat.sequence.tolist()]
    enc_nat_50 = encode_dna_matrix(disc_nat_50)

    # Top 5 upstream PA-DualCNN rules mapped onto [-50, -1]
    ranked_ec = dedup_ranked_motifs(pa_rankings["tjupan_escherichia_coli"], ec_rules["motifs"], cosine_gate=0.85)
    up_rules = []
    for it in ranked_ec:
        pr = ec_rules["priors"][it["candidate"]]
        w = it["width"]
        if pr["pos_min"] <= -w and pr["pos_max"] >= -50:
            b50 = (max(0, pr["pos_min"] + 50), min(50 - w, pr["pos_max"] + 50))
            sc_n50 = scan_pwm_batch(enc_nat_50, ec_rules["motifs"][it["candidate"]], bg_ec, double_strand=False, start_bounds=b50)[0]
            thr50 = float(np.quantile(sc_n50, 0.90, method="higher"))
            sc_s50 = scan_pwm_batch(enc_str, ec_rules["motifs"][it["candidate"]], bg_ec, double_strand=False, start_bounds=b50)[0]
            up_rules.append((it, sc_s50 > thr50))
            if len(up_rules) >= 5:
                break

    rule_hits_count = np.sum([h.astype(int) for _, h in up_rules], axis=0)
    tiers = np.where(rule_hits_count >= 2, "Tier 2 (>=2 Rules)", np.where(rule_hits_count == 1, "Tier 1 (1 Rule)", "Tier 0 (0 Rules)"))
    str_df = str_df.copy()
    str_df["grammar_tier"] = tiers

    t0_vals = str_df[str_df.grammar_tier == "Tier 0 (0 Rules)"].log10_strength.to_numpy()
    t1_vals = str_df[str_df.grammar_tier == "Tier 1 (1 Rule)"].log10_strength.to_numpy()
    t2_vals = str_df[str_df.grammar_tier == "Tier 2 (>=2 Rules)"].log10_strength.to_numpy()
    kw_stat, kw_p = kruskal(t0_vals, t1_vals, t2_vals)
    _, p_10 = mannwhitneyu(t1_vals, t0_vals, alternative="greater")
    _, p_20 = mannwhitneyu(t2_vals, t0_vals, alternative="greater")

    tier_rows = []
    for tname, p_vs_t0 in [("Tier 0 (0 Rules)", 1.0), ("Tier 1 (1 Rule)", float(p_10)), ("Tier 2 (>=2 Rules)", float(p_20))]:
        sub = str_df[str_df.grammar_tier == tname]
        tier_rows.append(
            {
                "grammar_tier": tname,
                "n_promoters": len(sub),
                "median_strength": float(sub.strength.median()),
                "mean_log10_strength": float(sub.log10_strength.mean()),
                "median_log10_strength": float(sub.log10_strength.median()),
                "fold_vs_tier0_median": float(sub.strength.median()) / max(float(str_df[str_df.grammar_tier == "Tier 0 (0 Rules)"].strength.median()), 1e-6),
                "mwu_p_vs_tier0": p_vs_t0,
                "kruskal_wallis_p": float(kw_p),
            }
        )

    return pd.DataFrame(rule_rows), pd.DataFrame(holdout_rows), pd.DataFrame(ext_rows), pd.DataFrame(tier_rows), str_df


def generate_extended_figures(
    exp5_df: pd.DataFrame,
    exp6_sum: pd.DataFrame,
    gram_hold: pd.DataFrame,
    gram_ext: pd.DataFrame,
    str_df: pd.DataFrame,
    tier_df: pd.DataFrame,
) -> None:
    fig_dir = OUT / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)

    methods_order = ["MEME", "STREME", "ONEHOT", "PROKBERT", "CNN_SHIFT", "PA-DualCNN (PWM)", "PA-DualCNN (PA)"]
    colors = {
        "MEME": "#5C6BC0",
        "STREME": "#26A69A",
        "ONEHOT": "#8D6E63",
        "PROKBERT": "#9E9E9E",
        "CNN_SHIFT": "#FFA726",
        "PA-DualCNN (PWM)": "#42A5F5",
        "PA-DualCNN (PA)": "#D81B60",
    }

    # Fig 5: Exp 5 (GC-adjusted Partial Spearman & Fold Change) + Exp 6 (Co-occurrence Enrichment)
    fig, axes = plt.subplots(1, 2, figsize=(14.2, 5.0), dpi=300)
    e5_plot = exp5_df.set_index("method").reindex(methods_order).reset_index()
    y5 = np.arange(len(methods_order))
    bar_cols = [colors[m] for m in methods_order]
    axes[0].barh(y5, e5_plot["partial_rho_gc"], color=bar_cols, height=0.58)
    axes[0].axvline(0.0, color="#424242", linestyle="--", linewidth=0.9)
    for i, row in e5_plot.iterrows():
        off = 0.003 if row["partial_rho_gc"] >= 0 else -0.003
        ha = "left" if row["partial_rho_gc"] >= 0 else "right"
        axes[0].text(row["partial_rho_gc"] + off, i, f"{row['partial_rho_gc']:+.3f} (FC={row['fold_change_linear']:.2f}×)", va="center", ha=ha, fontsize=8.3)
    axes[0].set_yticks(y5)
    axes[0].set_yticklabels(methods_order, fontsize=9.2)
    xlim_lo = min(-0.06, float(e5_plot["partial_rho_gc"].min()) - 0.045)
    xlim_hi = max(0.14, float(e5_plot["partial_rho_gc"].max()) + 0.085)
    axes[0].set_xlim(xlim_lo, xlim_hi)
    axes[0].set_xlabel("GC 校正偏 Spearman 相关系数 (与 log10 启动子强度)", fontsize=9.5)
    axes[0].set_title(f"实验 5：E. coli 启动子强度关联 (n={int(e5_plot['n_promoters'].iloc[0])})", fontsize=11, fontweight="bold")
    axes[0].spines["top"].set_visible(False)
    axes[0].spines["right"].set_visible(False)

    sp_labels = [SPECIES_SHORT[s] for s in SPECIES]
    x6 = np.arange(len(sp_labels))
    w6 = 0.25
    e6_plot = exp6_sum.set_index("species_short").reindex(sp_labels).reset_index()
    axes[1].bar(x6 - w6, e6_plot["pos_co_rate"], width=w6, label="Holdout 正类共现率", color="#D81B60")
    axes[1].bar(x6, e6_plot["shuf_co_rate"], width=w6, label="配对 Shuffle 共现率", color="#90A4AE")
    axes[1].bar(x6 + w6, e6_plot["nat_co_rate"], width=w6, label="天然负类共现率", color="#42A5F5")
    for i, row in e6_plot.iterrows():
        gap_txt = f"{row['gap_median_bp']:.0f}bp" if np.isfinite(row["gap_median_bp"]) else "-"
        axes[1].text(i - w6, row["pos_co_rate"] + 0.015, gap_txt, ha="center", va="bottom", fontsize=7.8, color="#880E4F", fontweight="bold")
    axes[1].set_xticks(x6)
    axes[1].set_xticklabels(sp_labels, rotation=18, ha="right", fontsize=9.2)
    axes[1].set_ylim(0, max(0.55, float(e6_plot["pos_co_rate"].max()) + 0.14))
    axes[1].set_ylabel("Holdout 组合共现命中率", fontsize=9.5)
    axes[1].set_title("实验 6：跨区域 Motif 组合共现与间距 (Holdout)", fontsize=11, fontweight="bold")
    axes[1].legend(frameon=False, fontsize=8.5, loc="upper right")
    axes[1].spines["top"].set_visible(False)
    axes[1].spines["right"].set_visible(False)
    fig.tight_layout()
    fig.savefig(fig_dir / "fig5_exp5_exp6_strength_cooccurrence.png", dpi=300)
    plt.close(fig)

    # Fig 6: Regulatory Grammar Ablation (Fold vs Shuffle) + Functional Strength Tiers
    fig, axes = plt.subplots(1, 2, figsize=(14.0, 5.0), dpi=300)
    gram_levels = ["Unconstrained_PWM", "Core_Positional_Grammar", "Pair_Spacing_Grammar"]
    g_colors = {"Unconstrained_PWM": "#90A4AE", "Core_Positional_Grammar": "#42A5F5", "Pair_Spacing_Grammar": "#D81B60"}
    g_labels = {"Unconstrained_PWM": "无约束 PWM", "Core_Positional_Grammar": "核心位置语法", "Pair_Spacing_Grammar": "双元件间距语法"}

    cohorts = sp_labels + ["RegulonDB-250"]
    xg = np.arange(len(cohorts))
    wg = 0.25
    for idx_g, gl in enumerate(gram_levels):
        vals = [float(gram_hold[(gram_hold.species_short == sp) & (gram_hold.grammar_level == gl)]["fold_vs_shuf"].iloc[0]) for sp in sp_labels]
        vals.append(float(gram_ext[gram_ext.grammar_level == gl]["fold_vs_shuf"].iloc[0]))
        axes[0].bar(xg + (idx_g - 1) * wg, vals, width=wg, label=g_labels[gl], color=g_colors[gl])
    axes[0].axhline(1.0, color="#424242", linestyle="--", linewidth=0.9)
    axes[0].set_xticks(xg)
    axes[0].set_xticklabels(cohorts, rotation=18, ha="right", fontsize=9.0)
    axes[0].set_ylabel("相对配对 Shuffle 富集倍数 (Fold)", fontsize=9.5)
    axes[0].set_title("探索项：调控语法约束在独立留出与外部集上的富集度", fontsize=10.5, fontweight="bold")
    axes[0].legend(frameon=False, fontsize=8.5, loc="upper left")
    axes[0].spines["top"].set_visible(False)
    axes[0].spines["right"].set_visible(False)

    tier_order = ["Tier 0 (0 Rules)", "Tier 1 (1 Rule)", "Tier 2 (>=2 Rules)"]
    t_colors = ["#B0BEC5", "#42A5F5", "#D81B60"]
    data_box = [str_df[str_df.grammar_tier == t]["log10_strength"].to_numpy() for t in tier_order]
    bp = axes[1].boxplot(data_box, patch_artist=True, showfliers=False, widths=0.48)
    for patch, col in zip(bp["boxes"], t_colors):
        patch.set_facecolor(col)
        patch.set_alpha(0.85)
    for med_line in bp["medians"]:
        med_line.set_color("#212121")
        med_line.set_linewidth(1.8)
    x_ticks_lbl = []
    for i, t in enumerate(tier_order):
        r = tier_df[tier_df.grammar_tier == t].iloc[0]
        x_ticks_lbl.append(f"{t.split(' (')[0]}\n(n={int(r['n_promoters'])})\n中位={r['median_strength']:.1f}")
    axes[1].set_xticks([1, 2, 3])
    axes[1].set_xticklabels(x_ticks_lbl, fontsize=8.8)
    axes[1].set_ylabel("log10 (启动子表达强度)", fontsize=9.5)
    kw_p = float(tier_df["kruskal_wallis_p"].iloc[0])
    fc_20 = float(tier_df[tier_df.grammar_tier == "Tier 2 (>=2 Rules)"]["fold_vs_tier0_median"].iloc[0])
    axes[1].set_title(f"调控语法分层活性验证 (Tier2/Tier0 = {fc_20:.2f}×, KW p={kw_p:.2e})", fontsize=10.5, fontweight="bold")
    axes[1].spines["top"].set_visible(False)
    axes[1].spines["right"].set_visible(False)
    fig.tight_layout()
    fig.savefig(fig_dir / "fig6_regulatory_grammar_validation.png", dpi=300)
    plt.close(fig)


def main() -> None:
    tju_data = {
        sp: {split: load_tju_split(sp, split) for split in ("discovery", "development", "holdout")}
        for sp in SPECIES
    }

    # Load frozen PA-DualCNN pools (seed 20261005) across all 6 species
    pa_pools = {}
    pa_rankings = {}
    for sp in SPECIES:
        pa_dir = OUT / "pa_dualcnn" / sp / "seed_20261005"
        motifs = read_meme_unique(pa_dir / "motifs.meme")
        priors = json.loads((pa_dir / "position_priors.json").read_text(encoding="utf-8"))
        pa_pools[sp] = (motifs, priors)
        dp, dn, ds, dm = tju_data[sp]["discovery"]
        bg = background(dn.sequence.tolist())
        pa_rankings[sp] = rank_and_calibrate_on_discovery(motifs, dp, dn, ds, dm, bg, double_strand=False, priors=priors)

    # Assemble all 7 methods for TJU E. coli (for Experiment 5)
    ec_sp = "tjupan_escherichia_coli"
    ec_dp, ec_dn, ec_ds, ec_dm = tju_data[ec_sp]["discovery"]
    ec_bg = background(ec_dn.sequence.tolist())
    ecoli_pools = {
        "MEME": (read_meme_unique(MEME_DIR / f"{ec_sp}__overall__natural_control__meme/discovery/meme.txt"), True, None),
        "STREME": (read_meme_unique(STREME_DIR / ec_sp / "natural/streme.txt"), True, None),
        "ONEHOT": (read_meme_unique(EMB_RUNS / f"{ec_sp}__onehot__L6W10__s20261005/motifs.meme"), True, None),
        "PROKBERT": (read_meme_unique(EMB_RUNS / f"{ec_sp}__prokbert__L6W10__s20261005/motifs.meme"), True, None),
        "CNN_SHIFT": (read_meme_unique(OUT / "cnn_shift" / ec_sp / "seed_20261005/motifs.meme"), True, None),
        "PA-DualCNN (PWM)": (pa_pools[ec_sp][0], True, None),
        "PA-DualCNN (PA)": (pa_pools[ec_sp][0], False, pa_pools[ec_sp][1]),
    }
    ecoli_rankings = {
        m: rank_and_calibrate_on_discovery(motifs, ec_dp, ec_dn, ec_ds, ec_dm, ec_bg, double_strand=ds, priors=priors)
        for m, (motifs, ds, priors) in ecoli_pools.items()
    }

    # Part A: Experiment 5
    exp5_df, exp5_motifs, str_df, excluded_n = run_experiment5_strength(ecoli_pools, ecoli_rankings, ec_dp, ec_dn)
    exp5_df.to_csv(OUT / "exp5_strength_method_comparison.tsv", sep="\t", index=False)
    exp5_motifs.to_csv(OUT / "exp5_strength_per_motif.tsv", sep="\t", index=False)

    # Part B: Experiment 6
    exp6_pairs, exp6_sum, exp6_sigma = run_experiment6_cooccurrence(pa_pools, pa_rankings, tju_data)
    exp6_pairs.to_csv(OUT / "exp6_cooccurrence_six_species.tsv", sep="\t", index=False)
    exp6_sum.to_csv(OUT / "exp6_cooccurrence_summary.tsv", sep="\t", index=False)
    exp6_sigma.to_csv(OUT / "exp6_sigma_combinations.tsv", sep="\t", index=False)

    # Part C: Regulatory Grammar
    gram_rules, gram_hold, gram_ext, tier_df, str_tiered = run_regulatory_grammar(pa_pools, pa_rankings, tju_data, str_df)
    gram_rules.to_csv(OUT / "exp_grammar_rules.tsv", sep="\t", index=False)
    gram_hold.to_csv(OUT / "exp_grammar_holdout.tsv", sep="\t", index=False)
    gram_ext.to_csv(OUT / "exp_grammar_external.tsv", sep="\t", index=False)
    tier_df.to_csv(OUT / "exp_grammar_strength_tiers.tsv", sep="\t", index=False)

    # Part D: Figures & Summary
    generate_extended_figures(exp5_df, exp6_sum, gram_hold, gram_ext, str_tiered, tier_df)

    lines = [
        "# Extended v2 Experiments Summary (Exp 5, Exp 6, Regulatory Grammar)",
        "",
        f"Non-overlapping E. coli strength promoters: {len(str_df)} retained ({excluded_n} excluded due to overlap with TJU E. coli Discovery).",
        "",
        "## Experiment 5: Promoter Strength Association (Method Comparison on Non-Overlapping E. coli 50-nt Promoters)",
        df_to_md(exp5_df[["method", "hit_rate", "spearman_rho", "partial_rho_gc", "partial_p_gc", "median_diff_log10", "fold_change_linear", "top10_vs_bot10_fold", "mwu_p"]]),
        "",
        "### Experiment 5 Top Per-Motif Hits (PA-DualCNN PA vs Baselines)",
        df_to_md(exp5_motifs[exp5_motifs.method == "PA-DualCNN (PA)"][["rank", "consensus", "zone", "tss_peak_disc", "hit_rate", "spearman_rho", "partial_rho_gc", "bh_q_gc", "fold_change", "mwu_bh_q"]].head(8)),
        "",
        "## Experiment 6: Six-Species Holdout Motif Combinatorial Co-occurrence Summary",
        df_to_md(exp6_sum),
        "",
        "### Experiment 6B: Sigma-Factor Combinatorial Specificity (Holdout)",
        df_to_md(exp6_sigma[["source", "sigma", "rule_origin", "upstream_motif", "downstream_motif", "target_co_rate", "other_co_rate", "fold_enrichment", "bh_q", "gap_median_bp"]]),
        "",
        "## Exploratory Item: Regulatory Grammar Validation (6-Species Holdout Means)",
        df_to_md(gram_hold.groupby("grammar_level", as_index=False).mean(numeric_only=True)[["grammar_level", "pos_sat_rate", "nat_sat_rate", "shuf_sat_rate", "fold_vs_nat", "fold_vs_shuf", "prec_vs_nat", "prec_vs_shuf"]]),
        "",
        "### Regulatory Grammar External Validation (RegulonDB 250 Non-Overlapping Promoters)",
        df_to_md(gram_ext),
        "",
        "### Regulatory Grammar Functional Activity Tiers (Non-Overlapping E. coli Strength Promoters)",
        df_to_md(tier_df),
    ]
    (OUT / "extended_summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines), flush=True)


if __name__ == "__main__":
    main()
