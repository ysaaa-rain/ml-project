"""Supplement Experiment 3 (component + 4-step ablation) and RQ2 per-sigma sequence logos."""
from __future__ import annotations

import json
import math
from itertools import combinations
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties, findfont
from matplotlib.gridspec import GridSpec
from matplotlib.patches import PathPatch
from matplotlib.textpath import TextPath
from matplotlib.transforms import Affine2D
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

from ..pr01_02_embedding_v2.audit import fasta
from ..pr01_02_embedding_v2.discovery import background
from .model import encode_dna_matrix, scan_pwm_batch
from .run_benchmark import (
    OUT,
    V2,
    compute_group_auroc,
    compute_group_rates,
    dedup_ranked_motifs,
    load_tju_split,
    rank_and_calibrate_on_discovery,
    read_meme_unique,
)

LETTERS = ("A", "C", "G", "T")
DNA_COLORS = {"A": "#2a9d55", "C": "#2878b5", "G": "#e49b25", "T": "#d1495b"}


def _has_font(family: str) -> bool:
    try:
        findfont(FontProperties(family=family), fallback_to_default=False)
        return True
    except ValueError:
        return False


CJK_FONT = next(
    (
        fam
        for fam in ("Arial Unicode MS", "Hiragino Sans GB", "PingFang SC", "Heiti SC", "DejaVu Sans")
        if _has_font(fam)
    ),
    "DejaVu Sans",
)
GLYPH_FONT = FontProperties(family="DejaVu Sans", weight="bold")
plt.rcParams["font.sans-serif"] = [CJK_FONT, "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

SIGMA_ORDER = [
    ("regulondb_ecoli", ["Sigma70", "Sigma38", "Sigma32", "Sigma24", "Sigma54"]),
    ("dbtbs_bsub", ["SigA", "SigB", "SigE", "SigG", "SigK"]),
]

COHORT_SPECS = [
    {
        "source": "regulondb_ecoli",
        "cohort_label": "E. coli (RegulonDB + TJU Nat)",
        "tju_same": "tjupan_escherichia_coli",
        "tju_cross": "tjupan_bacillus_subtilis",
        "cross_label": "B. subtilis 模型零样本迁移",
        "sigmas": ["Sigma70", "Sigma38", "Sigma32", "Sigma24", "Sigma54"],
        "major_sigma": "Sigma70",
    },
    {
        "source": "dbtbs_bsub",
        "cohort_label": "B. subtilis (DBTBS + TJU Nat)",
        "tju_same": "tjupan_bacillus_subtilis",
        "tju_cross": "tjupan_escherichia_coli",
        "cross_label": "E. coli 模型零样本迁移",
        "sigmas": ["SigA", "SigB", "SigE", "SigG", "SigK"],
        "major_sigma": "SigA",
    },
]


def shannon_ic_bits(pwm: np.ndarray) -> float:
    """Return total Shannon information content in bits relative to 2-bit DNA alphabet."""
    total = 0.0
    for row in pwm:
        entropy = -sum(float(p) * math.log2(float(p)) for p in row if p > 0.0)
        total += max(0.0, 2.0 - entropy)
    return float(total)


def draw_pwm_logo(
    axis: plt.Axes,
    pwm: np.ndarray,
    *,
    max_width: int | None = None,
    show_ylabel: bool = True,
    show_xlabel: bool = False,
) -> None:
    """Draw a vector DNA sequence logo from an (L, 4) ACGT probability matrix."""
    width = len(pwm)
    x_offset = 0.5 * (max_width - width) if max_width and max_width > width else 0.0
    for pos, row in enumerate(pwm):
        entropy = -sum(float(p) * math.log2(float(p)) for p in row if p > 0.0)
        info = max(0.0, 2.0 - entropy)
        baseline = 0.0
        order = sorted(range(4), key=lambda j: float(row[j]))
        for j in order:
            letter = LETTERS[j]
            height = float(row[j]) * info
            if height <= 0.002:
                continue
            glyph = TextPath((0, 0), letter, size=1, prop=GLYPH_FONT)
            bounds = glyph.get_extents()
            scale_x = 0.82 / max(bounds.width, 1e-6)
            scale_y = height / max(bounds.height, 1e-6)
            transform = (
                Affine2D()
                .scale(scale_x, scale_y)
                .translate(
                    x_offset + pos + 0.5 - (bounds.x0 + bounds.width / 2.0) * scale_x,
                    baseline - bounds.y0 * scale_y,
                )
            )
            axis.add_patch(PathPatch(glyph.transformed(transform), facecolor=DNA_COLORS[letter], edgecolor="none"))
            baseline += height

    total_span = max_width if max_width and max_width > width else width
    axis.set_xlim(0.0, float(total_span))
    axis.set_ylim(0.0, 2.28)
    tick_pos = [x_offset + i + 0.5 for i in range(width)]
    axis.set_xticks(tick_pos)
    axis.set_xticklabels([str(i + 1) for i in range(width)], fontsize=8)
    axis.set_yticks((0.0, 1.0, 2.0))
    if show_ylabel:
        axis.set_ylabel("信息量 (bits)", fontsize=8.5)
    else:
        axis.set_yticklabels([])
    if show_xlabel:
        axis.set_xlabel("基序位置 (bp)", fontsize=8.5)
    axis.grid(axis="y", linestyle=":", alpha=0.35, linewidth=0.7)
    axis.spines["top"].set_visible(False)
    axis.spines["right"].set_visible(False)


def _format_q(val: float) -> str:
    if pd.isna(val):
        return "NA"
    if val < 1e-3:
        return f"{val:.1e}"
    return f"{val:.4f}" if val < 0.05 else f"{val:.3f}"


def generate_rq2_sigma_logos() -> pd.DataFrame:
    """Render 5x2 Rank-1 sigma logo overview and 10 per-sigma Rank-1/Rank-2 figures."""
    fig_dir = OUT / "figures"
    per_sig_dir = fig_dir / "sigma_logos"
    per_sig_dir.mkdir(parents=True, exist_ok=True)

    t3 = pd.read_csv(OUT / "main_table3_rq2_sigma.tsv", sep="\t")
    pa3 = t3[t3["method"] == "PA-DualCNN"].copy()
    cv_df = pd.read_csv(OUT / "audit2_sigma_5fold_cv.tsv", sep="\t").set_index(["source", "sigma"])
    spacer_df = pd.read_csv(OUT / "rq2_sigma_spacers.tsv", sep="\t").set_index(["source", "sigma"])

    manifest_rows: List[dict] = []
    overview_panels: Dict[Tuple[str, str], dict] = {}

    for source, sigmas in SIGMA_ORDER:
        source_label = "RegulonDB (E. coli)" if source == "regulondb_ecoli" else "DBTBS (B. subtilis)"
        for sig in sigmas:
            mdir = OUT / "sigma_pa_dualcnn" / source / sig
            motifs = read_meme_unique(mdir / "motifs.meme")
            priors = json.loads((mdir / "position_priors.json").read_text(encoding="utf-8"))
            sub = pa3[(pa3["source"] == source) & (pa3["sigma"] == sig)].sort_values("rank")
            if len(sub) < 1:
                raise ValueError(f"Missing PA-DualCNN rows in main_table3_rq2_sigma.tsv for {source}/{sig}")

            has_cv = (source, sig) in cv_df.index
            cv_mean = float(cv_df.loc[(source, sig), "cv5_pa_mean_auroc"]) if has_cv else float("nan")
            cv_std = float(cv_df.loc[(source, sig), "cv5_pa_std_auroc"]) if has_cv else float("nan")

            has_sp = (source, sig) in spacer_df.index
            sp_pair = (
                f"{spacer_df.loc[(source, sig), 'upstream_motif']} -> {spacer_df.loc[(source, sig), 'downstream_motif']}"
                if has_sp
                else ""
            )
            sp_med = float(spacer_df.loc[(source, sig), "gap_median_bp"]) if has_sp else float("nan")

            ranks_data = []
            for row in sub.itertuples():
                mid = row.motif_id
                if mid not in motifs or mid not in priors:
                    raise KeyError(f"Motif {mid} missing in {mdir}")
                pwm = motifs[mid]
                pr = priors[mid]
                ic_bits = shannon_ic_bits(pwm)
                ranks_data.append({"row": row, "pwm": pwm, "prior": pr, "ic_bits": ic_bits})

                ind_rel = f"figures/sigma_logos/{source}_{sig}_logo.png"
                manifest_rows.append(
                    {
                        "source": source,
                        "sigma": sig,
                        "rank": int(row.rank),
                        "motif_id": mid,
                        "consensus": row.consensus,
                        "width": int(row.width),
                        "shannon_ic_bits": ic_bits,
                        "prior_ic_bits": float(pr["total_ic"]),
                        "zone": row.zone,
                        "pos_min": int(pr["pos_min"]),
                        "pos_max": int(pr["pos_max"]),
                        "tss_peak_median": float(row.tss_peak_median),
                        "disc_n": int(row.disc_n),
                        "hold_n": int(row.hold_n),
                        "hold_target_hits": int(row.hold_target_hits),
                        "hold_target_rate": float(row.hold_target_rate),
                        "hold_other_rate": float(row.hold_other_rate),
                        "fold_enrichment": float(row.fold_enrichment),
                        "bh_q": float(row.bh_q),
                        "auroc_vs_other": float(row.auroc_vs_other),
                        "cv5_mean_auroc": cv_mean,
                        "cv5_std_auroc": cv_std,
                        "spacer_pair": sp_pair,
                        "spacer_median_bp": sp_med,
                        "individual_logo_path": ind_rel,
                        "overview_logo_path": "figures/fig3b_rq2_sigma_logos.png",
                    }
                )

            overview_panels[(source, sig)] = {
                "rank1": ranks_data[0],
                "cv_mean": cv_mean,
                "cv_std": cv_std,
                "sp_med": sp_med,
            }

            # Individual 1x2 Rank-1 & Rank-2 high-resolution logo figure
            n_cols = len(ranks_data)
            fig, axes = plt.subplots(1, n_cols, figsize=(5.2 * n_cols, 3.6), dpi=300)
            if n_cols == 1:
                axes = [axes]
            max_w = max(len(d["pwm"]) for d in ranks_data)
            for idx, (ax, item) in enumerate(zip(axes, ranks_data)):
                r = item["row"]
                pr = item["prior"]
                draw_pwm_logo(ax, item["pwm"], max_width=max_w, show_ylabel=(idx == 0), show_xlabel=True)
                tss_txt = f"{r.tss_peak_median:+.1f} bp" if pd.notna(r.tss_peak_median) else "未命中"
                ax.set_title(
                    f"Rank-{int(r.rank)}: {r.consensus} ({r.zone}, 峰值 {tss_txt})\n"
                    f"窗 [{pr['pos_min']:+d}, {pr['pos_max']:+d}] bp | IC={item['ic_bits']:.2f} bits | "
                    f"AUROC={r.auroc_vs_other:.3f}, q={_format_q(r.bh_q)}",
                    fontsize=9.2,
                    pad=7,
                )
                ax.text(
                    0.98,
                    0.95,
                    f"命中 {r.hold_target_hits}/{r.hold_n} ({r.hold_target_rate * 100:.1f}%)\n"
                    f"其余 {r.hold_other_rate * 100:.1f}% ({r.fold_enrichment:.2f}x)",
                    transform=ax.transAxes,
                    ha="right",
                    va="top",
                    fontsize=7.8,
                    bbox={"boxstyle": "round,pad=0.25", "facecolor": "#f7f9fc", "edgecolor": "#cbd5e1", "alpha": 0.92},
                )

            cv_txt = f" | 5折 CV={cv_mean:.3f}±{cv_std:.3f}" if has_cv else ""
            sp_txt = f" | 共现中位间距={sp_med:.1f} bp" if has_sp else ""
            fig.suptitle(
                f"{source_label} · {sig}  (Disc n={ranks_data[0]['row'].disc_n}, Holdout 簇 n={ranks_data[0]['row'].hold_n}"
                f"{cv_txt}{sp_txt})",
                fontsize=10.8,
                fontweight="bold",
                y=0.985,
            )
            fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.93])
            fig.savefig(per_sig_dir / f"{source}_{sig}_logo.png", dpi=300, bbox_inches="tight")
            plt.close(fig)

    # Overview 5x2 grid (all 10 sigma groups Rank-1 logos)
    fig, axes = plt.subplots(5, 2, figsize=(12.2, 13.6), dpi=300)
    col_titles = [
        "RegulonDB (E. coli) 5 组 σ 因子 Rank-1 序列 Logo",
        "DBTBS (B. subtilis) 5 组 σ 因子 Rank-1 序列 Logo",
    ]
    for col_idx, (source, sigmas) in enumerate(SIGMA_ORDER):
        for row_idx, sig in enumerate(sigmas):
            ax = axes[row_idx, col_idx]
            info = overview_panels[(source, sig)]
            r = info["rank1"]["row"]
            pr = info["rank1"]["prior"]
            pwm = info["rank1"]["pwm"]
            draw_pwm_logo(
                ax,
                pwm,
                max_width=8,
                show_ylabel=(col_idx == 0),
                show_xlabel=(row_idx == 4),
            )
            tss_txt = f"{r.tss_peak_median:+.1f} bp" if pd.notna(r.tss_peak_median) else "未命中"
            cv_part = f" | CV {info['cv_mean']:.3f}" if not math.isnan(info["cv_mean"]) else ""
            sig_tag = "q<=0.01" if r.bh_q <= 0.01 else ("q<=0.05" if r.bh_q <= 0.05 else f"q={r.bh_q:.2f}")
            badge_bg = "#ecfdf5" if r.bh_q <= 0.05 else "#fff7ed"
            badge_ec = "#34d399" if r.bh_q <= 0.05 else "#fdba74"
            ax.set_title(
                f"{sig}: {r.consensus}  ({r.zone}, 峰值 {tss_txt}, 窗 [{pr['pos_min']:+d},{pr['pos_max']:+d}])",
                fontsize=9.4,
                fontweight="bold",
                loc="left",
                pad=5,
            )
            ax.text(
                0.985,
                0.95,
                f"AUROC {r.auroc_vs_other:.3f}{cv_part}\n命中 {r.hold_target_hits}/{r.hold_n} ({sig_tag})",
                transform=ax.transAxes,
                ha="right",
                va="top",
                fontsize=7.6,
                bbox={"boxstyle": "round,pad=0.22", "facecolor": badge_bg, "edgecolor": badge_ec, "alpha": 0.94},
            )
            if row_idx == 0:
                ax.text(
                    0.5,
                    1.24,
                    col_titles[col_idx],
                    transform=ax.transAxes,
                    ha="center",
                    va="bottom",
                    fontsize=11.0,
                    fontweight="bold",
                    color="#0f172a",
                )

    fig.suptitle(
        "RQ2 全部 10 个 σ 因子分组专属 Rank-1 基序序列 Logo 与定位区间总览",
        fontsize=12.6,
        fontweight="bold",
        y=0.992,
    )
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.965], h_pad=1.6, w_pad=1.2)
    fig.savefig(fig_dir / "fig3b_rq2_sigma_logos.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    manifest_df = pd.DataFrame(manifest_rows)
    manifest_df.to_csv(OUT / "rq2_sigma_logo_manifest.tsv", sep="\t", index=False)
    return manifest_df


def build_model_component_ablation_table() -> pd.DataFrame:
    """Build 3-stage PA-DualCNN structural ablation isolating strand vs positional window."""
    sens = pd.read_csv(OUT / "audit1_fairness_sensitivity.tsv", sep="\t").set_index("method_variant")
    stages = [
        (1, "PWM_Double_Strand", "PA-DualCNN (PWM) [Original]", "全81bp +/- 双链"),
        (2, "PWM_Forward_Only", "PA-DualCNN (PWM) [Forward-Only]", "全81bp + 纯前向链"),
        (3, "PA_Forward_ZonePrior", "PA-DualCNN (PA) [Original]", "+ 纯前向链 + 六区TSS先验"),
    ]
    rows = []
    base_dual = float(sens.loc[stages[0][2], "dual_auroc"])
    prev_shuf = None
    prev_dual = None
    for order, stage_id, key, pos_desc in stages:
        r = sens.loc[key]
        auc_shuf = float(r["auroc_shuf"])
        dual = float(r["dual_auroc"])
        rows.append(
            {
                "stage_order": order,
                "stage_id": stage_id,
                "method_variant": key,
                "strand": str(r["strand"]),
                "position_constraint": pos_desc,
                "pos_rate": float(r["pos_rate"]),
                "nat_rate": float(r["nat_rate"]),
                "shuf_rate": float(r["shuf_rate"]),
                "auroc_nat": float(r["auroc_nat"]),
                "auroc_shuf": auc_shuf,
                "dual_auroc": dual,
                "pos_minus_shuf": float(r["pos_minus_shuf"]),
                "core_zone_frac_hits": float(r["core_zone_frac_hits"]),
                "delta_auroc_shuf_vs_prev": 0.0 if prev_shuf is None else auc_shuf - prev_shuf,
                "delta_dual_auroc_vs_prev": 0.0 if prev_dual is None else dual - prev_dual,
                "delta_dual_auroc_vs_base": dual - base_dual,
            }
        )
        prev_shuf = auc_shuf
        prev_dual = dual

    df = pd.DataFrame(rows)
    df.to_csv(OUT / "exp3_model_component_ablation.tsv", sep="\t", index=False)
    return df


def _load_tju_top_pool(species: str) -> Tuple[List[dict], List[dict], Dict[str, np.ndarray], Dict[str, dict], pd.DataFrame, pd.DataFrame, List[str], np.ndarray]:
    dp, dn, ds, dm = load_tju_split(species, "discovery")
    bg = background(dn.sequence.tolist())
    mdir = OUT / "pa_dualcnn" / species / "seed_20261005"
    motifs = read_meme_unique(mdir / "motifs.meme")
    priors = json.loads((mdir / "position_priors.json").read_text(encoding="utf-8"))
    ranked = rank_and_calibrate_on_discovery(motifs, dp, dn, ds, dm, bg, False, priors)
    deduped = dedup_ranked_motifs(ranked, motifs, cosine_gate=0.85)
    return deduped[:5], deduped[:8], motifs, priors, dp, dn, ds, bg


def _extract_tju_discovery_pairs(
    top8: List[dict],
    motifs: Dict[str, np.ndarray],
    priors: Dict[str, dict],
    dp: pd.DataFrame,
    ds: Sequence[str],
    bg: np.ndarray,
) -> List[tuple]:
    """Extract top-3 cross-zone R_pair spacing rules strictly on TJU Discovery."""
    enc_dp = encode_dna_matrix(dp.sequence.tolist())
    enc_ds = encode_dna_matrix(ds)
    dscans = {}
    for it in top8:
        nm = it["candidate"]
        sp_d, st_d, _ = scan_pwm_batch(enc_dp, motifs[nm], bg, double_strand=False, start_bounds=it["bounds"])
        ss_d, _, _ = scan_pwm_batch(enc_ds, motifs[nm], bg, double_strand=False, start_bounds=it["bounds"])
        dscans[nm] = (sp_d > it["thr_nat_q90"], st_d, ss_d > it["thr_nat_q90"], it)

    pair_cands = []
    for it_a, it_b in combinations(top8, 2):
        na, nb = it_a["candidate"], it_b["candidate"]
        if priors[na]["primary_zone"] == priors[nb]["primary_zone"]:
            continue
        if priors[na]["tss_median"] > priors[nb]["tss_median"]:
            na, nb = nb, na
            it_a, it_b = it_b, it_a
        ha, sta, hsa, _ = dscans[na]
        hb, stb, hsb, _ = dscans[nb]
        co = ha & hb
        gaps_d = [
            int(stb[i]) - (int(sta[i]) + it_a["width"])
            for i in np.flatnonzero(co)
            if int(stb[i]) >= int(sta[i]) + it_a["width"]
        ]
        if len(gaps_d) < 5:
            continue
        g_lo = max(0, int(np.floor(np.percentile(gaps_d, 10))))
        g_hi = int(np.ceil(np.percentile(gaps_d, 90)))
        exc = float(co.mean() - (hsa & hsb).mean())
        pair_cands.append((exc, len(gaps_d), it_a, it_b, g_lo, g_hi))
    pair_cands.sort(key=lambda x: (-x[0], -x[1]))

    rules = []
    for _, _, it_a, it_b, g_lo, g_hi in pair_cands[:3]:
        na, nb = it_a["candidate"], it_b["candidate"]
        rules.append(
            (
                "TJU",
                motifs[na],
                it_a["bounds"],
                bg,
                it_a["mu_nat"],
                it_a["sd_nat"],
                it_a["thr_nat_q90"],
                motifs[nb],
                it_b["bounds"],
                bg,
                it_b["mu_nat"],
                it_b["sd_nat"],
                it_b["thr_nat_q90"],
                g_lo,
                g_hi,
            )
        )
    return rules


def _pool_scan_and_aggregate(
    items: List[tuple],
    enc_p: np.ndarray,
    enc_n: np.ndarray,
    enc_s: np.ndarray,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    zp_list, zn_list, zs_list = [], [], []
    hp_list, hn_list, hs_list = [], [], []
    for pwm, bounds, bg, mu, sd, thr in items:
        sp, _, _ = scan_pwm_batch(enc_p, pwm, bg, double_strand=False, start_bounds=bounds)
        sn, _, _ = scan_pwm_batch(enc_n, pwm, bg, double_strand=False, start_bounds=bounds)
        ss, _, _ = scan_pwm_batch(enc_s, pwm, bg, double_strand=False, start_bounds=bounds)
        zp_list.append((sp - mu) / sd)
        zn_list.append((sn - mu) / sd)
        zs_list.append((ss - mu) / sd)
        hp_list.append(sp > thr)
        hn_list.append(sn > thr)
        hs_list.append(ss > thr)
    return (
        np.max(np.stack(zp_list), axis=0),
        np.max(np.stack(zn_list), axis=0),
        np.max(np.stack(zs_list), axis=0),
        np.any(np.stack(hp_list), axis=0),
        np.any(np.stack(hn_list), axis=0),
        np.any(np.stack(hs_list), axis=0),
    )


def _minor_sigma_shuf_auroc(
    pos_df: pd.DataFrame,
    zp: np.ndarray,
    zs: np.ndarray,
    sigmas: Sequence[str],
    major_sigma: str,
) -> float:
    vals = []
    for sig in sigmas:
        if sig == major_sigma:
            continue
        idx = np.flatnonzero(pos_df["sigma"] == sig)
        sub_df = pos_df.iloc[idx].reset_index(drop=True)
        pg = pd.DataFrame({"group": sub_df.leakage_group.tolist(), "s": zp[idx]}).groupby("group").s.max()
        sg = pd.DataFrame({"group": sub_df.leakage_group.tolist(), "s": zs[idx]}).groupby("group").s.max()
        y = np.concatenate([np.ones(len(pg)), np.zeros(len(sg))])
        s = np.concatenate([pg.to_numpy(), sg.to_numpy()])
        vals.append(float(roc_auc_score(y, s)) if len(np.unique(s)) > 1 else 0.5)
    return float(np.mean(vals))


def _sigma_ovr_from_combined_scores(
    sigmas: Sequence[str],
    sigma_hold_dfs: Dict[str, pd.DataFrame],
    combined_scores_map: Dict[str, np.ndarray],
) -> float:
    vals = []
    for sig in sigmas:
        st_h = combined_scores_map[sig]
        so_h = np.concatenate([combined_scores_map[osig] for osig in sigmas if osig != sig])
        y = np.concatenate([np.ones(len(st_h)), np.zeros(len(so_h))])
        s = np.concatenate([st_h, so_h])
        vals.append(float(roc_auc_score(y, s)) if len(np.unique(s)) > 1 else 0.5)
    return float(np.mean(vals))


def _summarize_step(
    *,
    cohort: str,
    cohort_label: str,
    step_order: int,
    step_id: str,
    step_label: str,
    pos_df: pd.DataFrame,
    neg_df: pd.DataFrame,
    mixed: set,
    sp: np.ndarray,
    sn: np.ndarray,
    ss: np.ndarray,
    hp: np.ndarray,
    hn: np.ndarray,
    hs: np.ndarray,
    sigmas: Sequence[str],
    major_sigma: str,
    sigma_ovr_mean: float,
    motif_or_rule_count: int,
    minor_sigma_clusters: int,
    new_insight: str,
) -> dict:
    auc_nat, auc_shuf = compute_group_auroc(pos_df, neg_df, sp, sn, ss, mixed)
    rates = compute_group_rates(pos_df, neg_df, hp, hn, hs, mixed)
    minor_shuf = _minor_sigma_shuf_auroc(pos_df, sp, ss, sigmas, major_sigma)
    pos_r = float(rates["pos_rate"])
    nat_r = float(rates["nat_rate"])
    p_pos_r = float(rates["pair_pos_rate"])
    shuf_r = float(rates["shuf_rate"])
    return {
        "cohort": cohort,
        "cohort_label": cohort_label,
        "step_order": step_order,
        "step_id": step_id,
        "step_label": step_label,
        "pos_clusters": int(rates["pos_groups"]),
        "nat_clusters": int(rates["nat_groups"]),
        "minor_sigma_clusters": minor_sigma_clusters,
        "motif_or_rule_count": motif_or_rule_count,
        "auroc_nat": auc_nat,
        "auroc_shuf": auc_shuf,
        "dual_auroc": 0.5 * (auc_nat + auc_shuf),
        "minor_sigma_auroc_shuf": minor_shuf,
        "sigma_ovr_mean_auroc": sigma_ovr_mean,
        "pos_rate": pos_r,
        "nat_rate": nat_r,
        "shuf_rate": shuf_r,
        "prec_vs_nat": pos_r / max(pos_r + nat_r, 1e-9),
        "fold_vs_nat": (pos_r + 1e-4) / (nat_r + 1e-4),
        "prec_vs_shuf": p_pos_r / max(p_pos_r + shuf_r, 1e-9),
        "fold_vs_shuf": (p_pos_r + 1e-4) / (shuf_r + 1e-4),
        "new_insight": new_insight,
    }


def build_four_step_ablation_table() -> pd.DataFrame:
    """Evaluate aligned 4-step ablation (Whole -> +Sigma -> +Spacing -> +Cross-Species) on Holdout."""
    t3 = pd.read_csv(OUT / "main_table3_rq2_sigma.tsv", sep="\t")
    all_rows: List[dict] = []

    for spec in COHORT_SPECS:
        source = spec["source"]
        sigmas = spec["sigmas"]
        major_sigma = spec["major_sigma"]

        # Same-species and cross-species Discovery top pools
        top5_same, top8_same, m_same, p_same, dp_same, dn_same, ds_same, bg_same = _load_tju_top_pool(spec["tju_same"])
        top5_cross, _, m_cross, p_cross, _, _, _, bg_cross = _load_tju_top_pool(spec["tju_cross"])
        enc_dn_same = encode_dna_matrix(dn_same.sequence.tolist())

        # Unified sigma Holdout positives + paired dinuc nulls + TJU Holdout natural controls
        base = V2 / source / "core/sigma"
        master = pd.read_csv(V2 / source / "core/sequence_master.tsv", sep="\t").set_index("sequence_id")
        _, tju_hold_nat, _, _ = load_tju_split(spec["tju_same"], "holdout")

        disc_sig_dfs: Dict[str, pd.DataFrame] = {}
        hold_sig_dfs: Dict[str, pd.DataFrame] = {}
        pos_rows: List[dict] = []
        shuf_seqs: List[str] = []
        for sig in sigmas:
            dp = dict(fasta(base / sig / "discovery.positive.fasta"))
            disc_sig_dfs[sig] = pd.DataFrame(
                [
                    {"sequence_id": k, "sequence": v, "leakage_group": master.loc[k, "leakage_group"]}
                    for k, v in sorted(dp.items())
                ]
            )
            hp = dict(fasta(base / sig / "holdout.positive.fasta"))
            hs = dict(fasta(base / sig / "holdout.dinucleotide_null.fasta"))
            sig_hold = []
            for sid, seq in sorted(hp.items()):
                rec = {"sequence_id": sid, "sequence": seq, "sigma": sig, "leakage_group": master.loc[sid, "leakage_group"]}
                pos_rows.append(rec)
                sig_hold.append(rec)
                shuf_seqs.append(hs.get(f"{sid}__dinucleotide_null") or hs[sid])
            hold_sig_dfs[sig] = pd.DataFrame(sig_hold)

        pos_df = pd.DataFrame(pos_rows)
        mixed = set(pos_df.leakage_group) & set(tju_hold_nat.leakage_group)
        minor_clusters = int(pos_df[pos_df["sigma"] != major_sigma].leakage_group.nunique())

        enc_hp = encode_dna_matrix(pos_df.sequence.tolist())
        enc_hn = encode_dna_matrix(tju_hold_nat.sequence.tolist())
        enc_hs = encode_dna_matrix(shuf_seqs)
        enc_sig_hold = {sig: encode_dna_matrix(hold_sig_dfs[sig].sequence.tolist()) for sig in sigmas}

        # Step 1: Whole-sequence Discovery TOP5
        step1_items = [
            (m_same[it["candidate"]], it["bounds"], bg_same, it["mu_nat"], it["sd_nat"], it["thr_nat_q90"])
            for it in top5_same
        ]
        zp1, zn1, zs1, hp1, hn1, hs1 = _pool_scan_and_aggregate(step1_items, enc_hp, enc_hn, enc_hs)
        sig_s1 = {}
        for sig in sigmas:
            z_sig_list = []
            for pwm, bounds, bg, mu, sd, _ in step1_items:
                sc, _, _ = scan_pwm_batch(enc_sig_hold[sig], pwm, bg, double_strand=False, start_bounds=bounds)
                z_sig_list.append((sc - mu) / sd)
            sig_s1[sig] = np.max(np.stack(z_sig_list), axis=0)
        ovr1 = _sigma_ovr_from_combined_scores(sigmas, hold_sig_dfs, sig_s1)

        s1_row = _summarize_step(
            cohort=source,
            cohort_label=spec["cohort_label"],
            step_order=1,
            step_id="Step1_Whole_Seq",
            step_label="1. 全序列 (Whole-Seq TOP5)",
            pos_df=pos_df,
            neg_df=tju_hold_nat,
            mixed=mixed,
            sp=zp1,
            sn=zn1,
            ss=zs1,
            hp=hp1,
            hn=hn1,
            hs=hs1,
            sigmas=sigmas,
            major_sigma=major_sigma,
            sigma_ovr_mean=ovr1,
            motif_or_rule_count=len(step1_items),
            minor_sigma_clusters=minor_clusters,
            new_insight="捕获主 σ (-10/-35) 通用开关，但小众 σ 亚型不可区分 (OvR ~0.38-0.42)",
        )

        # Step 2: + Sigma-group Rank-1 motifs (label-free union calibrated on TJU Discovery natural_control)
        sub_t3 = t3[(t3["source"] == source) & (t3["method"] == "PA-DualCNN") & (t3["rank"] == 1)].set_index("sigma")
        bg_sig_all = background([s for df in disc_sig_dfs.values() for s in df.sequence.tolist()])

        sig_items = []
        sig_s2_scores = {}
        sig_pair_rules: Dict[str, tuple] = {}
        for sig in sigmas:
            mid = sub_t3.loc[sig, "motif_id"]
            mdir = OUT / "sigma_pa_dualcnn" / source / sig
            smot = read_meme_unique(mdir / "motifs.meme")
            spri = json.loads((mdir / "position_priors.json").read_text(encoding="utf-8"))
            pwm1, pr1 = smot[mid], spri[mid]
            b1 = (pr1["pos_min"] + 60, pr1["pos_max"] + 60)

            # TJU natural_control calibration for unbiased union pool scoring against Step 1
            sn_tju, _, _ = scan_pwm_batch(enc_dn_same, pwm1, bg_same, double_strand=False, start_bounds=b1)
            sig_items.append(
                (pwm1, b1, bg_same, float(sn_tju.mean()), float(max(sn_tju.std(), 1e-6)), float(np.quantile(sn_tju, 0.90, method="higher")))
            )

            # One-vs-Rest calibration strictly on Discovery other_sigmas (matches Table 3)
            od_df = pd.concat([disc_sig_dfs[s] for s in sigmas if s != sig], ignore_index=True)
            enc_od = encode_dna_matrix(od_df.sequence.tolist())
            so_r1, _, _ = scan_pwm_batch(enc_od, pwm1, bg_sig_all, double_strand=False, start_bounds=b1)
            mu_o1, sd_o1 = float(so_r1.mean()), float(max(so_r1.std(), 1e-6))

            enc_td = encode_dna_matrix(disc_sig_dfs[sig].sequence.tolist())
            ups, dns = [], []
            for mn, pwm in smot.items():
                pr = spri[mn]
                b = (pr["pos_min"] + 60, pr["pos_max"] + 60)
                sd_d, _, _ = scan_pwm_batch(enc_td, pwm, bg_sig_all, double_strand=False, start_bounds=b)
                so_d, _, _ = scan_pwm_batch(enc_od, pwm, bg_sig_all, double_strand=False, start_bounds=b)
                thr_o = float(np.quantile(so_d, 0.90, method="higher"))
                margin = float((sd_d > thr_o).mean() - (so_d > thr_o).mean())
                sn_u, _, _ = scan_pwm_batch(enc_dn_same, pwm, bg_same, double_strand=False, start_bounds=b)
                entry = (
                    margin,
                    mn,
                    pwm,
                    b,
                    float(np.quantile(sn_u, 0.90, method="higher")),
                    float(sn_u.mean()),
                    float(max(sn_u.std(), 1e-6)),
                    thr_o,
                    float(so_d.mean()),
                    float(max(so_d.std(), 1e-6)),
                )
                if pr["tss_median"] < -16.0:
                    ups.append(entry)
                else:
                    dns.append(entry)

            s2_vec = {}
            for osig in sigmas:
                sc_o, _, _ = scan_pwm_batch(enc_sig_hold[osig], pwm1, bg_sig_all, double_strand=False, start_bounds=b1)
                s2_vec[osig] = (sc_o - mu_o1) / sd_o1
            sig_s2_scores[sig] = s2_vec

            if ups and dns:
                c1 = max(ups, key=lambda x: x[0])
                c2 = max(dns, key=lambda x: x[0])
                su, pu, _ = scan_pwm_batch(enc_td, c1[2], bg_same, double_strand=False, start_bounds=c1[3])
                sd2, pd2, _ = scan_pwm_batch(enc_td, c2[2], bg_same, double_strand=False, start_bounds=c2[3])
                co = (su > c1[4]) & (sd2 > c2[4])
                gaps = [
                    int(pd2[i]) - (int(pu[i]) + len(c1[2]))
                    for i in np.flatnonzero(co)
                    if int(pd2[i]) >= int(pu[i]) + len(c1[2])
                ]
                if len(gaps) >= 3:
                    g_lo = max(0, int(np.floor(np.percentile(gaps, 10))))
                    g_hi = int(np.ceil(np.percentile(gaps, 90)))
                    sig_pair_rules[sig] = (c1, c2, g_lo, g_hi)

        # Compute Table 3 OvR mean AUROC across 5 sigmas
        ovr2 = float(sub_t3["auroc_vs_other"].mean())

        zp2, zn2, zs2, hp2, hn2, hs2 = _pool_scan_and_aggregate(step1_items + sig_items, enc_hp, enc_hn, enc_hs)
        s2_row = _summarize_step(
            cohort=source,
            cohort_label=spec["cohort_label"],
            step_order=2,
            step_id="Step2_Plus_Sigma_Group",
            step_label="2. + σ 分组 (+Sigma Rank-1)",
            pos_df=pos_df,
            neg_df=tju_hold_nat,
            mixed=mixed,
            sp=zp2,
            sn=zn2,
            ss=zs2,
            hp=hp2,
            hn=hn2,
            hs=hs2,
            sigmas=sigmas,
            major_sigma=major_sigma,
            sigma_ovr_mean=ovr2,
            motif_or_rule_count=len(step1_items) + len(sig_items),
            minor_sigma_clusters=minor_clusters,
            new_insight="识别出小众 σ 专属结合区与密码词 (OvR 跃升至 ~0.80-0.81), 但多池并集抬高天然误报 (~60%)",
        )

        # Step 3: + Cross-zone Pair Spacing Rules (TJU R_pair + Sigma Discovery cross-zone pairs)
        pair_rules = _extract_tju_discovery_pairs(top8_same, m_same, p_same, dp_same, ds_same, bg_same)
        for sig, (c1, c2, g_lo, g_hi) in sig_pair_rules.items():
            pair_rules.append(
                (
                    sig,
                    c1[2],
                    c1[3],
                    bg_same,
                    c1[5],
                    c1[6],
                    c1[4],
                    c2[2],
                    c2[3],
                    bg_same,
                    c2[5],
                    c2[6],
                    c2[4],
                    g_lo,
                    g_hi,
                )
            )

        def eval_step3(enc_x: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
            hits = np.zeros(len(enc_x), dtype=bool)
            bonus = np.zeros(len(enc_x), dtype=np.float64)
            for _, pa, ba, bga, mua, sda, thra, pb, bb, bgb, mub, sdb, thrb, g_lo, g_hi in pair_rules:
                sa, sta, _ = scan_pwm_batch(enc_x, pa, bga, double_strand=False, start_bounds=ba)
                sb, stb, _ = scan_pwm_batch(enc_x, pb, bgb, double_strand=False, start_bounds=bb)
                gap = stb - (sta + len(pa))
                valid_gap = (gap >= g_lo) & (gap <= g_hi)
                hits |= (sa > thra) & (sb > thrb) & valid_gap
                za = (sa - mua) / sda
                zb = (sb - mub) / sdb
                zta = (thra - mua) / sda
                ztb = (thrb - mub) / sdb
                excess = np.where(valid_gap, np.maximum(0.0, np.minimum(za - zta, zb - ztb)), 0.0)
                bonus = np.maximum(bonus, excess)
            return hits, bonus

        hp3, bp3 = eval_step3(enc_hp)
        hn3, bn3 = eval_step3(enc_hn)
        hs3, bs3 = eval_step3(enc_hs)
        zp3, zn3, zs3 = zp2 + bp3, zn2 + bn3, zs2 + bs3

        # Step 3 sigma OvR AUROC: Rank-1 z + Discovery sigma-specific valid-gap spacing excess
        ovr3_vals = []
        for sig in sigmas:
            s_target_parts = []
            s_other_parts = []
            for osig in sigmas:
                vec = sig_s2_scores[sig][osig].copy()
                if sig in sig_pair_rules:
                    c1, c2, g_lo, g_hi = sig_pair_rules[sig]
                    sa, sta, _ = scan_pwm_batch(enc_sig_hold[osig], c1[2], bg_sig_all, double_strand=False, start_bounds=c1[3])
                    sb, stb, _ = scan_pwm_batch(enc_sig_hold[osig], c2[2], bg_sig_all, double_strand=False, start_bounds=c2[3])
                    gap_o = stb - (sta + len(c1[2]))
                    vg = (gap_o >= g_lo) & (gap_o <= g_hi)
                    za = (sa - c1[8]) / c1[9]
                    zb = (sb - c2[8]) / c2[9]
                    zta = (c1[7] - c1[8]) / c1[9]
                    ztb = (c2[7] - c2[8]) / c2[9]
                    vec = vec + np.where(vg, np.maximum(0.0, np.minimum(za - zta, zb - ztb)), 0.0)
                if osig == sig:
                    s_target_parts.append(vec)
                else:
                    s_other_parts.append(vec)
            st_v = s_target_parts[0]
            so_v = np.concatenate(s_other_parts)
            ovr3_vals.append(float(roc_auc_score(np.concatenate([np.ones(len(st_v)), np.zeros(len(so_v))]), np.concatenate([st_v, so_v]))))
        ovr3 = float(np.mean(ovr3_vals))

        s3_row = _summarize_step(
            cohort=source,
            cohort_label=spec["cohort_label"],
            step_order=3,
            step_id="Step3_Plus_Spacing",
            step_label="3. + 间距约束 (+Pair Spacing)",
            pos_df=pos_df,
            neg_df=tju_hold_nat,
            mixed=mixed,
            sp=zp3,
            sn=zn3,
            ss=zs3,
            hp=hp3,
            hn=hn3,
            hs=hs3,
            sigmas=sigmas,
            major_sigma=major_sigma,
            sigma_ovr_mean=ovr3,
            motif_or_rule_count=len(pair_rules),
            minor_sigma_clusters=minor_clusters,
            new_insight="压缩背景误报至 2.8%–4.6%, 精确率升至 ~93% (12.5x–12.9x 富集), 揭示 -35/-10 协同方向与偏好间距",
        )

        # Step 4: Cross-Species Zero-Shot Verification
        step4_items = [
            (m_cross[it["candidate"]], it["bounds"], bg_cross, it["mu_nat"], it["sd_nat"], it["thr_nat_q90"])
            for it in top5_cross
        ]
        zp4, zn4, zs4, hp4, hn4, hs4 = _pool_scan_and_aggregate(step4_items, enc_hp, enc_hn, enc_hs)
        sig_s4 = {}
        for sig in sigmas:
            z_sig_list = []
            for pwm, bounds, bg, mu, sd, _ in step4_items:
                sc, _, _ = scan_pwm_batch(enc_sig_hold[sig], pwm, bg, double_strand=False, start_bounds=bounds)
                z_sig_list.append((sc - mu) / sd)
            sig_s4[sig] = np.max(np.stack(z_sig_list), axis=0)
        ovr4 = _sigma_ovr_from_combined_scores(sigmas, hold_sig_dfs, sig_s4)

        s4_row = _summarize_step(
            cohort=source,
            cohort_label=spec["cohort_label"],
            step_order=4,
            step_id="Step4_Cross_Species_Transfer",
            step_label=f"4. + 跨物种迁移 ({spec['cross_label']})",
            pos_df=pos_df,
            neg_df=tju_hold_nat,
            mixed=mixed,
            sp=zp4,
            sn=zn4,
            ss=zs4,
            hp=hp4,
            hn=hn4,
            hs=hs4,
            sigmas=sigmas,
            major_sigma=major_sigma,
            sigma_ovr_mean=ovr4,
            motif_or_rule_count=len(step4_items),
            minor_sigma_clusters=minor_clusters,
            new_insight="证明核心 AT -10 规律跨物种可迁移, 但丢失小众 σ 特异性与物种局部精细适配",
        )

        # Add delta columns relative to Step 1
        cohort_rows = [s1_row, s2_row, s3_row, s4_row]
        for row in cohort_rows:
            row["delta_dual_vs_step1"] = row["dual_auroc"] - s1_row["dual_auroc"]
            row["delta_minor_shuf_vs_step1"] = row["minor_sigma_auroc_shuf"] - s1_row["minor_sigma_auroc_shuf"]
            row["delta_ovr_vs_step1"] = row["sigma_ovr_mean_auroc"] - s1_row["sigma_ovr_mean_auroc"]
            row["delta_prec_nat_vs_step1"] = row["prec_vs_nat"] - s1_row["prec_vs_nat"]
        all_rows.extend(cohort_rows)

    df = pd.DataFrame(all_rows)

    # Append 2-species mean summary rows for each step
    mean_rows = []
    num_cols = [
        "pos_clusters",
        "nat_clusters",
        "minor_sigma_clusters",
        "motif_or_rule_count",
        "auroc_nat",
        "auroc_shuf",
        "dual_auroc",
        "minor_sigma_auroc_shuf",
        "sigma_ovr_mean_auroc",
        "pos_rate",
        "nat_rate",
        "shuf_rate",
        "prec_vs_nat",
        "fold_vs_nat",
        "prec_vs_shuf",
        "fold_vs_shuf",
        "delta_dual_vs_step1",
        "delta_minor_shuf_vs_step1",
        "delta_ovr_vs_step1",
        "delta_prec_nat_vs_step1",
    ]
    step_short_labels = {
        1: "1. 全序列 (Whole-Seq TOP5)",
        2: "2. + σ 分组 (+Sigma Rank-1)",
        3: "3. + 间距约束 (+Pair Spacing)",
        4: "4. + 跨物种迁移 (Zero-Shot Transfer)",
    }
    for order in (1, 2, 3, 4):
        sub = df[df["step_order"] == order]
        row = {
            "cohort": "mean_two_species",
            "cohort_label": "两物种队列均值",
            "step_order": order,
            "step_id": sub["step_id"].iloc[0],
            "step_label": step_short_labels[order],
        }
        for col in num_cols:
            row[col] = float(sub[col].mean())
        row["new_insight"] = sub["new_insight"].iloc[0]
        mean_rows.append(row)

    out_df = pd.concat([df, pd.DataFrame(mean_rows)], ignore_index=True)
    out_df.to_csv(OUT / "exp3_four_step_ablation.tsv", sep="\t", index=False)
    return out_df


def generate_exp3_figure(comp_df: pd.DataFrame, four_df: pd.DataFrame) -> None:
    """Plot Fig. 9: 4-step pipeline ablation (left) + 3-stage PA-DualCNN ablation (right)."""
    fig = plt.figure(figsize=(14.4, 7.6), dpi=300)
    gs = GridSpec(2, 2, figure=fig, width_ratios=[1.25, 0.95], hspace=0.40, wspace=0.25)

    ax_top = fig.add_subplot(gs[0, 0])
    ax_bot = fig.add_subplot(gs[1, 0])
    ax_right = fig.add_subplot(gs[:, 1])

    steps = [1, 2, 3, 4]
    x = np.arange(len(steps))
    w = 0.28
    step_names = ["1. 全序列\n(Whole-Seq)", "2. + σ 分组\n(+Sigma R1)", "3. + 间距约束\n(+Pair Gap)", "4. + 跨物种\n(Cross-Species)"]

    ec = four_df[four_df["cohort"] == "regulondb_ecoli"].sort_values("step_order")
    bs = four_df[four_df["cohort"] == "dbtbs_bsub"].sort_values("step_order")

    # Left Top: Dual_AUROC (bars) & Prec_vs_nat (lines)
    b1 = ax_top.bar(x - w / 2, ec["dual_auroc"], width=w, color="#2563eb", alpha=0.88, label="E. coli Dual_AUROC")
    b2 = ax_top.bar(x + w / 2, bs["dual_auroc"], width=w, color="#0d9488", alpha=0.88, label="B. subtilis Dual_AUROC")
    ax_top.plot(x, ec["prec_vs_nat"], marker="o", color="#dc2626", linewidth=2.2, zorder=5, label="E. coli 精确率 Prec_nat")
    ax_top.plot(x, bs["prec_vs_nat"], marker="s", linestyle="--", color="#f59e0b", linewidth=2.2, zorder=5, label="B. subtilis 精确率 Prec_nat")

    for rect in list(b1) + list(b2):
        val = rect.get_height()
        ax_top.text(
            rect.get_x() + rect.get_width() / 2,
            0.405,
            f"{val:.3f}",
            ha="center",
            va="bottom",
            fontsize=7.4,
            color="white",
            fontweight="bold",
            zorder=4,
        )
    for idx_i, (xi, ve, vb) in enumerate(zip(x, ec["prec_vs_nat"], bs["prec_vs_nat"])):
        if idx_i == 1:
            ax_top.text(xi, ve - 0.038, f"{ve:.3f}", ha="center", va="top", fontsize=7.6, color="#b91c1c", fontweight="bold")
            ax_top.text(xi, vb + 0.035, f"{vb:.3f}", ha="center", va="bottom", fontsize=7.6, color="#b45309", fontweight="bold")
        elif idx_i == 2:
            ax_top.text(xi - 0.16, ve + 0.024, f"{ve:.3f}", ha="center", va="bottom", fontsize=7.6, color="#b91c1c", fontweight="bold")
            ax_top.text(xi + 0.17, vb + 0.024, f"{vb:.3f}", ha="center", va="bottom", fontsize=7.6, color="#b45309", fontweight="bold")
        elif idx_i == 3:
            ax_top.text(xi + 0.14, ve + 0.022, f"{ve:.3f}", ha="center", va="bottom", fontsize=7.6, color="#b91c1c", fontweight="bold")
            ax_top.text(xi + 0.14, vb - 0.036, f"{vb:.3f}", ha="center", va="top", fontsize=7.6, color="#b45309", fontweight="bold")
        else:
            ax_top.text(xi - 0.13, ve - 0.036, f"{ve:.3f}", ha="center", va="top", fontsize=7.5, color="#b91c1c", fontweight="bold")
            ax_top.text(xi + 0.14, vb + 0.024, f"{vb:.3f}", ha="center", va="bottom", fontsize=7.5, color="#b45309", fontweight="bold")

    ax_top.set_xticks(x)
    ax_top.set_xticklabels(step_names, fontsize=8.8)
    ax_top.set_ylim(0.36, 1.15)
    ax_top.set_ylabel("分数 / 精确率", fontsize=9.5)
    ax_top.set_title("实验 3B（上）：四步同口径总体辨别力与规则精确率", fontsize=10.5, fontweight="bold")
    ax_top.grid(axis="y", linestyle=":", alpha=0.4)
    ax_top.spines["top"].set_visible(False)
    ax_top.spines["right"].set_visible(False)
    ax_top.legend(loc="upper center", ncol=2, fontsize=7.5, framealpha=0.95)

    # Left Bottom: Minor-Sigma Anti-Shuffle AUROC & Sigma One-vs-Rest Mean AUROC
    ax_bot.plot(x, ec["sigma_ovr_mean_auroc"], marker="o", color="#2563eb", linewidth=2.2, label="E. coli σ 一对多 AUROC")
    ax_bot.plot(x, bs["sigma_ovr_mean_auroc"], marker="s", color="#0d9488", linewidth=2.2, label="B. subtilis σ 一对多 AUROC")
    ax_bot.plot(x, ec["minor_sigma_auroc_shuf"], marker="^", linestyle="--", color="#db2777", linewidth=2.0, label="E. coli 小众 σ AUROC_shuf")
    ax_bot.plot(x, bs["minor_sigma_auroc_shuf"], marker="D", linestyle=":", color="#d97706", linewidth=2.0, label="B. subtilis 小众 σ AUROC_shuf")
    ax_bot.axhline(0.5, color="#64748b", linestyle="--", linewidth=1.0, alpha=0.6)

    for xi, v1, v2 in zip(x, ec["sigma_ovr_mean_auroc"], ec["minor_sigma_auroc_shuf"]):
        ax_bot.text(xi, v1 + 0.028, f"{v1:.3f}", ha="center", va="bottom", fontsize=7.6, color="#1d4ed8")
        ax_bot.text(xi, v2 - 0.045, f"{v2:.3f}", ha="center", va="top", fontsize=7.6, color="#be185d")
    ax_bot.text(x[0], float(bs["minor_sigma_auroc_shuf"].iloc[0]) + 0.028, f"{float(bs['minor_sigma_auroc_shuf'].iloc[0]):.3f}", ha="center", va="bottom", fontsize=7.5, color="#b45309")

    ax_bot.set_xticks(x)
    ax_bot.set_xticklabels(step_names, fontsize=8.8)
    ax_bot.set_ylim(0.24, 0.98)
    ax_bot.set_ylabel("AUROC", fontsize=9.5)
    ax_bot.set_title("实验 3B（下）：σ 亚型分辨力与小众 σ 抗打乱区分度", fontsize=10.5, fontweight="bold")
    ax_bot.grid(axis="y", linestyle=":", alpha=0.4)
    ax_bot.spines["top"].set_visible(False)
    ax_bot.spines["right"].set_visible(False)
    ax_bot.legend(loc="lower center", ncol=2, fontsize=7.4, framealpha=0.95)

    # Right Panel: 3-stage PA-DualCNN component ablation
    xr = np.arange(len(comp_df))
    wr = 0.25
    r1 = ax_right.bar(xr - wr, comp_df["dual_auroc"], width=wr, color="#1d4ed8", label="Dual_AUROC")
    r2 = ax_right.bar(xr, comp_df["auroc_shuf"], width=wr, color="#db2777", label="AUROC_shuf (抗打乱)")
    r3 = ax_right.bar(xr + wr, comp_df["core_zone_frac_hits"], width=wr, color="#059669", label="核心区 ([-45,-1]) 命中占比")

    for rect in list(r1) + list(r2) + list(r3):
        val = rect.get_height()
        ax_right.text(rect.get_x() + rect.get_width() / 2, val + 0.012, f"{val:.3f}", ha="center", va="bottom", fontsize=8.0)

    # Gain annotations on Dual_AUROC
    d0 = float(comp_df.iloc[0]["dual_auroc"])
    d1 = float(comp_df.iloc[1]["dual_auroc"])
    d2 = float(comp_df.iloc[2]["dual_auroc"])
    ax_right.annotate(
        f"+{d1 - d0:.3f}\n前向链独立贡献",
        xy=(1 - wr, d1 + 0.055),
        xytext=(0.45, 0.91),
        ha="center",
        fontsize=8.3,
        fontweight="bold",
        color="#1e3a8a",
        arrowprops={"arrowstyle": "->", "color": "#1e3a8a", "lw": 1.2},
    )
    ax_right.annotate(
        f"+{d2 - d1:.3f}\n位置先验独立贡献\n(总 +{d2 - d0:.3f})",
        xy=(2 - wr, d2 + 0.055),
        xytext=(1.75, 0.95),
        ha="center",
        fontsize=8.3,
        fontweight="bold",
        color="#9d174d",
        arrowprops={"arrowstyle": "->", "color": "#9d174d", "lw": 1.2},
    )

    stage_labels = ["PWM (+/-)\n双链全长", "PWM (+)\n纯前向链", "PA (+ & 位置窗)\n前向链 + 六区先验"]
    ax_right.set_xticks(xr)
    ax_right.set_xticklabels(stage_labels, fontsize=9.0)
    ax_right.set_ylim(0.45, 1.07)
    ax_right.set_ylabel("六物种 Holdout 均值", fontsize=9.5)
    ax_right.set_title("实验 3A：PA-DualCNN 链方向与位置编码三阶消融", fontsize=10.5, fontweight="bold")
    ax_right.grid(axis="y", linestyle=":", alpha=0.4)
    ax_right.spines["top"].set_visible(False)
    ax_right.spines["right"].set_visible(False)
    ax_right.legend(loc="lower right", fontsize=8.0, framealpha=0.94)

    fig.suptitle(
        "实验 3：模型结构三阶拆解（右）与四步流程同口径递进定量消融（左）",
        fontsize=12.4,
        fontweight="bold",
        y=0.985,
    )
    fig.savefig(OUT / "figures/fig9_exp3_four_step_ablation.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    manifest_df = generate_rq2_sigma_logos()
    comp_df = build_model_component_ablation_table()
    four_df = build_four_step_ablation_table()
    generate_exp3_figure(comp_df, four_df)
    print(f"RQ2 logos manifest rows: {len(manifest_df)}")
    print(f"Model component ablation rows: {len(comp_df)}")
    print(f"Four-step ablation rows: {len(four_df)}")


if __name__ == "__main__":
    main()
