"""End-to-end anti-leakage benchmark: PA-DualCNN vs 5 baselines across TJU, RegulonDB, and DBTBS."""
from __future__ import annotations

import csv
import json
import math
import re
import shutil
import subprocess
import time
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import torch
from scipy.stats import binomtest, fisher_exact
from sklearn.metrics import roc_auc_score

from ..pr01_02_embedding_v2.audit import fasta
from ..pr01_02_embedding_v2.discovery import (
    ALPHABET,
    background,
    bh,
    group_presence,
    read_meme,
    similarity,
    write_meme,
)
from .model import (
    ZONES,
    encode_dna_matrix,
    extract_pa_dualcnn_motifs,
    pwm_ic_per_col,
    run_cnn_shift_species,
    scan_pwm_batch,
    train_pa_dualcnn_binary,
    train_pa_dualcnn_multiclass,
)

ROOT = Path(__file__).resolve().parents[2]
V2 = ROOT / "data/processed/pr01_02_data_v2"
MEME_DIR = ROOT / "tmp/m3_expanded_20261009"
STREME_DIR = ROOT / "results/motif/tju_streme_v2_20261008"
EMB_RUNS = ROOT / "experiments/pr01_02_embedding_v2/runs"
BSUB_CNN_DIR = ROOT / "experiments/pr01_02_embedding_v2/cnn_real_pilot_20261027/artifacts"
REF_DIR = ROOT / "tmp/reference_library_v1_20261008"
MEME_BIN = ROOT / "tmp/meme-suite-5.5.9/bin"
OUT = ROOT / "results/motif/pa_dualcnn_benchmark"

SPECIES = [
    "tjupan_bacillus_subtilis",
    "tjupan_baumannii",
    "tjupan_bradyrhizobium",
    "tjupan_diphtheria",
    "tjupan_escherichia_coli",
    "tjupan_staphylococcus",
]
SPECIES_SHORT = {
    "tjupan_bacillus_subtilis": "B. subtilis",
    "tjupan_baumannii": "A. baumannii",
    "tjupan_bradyrhizobium": "B. japonicum",
    "tjupan_diphtheria": "C. diphtheriae",
    "tjupan_escherichia_coli": "E. coli",
    "tjupan_staphylococcus": "S. aureus",
}
SEEDS = [20261005, 20261006]

plt.rcParams["font.sans-serif"] = ["Arial Unicode MS", "Heiti SC", "PingFang SC", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False


def read_meme_unique(path: Path) -> Dict[str, np.ndarray]:
    """Parse MEME/STREME PWM files safely without colliding identical consensus strings."""
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    motifs: Dict[str, np.ndarray] = {}
    name = None
    for i, line in enumerate(lines):
        if line.startswith("MOTIF "):
            parts = line.split()
            if len(parts) >= 3 and (parts[2].startswith("MEME-") or parts[2].startswith("STREME-")):
                name = f"{parts[2]}_{parts[1]}"
            else:
                name = parts[1]
            if name in motifs:
                name = f"{name}_{i}"
        elif "letter-probability matrix:" in line and name is not None:
            m = re.search(r"w=\s*(\d+)", line)
            if not m:
                continue
            width = int(m.group(1))
            rows = []
            for row in lines[i + 1 : i + width + 1]:
                vals = [float(v) for v in row.split()[:4]]
                if len(vals) == 4:
                    rows.append(vals)
            if len(rows) == width:
                mat = np.array(rows, dtype=np.float64)
                mat = np.maximum(mat, 1e-12)
                mat = mat / mat.sum(axis=1, keepdims=True)
                motifs[name] = mat
            name = None
    return motifs


def pwm_consensus(pwm: np.ndarray) -> str:
    iupac = {
        frozenset("A"): "A", frozenset("C"): "C", frozenset("G"): "G", frozenset("T"): "T",
        frozenset("AG"): "R", frozenset("CT"): "Y", frozenset("CG"): "S", frozenset("AT"): "W",
        frozenset("GT"): "K", frozenset("AC"): "M", frozenset("CGT"): "B", frozenset("AGT"): "D",
        frozenset("ACT"): "H", frozenset("ACG"): "V", frozenset("ACGT"): "N",
    }
    chars = []
    for row in pwm:
        top = float(row.max())
        if top >= 0.45:
            chars.append(ALPHABET[int(np.argmax(row))])
        else:
            sel = frozenset(ALPHABET[j] for j, v in enumerate(row) if v >= 0.22)
            chars.append(iupac.get(sel, "N"))
    return "".join(chars)


def load_tju_split(species: str, split: str) -> Tuple[pd.DataFrame, pd.DataFrame, List[str], set]:
    folder = V2 / species / "main"
    master = pd.read_csv(folder / "sequence_master.tsv", sep="\t")
    pos = master[(master.split == split) & (master.label == 1)].sort_values("sequence_id").reset_index(drop=True)
    neg = master[(master.split == split) & (master.label == 0)].sort_values("sequence_id").reset_index(drop=True)
    mixed = set(pos.leakage_group) & set(neg.leakage_group)
    recs = dict(fasta(folder / f"{split}.dinucleotide_null.fasta"))
    shuf = []
    for sid in pos.sequence_id:
        seq = recs.get(f"{sid}__dinucleotide_null") or recs.get(sid)
        if seq is None:
            raise KeyError(f"Missing dinucleotide_null for {species}/{split}/{sid}")
        shuf.append(seq)
    return pos, neg, shuf, mixed


def compute_group_rates(
    pos_df: pd.DataFrame,
    neg_df: pd.DataFrame,
    pos_hit: np.ndarray,
    neg_hit: np.ndarray,
    shuf_hit: np.ndarray,
    mixed: set,
) -> dict:
    pg_nat = group_presence(pos_df, pos_hit).drop(index=list(mixed), errors="ignore")
    ng_nat = group_presence(neg_df, neg_hit).drop(index=list(mixed), errors="ignore")
    pg_pair = group_presence(pos_df, pos_hit)
    sg_pair = group_presence(pos_df, shuf_hit)
    pos_rate = float(pg_nat.mean())
    nat_rate = float(ng_nat.mean())
    shuf_rate = float(sg_pair.mean())
    pair_pos_rate = float(pg_pair.mean())
    return {
        "pos_groups": len(pg_nat),
        "nat_groups": len(ng_nat),
        "pos_hits": int(pg_nat.sum()),
        "nat_hits": int(ng_nat.sum()),
        "pos_rate": pos_rate,
        "nat_rate": nat_rate,
        "pos_minus_nat": pos_rate - nat_rate,
        "paired_groups": len(pg_pair),
        "pair_pos_hits": int(pg_pair.sum()),
        "shuf_hits": int(sg_pair.sum()),
        "pair_pos_rate": pair_pos_rate,
        "shuf_rate": shuf_rate,
        "pos_minus_shuf": pair_pos_rate - shuf_rate,
        "b_pos_only": int((pg_pair & ~sg_pair).sum()),
        "c_shuf_only": int((sg_pair & ~pg_pair).sum()),
    }


def compute_group_auroc(
    pos_df: pd.DataFrame,
    neg_df: pd.DataFrame,
    pos_scores: np.ndarray,
    neg_scores: np.ndarray,
    shuf_scores: np.ndarray,
    mixed: set,
) -> Tuple[float, float]:
    pg_nat = pd.DataFrame({"group": pos_df.leakage_group.tolist(), "s": pos_scores}).groupby("group").s.max().drop(index=list(mixed), errors="ignore")
    ng_nat = pd.DataFrame({"group": neg_df.leakage_group.tolist(), "s": neg_scores}).groupby("group").s.max().drop(index=list(mixed), errors="ignore")
    y_nat = np.concatenate([np.ones(len(pg_nat)), np.zeros(len(ng_nat))])
    s_nat = np.concatenate([pg_nat.to_numpy(), ng_nat.to_numpy()])
    auc_nat = float(roc_auc_score(y_nat, s_nat)) if len(np.unique(s_nat)) > 1 else 0.5

    pg_pair = pd.DataFrame({"group": pos_df.leakage_group.tolist(), "s": pos_scores}).groupby("group").s.max()
    sg_pair = pd.DataFrame({"group": pos_df.leakage_group.tolist(), "s": shuf_scores}).groupby("group").s.max()
    y_shuf = np.concatenate([np.ones(len(pg_pair)), np.zeros(len(sg_pair))])
    s_shuf = np.concatenate([pg_pair.to_numpy(), sg_pair.to_numpy()])
    auc_shuf = float(roc_auc_score(y_shuf, s_shuf)) if len(np.unique(s_shuf)) > 1 else 0.5
    return auc_nat, auc_shuf


def rank_and_calibrate_on_discovery(
    motifs: Dict[str, np.ndarray],
    disc_pos: pd.DataFrame,
    disc_nat: pd.DataFrame,
    disc_shuf: Sequence[str],
    disc_mixed: set,
    bg: np.ndarray,
    double_strand: bool,
    priors: Dict[str, dict] | None = None,
    q_thresh: float = 0.90,
) -> List[dict]:
    """Rank motifs strictly on Discovery and freeze thresholds + normalization stats."""
    enc_p = encode_dna_matrix(disc_pos.sequence.tolist())
    enc_n = encode_dna_matrix(disc_nat.sequence.tolist())
    enc_s = encode_dna_matrix(disc_shuf)
    ranked = []
    for name, pwm in motifs.items():
        bounds = None
        if priors is not None and name in priors:
            bounds = (priors[name]["pos_min"] + 60, priors[name]["pos_max"] + 60)
        sp, _, _ = scan_pwm_batch(enc_p, pwm, bg, double_strand=double_strand, start_bounds=bounds)
        sn, _, _ = scan_pwm_batch(enc_n, pwm, bg, double_strand=double_strand, start_bounds=bounds)
        ss, _, _ = scan_pwm_batch(enc_s, pwm, bg, double_strand=double_strand, start_bounds=bounds)

        thr_nat_q90 = float(np.quantile(sn, q_thresh, method="higher"))
        thr_shuf_q95 = float(np.quantile(ss, 0.95, method="higher"))
        mu_nat = float(np.mean(sn))
        sd_nat = float(max(np.std(sn), 1e-6))

        stats = compute_group_rates(
            disc_pos, disc_nat, sp > thr_nat_q90, sn > thr_nat_q90, ss > thr_nat_q90, disc_mixed
        )
        dual_margin = 0.5 * stats["pos_minus_nat"] + 0.5 * stats["pos_minus_shuf"]
        ic = float(np.sum(pwm * np.log2(np.maximum(pwm, 1e-12) / bg)))
        ranked.append(
            {
                "candidate": name,
                "width": len(pwm),
                "consensus": pwm_consensus(pwm),
                "dual_margin": dual_margin,
                "nat_margin": stats["pos_minus_nat"],
                "shuf_margin": stats["pos_minus_shuf"],
                "ic": ic,
                "thr_nat_q90": thr_nat_q90,
                "thr_shuf_q95": thr_shuf_q95,
                "mu_nat": mu_nat,
                "sd_nat": sd_nat,
                "bounds": bounds,
            }
        )
    ranked.sort(key=lambda r: (-r["dual_margin"], -r["ic"], r["candidate"]))
    return ranked


def dedup_ranked_motifs(ranked: List[dict], motifs: Dict[str, np.ndarray], cosine_gate: float = 0.85) -> List[dict]:
    kept = []
    for item in ranked:
        pwm = motifs[item["candidate"]]
        dup = False
        for prev in kept:
            p2 = motifs[prev["candidate"]]
            ov = min(6, len(pwm), len(p2))
            if similarity(pwm, p2, minimum_overlap=ov)[0] >= cosine_gate:
                dup = True
                break
        if not dup:
            kept.append(item)
    return kept


def evaluate_method_on_split(
    species: str,
    method: str,
    seed: str,
    split: str,
    motifs: Dict[str, np.ndarray],
    ranked: List[dict],
    pos_df: pd.DataFrame,
    neg_df: pd.DataFrame,
    shuf_seqs: Sequence[str],
    mixed: set,
    bg: np.ndarray,
    double_strand: bool,
) -> Tuple[dict, List[dict]]:
    """Evaluate TOP5 and non-redundant per-motif significance strictly on evaluation split."""
    enc_p = encode_dna_matrix(pos_df.sequence.tolist())
    enc_n = encode_dna_matrix(neg_df.sequence.tolist())
    enc_s = encode_dna_matrix(shuf_seqs)

    # Deduplicated non-redundant Discovery ranking for BH testing & TOP5 selection
    deduped = dedup_ranked_motifs(ranked, motifs, cosine_gate=0.85)
    top5 = deduped[:5] if len(deduped) >= 5 else ranked[:5]

    # Per-motif scanning on split
    scan_cache = {}
    motif_rows = []
    for item in deduped:
        name = item["candidate"]
        pwm = motifs[name]
        bounds = item["bounds"]
        sp, start_p, _ = scan_pwm_batch(enc_p, pwm, bg, double_strand=double_strand, start_bounds=bounds)
        sn, _, _ = scan_pwm_batch(enc_n, pwm, bg, double_strand=double_strand, start_bounds=bounds)
        ss, _, _ = scan_pwm_batch(enc_s, pwm, bg, double_strand=double_strand, start_bounds=bounds)
        scan_cache[name] = (sp, start_p, sn, ss, item)

        thr = item["thr_nat_q90"]
        rates = compute_group_rates(pos_df, neg_df, sp > thr, sn > thr, ss > thr, mixed)
        _, p_nat = fisher_exact(
            [[rates["pos_hits"], rates["pos_groups"] - rates["pos_hits"]],
             [rates["nat_hits"], rates["nat_groups"] - rates["nat_hits"]]],
            alternative="greater",
        )
        n_disc = rates["b_pos_only"] + rates["c_shuf_only"]
        p_shuf = float(binomtest(rates["b_pos_only"], n_disc, p=0.5, alternative="greater").pvalue) if n_disc > 0 else 1.0
        hit_mask = sp > thr
        if hit_mask.any():
            centers = start_p[hit_mask] + (len(pwm) - 1) / 2.0 - 60.0
            tss_med = float(np.median(centers))
            core_frac = float(np.mean((-45.0 <= centers) & (centers <= -1.0)))
        else:
            tss_med = float("nan")
            core_frac = 0.0
        motif_rows.append(
            {
                "species": species,
                "method": method,
                "seed": seed,
                "split": split,
                "candidate": name,
                "consensus": item["consensus"],
                "width": item["width"],
                "disc_dual_margin": item["dual_margin"],
                "pos_rate": rates["pos_rate"],
                "nat_rate": rates["nat_rate"],
                "pos_minus_nat": rates["pos_minus_nat"],
                "shuf_rate": rates["shuf_rate"],
                "pos_minus_shuf": rates["pos_minus_shuf"],
                "p_nat": float(p_nat),
                "p_shuf": float(p_shuf),
                "tss_peak_median": tss_med,
                "core_zone_frac": core_frac,
            }
        )

    if motif_rows:
        q_nat = bh([r["p_nat"] for r in motif_rows])
        q_shuf = bh([r["p_shuf"] for r in motif_rows])
        for r, qn, qs in zip(motif_rows, q_nat, q_shuf):
            r["q_nat"] = float(qn)
            r["q_shuf"] = float(qs)
            r["dual_verified"] = bool(qn <= 0.05 and qs <= 0.05)

    # Also ensure any top5 items not in deduped (only if len(deduped)<5) are scanned
    for item in top5:
        name = item["candidate"]
        if name not in scan_cache:
            pwm = motifs[name]
            bounds = item["bounds"]
            sp, start_p, _ = scan_pwm_batch(enc_p, pwm, bg, double_strand=double_strand, start_bounds=bounds)
            sn, _, _ = scan_pwm_batch(enc_n, pwm, bg, double_strand=double_strand, start_bounds=bounds)
            ss, _, _ = scan_pwm_batch(enc_s, pwm, bg, double_strand=double_strand, start_bounds=bounds)
            scan_cache[name] = (sp, start_p, sn, ss, item)

    # TOP5 aggregated family metrics
    hit_p = np.zeros(len(pos_df), dtype=bool)
    hit_n = np.zeros(len(neg_df), dtype=bool)
    hit_s = np.zeros(len(pos_df), dtype=bool)
    z_p = np.full(len(pos_df), -1e9)
    z_n = np.full(len(neg_df), -1e9)
    z_s = np.full(len(pos_df), -1e9)
    best_center_p = np.zeros(len(pos_df), dtype=float)

    for item in top5:
        sp, start_p, sn, ss, meta = scan_cache[item["candidate"]]
        thr = meta["thr_nat_q90"]
        hit_p |= sp > thr
        hit_n |= sn > thr
        hit_s |= ss > thr

        zp_i = (sp - meta["mu_nat"]) / meta["sd_nat"]
        zn_i = (sn - meta["mu_nat"]) / meta["sd_nat"]
        zs_i = (ss - meta["mu_nat"]) / meta["sd_nat"]
        better = zp_i > z_p
        best_center_p = np.where(better, start_p + (meta["width"] - 1) / 2.0 - 60.0, best_center_p)
        z_p = np.maximum(z_p, zp_i)
        z_n = np.maximum(z_n, zn_i)
        z_s = np.maximum(z_s, zs_i)

    fam_rates = compute_group_rates(pos_df, neg_df, hit_p, hit_n, hit_s, mixed)
    auc_nat, auc_shuf = compute_group_auroc(pos_df, neg_df, z_p, z_n, z_s, mixed)

    # Core zone fraction on hit positive groups (one best peak per positive leakage_group)
    pos_peak_df = pd.DataFrame(
        {"group": pos_df.leakage_group.tolist(), "hit": hit_p, "z": z_p, "center": best_center_p}
    )
    pos_peak_hit = pos_peak_df[pos_peak_df.hit].sort_values("z", ascending=False).drop_duplicates("group")
    core_frac_hit = float(
        np.mean((-45.0 <= pos_peak_hit.center.to_numpy()) & (pos_peak_hit.center.to_numpy() <= -1.0))
    ) if len(pos_peak_hit) else 0.0
    pos_peak_all = pos_peak_df.sort_values("z", ascending=False).drop_duplicates("group")
    core_frac_all = float(
        np.mean((-45.0 <= pos_peak_all.center.to_numpy()) & (pos_peak_all.center.to_numpy() <= -1.0))
    )

    verified_cnt = sum(1 for r in motif_rows if r["dual_verified"])
    summary_row = {
        "species": species,
        "species_short": SPECIES_SHORT[species],
        "method": method,
        "seed": seed,
        "split": split,
        "top_k": len(top5),
        "nonredundant_total": len(deduped),
        "pos_rate": fam_rates["pos_rate"],
        "nat_rate": fam_rates["nat_rate"],
        "pos_minus_nat": fam_rates["pos_minus_nat"],
        "shuf_rate": fam_rates["shuf_rate"],
        "pos_minus_shuf": fam_rates["pos_minus_shuf"],
        "auroc_nat": auc_nat,
        "auroc_shuf": auc_shuf,
        "dual_auroc": 0.5 * (auc_nat + auc_shuf),
        "core_zone_frac_hits": core_frac_hit,
        "core_zone_frac_all": core_frac_all,
        "verified_motifs": verified_cnt,
    }
    return summary_row, motif_rows


def load_reference_projections() -> Tuple[pd.DataFrame, Dict[str, pd.DataFrame], Dict[str, dict]]:
    """Project all 462 curated reference sites onto RegulonDB and DBTBS 81-bp sequences."""
    refsites = list(csv.DictReader((REF_DIR / "reference_sites.tsv").open(encoding="utf-8"), delimiter="\t"))
    regapi = json.loads((REF_DIR / "regulondb_promoters.json").read_text(encoding="utf-8"))
    apiid = {r["_id"]: r for r in regapi}

    masters = {}
    refmap = {}
    for source, sub in [("RegulonDB", "regulondb_ecoli"), ("DBTBS", "dbtbs_bsub")]:
        base = V2 / sub / "core"
        for row in csv.DictReader((base / "sequence_master.tsv").open(encoding="utf-8"), delimiter="\t"):
            masters[row["sequence_id"]] = row
        for m in csv.DictReader((base / "source_record_mapping.tsv").open(encoding="utf-8"), delimiter="\t"):
            k = re.sub(r"#\d+$", "", m["record_id"]) if source == "RegulonDB" else m["record_id"]
            refmap[(source, k)] = m

    projected = []
    for r in refsites:
        source = r["source"]
        key = (source, r["promoter"] if source == "RegulonDB" else r["record_id"])
        m = refmap[key]
        master = masters[m["sequence_id"]]
        tss = int(m["tss"])
        left, right = int(r["left"]), int(r["right"])
        assert m["assembly"] == r["assembly"] == master["assembly"]
        if source == "RegulonDB":
            at = apiid[r["record_id"]]["transcriptionStartSite"]
            assert at["leftEndPosition"] == at["rightEndPosition"] and int(at["leftEndPosition"]) == tss
        strand = m["strand"]
        if strand == "+":
            start, stop = left - tss + 61, right - tss + 61
        else:
            start, stop = tss - right + 61, tss - left + 61
        assert 1 <= start <= stop <= 81
        assert master["sequence"][start - 1 : stop] == r["sequence"].upper()
        projected.append(
            {
                "source": source,
                "species": "tjupan_escherichia_coli" if source == "RegulonDB" else "tjupan_bacillus_subtilis",
                "sequence_id": m["sequence_id"],
                "split": master["split"],
                "element_type": r["element_type"],
                "start1": start,
                "stop1": stop,
                "seq": master["sequence"],
            }
        )
    proj_df = pd.DataFrame(projected)
    assert len(proj_df) == 462, f"Expected 462 projected sites, got {len(proj_df)}"
    return proj_df, masters


def run_tomtom(query_meme: Path, target_meme: Path, out_dir: Path) -> pd.DataFrame:
    out_dir.mkdir(parents=True, exist_ok=True)
    tsv_path = out_dir / "tomtom.tsv"
    cmd = [
        str(MEME_BIN / "tomtom"),
        "-no-ssc",
        "-text",
        "-verbosity",
        "1",
        "-min-overlap",
        "5",
        "-dist",
        "pearson",
        "-evalue",
        "-thresh",
        "1.0",
        str(query_meme),
        str(target_meme),
    ]
    res = subprocess.run(cmd, check=True, capture_output=True, text=True)
    tsv_path.write_text(res.stdout, encoding="utf-8")
    lines = [ln for ln in res.stdout.splitlines() if ln and not ln.startswith("#")]
    if len(lines) <= 1:
        return pd.DataFrame()
    return pd.read_csv(tsv_path, sep="\t", comment="#")


def evaluate_rq1_known_elements(
    method_pools: dict,
    method_rankings: dict,
    tju_data: dict,
    proj_df: pd.DataFrame,
    masters: dict,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Evaluate RQ1 Tomtom matching & 462-site known-element coordinate recovery."""
    ref_meme_path = REF_DIR / "reference_library_v1.meme"
    ref_pwms = read_meme_unique(ref_meme_path)

    rows = []
    tomtom_rows = []
    for species, source_label in [
        ("tjupan_escherichia_coli", "RegulonDB"),
        ("tjupan_bacillus_subtilis", "DBTBS"),
    ]:
        disc_pos, disc_nat, disc_shuf, _ = tju_data[species]["discovery"]
        bg = background(disc_nat.sequence.tolist())

        sub_proj = proj_df[proj_df.species == species].copy()
        ann_seqs = (
            sub_proj[["sequence_id", "seq", "split"]]
            .drop_duplicates("sequence_id")
            .sort_values("sequence_id")
            .reset_index(drop=True)
        )
        enc_ann = encode_dna_matrix(ann_seqs.seq.tolist())
        sid_to_idx = {sid: idx for idx, sid in enumerate(ann_seqs.sequence_id)}

        sites_by_type = defaultdict(lambda: defaultdict(list))
        for r in sub_proj.itertuples():
            sites_by_type[r.element_type][r.sequence_id].append((r.start1, r.stop1))

        target_ref_prefix = "ecoli_Sigma70" if source_label == "RegulonDB" else "bsub_SigA"
        applicable_refs = {k: v for k, v in ref_pwms.items() if k.startswith(target_ref_prefix)}

        for (sp, method, seed), (motifs, double_strand, _) in method_pools.items():
            if sp != species or seed not in ("existing", "20261005"):
                continue
            ranked = method_rankings[(sp, method, seed)]
            deduped = dedup_ranked_motifs(ranked, motifs, cosine_gate=0.85)
            top5 = deduped[:5] if len(deduped) >= 5 else ranked[:5]

            # Save temporary TOP5 meme for Tomtom
            safe_m = re.sub(r"[^A-Za-z0-9_]+", "_", method).strip("_")
            top5_meme = OUT / "tomtom_tmp" / f"{species}__{safe_m}.meme"
            top5_meme.parent.mkdir(parents=True, exist_ok=True)
            write_meme(top5_meme, {item["candidate"]: motifs[item["candidate"]] for item in top5}, bg)
            tt_df = run_tomtom(top5_meme, ref_meme_path, OUT / "tomtom_tmp" / f"{species}__{safe_m}_out")

            best_tt_q = 1.0
            best_tt_p = 1.0
            best_tt_target = "none"
            best_cos = 0.0
            if len(tt_df):
                sub_tt = tt_df[tt_df["Target_ID"].astype(str).str.startswith(target_ref_prefix)]
                if len(sub_tt):
                    b_row = sub_tt.sort_values("p-value").iloc[0]
                    best_tt_p = float(b_row["p-value"])
                    best_tt_q = float(b_row["q-value"])
                    best_tt_target = str(b_row["Target_ID"])
            for item in top5:
                pwm = motifs[item["candidate"]]
                for rname, rpwm in applicable_refs.items():
                    cs, _, _ = similarity(pwm, rpwm, minimum_overlap=min(5, len(pwm), len(rpwm)))
                    if cs > best_cos:
                        best_cos = cs
                    tomtom_rows.append(
                        {
                            "species": species,
                            "method": method,
                            "candidate": item["candidate"],
                            "consensus": item["consensus"],
                            "reference": rname,
                            "cosine": cs,
                        }
                    )

            # Coordinate recovery on annotated sequences using Discovery paired-shuffle q95 threshold (5% FPR)
            for budget_name, cand_list in [("TOP5", top5), ("ALL", deduped)]:
                for scope_name, allowed_splits in [("all_462", {"discovery", "development", "holdout"}), ("non_disc", {"development", "holdout"})]:
                    scope_sids = {r.sequence_id for r in ann_seqs.itertuples() if r.split in allowed_splits}
                    pred_intervals_by_seq = defaultdict(list)
                    pred_centers = []
                    for item in cand_list:
                        pwm = motifs[item["candidate"]]
                        thr = item["thr_shuf_q95"]
                        scores, starts, _ = scan_pwm_batch(
                            enc_ann, pwm, bg, double_strand=double_strand, start_bounds=item["bounds"]
                        )
                        for idx, (sc, st) in enumerate(zip(scores, starts)):
                            sid = ann_seqs.sequence_id.iloc[idx]
                            if sid not in scope_sids:
                                continue
                            if sc > thr:
                                s1, e1 = int(st) + 1, int(st) + len(pwm)
                                pred_intervals_by_seq[sid].append((s1, e1))
                                pred_centers.append((s1 + e1) / 2.0 - 61.0)

                    def eval_box(box_type: str) -> Tuple[int, int]:
                        tot, hit = 0, 0
                        for sid, boxes in sites_by_type[box_type].items():
                            if sid not in scope_sids:
                                continue
                            preds = pred_intervals_by_seq.get(sid, [])
                            for b_s, b_e in boxes:
                                tot += 1
                                if any(min(pe, b_e) - max(ps, b_s) + 1 >= 3 for ps, pe in preds):
                                    hit += 1
                        return hit, tot

                    h10, t10 = eval_box("minus10")
                    h35, t35 = eval_box("minus35")
                    rec10 = h10 / t10 if t10 else 0.0
                    rec35 = h35 / t35 if t35 else 0.0
                    core_rec = (h10 + h35) / (t10 + t35) if (t10 + t35) else 0.0

                    total_preds = 0
                    tp_preds = 0
                    in_core_win = 0
                    for sid, preds in pred_intervals_by_seq.items():
                        all_boxes = sites_by_type["minus10"].get(sid, []) + sites_by_type["minus35"].get(sid, [])
                        for ps, pe in preds:
                            total_preds += 1
                            ctr = (ps + pe) / 2.0 - 61.0
                            if -45.0 <= ctr <= -1.0:
                                in_core_win += 1
                            if any(min(pe, b_e) - max(ps, b_s) + 1 >= 3 for b_s, b_e in all_boxes):
                                tp_preds += 1
                    prec = tp_preds / total_preds if total_preds else 0.0
                    f1 = 2 * prec * core_rec / (prec + core_rec) if (prec + core_rec) else 0.0
                    rows.append(
                        {
                            "species": species,
                            "source_ref": source_label,
                            "budget": budget_name,
                            "n_motifs_evaluated": len(cand_list),
                            "scope": scope_name,
                            "method": method,
                            "n_sites_minus10": t10,
                            "hit_minus10": h10,
                            "recall_minus10": rec10,
                            "n_sites_minus35": t35,
                            "hit_minus35": h35,
                            "recall_minus35": rec35,
                            "core_recall": core_rec,
                            "total_predictions": total_preds,
                            "tp_predictions": tp_preds,
                            "precision": prec,
                            "in_core_window_rate": in_core_win / total_preds if total_preds else 0.0,
                            "coord_f1": f1,
                            "peak_tss_median": float(np.median(pred_centers)) if pred_centers else float("nan"),
                            "best_tomtom_target": best_tt_target,
                            "best_tomtom_p": best_tt_p,
                            "best_tomtom_q": best_tt_q,
                            "best_ref_cosine": best_cos,
                        }
                    )
    shutil.rmtree(OUT / "tomtom_tmp", ignore_errors=True)
    return pd.DataFrame(rows), pd.DataFrame(tomtom_rows)


def run_rq2_sigma_experiment() -> Tuple[pd.DataFrame, pd.DataFrame]:
    """RQ2: Multi-class PA-DualCNN & differential STREME across RegulonDB and DBTBS sigma groups."""
    configs = [
        ("regulondb_ecoli", ["Sigma70", "Sigma38", "Sigma32", "Sigma24", "Sigma54"]),
        ("dbtbs_bsub", ["SigA", "SigB", "SigE", "SigG", "SigK"]),
    ]
    all_rows = []
    spacer_rows = []

    for source, sigmas in configs:
        base = V2 / source / "core/sigma"
        disc_dfs = {}
        hold_dfs = {}
        disc_shufs_by_sig = {}
        disc_shufs = []
        master = pd.read_csv(V2 / source / "core/sequence_master.tsv", sep="\t").set_index("sequence_id")
        for sig in sigmas:
            d_pos = dict(fasta(base / sig / "discovery.positive.fasta"))
            d_shf = dict(fasta(base / sig / "discovery.dinucleotide_null.fasta"))
            h_pos = dict(fasta(base / sig / "holdout.positive.fasta"))
            disc_dfs[sig] = pd.DataFrame(
                [
                    {"sequence_id": sid, "sequence": seq, "leakage_group": master.loc[sid, "leakage_group"]}
                    for sid, seq in sorted(d_pos.items())
                ]
            )
            hold_dfs[sig] = pd.DataFrame(
                [
                    {"sequence_id": sid, "sequence": seq, "leakage_group": master.loc[sid, "leakage_group"]}
                    for sid, seq in sorted(h_pos.items())
                ]
            )
            sig_shufs = [
                d_shf.get(f"{sid}__dinucleotide_null") or d_shf[sid]
                for sid in disc_dfs[sig].sequence_id
            ]
            disc_shufs_by_sig[sig] = sig_shufs
            disc_shufs.extend(sig_shufs)

        # 1. Differential STREME baseline (one vs rest sigmas on Discovery)
        streme_out_root = OUT / "sigma_streme" / source
        streme_out_root.mkdir(parents=True, exist_ok=True)
        for sig in sigmas:
            other_fa = streme_out_root / f"{sig}_other_disc.fasta"
            other_seqs = []
            for osig in sigmas:
                if osig != sig:
                    for r in disc_dfs[osig].itertuples():
                        other_seqs.append(f">{r.sequence_id}\n{r.sequence}")
            other_fa.write_text("\n".join(other_seqs) + "\n", encoding="utf-8")
            run_dir = streme_out_root / sig
            if not (run_dir / "streme.txt").exists():
                subprocess.run(
                    [
                        str(MEME_BIN / "streme"),
                        "--dna",
                        "--minw",
                        "6",
                        "--maxw",
                        "12",
                        "--nmotifs",
                        "5",
                        "--seed",
                        "20261005",
                        "--p",
                        str(base / sig / "discovery.positive.fasta"),
                        "--n",
                        str(other_fa),
                        "--oc",
                        str(run_dir),
                    ],
                    check=True,
                    stdout=subprocess.DEVNULL,
                    stderr=subprocess.DEVNULL,
                )

        # 2. Dedicated one-vs-rest PA-DualCNN trained strictly on Discovery per sigma factor
        bg_all = background([s for seqs in disc_dfs.values() for s in seqs.sequence.tolist()])
        hold_all_seqs = {sig: encode_dna_matrix(hold_dfs[sig].sequence.tolist()) for sig in sigmas}
        pa_sig_root = OUT / "sigma_pa_dualcnn" / source

        for sig in sigmas:
            target_disc = disc_dfs[sig]
            other_disc_df = pd.concat([disc_dfs[s] for s in sigmas if s != sig], ignore_index=True)
            other_hold_df = pd.concat([hold_dfs[s] for s in sigmas if s != sig], ignore_index=True)

            sig_dir = pa_sig_root / sig
            sig_meme = sig_dir / "motifs.meme"
            sig_priors_p = sig_dir / "position_priors.json"
            if sig_meme.exists() and sig_priors_p.exists():
                pa_motifs = read_meme_unique(sig_meme)
                pa_priors = json.loads(sig_priors_p.read_text(encoding="utf-8"))
            else:
                sig_dir.mkdir(parents=True, exist_ok=True)
                model, _ = train_pa_dualcnn_binary(
                    target_disc.sequence.tolist(),
                    other_disc_df.sequence.tolist(),
                    disc_shufs_by_sig[sig],
                    seed=20261005,
                    epochs=50,
                    kernels=(6, 8),
                )
                min_sup = max(5, min(20, int(0.25 * len(target_disc))))
                pa_motifs, pa_priors, _ = extract_pa_dualcnn_motifs(
                    model,
                    target_disc,
                    other_disc_df,
                    disc_shufs_by_sig[sig],
                    class_index=0,
                    min_support=min_sup,
                    act_quantile=0.90,
                    ic_threshold=0.20,
                    dedup_cosine=0.88,
                )
                write_meme(sig_meme, pa_motifs, bg_all)
                sig_priors_p.write_text(json.dumps(pa_priors, indent=2, ensure_ascii=False), encoding="utf-8")
                torch.save(model.state_dict(), sig_dir / "model.pt")

            # STREME differential extraction
            st_motifs = read_meme_unique(streme_out_root / sig / "streme.txt")

            for method_name, motifs, priors, is_pa in [
                ("STREME_Diff", st_motifs, None, False),
                ("PA-DualCNN", pa_motifs, pa_priors, True),
            ]:
                if not motifs:
                    all_rows.append(
                        {
                            "source": source,
                            "sigma": sig,
                            "method": method_name,
                            "rank": 1,
                            "motif_id": "none",
                            "consensus": "none",
                            "width": 0,
                            "zone": "none",
                            "disc_n": len(target_disc),
                            "hold_n": len(hold_dfs[sig]),
                            "hold_target_rate": 0.0,
                            "hold_other_rate": 0.0,
                            "fold_enrichment": 1.0,
                            "fisher_p": 1.0,
                            "auroc_vs_other": 0.5,
                            "tss_peak_median": float("nan"),
                            "tss_peak_iqr": float("nan"),
                        }
                    )
                    continue

                # Rank motifs strictly on Discovery (target vs other_sigmas)
                enc_td = encode_dna_matrix(target_disc.sequence.tolist())
                enc_od = encode_dna_matrix(other_disc_df.sequence.tolist())
                cand_scored = []
                for mname, pwm in motifs.items():
                    bounds = (priors[mname]["pos_min"] + 60, priors[mname]["pos_max"] + 60) if is_pa else None
                    st_d, _, _ = scan_pwm_batch(enc_td, pwm, bg_all, double_strand=False, start_bounds=bounds)
                    so_d, _, _ = scan_pwm_batch(enc_od, pwm, bg_all, double_strand=False, start_bounds=bounds)
                    thr = float(np.quantile(so_d, 0.90, method="higher"))
                    tr = float((st_d > thr).mean())
                    orr = float((so_d > thr).mean())
                    ic = float(np.sum(pwm * np.log2(np.maximum(pwm, 1e-12) / bg_all)))
                    cand_scored.append((tr - orr, ic, mname, pwm, thr, bounds))
                cand_scored.sort(key=lambda x: (-x[0], -x[1], x[2]))

                # Evaluate top-2 motifs per sigma on independent Holdout
                enc_th = hold_all_seqs[sig]
                enc_oh = encode_dna_matrix(other_hold_df.sequence.tolist())
                for rank_i, (_, _, mname, pwm, thr, bounds) in enumerate(cand_scored[:2], 1):
                    st_h, start_th, _ = scan_pwm_batch(enc_th, pwm, bg_all, double_strand=False, start_bounds=bounds)
                    so_h, _, _ = scan_pwm_batch(enc_oh, pwm, bg_all, double_strand=False, start_bounds=bounds)

                    pg = group_presence(hold_dfs[sig], st_h > thr)
                    og = group_presence(other_hold_df, so_h > thr)
                    ht = int(pg.sum())
                    nt = len(pg)
                    ho = int(og.sum())
                    no = len(og)
                    tr_h = ht / nt if nt else 0.0
                    or_h = ho / no if no else 0.0
                    _, p_val = fisher_exact([[ht, nt - ht], [ho, no - ho]], alternative="greater")
                    auc = float(roc_auc_score(np.concatenate([np.ones(len(st_h)), np.zeros(len(so_h))]), np.concatenate([st_h, so_h])))
                    hit_mask = st_h > thr
                    if hit_mask.any():
                        ctrs = start_th[hit_mask] + (len(pwm) - 1) / 2.0 - 60.0
                        med = float(np.median(ctrs))
                        iqr = float(np.percentile(ctrs, 75) - np.percentile(ctrs, 25))
                    else:
                        med, iqr = float("nan"), float("nan")

                    all_rows.append(
                        {
                            "source": source,
                            "sigma": sig,
                            "method": method_name,
                            "rank": rank_i,
                            "motif_id": mname,
                            "consensus": pwm_consensus(pwm),
                            "width": len(pwm),
                            "zone": priors[mname]["primary_zone"] if is_pa else "full",
                            "disc_n": len(target_disc),
                            "hold_n": nt,
                            "hold_target_hits": ht,
                            "hold_target_rate": tr_h,
                            "hold_other_hits": ho,
                            "hold_other_rate": or_h,
                            "fold_enrichment": (tr_h + 1e-3) / (or_h + 1e-3),
                            "fisher_p": float(p_val),
                            "auroc_vs_other": auc,
                            "tss_peak_median": med,
                            "tss_peak_iqr": iqr,
                        }
                    )

                # Spacer analysis on Holdout between upstream-zone motif and downstream-zone motif (PA-DualCNN)
                if is_pa and len(cand_scored) >= 2:
                    up_cands = [c for c in cand_scored if priors[c[2]]["tss_median"] < -20.0]
                    dn_cands = [c for c in cand_scored if priors[c[2]]["tss_median"] >= -20.0]
                    if up_cands and dn_cands:
                        _, _, un, upwm, uthr, ub = up_cands[0]
                        _, _, dn, dpwm, dthr, db = dn_cands[0]
                        su, pos_u, _ = scan_pwm_batch(enc_th, upwm, bg_all, double_strand=False, start_bounds=ub)
                        sd, pos_d, _ = scan_pwm_batch(enc_th, dpwm, bg_all, double_strand=False, start_bounds=db)
                        both = (su > uthr) & (sd > dthr)
                        gaps = [int(pos_d[i]) - (int(pos_u[i]) + len(upwm)) for i in np.flatnonzero(both) if pos_d[i] > pos_u[i] + len(upwm)]
                        if gaps:
                            spacer_rows.append(
                                {
                                    "source": source,
                                    "sigma": sig,
                                    "upstream_motif": pwm_consensus(upwm),
                                    "downstream_motif": pwm_consensus(dpwm),
                                    "n_cooccur_holdout": len(gaps),
                                    "gap_median_bp": float(np.median(gaps)),
                                    "gap_q25": float(np.percentile(gaps, 25)),
                                    "gap_q75": float(np.percentile(gaps, 75)),
                                }
                            )

    df = pd.DataFrame(all_rows)
    if len(df):
        df["bh_q"] = bh(df["fisher_p"].to_numpy())
    return df, pd.DataFrame(spacer_rows)


def evaluate_rq3_transfer(
    method_pools: dict,
    method_rankings: dict,
    tju_data: dict,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """RQ3: (1) TJU E. coli -> RegulonDB 250 external validation; (2) 6x6 cross-species PA-DualCNN transfer."""
    ext_dir = V2 / "regulondb_ecoli/core"
    ext_pos_recs = fasta(ext_dir / "external_validation.positive.fasta")
    ext_shf_recs = dict(fasta(ext_dir / "external_validation.dinucleotide_null.fasta"))
    ext_master = pd.read_csv(ext_dir / "sequence_master.tsv", sep="\t").set_index("sequence_id")

    ext_pos_df = pd.DataFrame(
        [
            {"sequence_id": sid, "sequence": seq, "leakage_group": ext_master.loc[sid, "leakage_group"]}
            for sid, seq in ext_pos_recs
        ]
    )
    ext_shf_seqs = [ext_shf_recs[f"{sid}__dinucleotide_null"] for sid in ext_pos_df.sequence_id]

    _, ecoli_hold_nat, _, _ = tju_data["tjupan_escherichia_coli"]["holdout"]
    _, ecoli_disc_nat, _, _ = tju_data["tjupan_escherichia_coli"]["discovery"]
    bg_ecoli = background(ecoli_disc_nat.sequence.tolist())

    enc_ext_p = encode_dna_matrix(ext_pos_df.sequence.tolist())
    enc_ext_s = encode_dna_matrix(ext_shf_seqs)
    enc_hold_n = encode_dna_matrix(ecoli_hold_nat.sequence.tolist())

    ext_rows = []
    for (sp, method, seed), (motifs, double_strand, _) in method_pools.items():
        if sp != "tjupan_escherichia_coli" or seed not in ("existing", "20261005"):
            continue
        ranked = method_rankings[(sp, method, seed)]
        deduped = dedup_ranked_motifs(ranked, motifs, cosine_gate=0.85)
        top5 = deduped[:5] if len(deduped) >= 5 else ranked[:5]

        hit_p = np.zeros(len(ext_pos_df), dtype=bool)
        hit_s = np.zeros(len(ext_pos_df), dtype=bool)
        hit_n = np.zeros(len(ecoli_hold_nat), dtype=bool)
        z_p = np.full(len(ext_pos_df), -1e9)
        z_s = np.full(len(ext_pos_df), -1e9)
        z_n = np.full(len(ecoli_hold_nat), -1e9)
        best_c = np.zeros(len(ext_pos_df))

        for item in top5:
            pwm = motifs[item["candidate"]]
            bounds = item["bounds"]
            sp_sc, st_p, _ = scan_pwm_batch(enc_ext_p, pwm, bg_ecoli, double_strand=double_strand, start_bounds=bounds)
            ss_sc, _, _ = scan_pwm_batch(enc_ext_s, pwm, bg_ecoli, double_strand=double_strand, start_bounds=bounds)
            sn_sc, _, _ = scan_pwm_batch(enc_hold_n, pwm, bg_ecoli, double_strand=double_strand, start_bounds=bounds)

            thr = item["thr_nat_q90"]
            hit_p |= sp_sc > thr
            hit_s |= ss_sc > thr
            hit_n |= sn_sc > thr

            zp_i = (sp_sc - item["mu_nat"]) / item["sd_nat"]
            zs_i = (ss_sc - item["mu_nat"]) / item["sd_nat"]
            zn_i = (sn_sc - item["mu_nat"]) / item["sd_nat"]
            best_c = np.where(zp_i > z_p, st_p + (item["width"] - 1) / 2.0 - 60.0, best_c)
            z_p = np.maximum(z_p, zp_i)
            z_s = np.maximum(z_s, zs_i)
            z_n = np.maximum(z_n, zn_i)

        rates = compute_group_rates(ext_pos_df, ecoli_hold_nat, hit_p, hit_n, hit_s, set())
        auc_nat, auc_shuf = compute_group_auroc(ext_pos_df, ecoli_hold_nat, z_p, z_n, z_s, set())
        peak_df = pd.DataFrame({"group": ext_pos_df.leakage_group.tolist(), "hit": hit_p, "z": z_p, "center": best_c})
        peak_hit = peak_df[peak_df.hit].sort_values("z", ascending=False).drop_duplicates("group")
        core_frac = float(np.mean((-45.0 <= peak_hit.center.to_numpy()) & (peak_hit.center.to_numpy() <= -1.0))) if len(peak_hit) else 0.0

        ext_rows.append(
            {
                "method": method,
                "seed": seed,
                "ext_pos_groups": rates["pos_groups"],
                "ext_pos_rate": rates["pos_rate"],
                "tju_nat_rate": rates["nat_rate"],
                "ext_pos_minus_nat": rates["pos_minus_nat"],
                "ext_shuf_rate": rates["shuf_rate"],
                "ext_pos_minus_shuf": rates["pos_minus_shuf"],
                "ext_auroc_nat": auc_nat,
                "ext_auroc_shuf": auc_shuf,
                "ext_dual_auroc": 0.5 * (auc_nat + auc_shuf),
                "ext_core_zone_frac": core_frac,
            }
        )

    # 6x6 Cross-species matrix using PA-DualCNN (PA) seed 20261005
    cross_rows = []
    for src_sp in SPECIES:
        motifs, double_strand, _ = method_pools[(src_sp, "PA-DualCNN (PA)", "20261005")]
        ranked = method_rankings[(src_sp, "PA-DualCNN (PA)", "20261005")]
        deduped = dedup_ranked_motifs(ranked, motifs, cosine_gate=0.85)
        top5 = deduped[:5] if len(deduped) >= 5 else ranked[:5]
        _, disc_nat_s, _, _ = tju_data[src_sp]["discovery"]
        bg_src = background(disc_nat_s.sequence.tolist())

        for tgt_sp in SPECIES:
            pos_df, neg_df, shuf_seqs, mixed = tju_data[tgt_sp]["holdout"]
            enc_p = encode_dna_matrix(pos_df.sequence.tolist())
            enc_n = encode_dna_matrix(neg_df.sequence.tolist())
            enc_s = encode_dna_matrix(shuf_seqs)
            z_p = np.full(len(pos_df), -1e9)
            z_n = np.full(len(neg_df), -1e9)
            z_s = np.full(len(pos_df), -1e9)
            for item in top5:
                pwm = motifs[item["candidate"]]
                sp_sc, _, _ = scan_pwm_batch(enc_p, pwm, bg_src, double_strand=double_strand, start_bounds=item["bounds"])
                sn_sc, _, _ = scan_pwm_batch(enc_n, pwm, bg_src, double_strand=double_strand, start_bounds=item["bounds"])
                ss_sc, _, _ = scan_pwm_batch(enc_s, pwm, bg_src, double_strand=double_strand, start_bounds=item["bounds"])
                z_p = np.maximum(z_p, (sp_sc - item["mu_nat"]) / item["sd_nat"])
                z_n = np.maximum(z_n, (sn_sc - item["mu_nat"]) / item["sd_nat"])
                z_s = np.maximum(z_s, (ss_sc - item["mu_nat"]) / item["sd_nat"])
            auc_nat, auc_shuf = compute_group_auroc(pos_df, neg_df, z_p, z_n, z_s, mixed)
            cross_rows.append(
                {
                    "source_species": SPECIES_SHORT[src_sp],
                    "target_species": SPECIES_SHORT[tgt_sp],
                    "auroc_nat": auc_nat,
                    "auroc_shuf": auc_shuf,
                    "dual_auroc": 0.5 * (auc_nat + auc_shuf),
                }
            )
    return pd.DataFrame(ext_rows), pd.DataFrame(cross_rows)


def generate_figures(
    t1_hold: pd.DataFrame,
    method_pools: dict,
    method_rankings: dict,
    tju_data: dict,
    rq2_df: pd.DataFrame,
    rq3_ext: pd.DataFrame,
    rq3_cross: pd.DataFrame,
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

    # Fig 1: Six-species x Method Dual-Control AUROC & Pos-Shuf Net Gain (Holdout)
    agg = t1_hold.groupby(["species_short", "method"], as_index=False).mean(numeric_only=True)
    sp_labels = [SPECIES_SHORT[s] for s in SPECIES]
    x = np.arange(len(sp_labels))
    w = 0.115

    fig, axes = plt.subplots(1, 2, figsize=(14.5, 5.2), dpi=300)
    for ax, col, title, ylabel, ref_y in [
        (axes[0], "auroc_shuf", "Holdout 去组成偏置区分度 (Pos vs Paired-Shuffle AUROC)", "AUROC", 0.50),
        (axes[1], "pos_minus_shuf", "Holdout TOP5 净位置模式增益 (Pos - Paired-Shuffle 命中率)", "净命中率差", 0.0),
    ]:
        for idx, m in enumerate(methods_order):
            vals = [float(agg[(agg.species_short == sp) & (agg.method == m)][col].iloc[0]) for sp in sp_labels]
            ax.bar(x + (idx - 3) * w, vals, width=w, label=m, color=colors[m], edgecolor="white", linewidth=0.5)
        ax.axhline(ref_y, color="#424242", linestyle="--", linewidth=0.9)
        ax.set_xticks(x)
        ax.set_xticklabels(sp_labels, rotation=18, ha="right", fontsize=9.5)
        ax.set_title(title, fontsize=11, fontweight="bold", pad=10)
        ax.set_ylabel(ylabel, fontsize=10)
        ax.grid(axis="y", alpha=0.25)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
    axes[0].set_ylim(0.42, 0.90)
    axes[1].set_ylim(-0.07, 0.42)
    axes[1].legend(frameon=False, fontsize=8.5, ncol=2, loc="upper left")
    fig.tight_layout()
    fig.savefig(fig_dir / "fig1_six_species_benchmark.png", dpi=300)
    plt.close(fig)

    # Fig 2: TSS Positional Density Profiles (B. subtilis & E. coli Holdout Positives)
    fig, axes = plt.subplots(1, 2, figsize=(13.0, 4.8), dpi=300)
    bins = np.arange(-60, 22, 2)
    centers_axis = bins[:-1] + 1.0
    for ax, sp in zip(axes, ["tjupan_bacillus_subtilis", "tjupan_escherichia_coli"]):
        pos_df, _, _, _ = tju_data[sp]["holdout"]
        _, disc_nat, _, _ = tju_data[sp]["discovery"]
        bg = background(disc_nat.sequence.tolist())
        enc_p = encode_dna_matrix(pos_df.sequence.tolist())
        for m in ["MEME", "STREME", "PROKBERT", "CNN_SHIFT", "PA-DualCNN (PA)"]:
            seed_key = "existing" if m == "STREME" else "20261005"
            motifs, ds, _ = method_pools[(sp, m, seed_key)]
            top_item = dedup_ranked_motifs(method_rankings[(sp, m, seed_key)], motifs)[0]
            pwm = motifs[top_item["candidate"]]
            sc, st, _ = scan_pwm_batch(enc_p, pwm, bg, double_strand=ds, start_bounds=top_item["bounds"])
            hits = st[sc > top_item["thr_nat_q90"]] + (len(pwm) - 1) / 2.0 - 60.0
            hist, _ = np.histogram(hits, bins=bins)
            dens = hist / max(len(pos_df), 1)
            lw = 2.4 if m == "PA-DualCNN (PA)" else 1.5
            ax.plot(centers_axis, dens, label=f"{m} ({top_item['consensus']})", color=colors[m], linewidth=lw)
        ax.axvspan(-38, -28, color="#ECEFF1", alpha=0.8)
        ax.axvspan(-15, -5, color="#FFF8E1", alpha=0.8)
        ax.axvline(0, color="#616161", linestyle=":", linewidth=1.0)
        ax.set_title(f"{SPECIES_SHORT[sp]} Holdout 首位候选位点分布", fontsize=11, fontweight="bold")
        ax.set_xlabel("相对 TSS 位置 (bp)", fontsize=10)
        ax.set_ylabel("每序列命中密度", fontsize=10)
        ax.legend(frameon=False, fontsize=8, loc="upper left")
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
    fig.tight_layout()
    fig.savefig(fig_dir / "fig2_tss_positional_profiles.png", dpi=300)
    plt.close(fig)

    # Fig 3: RQ2 RegulonDB Sigma-Factor Specificity (PA-DualCNN vs STREME_Diff)
    reg_rq2 = rq2_df[(rq2_df.source == "regulondb_ecoli") & (rq2_df["rank"] == 1)]
    sigmas = ["Sigma70", "Sigma38", "Sigma32", "Sigma24", "Sigma54"]
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.6), dpi=300)
    x_s = np.arange(len(sigmas))
    for i, m in enumerate(["STREME_Diff", "PA-DualCNN"]):
        vals = [
            float(reg_rq2[(reg_rq2.sigma == s) & (reg_rq2.method == m)]["auroc_vs_other"].iloc[0])
            if len(reg_rq2[(reg_rq2.sigma == s) & (reg_rq2.method == m)]) else 0.5
            for s in sigmas
        ]
        c = "#26A69A" if m == "STREME_Diff" else "#D81B60"
        axes[0].bar(x_s + (i - 0.5) * 0.36, vals, width=0.35, label=m, color=c)
    axes[0].axhline(0.5, color="#424242", linestyle="--", linewidth=0.9)
    axes[0].set_xticks(x_s)
    axes[0].set_xticklabels(sigmas, fontsize=9.5)
    axes[0].set_ylim(0.4, 1.02)
    axes[0].set_ylabel("Holdout One-vs-Rest AUROC", fontsize=10)
    axes[0].set_title("RegulonDB σ 因子特异性辨别 (Holdout)", fontsize=11, fontweight="bold")
    axes[0].legend(frameon=False, fontsize=9)
    axes[0].spines["top"].set_visible(False)
    axes[0].spines["right"].set_visible(False)

    # Right panel: Peak TSS median & IQR of PA-DualCNN top-2 motifs per sigma (staggered to avoid label overlap)
    pa_all = rq2_df[(rq2_df.source == "regulondb_ecoli") & (rq2_df.method == "PA-DualCNN")].dropna(subset=["tss_peak_median"])
    for idx_s, s in enumerate(sigmas):
        sub = pa_all[pa_all.sigma == s].sort_values("rank")
        for _, row in sub.iterrows():
            r_num = int(row["rank"])
            y_pos_pt = idx_s + (0.12 if r_num == 1 else -0.14)
            y_txt = y_pos_pt + (0.14 if r_num == 1 else -0.20)
            col_pt = "#D81B60" if r_num == 1 else "#8E24AA"
            col_err = "#F48FB1" if r_num == 1 else "#CE93D8"
            axes[1].errorbar(
                row["tss_peak_median"],
                y_pos_pt,
                xerr=row["tss_peak_iqr"] / 2.0 if np.isfinite(row["tss_peak_iqr"]) else 0.0,
                fmt="o" if r_num == 1 else "s",
                color=col_pt,
                ecolor=col_err,
                elinewidth=2.2,
                markersize=5.5,
            )
            axes[1].text(row["tss_peak_median"], y_txt, str(row["consensus"]), fontsize=7.8, ha="center", color="#212121")
    axes[1].set_yticks(range(len(sigmas)))
    axes[1].set_yticklabels(sigmas, fontsize=9.5)
    axes[1].set_ylim(-0.65, len(sigmas) - 0.35)
    axes[1].set_xlim(-58, 14)
    axes[1].axvline(0, color="#616161", linestyle=":", linewidth=1.0)
    axes[1].set_xlabel("Holdout 峰值相对 TSS 位置 (bp)", fontsize=10)
    axes[1].set_title("各 σ 因子主导 Motif 物理定位区间", fontsize=11, fontweight="bold")
    axes[1].spines["top"].set_visible(False)
    axes[1].spines["right"].set_visible(False)
    fig.tight_layout()
    fig.savefig(fig_dir / "fig3_rq2_sigma_architecture.png", dpi=300)
    plt.close(fig)

    # Fig 4: RQ3 Cross-Dataset (RegulonDB 250) + Cross-Species 6x6 Transfer Heatmap
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 4.8), dpi=300)
    ext_plot = rq3_ext.set_index("method").reindex(methods_order).reset_index()
    y_pos = np.arange(len(methods_order))
    axes[0].barh(y_pos - 0.18, ext_plot["ext_auroc_shuf"], height=0.35, label="Pos vs Paired-Shuffle AUROC", color="#D81B60")
    axes[0].barh(y_pos + 0.18, ext_plot["ext_auroc_nat"], height=0.35, label="Pos vs Natural-Control AUROC", color="#42A5F5")
    axes[0].axvline(0.5, color="#424242", linestyle="--", linewidth=0.9)
    axes[0].set_yticks(y_pos)
    axes[0].set_yticklabels(methods_order, fontsize=9)
    axes[0].set_xlim(0.40, 0.92)
    axes[0].set_xlabel("AUROC", fontsize=10)
    axes[0].set_title("跨数据集外部泛化: TJU E. coli -> RegulonDB 250", fontsize=10.5, fontweight="bold")
    axes[0].legend(frameon=False, fontsize=8.5, loc="lower right")
    axes[0].spines["top"].set_visible(False)
    axes[0].spines["right"].set_visible(False)

    piv = rq3_cross.pivot(index="source_species", columns="target_species", values="auroc_shuf").loc[sp_labels, sp_labels]
    im = axes[1].imshow(piv.to_numpy(), cmap="YlOrRd", vmin=0.48, vmax=0.88)
    axes[1].set_xticks(range(len(sp_labels)))
    axes[1].set_xticklabels(sp_labels, rotation=22, ha="right", fontsize=8.5)
    axes[1].set_yticks(range(len(sp_labels)))
    axes[1].set_yticklabels(sp_labels, fontsize=8.5)
    for i in range(len(sp_labels)):
        for j in range(len(sp_labels)):
            val = piv.to_numpy()[i, j]
            axes[1].text(j, i, f"{val:.2f}", ha="center", va="center", color="white" if val > 0.72 else "black", fontsize=8)
    axes[1].set_title("PA-DualCNN 跨物种迁移 (Holdout Pos vs Shuffle AUROC)", fontsize=10.5, fontweight="bold")
    fig.colorbar(im, ax=axes[1], fraction=0.046, pad=0.04)
    fig.tight_layout()
    fig.savefig(fig_dir / "fig4_rq3_transfer_generalization.png", dpi=300)
    plt.close(fig)


def df_to_md(df: pd.DataFrame, float_fmt: str = ".3f") -> str:
    cols = list(df.columns)
    header = "| " + " | ".join(cols) + " |"
    sep = "| " + " | ".join("---" for _ in cols) + " |"
    rows = []
    for _, row in df.iterrows():
        vals = []
        for c in cols:
            v = row[c]
            if isinstance(v, (float, np.floating)):
                vals.append("nan" if np.isnan(v) else format(float(v), float_fmt))
            else:
                vals.append(str(v))
        rows.append("| " + " | ".join(vals) + " |")
    return "\n".join([header, sep, *rows])


def main() -> None:
    t0 = time.monotonic()
    torch.set_num_threads(4)
    OUT.mkdir(parents=True, exist_ok=True)

    # Load all TJU data once
    tju_data = {}
    for sp in SPECIES:
        tju_data[sp] = {
            split: load_tju_split(sp, split)
            for split in ("discovery", "development", "holdout")
        }

    # Step 3A & 3B: Complete CNN_SHIFT (5 missing species) & train PA-DualCNN (all 6 species)
    cnn_shift_paths: Dict[Tuple[str, int], Path] = {}
    pa_dualcnn_pools: Dict[Tuple[str, int], Tuple[Dict[str, np.ndarray], Dict[str, dict]]] = {}

    for sp in SPECIES:
        disc_pos, disc_nat, disc_shuf, _ = tju_data[sp]["discovery"]
        for seed in SEEDS:
            legacy_bsub = BSUB_CNN_DIR / f"seed_{seed}/SHIFT/motifs.meme"
            if sp == "tjupan_bacillus_subtilis" and legacy_bsub.exists():
                cnn_shift_paths[(sp, seed)] = legacy_bsub
            else:
                out_m = OUT / "cnn_shift" / sp / f"seed_{seed}/motifs.meme"
                if not out_m.exists():
                    run_cnn_shift_species(disc_pos.sequence.tolist(), disc_nat.sequence.tolist(), seed, out_m)
                cnn_shift_paths[(sp, seed)] = out_m

            pa_dir = OUT / "pa_dualcnn" / sp / f"seed_{seed}"
            pa_meme = pa_dir / "motifs.meme"
            pa_priors_p = pa_dir / "position_priors.json"
            if pa_meme.exists() and pa_priors_p.exists():
                motifs = read_meme_unique(pa_meme)
                priors = json.loads(pa_priors_p.read_text(encoding="utf-8"))
            else:
                pa_dir.mkdir(parents=True, exist_ok=True)
                model, curve = train_pa_dualcnn_binary(
                    disc_pos.sequence.tolist(), disc_nat.sequence.tolist(), disc_shuf, seed=seed
                )
                motifs, priors, decisions = extract_pa_dualcnn_motifs(
                    model, disc_pos, disc_nat, disc_shuf, min_support=20
                )
                bg_disc = background(disc_nat.sequence.tolist())
                write_meme(pa_meme, motifs, bg_disc)
                pa_priors_p.write_text(json.dumps(priors, indent=2, ensure_ascii=False), encoding="utf-8")
                (pa_dir / "decisions.json").write_text(json.dumps(decisions, indent=2, ensure_ascii=False), encoding="utf-8")
                torch.save(model.state_dict(), pa_dir / "model.pt")
            pa_dualcnn_pools[(sp, seed)] = (motifs, priors)
            print(f"[FIT] {SPECIES_SHORT[sp]:14s} seed={seed}: PA-DualCNN={len(motifs)} non-redundant PWMs", flush=True)

    # Assemble all method PWM pools across all 6 species
    # Value: (motifs_dict, double_strand_bool, priors_or_None)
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
            method_pools[(sp, "CNN_SHIFT", str(seed))] = (
                read_meme_unique(cnn_shift_paths[(sp, seed)]),
                True,
                None,
            )
            pa_m, pa_pr = pa_dualcnn_pools[(sp, seed)]
            method_pools[(sp, "PA-DualCNN (PWM)", str(seed))] = (pa_m, True, None)
            method_pools[(sp, "PA-DualCNN (PA)", str(seed))] = (pa_m, False, pa_pr)

    # Step 3C: Discovery ranking & unified Development/Holdout evaluation
    method_rankings = {}
    t1_rows = []
    per_motif_rows = []
    for (sp, method, seed), (motifs, ds, priors) in method_pools.items():
        disc_pos, disc_nat, disc_shuf, disc_mix = tju_data[sp]["discovery"]
        bg = background(disc_nat.sequence.tolist())
        ranked = rank_and_calibrate_on_discovery(
            motifs, disc_pos, disc_nat, disc_shuf, disc_mix, bg, double_strand=ds, priors=priors
        )
        method_rankings[(sp, method, seed)] = ranked
        for split in ("development", "holdout"):
            pos_df, neg_df, shuf_seqs, mixed = tju_data[sp][split]
            srow, mrows = evaluate_method_on_split(
                sp, method, seed, split, motifs, ranked, pos_df, neg_df, shuf_seqs, mixed, bg, double_strand=ds
            )
            t1_rows.append(srow)
            per_motif_rows.extend(mrows)

    t1_df = pd.DataFrame(t1_rows)
    per_motif_df = pd.DataFrame(per_motif_rows)
    t1_hold = t1_df[t1_df.split == "holdout"].copy()
    t1_agg = t1_hold.groupby(["species", "species_short", "method"], as_index=False).mean(numeric_only=True)
    t1_df.to_csv(OUT / "main_table1_six_species_all_runs.tsv", sep="\t", index=False)
    t1_agg.to_csv(OUT / "main_table1_six_species.tsv", sep="\t", index=False)
    per_motif_df.to_csv(OUT / "per_motif_holdout_dev_tests.tsv", sep="\t", index=False)

    pa_verified = per_motif_df[
        (per_motif_df.method == "PA-DualCNN (PA)")
        & (per_motif_df.split == "holdout")
        & (per_motif_df.seed == "20261005")
        & (per_motif_df.dual_verified)
    ].copy()
    pa_verified.to_csv(OUT / "pa_dualcnn_verified_motifs.tsv", sep="\t", index=False)

    # Step 3D: RQ1 462-site projection, Tomtom, & Coordinate Recovery
    proj_df, masters = load_reference_projections()
    rq1_df, tomtom_df = evaluate_rq1_known_elements(method_pools, method_rankings, tju_data, proj_df, masters)
    rq1_df.to_csv(OUT / "main_table2_rq1_known_novel.tsv", sep="\t", index=False)
    tomtom_df.to_csv(OUT / "rq1_tomtom_cosine_matches.tsv", sep="\t", index=False)

    # Step 3E: RQ2 Sigma-factor differential discovery & architecture
    rq2_df, rq2_spacers = run_rq2_sigma_experiment()
    rq2_df.to_csv(OUT / "main_table3_rq2_sigma.tsv", sep="\t", index=False)
    rq2_spacers.to_csv(OUT / "rq2_sigma_spacers.tsv", sep="\t", index=False)

    # Step 3F: RQ3 Cross-dataset (RegulonDB 250) & Cross-species generalization
    rq3_ext, rq3_cross = evaluate_rq3_transfer(method_pools, method_rankings, tju_data)
    rq3_ext.to_csv(OUT / "main_table4_rq3_transfer.tsv", sep="\t", index=False)
    rq3_cross.to_csv(OUT / "rq3_cross_species_matrix.tsv", sep="\t", index=False)

    # Step 3G: Generate clean figures & summary
    generate_figures(t1_hold, method_pools, method_rankings, tju_data, rq2_df, rq3_ext, rq3_cross)

    elapsed = time.monotonic() - t0
    method_means = t1_agg.groupby("method", as_index=False).mean(numeric_only=True)
    summary_lines = [
        "# PA-DualCNN Benchmark Summary",
        "",
        f"Elapsed: {elapsed:.1f} s | Holdout/External leakage: 0 groups | Projected known sites: {len(proj_df)}/462",
        "",
        "## Table 1: Mean Holdout Performance Across All 6 TJU Species",
        df_to_md(method_means[
            ["method", "pos_rate", "nat_rate", "pos_minus_nat", "shuf_rate", "pos_minus_shuf", "auroc_nat", "auroc_shuf", "dual_auroc", "core_zone_frac_hits", "verified_motifs"]
        ]),
        "",
        "## Table 2: RQ1 Known-Element Coordinate Recovery (All 462 Curated Sites, TOP5 & ALL)",
        df_to_md(rq1_df[(rq1_df.scope == "all_462") & (rq1_df.budget == "TOP5")][
            ["species", "method", "recall_minus10", "recall_minus35", "core_recall", "precision", "coord_f1", "in_core_window_rate", "best_tomtom_target", "best_tomtom_q", "best_ref_cosine"]
        ]),
        "",
        "### Table 2B: RQ1 Known-Element Coordinate Recovery (ALL Discovery-Retained Non-Redundant Motifs)",
        df_to_md(rq1_df[(rq1_df.scope == "all_462") & (rq1_df.budget == "ALL")][
            ["species", "method", "n_motifs_evaluated", "recall_minus10", "recall_minus35", "core_recall", "precision", "coord_f1", "in_core_window_rate"]
        ]),
        "",
        "## Table 3: RQ2 RegulonDB Sigma-Factor Specificity (Holdout Top-1 per Sigma)",
        df_to_md(rq2_df[(rq2_df.source == "regulondb_ecoli") & (rq2_df["rank"] == 1)][
            ["sigma", "method", "consensus", "zone", "hold_target_rate", "hold_other_rate", "fold_enrichment", "auroc_vs_other", "bh_q", "tss_peak_median"]
        ]),
        "",
        "## Table 4: RQ3 External Validation (TJU E. coli -> RegulonDB 250 Non-Overlapping Promoters)",
        df_to_md(rq3_ext[
            ["method", "ext_pos_rate", "tju_nat_rate", "ext_pos_minus_nat", "ext_shuf_rate", "ext_pos_minus_shuf", "ext_auroc_nat", "ext_auroc_shuf", "ext_dual_auroc", "ext_core_zone_frac"]
        ]),
        "",
        f"## Dual-Verified Holdout Motifs (PA-DualCNN PA, seed 20261005): {len(pa_verified)} motifs across 6 species",
        df_to_md(pa_verified[
            ["species", "candidate", "consensus", "width", "pos_rate", "nat_rate", "shuf_rate", "q_nat", "q_shuf", "tss_peak_median"]
        ]),
    ]
    (OUT / "summary.md").write_text("\n".join(summary_lines) + "\n", encoding="utf-8")
    (OUT / "manifest.json").write_text(
        json.dumps(
            {
                "status": "COMPLETED",
                "elapsed_seconds": round(elapsed, 2),
                "species": SPECIES,
                "seeds": SEEDS,
                "projected_reference_sites": len(proj_df),
                "verified_motifs_count": len(pa_verified),
            },
            indent=2,
            ensure_ascii=False,
        ),
        encoding="utf-8",
    )
    print(f"BENCHMARK COMPLETED in {elapsed:.1f}s -> {OUT}", flush=True)
    print("\n" + "\n".join(summary_lines[:40]), flush=True)


if __name__ == "__main__":
    main()
