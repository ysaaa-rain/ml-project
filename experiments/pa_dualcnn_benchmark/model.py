"""Model definitions and Discovery-only motif extraction for PA-DualCNN and CNN_SHIFT."""
from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
import torch.nn.functional as F

from ..pr01_02_embedding_v2.cnn_boundary_20261027.pipeline import (
    choose_shift,
    direction_maxima,
    shifted_fragment,
    train as train_legacy_cnn,
)
from ..pr01_02_embedding_v2.cnn_features_20261026.pipeline import LocalCNN, tensor as seq_to_tensor
from ..pr01_02_embedding_v2.discovery import (
    ALPHABET,
    background,
    group_presence,
    make_pwm,
    read_meme,
    similarity,
    write_meme,
)

# Six biologically aligned overlapping zones relative to TSS (0-based index 60 in 81-bp [-60, +20]).
ZONES: List[Tuple[str, int, int]] = [
    ("Z1_UP", 0, 20),     # [-60, -40]
    ("Z2_-35", 15, 34),   # [-45, -26]
    ("Z3_-24", 28, 46),   # [-32, -14]
    ("Z4_-10", 40, 57),   # [-20, -3]
    ("Z5_TSS", 52, 68),   # [-8, +8]
    ("Z6_DS", 61, 81),    # [+1, +20]
]

LOOKUP = np.zeros(256, dtype=np.int8)
LOOKUP[np.frombuffer(b"ACGT", dtype=np.uint8)] = np.arange(4)


def encode_dna_matrix(sequences: Sequence[str]) -> np.ndarray:
    if not sequences:
        return np.zeros((0, 81), dtype=np.int8)
    joined = "".join(s.upper() for s in sequences).encode("ascii")
    return LOOKUP[np.frombuffer(joined, dtype=np.uint8)].reshape(len(sequences), len(sequences[0]))


def scan_pwm_batch(
    encoded: np.ndarray,
    pwm: np.ndarray,
    bg: np.ndarray,
    double_strand: bool = True,
    start_bounds: Tuple[int, int] | None = None,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Fast vectorized log-odds scan returning (max_score, best_start0, is_forward) per sequence."""
    w = len(pwm)
    seq_len = encoded.shape[1]
    windows = np.lib.stride_tricks.sliding_window_view(encoded, w, axis=1)
    lo = 0 if start_bounds is None else max(0, int(start_bounds[0]))
    hi = seq_len - w if start_bounds is None else min(seq_len - w, int(start_bounds[1]))
    if hi < lo:
        lo, hi = 0, seq_len - w
    win_slice = windows[:, lo : hi + 1, :]

    fwd_ll = np.log2(np.maximum(pwm, 1e-12) / bg)
    pos_idx = np.arange(w)
    fwd_scores = fwd_ll[pos_idx, win_slice].sum(axis=-1)  # (N, L)

    if not double_strand:
        idx = fwd_scores.argmax(axis=1)
        scores = fwd_scores[np.arange(len(encoded)), idx]
        return scores, lo + idx, np.ones(len(encoded), dtype=bool)

    rc_pwm = pwm[::-1, ::-1]
    rc_ll = np.log2(np.maximum(rc_pwm, 1e-12) / bg)
    rev_scores = rc_ll[pos_idx, win_slice].sum(axis=-1)
    both = np.concatenate([fwd_scores, rev_scores], axis=1)
    width_span = fwd_scores.shape[1]
    idx = both.argmax(axis=1)
    scores = both[np.arange(len(encoded)), idx]
    is_fwd = idx < width_span
    starts = lo + (idx % width_span)
    return scores, starts, is_fwd


def pwm_ic_per_col(pwm: np.ndarray, bg: np.ndarray | None = None) -> np.ndarray:
    ref = np.full(4, 0.25) if bg is None else bg
    return np.sum(pwm * np.log2(np.maximum(pwm, 1e-12) / ref), axis=1)


def trim_pwm_and_fragments(
    fragments: Sequence[str],
    starts: Sequence[int],
    ic_threshold: float = 0.20,
    min_width: int = 6,
    max_width: int = 10,
) -> Tuple[np.ndarray, List[str], List[int]]:
    """Trim low-information flanking columns while preserving width in [min_width, max_width]."""
    _, pwm = make_pwm(list(fragments))
    col_ic = pwm_ic_per_col(pwm)
    left, right = 0, len(pwm)
    while right - left > max_width:
        if col_ic[left] <= col_ic[right - 1]:
            left += 1
        else:
            right -= 1
    while right - left > min_width:
        ic_l, ic_r = col_ic[left], col_ic[right - 1]
        if ic_l >= ic_threshold and ic_r >= ic_threshold:
            break
        if ic_l <= ic_r and ic_l < ic_threshold:
            left += 1
        elif ic_r < ic_threshold:
            right -= 1
        else:
            break
    trimmed_frags = [f[left:right] for f in fragments]
    trimmed_starts = [int(s) + left for s in starts]
    _, final_pwm = make_pwm(trimmed_frags)
    return final_pwm, trimmed_frags, trimmed_starts


def choose_forward_shift(
    sequences: Sequence[str],
    instances: List[dict],
    bg: np.ndarray,
    width: int,
    shifts: Sequence[int] = (-2, -1, 0, 1, 2),
) -> Tuple[List[dict], int]:
    """Forward-strand Discovery-only boundary shift maximizing PWM information content."""
    eligible = [
        r
        for r in instances
        if all(0 <= int(r["start0"]) + s <= len(sequences[r["sequence_index"]]) - width for s in shifts)
    ]
    if not eligible:
        eligible = [
            r for r in instances if 0 <= int(r["start0"]) <= len(sequences[r["sequence_index"]]) - width
        ]
        return eligible, 0
    values = {}
    for s in shifts:
        frags = [
            sequences[r["sequence_index"]][int(r["start0"]) + s : int(r["start0"]) + s + width]
            for r in eligible
        ]
        _, pwm = make_pwm(frags)
        values[s] = float(np.sum(pwm * np.log2(np.maximum(pwm, 1e-12) / bg)))
    best = min(shifts, key=lambda s: (-values[s], abs(s), s))
    return eligible, best


class PADualCNN(nn.Module):
    """Position- and strand-aware multi-scale 1D-CNN with zone spatial pyramid pooling."""

    def __init__(self, filters_per_branch: int = 16, kernels: Tuple[int, int] = (8, 10), out_dim: int = 1):
        super().__init__()
        self.kernels = kernels
        self.filters_per_branch = filters_per_branch
        self.conv1 = nn.Conv1d(4, filters_per_branch, kernel_size=kernels[0])
        self.conv2 = nn.Conv1d(4, filters_per_branch, kernel_size=kernels[1])
        self.dropout = nn.Dropout(0.20)
        self.total_filters = filters_per_branch * 2
        self.head = nn.Linear(self.total_filters * len(ZONES), out_dim)

    def branch_activations(self, x: torch.Tensor) -> Tuple[torch.Tensor, torch.Tensor]:
        return F.relu(self.conv1(x)), F.relu(self.conv2(x))

    def pool_zones(self, x: torch.Tensor) -> torch.Tensor:
        a1, a2 = self.branch_activations(x)
        pooled_branches = []
        for act, k in [(a1, self.kernels[0]), (a2, self.kernels[1])]:
            max_start = 81 - k
            z_feats = []
            for _, lo, hi in ZONES:
                hi_k = min(hi, max_start)
                z_feats.append(act[:, :, lo : hi_k + 1].amax(dim=-1))  # (B, C)
            pooled_branches.append(torch.stack(z_feats, dim=-1))  # (B, C, 6)
        combined = torch.cat(pooled_branches, dim=1)  # (B, 2C, 6)
        return combined.reshape(x.size(0), -1)

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        feats = self.pool_zones(x)
        logits = self.head(self.dropout(feats))
        return logits.squeeze(-1) if logits.shape[-1] == 1 else logits


def train_pa_dualcnn_binary(
    pos_seqs: Sequence[str],
    nat_seqs: Sequence[str],
    shuf_seqs: Sequence[str],
    seed: int,
    epochs: int = 40,
    batch_size: int = 64,
    lr: float = 3e-3,
    weight_decay: float = 1e-3,
    l1_lambda: float = 1e-4,
    kernels: Tuple[int, int] = (8, 10),
    filters_per_branch: int = 16,
) -> Tuple[PADualCNN, List[dict]]:
    """Train binary PA-DualCNN strictly on Discovery split using dual controls."""
    torch.manual_seed(seed)
    rng = np.random.default_rng(seed)
    all_seqs = list(pos_seqs) + list(nat_seqs) + list(shuf_seqs)
    n_pos, n_nat, n_shuf = len(pos_seqs), len(nat_seqs), len(shuf_seqs)
    y_arr = np.array([1.0] * n_pos + [0.0] * (n_nat + n_shuf), dtype=np.float32)

    w_nat = 0.5 * n_pos / max(n_nat, 1)
    w_shuf = 0.5 * n_pos / max(n_shuf, 1)
    w_arr = np.array([1.0] * n_pos + [w_nat] * n_nat + [w_shuf] * n_shuf, dtype=np.float32)
    w_arr = w_arr / w_arr.mean()

    x = seq_to_tensor(all_seqs)
    y = torch.from_numpy(y_arr)
    w = torch.from_numpy(w_arr)

    model = PADualCNN(filters_per_branch=filters_per_branch, kernels=kernels, out_dim=1)
    optimizer = torch.optim.AdamW(model.parameters(), lr=lr, weight_decay=weight_decay)
    scheduler = torch.optim.lr_scheduler.CosineAnnealingLR(optimizer, T_max=epochs)

    curve = []
    model.train()
    for epoch in range(epochs):
        order = rng.permutation(len(y))
        loss_sum = 0.0
        for left in range(0, len(y), batch_size):
            ids = order[left : left + batch_size]
            optimizer.zero_grad(set_to_none=True)
            logits = model(x[ids])
            bce = F.binary_cross_entropy_with_logits(logits, y[ids], weight=w[ids])
            l1 = l1_lambda * model.head.weight.abs().sum()
            loss = bce + l1
            loss.backward()
            optimizer.step()
            loss_sum += float(bce.item()) * len(ids)
        scheduler.step()
        if epoch == 0 or (epoch + 1) % 10 == 0:
            curve.append({"epoch": epoch + 1, "bce_loss": loss_sum / len(y)})
    model.eval()
    return model, curve


def extract_pa_dualcnn_motifs(
    model: PADualCNN,
    pos_frame: pd.DataFrame,
    nat_frame: pd.DataFrame,
    shuf_seqs: Sequence[str],
    class_index: int = 0,
    min_support: int = 20,
    act_quantile: float = 0.90,
    ic_threshold: float = 0.20,
    dedup_cosine: float = 0.88,
    neg_seqs_override: Sequence[str] | None = None,
) -> Tuple[Dict[str, np.ndarray], Dict[str, dict], List[dict]]:
    """Extract forward-strand trimmed PWMs and Discovery-learned TSS positional priors."""
    pos_seqs = pos_frame.sequence.tolist()
    nat_seqs = nat_frame.sequence.tolist() if neg_seqs_override is None else list(neg_seqs_override)
    bg = background(nat_seqs if len(nat_seqs) else list(shuf_seqs))

    x_pos = seq_to_tensor(pos_seqs)
    dual_neg_seqs = list(nat_seqs) + list(shuf_seqs)
    x_neg = seq_to_tensor(dual_neg_seqs)

    with torch.no_grad():
        p1, p2 = model.branch_activations(x_pos)
        n1, n2 = model.branch_activations(x_neg)
    p1_np, p2_np = p1.numpy(), p2.numpy()
    n1_np, n2_np = n1.numpy(), n2.numpy()

    W = model.head.weight.detach().cpu().numpy()[class_index].reshape(model.total_filters, len(ZONES))

    # Encoded sequences for Discovery dual-margin scoring and ranking
    enc_pos = encode_dna_matrix(pos_seqs)
    enc_nat = encode_dna_matrix(nat_seqs)
    enc_shuf = encode_dna_matrix(shuf_seqs)
    mixed = set(pos_frame.leakage_group) & set(nat_frame.leakage_group) if neg_seqs_override is None else set()

    raw_candidates = []
    for k in range(model.total_filters):
        z_weights = W[k]
        max_w = float(z_weights.max())
        if max_w <= 0.05:
            continue
        is_branch1 = k < model.filters_per_branch
        width = model.kernels[0] if is_branch1 else model.kernels[1]
        c_idx = k if is_branch1 else k - model.filters_per_branch
        act_pos_k = p1_np[:, c_idx, :] if is_branch1 else p2_np[:, c_idx, :]
        act_neg_k = n1_np[:, c_idx, :] if is_branch1 else n2_np[:, c_idx, :]

        z_idx = int(np.argmax(z_weights))
        _, z_lo, z_hi = ZONES[z_idx]
        max_start = 81 - width
        lo = max(0, z_lo - 4)
        hi = min(max_start, min(z_hi, max_start) + 4)

        sub_pos = act_pos_k[:, lo : hi + 1]
        sub_neg = act_neg_k[:, lo : hi + 1]
        s_pos = sub_pos.max(axis=1)
        rel_pos = sub_pos.argmax(axis=1)
        s_neg = sub_neg.max(axis=1)

        thr = float(np.quantile(s_neg, act_quantile, method="higher"))
        ids = np.flatnonzero(s_pos > thr)
        if len(ids) < min_support:
            continue

        selected = [
            {
                "sequence_index": int(i),
                "start0": int(lo + rel_pos[i]),
                "activation": float(s_pos[i]),
            }
            for i in ids
        ]
        eligible, best_shift = choose_forward_shift(pos_seqs, selected, bg, width)
        if len(eligible) < min_support:
            continue

        raw_frags = [
            pos_seqs[r["sequence_index"]][r["start0"] + best_shift : r["start0"] + best_shift + width]
            for r in eligible
        ]
        raw_starts = [r["start0"] + best_shift for r in eligible]
        pwm, trimmed_frags, trimmed_starts = trim_pwm_and_fragments(
            raw_frags, raw_starts, ic_threshold=ic_threshold, min_width=6, max_width=width
        )
        w_trim = len(pwm)
        total_ic = float(np.sum(pwm_ic_per_col(pwm, bg)))

        rel_starts = np.array(trimmed_starts) - 60
        p10 = int(np.floor(np.percentile(rel_starts, 10)))
        p90 = int(np.ceil(np.percentile(rel_starts, 90)))
        pos_min = max(-60, p10 - 3)
        pos_max = min(20 - w_trim, p90 + 3)

        # Evaluate Discovery dual-margin (window-constrained forward scan)
        win_bounds = (pos_min + 60, pos_max + 60)
        sc_pos_win, _, _ = scan_pwm_batch(enc_pos, pwm, bg, double_strand=False, start_bounds=win_bounds)
        sc_nat_win, _, _ = scan_pwm_batch(enc_nat, pwm, bg, double_strand=False, start_bounds=win_bounds)
        sc_shuf_win, _, _ = scan_pwm_batch(enc_shuf, pwm, bg, double_strand=False, start_bounds=win_bounds)

        scan_thr = float(np.quantile(sc_nat_win, 0.90, method="higher"))
        if neg_seqs_override is None:
            pg = group_presence(pos_frame, sc_pos_win > scan_thr).drop(index=list(mixed), errors="ignore")
            ng = group_presence(nat_frame, sc_nat_win > scan_thr).drop(index=list(mixed), errors="ignore")
            disc_pos_rate = float(pg.mean())
            disc_nat_rate = float(ng.mean())
        else:
            disc_pos_rate = float((sc_pos_win > scan_thr).mean())
            disc_nat_rate = float((sc_nat_win > scan_thr).mean())

        if len(shuf_seqs) == len(pos_frame):
            pg_pair = group_presence(pos_frame, sc_pos_win > scan_thr)
            sg_pair = group_presence(pos_frame, sc_shuf_win > scan_thr)
            disc_shuf_rate = float(sg_pair.mean())
            disc_pair_pos = float(pg_pair.mean())
        else:
            disc_shuf_rate = float((sc_shuf_win > scan_thr).mean())
            disc_pair_pos = float((sc_pos_win > scan_thr).mean())
        dual_margin = 0.5 * (disc_pos_rate - disc_nat_rate) + 0.5 * (disc_pair_pos - disc_shuf_rate)

        name = f"PA_F{k:02d}_{ZONES[z_idx][0]}"
        raw_candidates.append(
            {
                "name": name,
                "pwm": pwm,
                "width": w_trim,
                "primary_zone": ZONES[z_idx][0],
                "zone_weight": max_w,
                "support": len(eligible),
                "shift": best_shift,
                "pos_min": pos_min,
                "pos_max": pos_max,
                "tss_median": float(np.median(rel_starts) + (w_trim - 1) / 2.0),
                "total_ic": total_ic,
                "disc_pos_rate": disc_pos_rate,
                "disc_nat_rate": disc_nat_rate,
                "disc_shuf_rate": disc_shuf_rate,
                "dual_margin": dual_margin,
                "scan_threshold_win_q90": scan_thr,
            }
        )

    # Rank and deduplicate on Discovery only
    raw_candidates.sort(key=lambda r: (-r["dual_margin"], -r["total_ic"], r["name"]))
    kept_motifs: Dict[str, np.ndarray] = {}
    priors: Dict[str, dict] = {}
    decisions: List[dict] = []

    for item in raw_candidates:
        pwm = item["pwm"]
        is_dup = False
        for k_name, k_pwm in kept_motifs.items():
            ov = min(6, len(pwm), len(k_pwm))
            cos_sim, _, _ = similarity(pwm, k_pwm, minimum_overlap=ov)
            if cos_sim >= dedup_cosine:
                is_dup = True
                break
        decisions.append({k: v for k, v in item.items() if k != "pwm"} | {"retained_after_dedup": not is_dup})
        if not is_dup:
            name = item["name"]
            kept_motifs[name] = pwm
            priors[name] = {
                "pos_min": item["pos_min"],
                "pos_max": item["pos_max"],
                "primary_zone": item["primary_zone"],
                "tss_median": item["tss_median"],
                "dual_margin": item["dual_margin"],
                "total_ic": item["total_ic"],
                "support": item["support"],
            }
    return kept_motifs, priors, decisions


def train_pa_dualcnn_multiclass(
    class_sequences: Dict[str, Sequence[str]],
    shuf_sequences: Sequence[str],
    seed: int,
    epochs: int = 50,
    batch_size: int = 64,
    lr: float = 3e-3,
    weight_decay: float = 2e-3,
    l1_lambda: float = 1e-4,
    kernels: Tuple[int, int] = (6, 8),
    filters_per_branch: int = 16,
) -> Tuple[PADualCNN, List[str], List[dict]]:
    """Train multi-class PA-DualCNN on Discovery sigma classes + dinucleotide null."""
    torch.manual_seed(seed)
    rng = np.random.default_rng(seed)
    class_names = list(class_sequences.keys()) + ["DinucNull"]
    seqs_list: List[str] = []
    labels_list: List[int] = []
    counts = []
    for idx, cname in enumerate(class_sequences.keys()):
        c_seqs = list(class_sequences[cname])
        seqs_list.extend(c_seqs)
        labels_list.extend([idx] * len(c_seqs))
        counts.append(len(c_seqs))
    null_idx = len(class_sequences)
    seqs_list.extend(list(shuf_sequences))
    labels_list.extend([null_idx] * len(shuf_sequences))
    counts.append(len(shuf_sequences))

    n_total = sum(counts)
    k_cls = len(class_names)
    # Moderated balanced weights to empower smaller sigma groups (e.g. Sigma54, Sigma32) without collapse
    cls_weights = np.array([(n_total / (k_cls * max(c, 1))) ** 0.75 for c in counts], dtype=np.float32)
    cls_weights = np.clip(cls_weights, 0.3, 10.0)
    cls_weights = cls_weights / cls_weights.mean()

    x = seq_to_tensor(seqs_list)
    y = torch.tensor(labels_list, dtype=torch.long)
    w_t = torch.tensor(cls_weights, dtype=torch.float32)

    model = PADualCNN(filters_per_branch=filters_per_branch, kernels=kernels, out_dim=k_cls)
    optimizer = torch.optim.AdamW(model.parameters(), lr=lr, weight_decay=weight_decay)
    scheduler = torch.optim.lr_scheduler.CosineAnnealingLR(optimizer, T_max=epochs)

    curve = []
    model.train()
    for epoch in range(epochs):
        order = rng.permutation(len(y))
        loss_sum = 0.0
        for left in range(0, len(y), batch_size):
            ids = order[left : left + batch_size]
            optimizer.zero_grad(set_to_none=True)
            logits = model(x[ids])
            ce = F.cross_entropy(logits, y[ids], weight=w_t)
            l1 = l1_lambda * model.head.weight.abs().sum()
            loss = ce + l1
            loss.backward()
            optimizer.step()
            loss_sum += float(ce.item()) * len(ids)
        scheduler.step()
        if epoch == 0 or (epoch + 1) % 10 == 0:
            curve.append({"epoch": epoch + 1, "ce_loss": loss_sum / len(y)})
    model.eval()
    return model, class_names, curve


def run_cnn_shift_species(
    pos_seqs: Sequence[str],
    nat_seqs: Sequence[str],
    seed: int,
    out_meme_path: Path,
    filters: int = 24,
    width: int = 12,
    epochs: int = 80,
    batch_size: int = 64,
    lr: float = 0.005,
    weight_decay: float = 0.0001,
    activation_quantile: float = 0.90,
    min_support: int = 10,
) -> Dict[str, np.ndarray]:
    """Train LocalCNN (natural control only, TIED) and extract SHIFT PWMs identically to cnn_real_pilot_20261027."""
    torch.manual_seed(seed)
    model = LocalCNN(filters, width)
    cfg = {"epochs": epochs, "batch_size": batch_size, "learning_rate": lr, "weight_decay": weight_decay}
    train_legacy_cnn(model, list(pos_seqs) + list(nat_seqs), [1] * len(pos_seqs) + [0] * len(nat_seqs), cfg, seed)

    bg = background(list(nat_seqs))
    score, start, forward = direction_maxima(model, list(pos_seqs), "TIED")
    null, _, _ = direction_maxima(model, list(nat_seqs), "TIED")
    thresholds = np.quantile(null, activation_quantile, axis=0, method="higher")

    pwms: Dict[str, np.ndarray] = {}
    for j in range(score.shape[1]):
        ids = np.flatnonzero(score[:, j] > thresholds[j])
        name = f"F{j:02d}"
        selected = [
            {"sequence_index": int(i), "start0": int(start[i, j]), "forward": bool(forward[i, j]), "activation": float(score[i, j])}
            for i in ids
        ]
        eligible, shift, _ = choose_shift(list(pos_seqs), selected, bg, width)
        if len(eligible) < min_support:
            continue
        frags = [
            shifted_fragment(pos_seqs[item["sequence_index"]], item["start0"], item["forward"], shift, width)[1]
            for item in eligible
        ]
        _, pwms[name] = make_pwm(frags)

    out_meme_path.parent.mkdir(parents=True, exist_ok=True)
    write_meme(out_meme_path, pwms, bg)
    return pwms
