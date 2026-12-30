#!/usr/bin/env python3
"""
FDA 510(k) K261910 — Inter-Reviewer Variability Study Analysis Pipeline
========================================================================
Generates all statistical summary tables (CSV + Multi-Tab Excel + Markdown)
and publication-grade figures (PNG/PDF/SVG) for the Nucleated Differential
Count (NDC) paired head-to-head inter-reviewer variability study.

Design highlights:
- Modular, decoupled functions for data cleaning, statistical computations,
  table formatting/export, and figure generation.
- Centralized `AnalysisConfig` and `PlotStyleConfig` dataclasses so thresholds,
  bootstrap settings, colors, fonts, figure dimensions, and decimal precision
  can be modified in one place.
- Optional correction flag (`fix_int005_manual_swap`) to handle the documented
  Reviewer 2 / Reviewer 3 ID swap in the Manual arm for sample INT005.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd


# =============================================================================
# 1. CONFIGURATION & STYLING DATACLASSES
# =============================================================================

NDC_PARAMETERS: List[str] = [
    "Blast",
    "Promyelocyte",
    "Myelocyte",
    "Metamyelocyte",
    "Band neutrophil",
    "Segmented neutrophil",
    "Plasma cell",
    "Lymphocyte",
    "Erythroblast",
    "Basophilic normoblast",
    "Polychromatophilic normoblast",
    "Normoblast",
    "Monocyte",
    "Eosinophil",
    "Basophil",
    "Mast cell",
]

LINEAGE_GROUPS: Dict[str, List[str]] = {
    "Blasts": ["Blast"],
    "Granulocytic": [
        "Promyelocyte",
        "Myelocyte",
        "Metamyelocyte",
        "Band neutrophil",
        "Segmented neutrophil",
        "Eosinophil",
        "Basophil",
    ],
    "Erythroid": [
        "Erythroblast",
        "Basophilic normoblast",
        "Polychromatophilic normoblast",
        "Normoblast",
    ],
    "Lymphocytes": ["Lymphocyte"],
    "Plasma cells": ["Plasma cell"],
    "Monocytes": ["Monocyte"],
    "Mast cells": ["Mast cell"],
}


@dataclass
class AnalysisConfig:
    """Centralized statistical and cohort configuration."""
    parameters: List[str] = field(default_factory=lambda: list(NDC_PARAMETERS))
    lineage_groups: Dict[str, List[str]] = field(default_factory=lambda: dict(LINEAGE_GROUPS))
    digital_label: str = "Digital"
    manual_label: str = "Manual"
    n_bootstrap: int = 10_000
    random_seed: int = 42
    elevated_mean_threshold: float = 5.0   # Threshold (%) for Stratified SD & descriptive %CV
    extreme_swap_samples: List[str] = field(default_factory=lambda: ["INT005", "INT013"])
    fix_int005_manual_swap: bool = True    # Unswaps Manual R2/R3 on INT005 for paired within-reviewer analysis
    slopegraph_params: List[str] = field(
        default_factory=lambda: ["Blast", "Lymphocyte", "Segmented neutrophil", "Normoblast"]
    )
    top_n_disagreement_slides: int = 5
    extra_case_samples: List[str] = field(default_factory=lambda: ["INT004"])
    decimal_places: int = 2


@dataclass
class PlotStyleConfig:
    """Centralized visual styling for all figures and Excel exports."""
    font_family: str = "sans-serif"
    title_fontsize: int = 13
    subtitle_fontsize: int = 11
    axis_label_fontsize: int = 10
    tick_fontsize: int = 9
    annotation_fontsize: int = 8
    legend_fontsize: float = 9.5
    dpi: int = 300
    save_formats: Tuple[str, ...] = ("png",)  # Add "pdf" or "svg" as needed

    # Slopegraph styling
    slope_figsize: Tuple[float, float] = (11.5, 8.5)
    color_digital_win: str = "#1f77b4"   # Blue: Digital SD <= Manual SD
    color_digital_loss: str = "#d62728"  # Red:  Digital SD > Manual SD
    slope_label_sd_threshold: float = 10.0

    # Stacked composition chart styling
    stacked_figsize: Tuple[float, float] = (16.5, 5.4)
    bar_width: float = 0.78
    lineage_colors: Dict[str, str] = field(
        default_factory=lambda: {
            "Blasts": "#d62728",
            "Granulocytic": "#4e79a7",
            "Erythroid": "#76b7b2",
            "Lymphocytes": "#59a14f",
            "Plasma cells": "#b07aa1",
            "Monocytes": "#f28e2b",
            "Mast cells": "#edc948",
        }
    )

    # Excel table styling
    excel_header_bg: str = "#1F4E78"
    excel_header_fg: str = "#FFFFFF"
    excel_zebra_bg: str = "#F7F9FC"


def apply_matplotlib_theme(style: PlotStyleConfig) -> None:
    """Applies clean, publication-ready matplotlib defaults."""
    mpl.rcParams.update({
        "font.family": style.font_family,
        "axes.edgecolor": "#333333",
        "axes.linewidth": 0.8,
        "xtick.labelsize": style.tick_fontsize,
        "ytick.labelsize": style.tick_fontsize,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
    })


# =============================================================================
# 2. DATA LOADING & PREPROCESSING
# =============================================================================

def load_and_clean_data(filepath: Path | str, cfg: AnalysisConfig) -> pd.DataFrame:
    """
    Reads the raw study CSV, validates required columns and balanced design,
    and optionally corrects the documented Manual R2/R3 ID swap on INT005.
    """
    df = pd.read_csv(filepath)
    required_meta = ["Sample", "Site", "Method", "Reviewer"]
    missing_cols = [c for c in required_meta + cfg.parameters if c not in df.columns]
    if missing_cols:
        raise ValueError(f"Missing required columns in dataset: {missing_cols}")

    df = df[required_meta + cfg.parameters].copy()
    df["Sample"] = df["Sample"].astype(str).str.strip()
    df["Site"] = df["Site"].astype(str).str.strip()
    df["Method"] = df["Method"].astype(str).str.strip()
    df["Reviewer"] = df["Reviewer"].astype(int)

    for p in cfg.parameters:
        df[p] = pd.to_numeric(df[p], errors="raise").astype(float)

    # Optional correction for INT005 Manual Reviewer 2 & 3 label swap
    if cfg.fix_int005_manual_swap:
        mask_r2 = (df["Sample"] == "INT005") & (df["Method"] == cfg.manual_label) & (df["Reviewer"] == 2)
        mask_r3 = (df["Sample"] == "INT005") & (df["Method"] == cfg.manual_label) & (df["Reviewer"] == 3)
        if mask_r2.any() and mask_r3.any():
            df.loc[mask_r2, "Reviewer"] = -99
            df.loc[mask_r3, "Reviewer"] = 2
            df.loc[df["Reviewer"] == -99, "Reviewer"] = 3

    df = df.sort_values(["Sample", "Method", "Reviewer"]).reset_index(drop=True)
    return df


def extract_paired_matrices(
    df: pd.DataFrame, parameter: str, samples: Sequence[str], cfg: AnalysisConfig
) -> Tuple[np.ndarray, np.ndarray]:
    """Returns aligned (N_slides x K_reviewers) matrices for Digital and Manual."""
    mat_d = (
        df[df["Method"] == cfg.digital_label]
        .pivot(index="Sample", columns="Reviewer", values=parameter)
        .loc[list(samples)]
        .sort_index(axis=1)
        .values
    )
    mat_m = (
        df[df["Method"] == cfg.manual_label]
        .pivot(index="Sample", columns="Reviewer", values=parameter)
        .loc[list(samples)]
        .sort_index(axis=1)
        .values
    )
    return mat_d, mat_m


# =============================================================================
# 3. STATISTICAL HELPER FUNCTIONS
# =============================================================================

def compute_icc_1_1(matrix: np.ndarray) -> float:
    """
    Computes one-way random-effects intraclass correlation ICC(1,1).
    Appropriate when reviewer identities are nested/unlinked across slides.
    """
    n_slides, k_raters = matrix.shape
    if n_slides < 2 or k_raters < 2:
        return np.nan
    grand_mean = np.mean(matrix)
    row_means = np.mean(matrix, axis=1)
    ss_between = k_raters * np.sum((row_means - grand_mean) ** 2)
    ss_within = np.sum((matrix - row_means[:, None]) ** 2)
    ms_between = ss_between / (n_slides - 1)
    ms_within = ss_within / (n_slides * (k_raters - 1))
    denom = ms_between + (k_raters - 1) * ms_within
    if np.isclose(denom, 0.0):
        return np.nan
    return float((ms_between - ms_within) / denom)


def compute_pooled_sd(per_slide_sds: np.ndarray) -> float:
    """Root-mean-square of per-slide SDs (equal degrees of freedom per slide)."""
    if len(per_slide_sds) == 0:
        return np.nan
    return float(np.sqrt(np.mean(np.square(per_slide_sds))))


# =============================================================================
# 4. ANALYSIS TABLE GENERATORS
# =============================================================================

def build_primary_summary_table(df: pd.DataFrame, cfg: AnalysisConfig) -> pd.DataFrame:
    """
    Table 1: Dual-layer inter-reviewer variability summary across all parameters
    (Median/IQR per-slide SD, Median paired Delta SD + 95% bootstrap CI,
    Win/Tie rate, Pooled SD + 95% bootstrap CI, and ICC(1,1)).
    """
    samples = df["Sample"].unique()
    n_slides = len(samples)
    rng = np.random.default_rng(cfg.random_seed)
    boot_idx = rng.integers(0, n_slides, size=(cfg.n_bootstrap, n_slides))
    dp = cfg.decimal_places

    rows = []
    for param in cfg.parameters:
        mat_d, mat_m = extract_paired_matrices(df, param, samples, cfg)
        sd_d = np.std(mat_d, axis=1, ddof=1)
        sd_m = np.std(mat_m, axis=1, ddof=1)
        delta_sd = sd_d - sd_m

        med_d = float(np.median(sd_d))
        q25_d, q75_d = np.percentile(sd_d, [25, 75])
        med_m = float(np.median(sd_m))
        q25_m, q75_m = np.percentile(sd_m, [25, 75])

        med_delta = float(np.median(delta_sd))
        boot_med_delta = np.median(delta_sd[boot_idx], axis=1)
        ci_med_lo, ci_med_hi = np.percentile(boot_med_delta, [2.5, 97.5])

        ties = int(np.sum(np.isclose(sd_d, sd_m, atol=1e-12)))
        strict_wins = int(np.sum((sd_d < sd_m) & ~np.isclose(sd_d, sd_m, atol=1e-12)))
        win_tie = strict_wins + ties

        pooled_d = compute_pooled_sd(sd_d)
        pooled_m = compute_pooled_sd(sd_m)
        pooled_diff = pooled_d - pooled_m

        boot_pooled_d = np.sqrt(np.mean(np.square(sd_d)[boot_idx], axis=1))
        boot_pooled_m = np.sqrt(np.mean(np.square(sd_m)[boot_idx], axis=1))
        ci_p_lo, ci_p_hi = np.percentile(boot_pooled_d - boot_pooled_m, [2.5, 97.5])

        icc_d = compute_icc_1_1(mat_d)
        icc_m = compute_icc_1_1(mat_m)

        rows.append({
            "Parameter": param,
            "Digital Median SD (IQR)": f"{med_d:.{dp}f} ({q25_d:.{dp}f}–{q75_d:.{dp}f})",
            "Manual Median SD (IQR)": f"{med_m:.{dp}f} ({q25_m:.{dp}f}–{q75_m:.{dp}f})",
            "Median Delta SD [95% CI]": f"{med_delta:+.{dp}f} [{ci_med_lo:+.{dp}f}, {ci_med_hi:+.{dp}f}]",
            "Digital Win/Tie (SD_D <= SD_M)": f"{win_tie}/{n_slides} ({100.0 * win_tie / n_slides:.1f}%)",
            "Digital Pooled SD": round(pooled_d, dp),
            "Manual Pooled SD": round(pooled_m, dp),
            "Pooled SD Diff [95% CI]": f"{pooled_diff:+.{dp}f} [{ci_p_lo:+.{dp}f}, {ci_p_hi:+.{dp}f}]",
            "Digital ICC(1,1)": round(icc_d, dp),
            "Manual ICC(1,1)": round(icc_m, dp),
        })

    return pd.DataFrame(rows)


def build_sensitivity_and_stratified_table(df: pd.DataFrame, cfg: AnalysisConfig) -> pd.DataFrame:
    """
    Table 2: Sensitivity Pooled SD (all slides vs. excluding extreme lineage-swap
    cases) and Stratified Pooled SD (elevated slides with mean >= threshold vs. low).
    """
    samples = df["Sample"].unique()
    keep_mask = ~np.isin(samples, cfg.extreme_swap_samples)
    dp = cfg.decimal_places
    thr = cfg.elevated_mean_threshold

    rows = []
    for param in cfg.parameters:
        mat_d, mat_m = extract_paired_matrices(df, param, samples, cfg)
        sd_d = np.std(mat_d, axis=1, ddof=1)
        sd_m = np.std(mat_m, axis=1, ddof=1)
        overall_slide_mean = 0.5 * (np.mean(mat_d, axis=1) + np.mean(mat_m, axis=1))

        elev_mask = overall_slide_mean >= thr
        low_mask = ~elev_mask

        rows.append({
            "Parameter": param,
            "All Slides Pooled SD (D)": round(compute_pooled_sd(sd_d), dp),
            "All Slides Pooled SD (M)": round(compute_pooled_sd(sd_m), dp),
            f"Excl. {','.join(cfg.extreme_swap_samples)} Pooled SD (D)": round(compute_pooled_sd(sd_d[keep_mask]), dp),
            f"Excl. {','.join(cfg.extreme_swap_samples)} Pooled SD (M)": round(compute_pooled_sd(sd_m[keep_mask]), dp),
            "Excl. Swaps Diff (D - M)": round(
                compute_pooled_sd(sd_d[keep_mask]) - compute_pooled_sd(sd_m[keep_mask]), dp
            ),
            f"Elevated N (Mean >= {thr:g}%)": int(np.sum(elev_mask)),
            "Elevated Pooled SD (D)": round(compute_pooled_sd(sd_d[elev_mask]), dp) if np.any(elev_mask) else np.nan,
            "Elevated Pooled SD (M)": round(compute_pooled_sd(sd_m[elev_mask]), dp) if np.any(elev_mask) else np.nan,
            f"Low N (Mean < {thr:g}%)": int(np.sum(low_mask)),
            "Low Pooled SD (D)": round(compute_pooled_sd(sd_d[low_mask]), dp) if np.any(low_mask) else np.nan,
            "Low Pooled SD (M)": round(compute_pooled_sd(sd_m[low_mask]), dp) if np.any(low_mask) else np.nan,
        })

    return pd.DataFrame(rows)


def build_within_vs_between_and_icsh_summary(df: pd.DataFrame, cfg: AnalysisConfig) -> pd.DataFrame:
    """
    Table 3: Within-reviewer between-method absolute differences (|D_r - M_r|)
    vs. between-reviewer within-method differences (|r1 - r2|), paired with
    parameter-level ICSH descriptive summaries (Max SD and Median %CV where mean >= threshold).
    """
    samples = df["Sample"].unique()
    dp = cfg.decimal_places
    thr = cfg.elevated_mean_threshold
    pairs = [(0, 1), (0, 2), (1, 2)]

    rows = []
    for param in cfg.parameters:
        mat_d, mat_m = extract_paired_matrices(df, param, samples, cfg)
        mean_d = np.mean(mat_d, axis=1)
        mean_m = np.mean(mat_m, axis=1)
        sd_d = np.std(mat_d, axis=1, ddof=1)
        sd_m = np.std(mat_m, axis=1, ddof=1)

        within_dm = np.abs(mat_d - mat_m).ravel()
        btw_d = np.concatenate([np.abs(mat_d[:, i] - mat_d[:, j]) for i, j in pairs])
        btw_m = np.concatenate([np.abs(mat_m[:, i] - mat_m[:, j]) for i, j in pairs])

        cv_d = 100.0 * sd_d[mean_d >= thr] / mean_d[mean_d >= thr]
        cv_m = 100.0 * sd_m[mean_m >= thr] / mean_m[mean_m >= thr]

        idx_max_d = int(np.argmax(sd_d))
        idx_max_m = int(np.argmax(sd_m))

        rows.append({
            "Parameter": param,
            "Median Within-Rev |D - M|": round(float(np.median(within_dm)), dp),
            "Median Btw-Rev Digital |r1 - r2|": round(float(np.median(btw_d)), dp),
            "Median Btw-Rev Manual |r1 - r2|": round(float(np.median(btw_m)), dp),
            "Mean Within-Rev |D - M|": round(float(np.mean(within_dm)), dp),
            "Mean Btw-Rev Digital |r1 - r2|": round(float(np.mean(btw_d)), dp),
            "Mean Btw-Rev Manual |r1 - r2|": round(float(np.mean(btw_m)), dp),
            "Max Per-Slide SD (Digital)": f"{sd_d[idx_max_d]:.{dp}f} ({samples[idx_max_d]})",
            "Max Per-Slide SD (Manual)": f"{sd_m[idx_max_m]:.{dp}f} ({samples[idx_max_m]})",
            f"Digital Median %CV (Mean>={thr:g}%, n)": (
                f"{np.median(cv_d):.1f}% (n={len(cv_d)})" if len(cv_d) > 0 else "N/A (n=0)"
            ),
            f"Manual Median %CV (Mean>={thr:g}%, n)": (
                f"{np.median(cv_m):.1f}% (n={len(cv_m)})" if len(cv_m) > 0 else "N/A (n=0)"
            ),
        })

    return pd.DataFrame(rows)


def build_icsh_per_sample_table(df: pd.DataFrame, cfg: AnalysisConfig) -> pd.DataFrame:
    """
    Table 4 (Appendix): Full ICSH-style per-sample descriptive table across all
    21 slides x 16 parameters. Reports individual reads, Mean, SD, and descriptive
    %CV strictly when the method-specific slide mean >= uniform threshold.
    """
    samples = df["Sample"].unique()
    site_map = df.drop_duplicates("Sample").set_index("Sample")["Site"].to_dict()
    dp = cfg.decimal_places
    thr = cfg.elevated_mean_threshold

    rows = []
    for sample in samples:
        sub = df[df["Sample"] == sample]
        for param in cfg.parameters:
            d_vals = sub[sub["Method"] == cfg.digital_label].sort_values("Reviewer")[param].values
            m_vals = sub[sub["Method"] == cfg.manual_label].sort_values("Reviewer")[param].values

            mean_d, sd_d = float(np.mean(d_vals)), float(np.std(d_vals, ddof=1))
            mean_m, sd_m = float(np.mean(m_vals)), float(np.std(m_vals, ddof=1))

            cv_d = round(100.0 * sd_d / mean_d, 1) if mean_d >= thr else np.nan
            cv_m = round(100.0 * sd_m / mean_m, 1) if mean_m >= thr else np.nan

            rows.append({
                "Sample": sample,
                "Site": site_map[sample],
                "Parameter": param,
                "Digital Reads [R1, R2, R3]": f"[{', '.join(f'{v:.1f}' for v in d_vals)}]",
                "Digital Mean": round(mean_d, dp),
                "Digital SD": round(sd_d, dp),
                f"Digital %CV (Mean>={thr:g}%)": cv_d,
                "Manual Reads [R1, R2, R3]": f"[{', '.join(f'{v:.1f}' for v in m_vals)}]",
                "Manual Mean": round(mean_m, dp),
                "Manual SD": round(sd_m, dp),
                f"Manual %CV (Mean>={thr:g}%)": cv_m,
                "Delta SD (D - M)": round(sd_d - sd_m, dp),
                "Max Within-Method SD": round(max(sd_d, sd_m), dp),
            })

    return pd.DataFrame(rows)


def rank_high_disagreement_slides(
    per_sample_df: pd.DataFrame, cfg: AnalysisConfig
) -> Tuple[List[str], pd.DataFrame]:
    """
    Ranks specimens by maximum within-method SD across all 16 parameters,
    returning the Top N sample IDs and a detailed case-profile DataFrame
    (including any configured extra case samples such as INT004).
    """
    slide_rank = (
        per_sample_df.groupby(["Sample", "Site"], as_index=False)
        .agg(
            Max_SD_Overall=("Max Within-Method SD", "max"),
            Max_SD_Digital=("Digital SD", "max"),
            Max_SD_Manual=("Manual SD", "max"),
            Sum_SD_Digital=("Digital SD", "sum"),
            Sum_SD_Manual=("Manual SD", "sum"),
        )
        .sort_values("Max_SD_Overall", ascending=False)
        .reset_index(drop=True)
    )
    top_samples = slide_rank["Sample"].head(cfg.top_n_disagreement_slides).tolist()

    target_samples = list(top_samples)
    for extra in cfg.extra_case_samples:
        if extra in per_sample_df["Sample"].values and extra not in target_samples:
            target_samples.append(extra)

    case_profiles = (
        per_sample_df[
            per_sample_df["Sample"].isin(target_samples)
            & (per_sample_df["Max Within-Method SD"] >= 5.0)
        ]
        .copy()
    )
    sample_order = {s: idx for idx, s in enumerate(target_samples)}
    case_profiles["_order"] = case_profiles["Sample"].map(sample_order)
    case_profiles = case_profiles.sort_values(
        ["_order", "Max Within-Method SD"], ascending=[True, False]
    ).drop(columns=["_order"])

    return top_samples, case_profiles


# =============================================================================
# 5. FIGURE GENERATORS
# =============================================================================


def _place_non_overlapping_labels(
    ax: plt.Axes,
    items: List[Tuple[float, str]],
    x_pos: float,
    ha: str,
    min_gap_frac: float = 0.055,
    fontsize: int = 8,
) -> None:
    """Spaces out vertical text annotations so nearby sample IDs never overlap."""
    if not items:
        return
    y_min, y_max = ax.get_ylim()
    min_gap = max((y_max - y_min) * min_gap_frac, 0.35)
    sorted_items = sorted(items, key=lambda t: t[0])
    placed_y: List[float] = []
    for y_val, label in sorted_items:
        y_adj = y_val
        if placed_y and (y_adj - placed_y[-1]) < min_gap:
            y_adj = placed_y[-1] + min_gap
        placed_y.append(y_adj)
        ax.text(
            x_pos,
            y_adj,
            label,
            ha=ha,
            va="center",
            fontsize=fontsize,
            color="#222222",
            fontweight="bold",
        )


def plot_paired_slopegraphs(
    df: pd.DataFrame,
    cfg: AnalysisConfig,
    style: PlotStyleConfig,
    output_dir: Path,
    filename_stem: str = "fig1_paired_slopegraphs_ndc",
) -> List[Path]:
    """
    Generates a multi-panel paired slopegraph comparing Manual vs. Digital
    per-slide Inter-Reviewer SD for key clinical parameters.
    """
    apply_matplotlib_theme(style)
    samples = df["Sample"].unique()
    n_params = len(cfg.slopegraph_params)
    ncols = 2
    nrows = int(np.ceil(n_params / ncols))

    fig, axes = plt.subplots(nrows, ncols, figsize=style.slope_figsize, dpi=style.dpi)
    axes_flat = np.atleast_1d(axes).ravel()

    for ax, param in zip(axes_flat, cfg.slopegraph_params):
        mat_d, mat_m = extract_paired_matrices(df, param, samples, cfg)
        sd_d = np.std(mat_d, axis=1, ddof=1)
        sd_m = np.std(mat_m, axis=1, ddof=1)

        left_labels: List[Tuple[float, str]] = []
        right_labels: List[Tuple[float, str]] = []
        for i, sample_id in enumerate(samples):
            is_win = (sd_d[i] <= sd_m[i]) or np.isclose(sd_d[i], sd_m[i])
            color = style.color_digital_win if is_win else style.color_digital_loss
            is_prominent = max(sd_d[i], sd_m[i]) >= style.slope_label_sd_threshold
            alpha = 0.85 if is_prominent else 0.50
            lw = 1.8 if is_prominent else 1.1

            ax.plot(
                [0, 1],
                [sd_m[i], sd_d[i]],
                color=color,
                alpha=alpha,
                linewidth=lw,
                marker="o",
                markersize=4.5,
            )

            if is_prominent:
                left_labels.append((sd_m[i], sample_id)) if sd_m[i] >= sd_d[i] else right_labels.append((sd_d[i], sample_id))

        _place_non_overlapping_labels(ax, left_labels, -0.04, 'right', fontsize=style.annotation_fontsize)
        _place_non_overlapping_labels(ax, right_labels, 1.04, 'left', fontsize=style.annotation_fontsize)
        win_cnt = int(np.sum((sd_d <= sd_m) | np.isclose(sd_d, sd_m)))
        ax.set_xticks([0, 1])
        ax.set_xticklabels(
            ["Manual\n(Light Microscopy)", "Digital\n(Scopio X100/X100HT)"],
            fontsize=style.axis_label_fontsize,
            fontweight="bold",
        )
        ax.set_xlim(-0.35, 1.35)
        ax.set_ylabel("Per-Slide Inter-Reviewer SD (pp)", fontsize=style.axis_label_fontsize)
        ax.set_title(
            f"{param}\n(Digital \u2264 Manual: {win_cnt}/{len(samples)} slides, {100.0 * win_cnt / len(samples):.1f}%)",
            fontsize=style.subtitle_fontsize,
            fontweight="bold",
        )
        ax.grid(axis="y", linestyle="--", alpha=0.4)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    for unused_ax in axes_flat[n_params:]:
        unused_ax.set_visible(False)

    legend_handles = [
        Line2D([0], [0], color=style.color_digital_win, lw=2, marker="o",
               label="Digital SD \u2264 Manual SD (Lower/Equal Variability)"),
        Line2D([0], [0], color=style.color_digital_loss, lw=2, marker="o",
               label="Digital SD > Manual SD (Higher Variability)"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="lower center",
        ncol=2,
        frameon=False,
        fontsize=style.legend_fontsize,
        bbox_to_anchor=(0.5, 0.01),
    )
    fig.suptitle(
        f"Paired Per-Slide Inter-Reviewer SD: Manual vs. Digital (N = {len(samples)} BMA Specimens)",
        fontsize=style.title_fontsize,
        fontweight="bold",
        y=0.98,
    )
    plt.tight_layout(rect=[0, 0.05, 1, 0.95])

    saved_paths = []
    for ext in style.save_formats:
        out_path = output_dir / f"{filename_stem}.{ext}"
        fig.savefig(out_path, dpi=style.dpi)
        saved_paths.append(out_path)
    plt.close(fig)
    return saved_paths


def plot_stacked_lineage_composition(
    df: pd.DataFrame,
    sample_ids: Sequence[str],
    cfg: AnalysisConfig,
    style: PlotStyleConfig,
    output_dir: Path,
    filename_stem: str = "fig2_top_disagreement_stacked_composition",
) -> List[Path]:
    """
    Generates side-by-side Paired 100% Stacked Lineage Composition bar charts
    (Digital R1-R3 vs. Manual R1-R3) for the specified high-disagreement specimens.
    """
    apply_matplotlib_theme(style)
    n_panels = len(sample_ids)
    fig, axes = plt.subplots(1, n_panels, figsize=style.stacked_figsize, dpi=style.dpi, sharey=True)
    axes_list = np.atleast_1d(axes).ravel()

    x_pos = np.array([0.0, 1.0, 2.0, 3.6, 4.6, 5.6])
    x_labels = ["D1", "D2", "D3", "M1", "M2", "M3"]

    for ax, sample_id in zip(axes_list, sample_ids):
        sub = df[df["Sample"] == sample_id].copy()
        site = sub["Site"].iloc[0]

        d_sub = sub[sub["Method"] == cfg.digital_label].sort_values("Reviewer")
        m_sub = sub[sub["Method"] == cfg.manual_label].sort_values("Reviewer")
        ordered = pd.concat([d_sub, m_sub], ignore_index=True)

        totals = ordered[cfg.parameters].sum(axis=1).values
        bottom = np.zeros(len(ordered))

        for lin_name, cols in cfg.lineage_groups.items():
            vals = (ordered[cols].sum(axis=1).values / totals) * 100.0
            ax.bar(
                x_pos,
                vals,
                bottom=bottom,
                width=style.bar_width,
                color=style.lineage_colors.get(lin_name, "#999999"),
                edgecolor="white",
                linewidth=0.5,
                label=lin_name,
            )
            bottom += vals

        ax.axvline(2.8, color="#444444", linestyle="--", linewidth=1.0, alpha=0.7)
        ax.set_xticks(x_pos)
        ax.set_xticklabels(x_labels, fontsize=style.tick_fontsize, fontweight="bold")
        ax.set_title(f"{sample_id} ({site})", fontsize=style.subtitle_fontsize, fontweight="bold", pad=18)
        ax.set_ylim(0, 102)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.text(1.0, 102.5, "Digital", ha="center", va="bottom",
                fontsize=style.tick_fontsize, fontweight="bold", color=style.color_digital_win)
        ax.text(4.6, 102.5, "Manual", ha="center", va="bottom",
                fontsize=style.tick_fontsize, fontweight="bold", color="#555555")

    axes_list[0].set_ylabel("Relative Lineage Composition (%)", fontsize=style.axis_label_fontsize, fontweight="bold")
    handles, labels = axes_list[0].get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        loc="lower center",
        ncol=len(cfg.lineage_groups),
        frameon=False,
        fontsize=style.legend_fontsize,
        bbox_to_anchor=(0.5, 0.01),
    )
    fig.suptitle(
        f"High-Disagreement Specimens (N = {n_panels}): Paired 100% Stacked Lineage Composition",
        fontsize=style.title_fontsize,
        fontweight="bold",
        y=0.99,
    )
    plt.tight_layout(rect=[0, 0.08, 1, 0.93])

    saved_paths = []
    for ext in style.save_formats:
        out_path = output_dir / f"{filename_stem}.{ext}"
        fig.savefig(out_path, dpi=style.dpi)
        saved_paths.append(out_path)
    plt.close(fig)
    return saved_paths


# =============================================================================
# 6. TABLE EXPORT UTILITIES (CSV, STYLED EXCEL, MARKDOWN)
# =============================================================================

def export_tables_to_excel(
    tables: Dict[str, pd.DataFrame],
    excel_path: Path,
    style: PlotStyleConfig,
) -> None:
    """
    Exports all summary tables into a single formatted multi-tab Excel workbook
    using openpyxl styling (header fills, bold text, zebra striping, auto-widths).
    """
    from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
    from openpyxl.utils import get_column_letter

    header_fill = PatternFill(start_color=style.excel_header_bg.lstrip("#"),
                              end_color=style.excel_header_bg.lstrip("#"),
                              fill_type="solid")
    zebra_fill = PatternFill(start_color=style.excel_zebra_bg.lstrip("#"),
                             end_color=style.excel_zebra_bg.lstrip("#"),
                             fill_type="solid")
    header_font = Font(bold=True, color=style.excel_header_fg.lstrip("#"), name="Calibri", size=10.5)
    body_font = Font(name="Calibri", size=10)
    thin_border = Border(bottom=Side(style="thin", color="D9D9D9"))

    with pd.ExcelWriter(excel_path, engine="openpyxl") as writer:
        for sheet_name, table_df in tables.items():
            safe_sheet = sheet_name[:31]
            table_df.to_excel(writer, sheet_name=safe_sheet, index=False)
            ws = writer.sheets[safe_sheet]
            ws.views.sheetView[0].showGridLines = True
            ws.freeze_panes = "B2"

            for col_idx, col_name in enumerate(table_df.columns, start=1):
                cell = ws.cell(row=1, column=col_idx)
                cell.fill = header_fill
                cell.font = header_font
                cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)

                max_val_len = table_df[col_name].astype(str).map(len).max() if not table_df.empty else 10
                col_width = min(max(int(max_val_len) + 3, min(len(str(col_name)) + 3, 24)), 38)
                ws.column_dimensions[get_column_letter(col_idx)].width = col_width

            ws.row_dimensions[1].height = 28

            for row_idx in range(2, len(table_df) + 2):
                is_even = (row_idx % 2) == 0
                for col_idx in range(1, len(table_df.columns) + 1):
                    c = ws.cell(row=row_idx, column=col_idx)
                    c.font = body_font
                    c.border = thin_border
                    if is_even:
                        c.fill = zebra_fill
                    c.alignment = Alignment(
                        horizontal="left" if col_idx <= 3 else "center",
                        vertical="center",
                    )


def export_all_tables(
    tables: Dict[str, pd.DataFrame],
    output_dir: Path,
    style: PlotStyleConfig,
) -> None:
    """Saves each table to individual CSVs, a Markdown report, and a multi-sheet Excel file."""
    output_dir.mkdir(parents=True, exist_ok=True)

    for name, df_tab in tables.items():
        slug = name.lower().replace(" ", "_").replace("-", "_")
        df_tab.to_csv(output_dir / f"{slug}.csv", index=False)

    export_tables_to_excel(tables, output_dir / "ndc_inter_reviewer_tables.xlsx", style)

    md_lines = ["# FDA 510(k) K261910 — Inter-Reviewer Variability Analysis Tables", ""]
    for name, df_tab in tables.items():
        if len(df_tab) > 100:
            continue
        md_lines.append(f"## {name}")
        md_lines.append("")
        md_lines.append(df_tab.to_markdown(index=False))
        md_lines.append("")
    (output_dir / "ndc_summary_tables.md").write_text("\n".join(md_lines), encoding="utf-8")


# =============================================================================
# 7. MAIN PIPELINE ENTRY POINT
# =============================================================================

def run_pipeline(
    input_csv: Path | str,
    output_dir: Path | str = "inter_reviewer_outputs",
    cfg: Optional[AnalysisConfig] = None,
    style: Optional[PlotStyleConfig] = None,
) -> Dict[str, pd.DataFrame]:
    """Executes the end-to-end statistical and visualization pipeline."""
    cfg = cfg or AnalysisConfig()
    style = style or PlotStyleConfig()
    out_path = Path(output_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    df = load_and_clean_data(input_csv, cfg)

    t1_primary = build_primary_summary_table(df, cfg)
    t2_sens_strat = build_sensitivity_and_stratified_table(df, cfg)
    t3_wvb_icsh = build_within_vs_between_and_icsh_summary(df, cfg)
    t4_per_sample = build_icsh_per_sample_table(df, cfg)
    top_samples, t5_case_profiles = rank_high_disagreement_slides(t4_per_sample, cfg)

    tables = {
        "1_Primary_Summary": t1_primary,
        "2_Sensitivity_Stratified": t2_sens_strat,
        "3_Within_vs_Between_ICSH": t3_wvb_icsh,
        "4_Top_Case_Profiles": t5_case_profiles,
        "5_Per_Sample_ICSH_Full": t4_per_sample,
    }

    export_all_tables(tables, out_path, style)
    plot_paired_slopegraphs(df, cfg, style, out_path)
    plot_stacked_lineage_composition(df, top_samples, cfg, style, out_path)

    return tables


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run FDA 510(k) K261910 NDC Inter-Reviewer Variability Analysis."
    )
    parser.add_argument(
        "-i", "--input",
        type=Path,
        default=Path("inter-rev study results cleaning - both methods static.csv"),
        help="Path to input CSV file.",
    )
    parser.add_argument(
        "-o", "--output-dir",
        type=Path,
        default=Path("inter_reviewer_outputs"),
        help="Directory where tables and figures will be saved.",
    )
    parser.add_argument(
        "--no-int005-swap-fix",
        action="store_true",
        help="Disable automatic unswapping of Manual Reviewers 2 and 3 on INT005.",
    )
    parser.add_argument(
        "--bootstraps",
        type=int,
        default=10_000,
        help="Number of slide-level paired bootstrap resamples (default: 10000).",
    )
    return parser.parse_args()


if __name__ == "__main__":
    args = parse_args()
    config = AnalysisConfig(
        fix_int005_manual_swap=not args.no_int005_swap_fix,
        n_bootstrap=args.bootstraps,
    )
    tables_out = run_pipeline(args.input, args.output_dir, cfg=config)
    print(f"Pipeline completed successfully. Outputs saved to: {args.output_dir.resolve()}")
    for t_name, t_df in tables_out.items():
        print(f"  - {t_name}: {t_df.shape[0]} rows x {t_df.shape[1]} cols")
        