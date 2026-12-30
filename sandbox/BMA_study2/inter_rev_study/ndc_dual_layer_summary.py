#!/usr/bin/env python3
"""
Computes the Dual-Layer Summary Framework & Outlier Policy tables for FDA 510(k) K261910
Inter-Reviewer Variability Study and exports formatted Excel tables.

Usage:
    python compute_dual_layer_summary.py \
        --ndc-csv inter_rev_ndc_data.csv \
        --output ndc_dual_layer_summary.xlsx

    # Optional: Append Megakaryocytes (raw counts) row from a similarly structured CSV:
    python compute_dual_layer_summary.py \
        --ndc-csv inter_rev_ndc_data.csv \
        --mk-csv inter_rev_mk_data.csv \
        --mk-col "Megakaryocyte" \
        --output dual_layer_summary_with_mk.xlsx
"""

from __future__ import annotations
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

NDC_CELL_COLUMNS = [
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


def compute_icc_1_1(
    df_method: pd.DataFrame,
    value_col: str,
    sample_col: str = "Sample",
) -> tuple[float, float, float]:
    """
    Computes one-way random-effects intraclass correlation coefficient ICC(1,1)
    and exact F-distribution 95% confidence interval (Shrout & Fleiss, 1979).
    Compatible with nested reviewer designs (does not assume identical raters across slides).
    """
    groups = [
        grp[value_col].dropna().to_numpy(dtype=float)
        for _, grp in df_method.groupby(sample_col, sort=True)
    ]
    if not groups:
        return np.nan, np.nan, np.nan

    rater_counts = {len(g) for g in groups}
    if len(rater_counts) != 1:
        raise ValueError(
            f"Unbalanced reviewer counts across slides for '{value_col}': {rater_counts}"
        )

    Y = np.vstack(groups)  # Shape: (N_slides, k_reviewers)
    N, k = Y.shape
    if N < 2 or k < 2:
        return np.nan, np.nan, np.nan

    grand_mean = np.mean(Y)
    slide_means = np.mean(Y, axis=1)

    bms = k * np.sum((slide_means - grand_mean) ** 2) / (N - 1)
    wms = np.sum((Y - slide_means[:, None]) ** 2) / (N * (k - 1))

    denom = bms + (k - 1) * wms
    if denom == 0.0:
        return np.nan, np.nan, np.nan

    icc = (bms - wms) / denom
    if wms == 0.0:
        return float(icc), np.nan, np.nan

    f_stat = bms / wms
    df1 = N - 1
    df2 = N * (k - 1)
    alpha = 0.05

    f_low = f_stat / stats.f.ppf(1.0 - alpha / 2.0, df1, df2)
    f_high = f_stat / stats.f.ppf(alpha / 2.0, df1, df2)

    ci_low = (f_low - 1.0) / (f_low + k - 1.0)
    ci_high = (f_high - 1.0) / (f_high + k - 1.0)
    return float(icc), float(ci_low), float(ci_high)


def evaluate_parameter(
    df: pd.DataFrame,
    param_col: str,
    unit_label: str,
    n_boot: int = 10_000,
    rng: np.random.Generator | None = None,
    sample_col: str = "Sample",
    method_col: str = "Method",
    display_name: str | None = None,
) -> tuple[dict, dict, pd.DataFrame]:
    """
    Calculates per-slide SDs and all Dual-Layer Summary statistics for one parameter.
    """
    if rng is None:
        rng = np.random.default_rng(42)

    label = display_name or param_col

    grouped = (
        df.groupby([sample_col, method_col])[param_col]
        .agg(
            mean="mean",
            sd=lambda x: float(np.std(x.to_numpy(dtype=float), ddof=1)),
        )
        .unstack(method_col)
    )

    for required_method in ("Digital", "Manual"):
        if ("sd", required_method) not in grouped.columns:
            raise ValueError(
                f"Method '{required_method}' missing for parameter '{param_col}'."
            )

    grouped = grouped.dropna(subset=[("sd", "Digital"), ("sd", "Manual")]).sort_index()
    samples = grouped.index.to_numpy()
    N = len(samples)

    mean_dig = grouped[("mean", "Digital")].to_numpy(dtype=float)
    mean_man = grouped[("mean", "Manual")].to_numpy(dtype=float)
    sd_dig = grouped[("sd", "Digital")].to_numpy(dtype=float)
    sd_man = grouped[("sd", "Manual")].to_numpy(dtype=float)

    delta_sd = sd_dig - sd_man
    win_tie_flags = sd_dig <= (sd_man + 1e-12)

    per_slide_df = pd.DataFrame(
        {
            "Parameter": label,
            "Unit": unit_label,
            "Sample": samples,
            "Digital_Mean": mean_dig,
            "Manual_Mean": mean_man,
            "Digital_SD": sd_dig,
            "Manual_SD": sd_man,
            "Delta_SD_Dig_minus_Man": delta_sd,
            "Digital_Win_or_Tie": win_tie_flags,
        }
    )

    # Medians and IQRs
    med_dig, q1_dig, q3_dig = np.percentile(sd_dig, [50, 25, 75])
    med_man, q1_man, q3_man = np.percentile(sd_man, [50, 25, 75])
    iqr_dig = q3_dig - q1_dig
    iqr_man = q3_man - q1_man

    # Slide-level paired bootstrap 95% CI for Median(Delta SD)
    med_delta = float(np.median(delta_sd))
    boot_idx = rng.integers(0, N, size=(n_boot, N))
    boot_medians = np.median(delta_sd[boot_idx], axis=1)
    ci_low, ci_high = np.percentile(boot_medians, [2.5, 97.5])

    # Slide-level win/tie rate (SD_Digital <= SD_Manual)
    win_tie_count = int(np.sum(win_tie_flags))
    win_tie_pct = 100.0 * win_tie_count / N

    # Pooled Inter-Reviewer SD: sqrt((1/N) * sum(SD_i^2))
    pooled_dig = float(np.sqrt(np.mean(sd_dig**2)))
    pooled_man = float(np.sqrt(np.mean(sd_man**2)))
    delta_pooled = pooled_dig - pooled_man

    # One-way random-effects ICC(1,1)
    df_paired = df[df[sample_col].isin(samples)]
    icc_dig, icc_dig_lo, icc_dig_hi = compute_icc_1_1(
        df_paired[df_paired[method_col] == "Digital"], param_col, sample_col=sample_col
    )
    icc_man, icc_man_lo, icc_man_hi = compute_icc_1_1(
        df_paired[df_paired[method_col] == "Manual"], param_col, sample_col=sample_col
    )

    def fmt_icc(val: float, lo: float, hi: float) -> str:
        if np.isnan(val):
            return "N/A"
        if np.isnan(lo) or np.isnan(hi):
            return f"{val:.3f}"
        return f"{val:.3f} ({lo:.3f}, {hi:.3f})"

    formatted_row = {
        "Parameter": label,
        "Unit": unit_label,
        "N Slides": N,
        "Digital Median SD (Q1–Q3)": f"{med_dig:.2f} ({q1_dig:.2f}–{q3_dig:.2f})",
        "Manual Median SD (Q1–Q3)": f"{med_man:.2f} ({q1_man:.2f}–{q3_man:.2f})",
        "Median Paired ΔSD (95% Bootstrap CI)": f"{med_delta:+.2f} ({ci_low:+.2f}, {ci_high:+.2f})",
        "Slides with SD_D ≤ SD_M": f"{win_tie_count}/{N} ({win_tie_pct:.1f}%)",
        "Digital Pooled SD": round(pooled_dig, 2),
        "Manual Pooled SD": round(pooled_man, 2),
        "Digital ICC(1,1) (95% CI)": fmt_icc(icc_dig, icc_dig_lo, icc_dig_hi),
        "Manual ICC(1,1) (95% CI)": fmt_icc(icc_man, icc_man_lo, icc_man_hi),
    }

    numeric_row = {
        "Parameter": label,
        "Unit": unit_label,
        "N_Slides": N,
        "Digital_Median_SD": med_dig,
        "Digital_Q1_SD": q1_dig,
        "Digital_Q3_SD": q3_dig,
        "Digital_IQR_Width": iqr_dig,
        "Manual_Median_SD": med_man,
        "Manual_Q1_SD": q1_man,
        "Manual_Q3_SD": q3_man,
        "Manual_IQR_Width": iqr_man,
        "Median_Delta_SD": med_delta,
        "Median_Delta_SD_CI_Low": float(ci_low),
        "Median_Delta_SD_CI_High": float(ci_high),
        "Win_Tie_Count": win_tie_count,
        "Win_Tie_Rate_Pct": win_tie_pct,
        "Digital_Pooled_SD": pooled_dig,
        "Manual_Pooled_SD": pooled_man,
        "Delta_Pooled_SD": delta_pooled,
        "Digital_ICC11": icc_dig,
        "Digital_ICC11_CI_Low": icc_dig_lo,
        "Digital_ICC11_CI_High": icc_dig_hi,
        "Manual_ICC11": icc_man,
        "Manual_ICC11_CI_Low": icc_man_lo,
        "Manual_ICC11_CI_High": icc_man_hi,
    }

    return formatted_row, numeric_row, per_slide_df


def export_to_excel(
    formatted_df: pd.DataFrame,
    numeric_df: pd.DataFrame,
    per_slide_df: pd.DataFrame,
    output_path: Path,
    n_boot: int,
    seed: int,
) -> None:
    """Exports formatted and raw numeric Dual-Layer tables to an Excel workbook."""
    wb = Workbook()
    wb.remove(wb.active)

    header_fill = PatternFill(start_color="1F4E78", end_color="1F4E78", fill_type="solid")
    header_font = Font(name="Calibri", size=11, bold=True, color="FFFFFF")
    body_font = Font(name="Calibri", size=10, bold=False, color="000000")
    note_font = Font(name="Calibri", size=9, italic=True, color="333333")
    alt_fill = PatternFill(start_color="F2F6FA", end_color="F2F6FA", fill_type="solid")
    thin_side = Side(border_style="thin", color="D9D9D9")
    med_bottom = Side(border_style="medium", color="1F4E78")
    cell_border = Border(left=thin_side, right=thin_side, top=thin_side, bottom=thin_side)

    def write_styled_sheet(ws, df_sheet, float_fmt="0.00", footnotes=None, freeze="B2"):
        for col_idx, col_name in enumerate(df_sheet.columns, start=1):
            cell = ws.cell(row=1, column=col_idx, value=col_name)
            cell.fill = header_fill
            cell.font = header_font
            cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
            cell.border = Border(
                left=thin_side, right=thin_side, top=thin_side, bottom=med_bottom
            )
        ws.row_dimensions[1].height = 30

        for row_idx, row_vals in enumerate(df_sheet.itertuples(index=False), start=2):
            is_even = row_idx % 2 == 0
            for col_idx, val in enumerate(row_vals, start=1):
                if isinstance(val, (float, np.floating)) and np.isnan(val):
                    write_val = None
                elif isinstance(val, np.integer):
                    write_val = int(val)
                elif isinstance(val, np.floating):
                    write_val = float(val)
                elif isinstance(val, (np.bool_, bool)):
                    write_val = bool(val)
                else:
                    write_val = val

                cell = ws.cell(row=row_idx, column=col_idx, value=write_val)
                cell.font = body_font
                cell.border = cell_border
                if is_even:
                    cell.fill = alt_fill

                col_header = df_sheet.columns[col_idx - 1]
                if col_idx == 1:
                    cell.alignment = Alignment(horizontal="left", vertical="center")
                elif isinstance(write_val, float):
                    cell.alignment = Alignment(horizontal="right", vertical="center")
                    if "ICC" in col_header:
                        cell.number_format = "0.000"
                    elif "Pct" in col_header:
                        cell.number_format = "0.0"
                    else:
                        cell.number_format = float_fmt
                elif isinstance(write_val, int) and not isinstance(write_val, bool):
                    cell.alignment = Alignment(horizontal="center", vertical="center")
                    cell.number_format = "0"
                else:
                    cell.alignment = Alignment(horizontal="center", vertical="center")

        for col_idx, col_name in enumerate(df_sheet.columns, start=1):
            col_letter = get_column_letter(col_idx)
            sample_lengths = [
                len(str(v))
                for v in df_sheet.iloc[:, col_idx - 1].astype(str).values[:200]
            ]
            max_data_len = max(sample_lengths) if sample_lengths else 10
            header_len = max(len(line) for line in str(col_name).split("\n"))
            width = min(max(max_data_len + 4, min(header_len + 3, 28), 12), 40)
            ws.column_dimensions[col_letter].width = width

        if footnotes:
            start_row = len(df_sheet) + 3
            for offset, note in enumerate(footnotes):
                ncell = ws.cell(row=start_row + offset, column=1, value=note)
                ncell.font = note_font

        ws.freeze_panes = freeze

    ws1 = wb.create_sheet(title="Dual_Layer_Summary")
    footnotes = [
        "Notes:",
        "1. All slides (including high-disagreement specimens) are retained per the Dual-Layer Summary Framework & Outlier Policy.",
        "2. Per-Slide SD (SD_i,m) is the sample standard deviation (ddof = 1) across the 3 independent reviewers per slide and modality.",
        f"3. Median Paired ΔSD = Median(SD_i,Digital - SD_i,Manual); 95% CI via {n_boot:,} slide-level paired percentile bootstrap resamples (seed = {seed}).",
        "4. Pooled Inter-Reviewer SD = sqrt((1/N) * sum(SD_i,m^2)).",
        "5. ICC(1,1) = One-way random-effects absolute-agreement intraclass correlation coefficient with exact F-test 95% CI.",
    ]
    write_styled_sheet(ws1, formatted_df, float_fmt="0.00", footnotes=footnotes, freeze="B2")

    ws2 = wb.create_sheet(title="Summary_Numeric")
    write_styled_sheet(ws2, numeric_df, float_fmt="0.0000", freeze="B2")

    ws3 = wb.create_sheet(title="Per_Slide_SD")
    write_styled_sheet(ws3, per_slide_df, float_fmt="0.0000", freeze="D2")

    ndc_only = per_slide_df[per_slide_df["Unit"] == "% points"]
    if not ndc_only.empty:
        ndc_params = [p for p in formatted_df["Parameter"] if p in ndc_only["Parameter"].unique()]
        delta_matrix = (
            ndc_only.pivot(index="Sample", columns="Parameter", values="Delta_SD_Dig_minus_Man")
            .reindex(columns=ndc_params)
            .reset_index()
        )
        ws4 = wb.create_sheet(title="Per_Slide_Delta_SD_Matrix")
        write_styled_sheet(ws4, delta_matrix, float_fmt="+0.00;-0.00;0.00", freeze="B2")

    wb.save(output_path)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Compute Dual-Layer Inter-Reviewer Variability Summary and export to Excel."
    )
    parser.add_argument(
        "--ndc-csv",
        type=Path,
        default=Path("inter_rev_ndc_data.csv"),
        help="Path to NDC input CSV file.",
    )
    parser.add_argument(
        "--mk-csv",
        type=Path,
        default=None,
        help="Optional path to Megakaryocyte (MK) input CSV file to append as a raw-counts row.",
    )
    parser.add_argument(
        "--mk-col",
        type=str,
        default="Megakaryocyte",
        help="Column name for raw MK counts in --mk-csv.",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("ndc_dual_layer_summary.xlsx"),
        help="Output Excel workbook path.",
    )
    parser.add_argument(
        "--n-boot",
        type=int,
        default=10_000,
        help="Number of slide-level paired bootstrap resamples for Median ΔSD 95%% CI.",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=42,
        help="Random seed for bootstrap reproducibility.",
    )
    args = parser.parse_args()

    df_ndc = pd.read_csv(args.ndc_csv)
    present_cols = [c for c in NDC_CELL_COLUMNS if c in df_ndc.columns]
    if not present_cols:
        raise ValueError(f"None of the expected NDC cell columns were found in {args.ndc_csv}.")

    rng = np.random.default_rng(args.seed)
    formatted_rows, numeric_rows, per_slide_frames = [], [], []

    for col in present_cols:
        f_row, n_row, ps_df = evaluate_parameter(
            df_ndc,
            param_col=col,
            unit_label="% points",
            n_boot=args.n_boot,
            rng=rng,
        )
        formatted_rows.append(f_row)
        numeric_rows.append(n_row)
        per_slide_frames.append(ps_df)

    if args.mk_csv is not None:
        df_mk = pd.read_csv(args.mk_csv)
        f_row, n_row, ps_df = evaluate_parameter(
            df_mk,
            param_col=args.mk_col,
            unit_label="raw counts",
            n_boot=args.n_boot,
            rng=rng,
            display_name="Megakaryocytes (MK)",
        )
        formatted_rows.append(f_row)
        numeric_rows.append(n_row)
        per_slide_frames.append(ps_df)

    export_to_excel(
        formatted_df=pd.DataFrame(formatted_rows),
        numeric_df=pd.DataFrame(numeric_rows),
        per_slide_df=pd.concat(per_slide_frames, ignore_index=True),
        output_path=args.output,
        n_boot=args.n_boot,
        seed=args.seed,
    )
    print(f"Successfully saved Dual-Layer Summary workbook to: {args.output}")


if __name__ == "__main__":
    main()
