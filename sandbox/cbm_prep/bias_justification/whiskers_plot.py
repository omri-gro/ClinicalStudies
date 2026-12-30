import pandas as pd
import numpy as np
from statsmodels.stats.proportion import proportion_confint
import matplotlib.pyplot as plt
import seaborn as sns
import re
import warnings
from matplotlib.backends.backend_pdf import PdfPages

warnings.filterwarnings('ignore')

# ==========================================
# CONFIGURATION TOGGLES
# ==========================================
FILTER_MIN_300_WBC = False         # Set to True to require >= 300 WBC on all manual reviews
FILTER_NO_TECHNICAL_FLAG = True    # Set to False to include samples with Technical Flag == True
ALLOW_INCOMPLETE_REVIEWS = False   # Set to True to salvage single/partial reviewer data

GENERATE_WHISKER_PLOTS = True      # Add a horizontal-whisker plot page for each parameter
WHISKERS_ONLY_DISCORDANT = True    # True = whiskers on Discordant & Arbitrated only (avoids clutter)
WHISKERS_ONLY_HIGH = True          # True = whiskers when [abs(Rev1 - Rev2) >= 2.0] only (avoids clutter)
SAVE_WHISKER_PNGS = True           # Also save standalone 300-DPI PNGs for PowerPoint slides

FILE_PATH = "CBM Study Line Data.xlsx"
# ==========================================


# --- Helper Functions ---
def deming_regression(x, y, variance_ratio=2.5):
    """Calculates Deming regression slope and intercept."""
    if len(x) < 2:
        return np.nan, np.nan
    cov_mat = np.cov(x, y)
    s_xx, s_yy, s_xy = cov_mat[0, 0], cov_mat[1, 1], cov_mat[0, 1]
    if s_xy == 0:
        return np.nan, np.nan
    term = np.sqrt((s_yy - variance_ratio * s_xx) ** 2 + 4 * variance_ratio * s_xy ** 2)
    slope = (s_yy - variance_ratio * s_xx + term) / (2 * s_xy)
    intercept = np.mean(y) - slope * np.mean(x)
    return slope, intercept


def calculate_rumke_limits(pct, n_cells):
    """Calculates 95% Clopper-Pearson (Beta) binomial limits."""
    if pd.isna(pct) or pd.isna(n_cells) or n_cells <= 0:
        return np.nan, np.nan
    count = int(np.clip(round((pct / 100.0) * n_cells), 0, n_cells))
    ci_low, ci_high = proportion_confint(count, int(n_cells), alpha=0.05, method='beta')
    return ci_low * 100, ci_high * 100


def calculate_icc_oneway(rev1, rev2):
    """
    Calculates one-way random effects ICC(1,1) for paired interchangeable reviewers (k=2).
    """
    valid = pd.DataFrame({'r1': rev1, 'r2': rev2}).dropna()
    n = len(valid)
    if n < 2:
        return np.nan
    r1 = valid['r1'].to_numpy(dtype=float)
    r2 = valid['r2'].to_numpy(dtype=float)

    row_means = (r1 + r2) / 2.0
    grand_mean = np.mean(np.concatenate([r1, r2]))

    ms_between = 2.0 * np.sum((row_means - grand_mean) ** 2) / (n - 1)
    ms_within = np.sum((r1 - r2) ** 2) / (2.0 * n)

    if (ms_between + ms_within) == 0:
        return np.nan
    return (ms_between - ms_within) / (ms_between + ms_within)


def get_site(sample_id):
    """Extracts the clinical site prefix from the sample ID."""
    match = re.match(r"^[A-Za-z]+", str(sample_id))
    return match.group(0) if match else "Unknown"


# --- Core Pipeline Functions ---
def load_data(file_path, filter_tech_flag):
    """Loads Device (CBM) and Reference datasets, applying baseline filters."""
    df_cbm = pd.read_excel(file_path, 'CBM')
    if filter_tech_flag:
        df_cbm = df_cbm[df_cbm['Technical Flag (any type)'] == False].copy()
    df_man = pd.read_excel(file_path, 'Manual Microscope')
    return df_cbm, df_man


def build_reference_dataset(df_man, param_name, filter_min_300, allow_incomplete):
    """
    Parses manual reference data to determine concordance tiers, final reference truth,
    and individual pre-arbitration reviewer values (Rev1_Val, Rev2_Val) for whisker plots.
    """
    records = []
    for sample, group in df_man.groupby('Sample'):
        if filter_min_300 and not (group['Total WBC'] >= 300).all():
            continue

        revs = group[group['Reviewer'].str.contains('Rev', case=False, na=False)]
        arb = group[group['Reviewer'].str.contains('Arbitrator', case=False, na=False)]

        val1, val2 = np.nan, np.nan

        if not allow_incomplete:
            if len(revs) >= 2:
                row1, row2 = revs.iloc[0], revs.iloc[1]
                if param_name not in row1 or param_name not in row2:
                    continue

                val1, val2 = row1[param_name], row2[param_name]
                wbc1, wbc2 = row1['Total WBC'], row2['Total WBC']
                if pd.isna(val1) or pd.isna(val2):
                    continue

                ci_low_rev1, ci_high_rev1 = calculate_rumke_limits(val1, wbc1)
                is_concordant = (val2 >= ci_low_rev1) and (val2 <= ci_high_rev1)

                if len(arb) > 0:
                    tier = "Arbitrated"
                    ref_val = arb.iloc[0][param_name]
                    ref_n = arb.iloc[0]['Total WBC']
                else:
                    tier = "Concordant" if is_concordant else "Discordant"
                    ref_val = (val1 + val2) / 2.0
                    ref_n = wbc1 + wbc2

                records.append({
                    'Sample': sample,
                    'Site': get_site(sample),
                    'Reference_Tier': tier,
                    'Ref_Val': ref_val,
                    'Ref_N': ref_n,
                    'Rev1_Val': val1,
                    'Rev2_Val': val2
                })
        else:
            if len(revs) >= 2:
                row1, row2 = revs.iloc[0], revs.iloc[1]
                val1 = row1.get(param_name, np.nan)
                val2 = row2.get(param_name, np.nan)
                wbc1 = row1.get('Total WBC', np.nan)

                if pd.notna(val1) and pd.notna(val2) and pd.notna(wbc1):
                    ci_low_rev1, ci_high_rev1 = calculate_rumke_limits(val1, wbc1)
                    is_concordant = (val2 >= ci_low_rev1) and (val2 <= ci_high_rev1)
                else:
                    is_concordant = False
            else:
                if len(revs) == 1:
                    val1 = revs.iloc[0].get(param_name, np.nan)
                is_concordant = False

            if len(arb) > 0 and pd.notna(arb.iloc[0].get(param_name, np.nan)):
                tier = "Arbitrated"
                ref_val = arb.iloc[0][param_name]
                ref_n = arb.iloc[0]['Total WBC']
            else:
                tier = "Concordant" if is_concordant else "Discordant"
                ref_val = revs[param_name].mean()
                ref_n = revs['Total WBC'].sum()

            if pd.notna(ref_val):
                records.append({
                    'Sample': sample,
                    'Site': get_site(sample),
                    'Reference_Tier': tier,
                    'Ref_Val': ref_val,
                    'Ref_N': ref_n,
                    'Rev1_Val': val1,
                    'Rev2_Val': val2
                })

    return pd.DataFrame(records)


def calculate_metrics(df_merged, clinical_threshold):
    """Calculates FDA-aligned biostatistics (Regression, Bias, ICC, PPA/NPA)."""
    n_total = len(df_merged)
    n_conc = len(df_merged[df_merged['Reference_Tier'] == 'Concordant'])
    pct_conc = (n_conc / n_total) * 100 if n_total > 0 else np.nan

    slope, intercept = deming_regression(df_merged['Ref_Val'], df_merged['Device_Val'], variance_ratio=2.5)
    icc = calculate_icc_oneway(df_merged['Rev1_Val'], df_merged['Rev2_Val'])

    tiers = df_merged.groupby('Reference_Tier')['Abs_Bias'].agg(['count', 'mean']).to_dict('index')
    conc_bias = tiers.get('Concordant', {}).get('mean', np.nan)
    disc_bias = tiers.get('Discordant', {}).get('mean', np.nan)
    arb_bias = tiers.get('Arbitrated', {}).get('mean', np.nan)

    # Raw Concordance
    ref_pos = df_merged['Ref_Val'] > clinical_threshold
    ref_neg = df_merged['Ref_Val'] <= clinical_threshold
    dev_pos = df_merged['Device_Val'] > clinical_threshold
    dev_neg = df_merged['Device_Val'] <= clinical_threshold

    tp_raw = (ref_pos & dev_pos).sum()
    fn_raw = (ref_pos & dev_neg).sum()
    tn_raw = (ref_neg & dev_neg).sum()
    fp_raw = (ref_neg & dev_pos).sum()

    # Post-Hoc Adjudication (Rümke Tolerance Band)
    df_merged['Ref_CI_Low'] = df_merged.apply(lambda r: calculate_rumke_limits(r['Ref_Val'], r['Ref_N'])[0], axis=1)
    df_merged['Ref_CI_High'] = df_merged.apply(lambda r: calculate_rumke_limits(r['Ref_Val'], r['Ref_N'])[1], axis=1)

    fp_in_noise, fn_in_noise = 0, 0
    for _, row in df_merged.iterrows():
        is_ref_pos = row['Ref_Val'] > clinical_threshold
        is_dev_pos = row['Device_Val'] > clinical_threshold

        if not is_ref_pos and is_dev_pos and (row['Device_Val'] <= row['Ref_CI_High']):
            fp_in_noise += 1
        elif is_ref_pos and not is_dev_pos and (row['Device_Val'] >= row['Ref_CI_Low']):
            fn_in_noise += 1

    tp_adj = tp_raw + fn_in_noise
    fn_adj = fn_raw - fn_in_noise
    tn_adj = tn_raw + fp_in_noise
    fp_adj = fp_raw - fp_in_noise

    ppa_adj = tp_adj / (tp_adj + fn_adj) * 100 if (tp_adj + fn_adj) > 0 else np.nan
    npa_adj = tn_adj / (tn_adj + fp_adj) * 100 if (tn_adj + fp_adj) > 0 else np.nan

    return {
        'N': n_total,
        '% Concordant': pct_conc,
        'Rev_ICC': icc,
        'Threshold': f"> {clinical_threshold}%",
        'Slope': slope,
        'Conc_Bias': conc_bias,
        'Disc_Bias': disc_bias,
        'Arb_Bias': arb_bias,
        'Adj_PPA': ppa_adj,
        'Adj_NPA': npa_adj
    }


def generate_and_save_plot(df_merged, param_name, clinical_threshold, metrics, pdf):
    """Generates the multi-variable site/concordance scatter plot and saves it to the PDF."""
    fig = plt.figure(figsize=(12, 8))
    sns.set_theme(style="whitegrid")

    markers = {'Concordant': 'o', 'Discordant': 'X', 'Arbitrated': '^'}
    present_tiers = df_merged['Reference_Tier'].unique()
    current_markers = {k: v for k, v in markers.items() if k in present_tiers}

    sns.scatterplot(
        data=df_merged, x='Ref_Val', y='Device_Val',
        hue='Site', style='Reference_Tier',
        markers=current_markers, s=110, alpha=0.8, palette='tab10'
    )

    max_val = max(df_merged['Ref_Val'].max(), df_merged['Device_Val'].max())
    if pd.isna(max_val):
        max_val = 10
    max_val += max_val * 0.05 + 0.1

    plt.plot([0, max_val], [0, max_val], 'k--', alpha=0.5, label='Identity Line')
    plt.axvline(x=clinical_threshold, color='red', linestyle=':', alpha=0.6, label=f'Threshold ({clinical_threshold}%)')
    plt.axhline(y=clinical_threshold, color='red', linestyle=':', alpha=0.6)

    x_label_suffix = " [>= 300 WBC]" if FILTER_MIN_300_WBC else ""
    plt.xlabel(f'Manual Reference {param_name} (%){x_label_suffix}', fontsize=12)
    plt.ylabel(f'Device {param_name} (%)', fontsize=12)

    title_suffix = " (Filtered N>=300)" if FILTER_MIN_300_WBC else ""
    plt.title(
        f'Device vs Reference: {param_name}{title_suffix}\n'
        f'N = {metrics["N"]} | Concordant = {metrics["% Concordant"]:.1f}% | Inter-Reviewer ICC = {metrics["Rev_ICC"]:.3f}\n'
        f'Agreement Within Statistical Limits: PPA {metrics["Adj_PPA"]:.1f}% | NPA {metrics["Adj_NPA"]:.1f}%',
        fontsize=13
    )

    plt.legend(bbox_to_anchor=(1.02, 1), loc='upper left', borderaxespad=0.)
    plt.tight_layout()

    pdf.savefig(fig)
    plt.close(fig)


def generate_and_save_whisker_plot(
    df_merged, param_name, clinical_threshold, metrics, pdf,
    only_discordant_whiskers=True, only_high_whiskers=False, save_png=False
):
    """
    Generates a horizontal-whisker plot showing inter-reviewer spread (Rev 1 <-> Rev 2)
    along the X-axis against CBM Analyzer readings on the Y-axis.
    Whiskers crossing the 45-degree identity line indicate CBM landed between the two reviewers.
    """
    fig, ax = plt.subplots(figsize=(11, 8))
    sns.set_theme(style="whitegrid")

    df_plot = df_merged.copy()
    df_plot['Rev_Min'] = np.minimum(df_plot['Rev1_Val'], df_plot['Rev2_Val'])
    df_plot['Rev_Max'] = np.maximum(df_plot['Rev1_Val'], df_plot['Rev2_Val'])

    # Separate tiers for clean visual layering
    df_conc = df_plot[df_plot['Reference_Tier'] == 'Concordant']
    df_disc = df_plot[df_plot['Reference_Tier'] == 'Discordant']
    df_arb = df_plot[df_plot['Reference_Tier'] == 'Arbitrated']

    # 1. Plot Concordant points as muted background dots
    if len(df_conc) > 0:
        if not only_discordant_whiskers:
            valid_c = df_conc.dropna(subset=['Rev_Min', 'Rev_Max'])
            ax.hlines(
                y=valid_c['Device_Val'], xmin=valid_c['Rev_Min'], xmax=valid_c['Rev_Max'],
                color='#B0BEC5', alpha=0.35, linewidth=1.0, zorder=1
            )
        ax.scatter(
            df_conc['Ref_Val'], df_conc['Device_Val'],
            color='#90A4AE', marker='o', s=40, alpha=0.45,
            label=f'Concordant Reference (N={len(df_conc)})', zorder=2
        )

    # 2. Plot Discordant points + horizontal Rev1 <-> Rev2 whiskers
    if len(df_disc) > 0:
        valid_d = df_disc.dropna(subset=['Rev_Min', 'Rev_Max'])
        if only_high_whiskers:
            valid_d = valid_d[(valid_d['Rev_Max'] - valid_d['Rev_Min']) >= 3.0]
        if len(valid_d) > 0:
            ax.hlines(
                y=valid_d['Device_Val'], xmin=valid_d['Rev_Min'], xmax=valid_d['Rev_Max'],
                color='#1B365D', alpha=0.55, linewidth=1.6, zorder=3,
                label='Inter-Reviewer Spread (Rev 1 \u2194 Rev 2)'
            )
            # Small vertical end-caps on each whisker
            ax.scatter(valid_d['Rev_Min'], valid_d['Device_Val'], color='#1B365D', marker='|', s=35, alpha=0.7, zorder=3)
            ax.scatter(valid_d['Rev_Max'], valid_d['Device_Val'], color='#1B365D', marker='|', s=35, alpha=0.7, zorder=3)

        ax.scatter(
            df_disc['Ref_Val'], df_disc['Device_Val'],
            color='#1B365D', marker='X', s=85, alpha=0.9, edgecolors='white', linewidth=0.5,
            label=f'Discordant Mean (N={len(df_disc)})', zorder=4
        )

    # 3. Plot Arbitrated points + pre-arbitration Rev1 <-> Rev2 whiskers
    if len(df_arb) > 0:
        valid_a = df_arb.dropna(subset=['Rev_Min', 'Rev_Max'])
        if len(valid_a) > 0:
            ax.hlines(
                y=valid_a['Device_Val'], xmin=valid_a['Rev_Min'], xmax=valid_a['Rev_Max'],
                color='#E6007E', alpha=0.55, linewidth=1.8, linestyle='-', zorder=4,
                label='Pre-Arbitration Spread (Rev 1 \u2194 Rev 2)'
            )
            ax.scatter(valid_a['Rev_Min'], valid_a['Device_Val'], color='#E6007E', marker='|', s=40, alpha=0.8, zorder=4)
            ax.scatter(valid_a['Rev_Max'], valid_a['Device_Val'], color='#E6007E', marker='|', s=40, alpha=0.8, zorder=4)

        ax.scatter(
            df_arb['Ref_Val'], df_arb['Device_Val'],
            color='#E6007E', marker='^', s=105, alpha=0.95, edgecolors='white', linewidth=0.6,
            label=f'Arbitrated Reference (N={len(df_arb)})', zorder=5
        )

    # Axis limits covering whiskers too so nothing clips
    max_val = np.nanmax([
        df_plot['Ref_Val'].max(),
        df_plot['Device_Val'].max(),
        df_plot['Rev_Max'].max()
    ])
    if pd.isna(max_val) or max_val <= 0:
        max_val = 10.0
    max_val = max_val * 1.06 + 0.3

    # 45-degree Identity Line & Clinical Thresholds
    ax.plot([0, max_val], [0, max_val], color='#37474F', linestyle='--', linewidth=1.3, alpha=0.7, label='Identity Line (y = x)', zorder=1)
    if clinical_threshold > 0:
        ax.axvline(x=clinical_threshold, color='#D32F2F', linestyle=':', alpha=0.55, label=f'Clinical Threshold ({clinical_threshold}%)', zorder=1)
        ax.axhline(y=clinical_threshold, color='#D32F2F', linestyle=':', alpha=0.55, zorder=1)

    ax.set_xlim(-0.3, max_val)
    ax.set_ylim(-0.3, max_val)

    # Calculate how often CBM falls strictly between Rev 1 and Rev 2 on Discordant/Arbitrated slides
    non_conc = df_plot[df_plot['Reference_Tier'].isin(['Discordant', 'Arbitrated'])].dropna(subset=['Rev_Min', 'Rev_Max'])
    n_between = ((non_conc['Device_Val'] >= non_conc['Rev_Min']) & (non_conc['Device_Val'] <= non_conc['Rev_Max'])).sum()
    pct_between = (n_between / len(non_conc) * 100) if len(non_conc) > 0 else np.nan

    # Callout Box for FDA slide clarity
    callout_text = (
        f"Inter-Reviewer ICC(1,1): {metrics['Rev_ICC']:.3f}\n"
        f"Discordant / Arbitrated: {len(non_conc)}/{metrics['N']} ({100 - metrics['% Concordant']:.1f}%)\n"
        f"CBM Between Rev 1 & Rev 2: {n_between}/{len(non_conc)} ({pct_between:.1f}%)"
    )
    ax.text(
        0.02, 0.97, callout_text, transform=ax.transAxes,
        fontsize=10.5, verticalalignment='top',
        bbox=dict(boxstyle='round,pad=0.5', facecolor='white', edgecolor='#1B365D', alpha=0.92)
    )

    ax.set_xlabel(f'Manual Reference {param_name} (%) — Whiskers Show Rev 1 \u2194 Rev 2 Range', fontsize=12)
    ax.set_ylabel(f'CBM Analyzer {param_name} (%)', fontsize=12)
    ax.set_title(
        f'Inter-Reviewer Variability vs. CBM Analyzer: {param_name}\n'
        f'Whiskers Crossing the Identity Line Indicate CBM Fell Between the Two Human Reviewers',
        fontsize=13, fontweight='bold', pad=12
    )

    ax.legend(loc='lower right', frameon=True, facecolor='white', framealpha=0.92, fontsize=9.5)
    plt.tight_layout()

    pdf.savefig(fig)
    if save_png:
        safe_name = param_name.replace(" ", "_").lower()
        fig.savefig(rf'results/{safe_name}_whisker_plot.png', dpi=300)
    plt.close(fig)


# --- Main Execution ---
def main():
    print("Loading data...")
    df_cbm, df_man = load_data(FILE_PATH, FILTER_NO_TECHNICAL_FLAG)

    # Adjust parameters & thresholds as needed
    params_to_run = [
        ('LGL', 5.0),
        ('Myelocyte', 1.0),
        ('Blast', 1.0),
        ('Promyelocyte', 1.0),
        ('Metamyelocyte', 2.0),
        ('Abnormal Lymphocyte', 1.0),
        ('nRBC', 0.0),
        ('Plasma cell', 1.0)
    ]

    summary_results = []
    pdf_path = (
        rf"results/"
        rf"Analysis_Plots_WBC300-{FILTER_MIN_300_WBC}"
        rf"_TechFlag-{not FILTER_NO_TECHNICAL_FLAG}"
        rf"_IncRev-{ALLOW_INCOMPLETE_REVIEWS}.pdf"
    )

    print(f"Generating analysis and saving plots to {pdf_path}...")

    with PdfPages(pdf_path) as pdf:
        for param_name, clinical_threshold in params_to_run:
            # 1. Build Reference Dataset (now includes Rev1_Val and Rev2_Val)
            df_study = build_reference_dataset(df_man, param_name, FILTER_MIN_300_WBC, ALLOW_INCOMPLETE_REVIEWS)
            if len(df_study) == 0:
                print(f"Skipping {param_name}: No samples left after filters.")
                continue

            # 2. Merge with Device
            df_merged = pd.merge(df_study, df_cbm[['Sample', param_name]], on='Sample', how='inner')
            df_merged.rename(columns={param_name: 'Device_Val'}, inplace=True)
            df_merged.dropna(subset=['Device_Val', 'Ref_Val'], inplace=True)
            df_merged['Abs_Bias'] = np.abs(df_merged['Device_Val'] - df_merged['Ref_Val'])

            # 3. Calculate Metrics
            metrics = calculate_metrics(df_merged, clinical_threshold)
            summary_entry = {'Parameter': param_name}
            summary_entry.update(metrics)
            summary_results.append(summary_entry)

            # 4. Generate Standard Scatter Plot
            generate_and_save_plot(df_merged, param_name, clinical_threshold, metrics, pdf)

            # 5. Generate Horizontal-Whisker Plot (if toggled on)
            if GENERATE_WHISKER_PLOTS:
                generate_and_save_whisker_plot(
                    df_merged, param_name, clinical_threshold, metrics, pdf,
                    only_discordant_whiskers=WHISKERS_ONLY_DISCORDANT,
                    only_high_whiskers=WHISKERS_ONLY_HIGH,
                    save_png=SAVE_WHISKER_PNGS
                )

    print("\n--- Final Summary Table ---")
    df_res = pd.DataFrame(summary_results).round(3)
    print(df_res.to_string(index=False))


if __name__ == "__main__":
    main()
