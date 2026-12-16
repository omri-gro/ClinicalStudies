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
FILTER_MIN_300_WBC = False  # Set to False to include all manual counts regardless of WBC
FILTER_NO_TECHNICAL_FLAG = True  # Set to False to include samples even if Technical Flag is True
ALLOW_INCOMPLETE_REVIEWS = True  # Set to True to include missing/single reviewer data (matches historical N totals)
FILE_PATH = "CBM Study Line Data.xlsx"


# ==========================================

# --- Helper Functions ---
def deming_regression(x, y, variance_ratio=2.5):
    """Calculates Deming regression slope and intercept."""
    if len(x) < 2: return np.nan, np.nan
    cov_mat = np.cov(x, y)
    s_xx = cov_mat[0, 0]
    s_yy = cov_mat[1, 1]
    s_xy = cov_mat[0, 1]
    if s_xy == 0: return np.nan, np.nan
    term = np.sqrt((s_yy - variance_ratio * s_xx) ** 2 + 4 * variance_ratio * s_xy ** 2)
    slope = (s_yy - variance_ratio * s_xx + term) / (2 * s_xy)
    intercept = np.mean(y) - slope * np.mean(x)
    return slope, intercept


def calculate_rumke_limits(pct, n_cells):
    """Calculates 95% Clopper-Pearson (Beta) binomial limits."""
    if pd.isna(pct) or pd.isna(n_cells) or n_cells <= 0: return np.nan, np.nan
    count = int(np.clip(round((pct / 100.0) * n_cells), 0, n_cells))
    ci_low, ci_high = proportion_confint(count, int(n_cells), alpha=0.05, method='beta')
    return ci_low * 100, ci_high * 100


def get_site(sample_id):
    """Extracts the clinical site string from the sample ID."""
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
    """Parses manual reference data to determine concordance tiers and final pooled truth."""
    records = []
    for sample, group in df_man.groupby('Sample'):
        if filter_min_300 and not (group['Total WBC'] >= 300).all():
            continue

        revs = group[group['Reviewer'].str.contains('Rev', case=False, na=False)]
        arb = group[group['Reviewer'].str.contains('Arbitrator', case=False, na=False)]

        if not allow_incomplete:
            # STRICT MODE: Requires 2 valid frontline reviewers
            if len(revs) >= 2:
                row1, row2 = revs.iloc[0], revs.iloc[1]
                if param_name not in row1 or param_name not in row2: continue

                val1, val2 = row1[param_name], row2[param_name]
                wbc1, wbc2 = row1['Total WBC'], row2['Total WBC']

                if pd.isna(val1) or pd.isna(val2): continue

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
                    'Ref_N': ref_n
                })
        else:
            # RELAXED MODE: Salvages incomplete reviewer data
            if len(revs) >= 2:
                row1, row2 = revs.iloc[0], revs.iloc[1]
                val1 = row1.get(param_name, np.nan)
                val2 = row2.get(param_name, np.nan)
                wbc1 = row1.get('Total WBC', np.nan)

                if pd.notna(val1) and pd.notna(val2) and pd.notna(wbc1):
                    ci_low_rev1, ci_high_rev1 = calculate_rumke_limits(val1, wbc1)
                    is_concordant = (val2 >= ci_low_rev1) and (val2 <= ci_high_rev1)
                else:
                    is_concordant = False  # Force to discordant if data missing
            else:
                is_concordant = False

            # Establish Reference Value using nanmean
            if len(arb) > 0 and pd.notna(arb.iloc[0].get(param_name, np.nan)):
                tier = "Arbitrated"
                ref_val = arb.iloc[0][param_name]
                ref_n = arb.iloc[0]['Total WBC']
            else:
                tier = "Concordant" if is_concordant else "Discordant"
                ref_val = revs[param_name].mean()  # Safely ignores NaNs
                ref_n = revs['Total WBC'].sum()

            if pd.notna(ref_val):
                records.append({
                    'Sample': sample,
                    'Site': get_site(sample),
                    'Reference_Tier': tier,
                    'Ref_Val': ref_val,
                    'Ref_N': ref_n
                })

    return pd.DataFrame(records)


def calculate_metrics(df_merged, clinical_threshold):
    """Calculates all FDA-aligned biostatistics (Regression, Bias, PPA/NPA)."""
    n_total = len(df_merged)
    n_conc = len(df_merged[df_merged['Reference_Tier'] == 'Concordant'])
    pct_conc = (n_conc / n_total) * 100 if n_total > 0 else np.nan

    slope, intercept = deming_regression(df_merged['Ref_Val'], df_merged['Device_Val'], variance_ratio=2.5)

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

    # Post-Hoc Adjudication (Tolerance Bands)
    df_merged['Ref_CI_Low'] = df_merged.apply(lambda r: calculate_rumke_limits(r['Ref_Val'], r['Ref_N'])[0], axis=1)
    df_merged['Ref_CI_High'] = df_merged.apply(lambda r: calculate_rumke_limits(r['Ref_Val'], r['Ref_N'])[1], axis=1)

    fp_in_noise, fn_in_noise = 0, 0
    for idx, row in df_merged.iterrows():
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
        'Threshold': f"> {clinical_threshold}%",
        'Slope': slope,
        'Conc_Bias': conc_bias,
        'Disc_Bias': disc_bias,
        'Arb_Bias': arb_bias,
        'Adj_PPA': ppa_adj,
        'Adj_NPA': npa_adj
    }


def generate_and_save_plot(df_merged, param_name, clinical_threshold, metrics, pdf):
    """Generates the multi-variable scatter plot and saves it to the active PDF."""
    fig = plt.figure(figsize=(12, 8))
    sns.set_theme(style="whitegrid")

    markers = {'Concordant': 'o', 'Discordant': 'X', 'Arbitrated': '^'}
    present_tiers = df_merged['Reference_Tier'].unique()
    current_markers = {k: v for k, v in markers.items() if k in present_tiers}

    ax = sns.scatterplot(
        data=df_merged, x='Ref_Val', y='Device_Val',
        hue='Site', style='Reference_Tier',
        markers=current_markers, s=110, alpha=0.8, palette='tab10'
    )

    max_val = max(df_merged['Ref_Val'].max(), df_merged['Device_Val'].max())
    if pd.isna(max_val): max_val = 10
    max_val += max_val * 0.05 + 0.1

    plt.plot([0, max_val], [0, max_val], 'k--', alpha=0.5, label='Identity Line')
    plt.axvline(x=clinical_threshold, color='red', linestyle=':', alpha=0.6, label=f'Threshold ({clinical_threshold}%)')
    plt.axhline(y=clinical_threshold, color='red', linestyle=':', alpha=0.6)

    x_label_suffix = " [>= 300 WBC]" if FILTER_MIN_300_WBC else ""
    plt.xlabel(f'Manual Reference {param_name} (%){x_label_suffix}', fontsize=12)
    plt.ylabel(f'Device {param_name} (%)', fontsize=12)

    title_suffix = " (Filtered N>=300)" if FILTER_MIN_300_WBC else ""
    plt.title(f'Device vs Reference: {param_name}{title_suffix}\n'
              f'N = {metrics["N"]} | Concordant = {metrics["% Concordant"]:.1f}%\n'
              f'Adjudicated PPA: {metrics["Adj_PPA"]:.1f}% | NPA: {metrics["Adj_NPA"]:.1f}%', fontsize=14)

    plt.legend(bbox_to_anchor=(1.02, 1), loc='upper left', borderaxespad=0.)
    plt.tight_layout()

    pdf.savefig(fig)
    plt.close(fig)


# --- Main Execution ---
def main():
    print("Loading data...")
    df_cbm, df_man = load_data(FILE_PATH, FILTER_NO_TECHNICAL_FLAG)

    params_to_run = [
        ('Blast', 1.0),
        ('Promyelocyte', 1.0),
        ('Myelocyte', 2.0),
        ('Metamyelocyte', 2.0),
        ('Band Neutrophil', 5.0),
        ('LGL', 5.0),
        ('Reactive Lymphocyte', 5.0),
        ('Abnormal Lymphocyte', 1.0),
        ('nRBC', 0.0),
        ('Plasma cell', 1.0)
    ]

    summary_results = []
    pdf_path = rf"results/Analysis_Plots_WBC300-{FILTER_MIN_300_WBC}_TechFlag-{not FILTER_NO_TECHNICAL_FLAG}_IncRev-{ALLOW_INCOMPLETE_REVIEWS}.pdf"

    print(f"Generating analysis and saving plots to {pdf_path}...")

    with PdfPages(pdf_path) as pdf:
        for param_name, clinical_threshold in params_to_run:

            # 1. Build Reference Tier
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

            # 4. Generate Plot
            generate_and_save_plot(df_merged, param_name, clinical_threshold, metrics, pdf)

    print("\n--- Final Summary Table ---")
    df_res = pd.DataFrame(summary_results).round(3)
    print(df_res.to_string(index=False))


if __name__ == "__main__":
    main()
