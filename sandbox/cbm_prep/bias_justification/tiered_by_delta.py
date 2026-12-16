import pandas as pd
import numpy as np
import scipy.stats as stats
import pingouin as pg


def calculate_pairwise_icc(df, sample_col, dev_col, rev1_col, rev2_col):
    """
    Calculates the mean ICC(2,1) of (Device vs Rev1) and (Device vs Rev2)
    to preserve statistical independence and simulate standard of care.
    """
    # 1. Device vs Rev 1
    df_pair1 = pd.DataFrame({
        'Sample': np.repeat(df[sample_col].values, 2),
        'Rater': np.tile(['Device', 'Human'], len(df)),
        'Score': np.column_stack((df[dev_col], df[rev1_col])).flatten()
    })

    try:
        icc1_results = pg.intraclass_corr(data=df_pair1, targets='Sample', raters='Rater', ratings='Score')
        icc1 = icc1_results.set_index('Type').loc['ICC2', 'ICC']
    except:
        icc1 = np.nan

    # 2. Device vs Rev 2
    df_pair2 = pd.DataFrame({
        'Sample': np.repeat(df[sample_col].values, 2),
        'Rater': np.tile(['Device', 'Human'], len(df)),
        'Score': np.column_stack((df[dev_col], df[rev2_col])).flatten()
    })

    try:
        icc2_results = pg.intraclass_corr(data=df_pair2, targets='Sample', raters='Rater', ratings='Score')
        icc2 = icc2_results.set_index('Type').loc['ICC2', 'ICC']
    except:
        icc2 = np.nan

    # Return the mean of the independent pairs
    if pd.notna(icc1) and pd.notna(icc2):
        return (icc1 + icc2) / 2.0
    elif pd.notna(icc1):
        return icc1
    elif pd.notna(icc2):
        return icc2
    else:
        return np.nan


def calculate_human_icc(df, sample_col, rev1_col, rev2_col):
    """
    Calculates ICC(2,1) for absolute agreement between the two human reviewers.
    """
    long_df = pd.DataFrame({
        'Sample': np.repeat(df[sample_col].values, 2),
        'Rater': np.tile(['Rev1', 'Rev2'], len(df)),
        'Score': np.column_stack((df[rev1_col], df[rev2_col])).flatten()
    })

    try:
        icc_results = pg.intraclass_corr(data=long_df, targets='Sample', raters='Rater', ratings='Score')
        icc_val = icc_results.set_index('Type').loc['ICC2', 'ICC']
        return icc_val
    except:
        return np.nan


def generate_tiered_table(df_long, parameter, delta_threshold, clinical_threshold):
    """
    Generates the Tiered Agreement and Clinical Robustness table.
    """
    df_param = df_long[df_long['Parameter'] == parameter].copy()
    df_param = df_param.dropna(subset=['Rev1_Val', 'Rev2_Val', 'Ref_Val', 'Test_Val'])

    if df_param.empty:
        return pd.DataFrame()

    # 1. Establish the Human Delta for Tiers
    df_param['Human_Delta'] = abs(df_param['Rev1_Val'] - df_param['Rev2_Val'])

    # 2. Create "Adjudicated Raters" (Replace rogue frontline score with Arb_Val if arbitrated)
    if 'Arb_Val' not in df_param.columns:
        df_param['Arb_Val'] = np.nan

    df_param['Adj_Rev1'] = np.where(df_param['Arb_Val'].notna(), df_param['Arb_Val'], df_param['Rev1_Val'])
    df_param['Adj_Rev2'] = np.where(df_param['Arb_Val'].notna(), df_param['Arb_Val'], df_param['Rev2_Val'])

    tiers = {
        'Tier 1: Full Cohort': df_param,
        f'Tier 2: Consensus (Delta < {delta_threshold}%)': df_param[df_param['Human_Delta'] < delta_threshold],
        f'Tier 3: Split-Decision (Delta >= {delta_threshold}%)': df_param[df_param['Human_Delta'] >= delta_threshold]
    }

    results = []
    for tier_name, tier_df in tiers.items():
        n_samples = len(tier_df)

        if n_samples > 2:
            # Clinical Robustness
            abnormal_count = (tier_df['Ref_Val'] > clinical_threshold).sum()
            val_min = tier_df['Ref_Val'].min()
            val_max = tier_df['Ref_Val'].max()
            measuring_range = f"{val_min:.1f}% - {val_max:.1f}%"

            # 1. Human Baseline: Inter-Reviewer ICC
            ir_icc = calculate_human_icc(tier_df, 'Sample', 'Rev1_Val', 'Rev2_Val')

            # 2. Device Performance: Mean Pairwise ICC
            raw_dev_icc = calculate_pairwise_icc(tier_df, 'Sample', 'Test_Val', 'Rev1_Val', 'Rev2_Val')

            # 3. Vindicated Device: Device vs Adjudicated Human
            adj_dev_icc = calculate_pairwise_icc(tier_df, 'Sample', 'Test_Val', 'Adj_Rev1', 'Adj_Rev2')

            # 4. FDA Cited Metric: Device vs Pooled Ref Pearson r
            dev_r, _ = stats.pearsonr(tier_df['Ref_Val'], tier_df['Test_Val'])

            results.append({
                'Analysis Tier': tier_name,
                'N': n_samples,
                f'Abnormal (>{clinical_threshold}%)': abnormal_count,
                'Range': measuring_range,
                'Frontline Human Agreement (ICC)': f"{ir_icc:.3f}" if pd.notna(ir_icc) else "N/A",
                'Device vs Raw Human (ICC)': f"{raw_dev_icc:.3f}" if pd.notna(raw_dev_icc) else "N/A",
                'Device vs ADJUDICATED Human (ICC)': f"{adj_dev_icc:.3f}" if pd.notna(adj_dev_icc) else "N/A",
                'FDA Cited Metric (Pearson r)': f"{dev_r:.3f}"
            })
        else:
            results.append({
                'Analysis Tier': tier_name,
                'N': n_samples,
                f'Abnormal (>{clinical_threshold}%)': 0,
                'Range': "N/A",
                'Frontline Human Agreement (ICC)': f"{ir_icc:.3f}" if pd.notna(ir_icc) else "N/A",
                'Device vs Raw Human (ICC)': f"{raw_dev_icc:.3f}" if pd.notna(raw_dev_icc) else "N/A",
                'Device vs ADJUDICATED Human (ICC)': f"{adj_dev_icc:.3f}" if pd.notna(adj_dev_icc) else "N/A"
            })

    return pd.DataFrame(results)


if __name__ == "__main__":
    file_path = 'manual_long.xlsx'
    try:
        df_raw = pd.read_excel(file_path)
    except FileNotFoundError:
        print(f"File '{file_path}' not found.")
        exit()

    # Define parameters: 'Parameter Name': (Delta Threshold for Consensus, Clinical Positivity Threshold)
    analysis_config = {
        'Promyelocyte': (3.0, 1.0),
        'Myelocyte': (3.0, 1.0),
        'Metamyelocyte': (3.0, 1.0),
        'Band Neutrophil': (5.0, 5.0),
        'Abnormal Lymphocyte': (2.0, 1.0),
        'Reactive Lymphocyte': (3.0, 2.0),
        'LGL': (3.0, 2.0)
    }

    for param, thresholds in analysis_config.items():
        delta_thr, clin_thr = thresholds
        print(f"\n{'=' * 100}")
        print(f"TIERED AGREEMENT & CLINICAL ROBUSTNESS: {param.upper()}")
        print(f"{'=' * 100}")

        tier_table = generate_tiered_table(df_raw, param, delta_thr, clin_thr)
        if not tier_table.empty:
            print(tier_table.to_string(index=False))
