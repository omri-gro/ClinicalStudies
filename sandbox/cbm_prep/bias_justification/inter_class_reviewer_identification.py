import pandas as pd
import numpy as np


def prep_reviewer_data(file_path):
    """Unrolls the wide dataset into a long format mapped to specific named reviewers."""
    df = pd.read_excel(file_path)

    records = []
    for idx, row in df.iterrows():
        sample = row.get('Sample')
        site = row.get('Site')
        param = row.get('Parameter')
        dev_val = row.get('Test_Val')

        if pd.isna(dev_val):
            continue

        # Reviewer 1
        if pd.notna(row.get('Rev1_Val')):
            rev1_name = str(row.get('Rev1')).strip() if 'Rev1' in df.columns and pd.notna(
                row.get('Rev1')) else f"Rev1_{site}"
            records.append({
                'Sample': sample, 'Site': site, 'Reviewer': rev1_name,
                'Parameter': param, 'Rev_Val': row['Rev1_Val'], 'Dev_Val': dev_val,
                'Delta': row['Rev1_Val'] - dev_val  # Positive means Reviewer calls MORE than Device
            })

        # Reviewer 2
        if pd.notna(row.get('Rev2_Val')):
            rev2_name = str(row.get('Rev2')).strip() if 'Rev2' in df.columns and pd.notna(
                row.get('Rev2')) else f"Rev2_{site}"
            records.append({
                'Sample': sample, 'Site': site, 'Reviewer': rev2_name,
                'Parameter': param, 'Rev_Val': row['Rev2_Val'], 'Dev_Val': dev_val,
                'Delta': row['Rev2_Val'] - dev_val
            })

    return pd.DataFrame(records)


def analyze_systematic_bias(df_rev, cell_classes):
    """Finds reviewers who systematically over/undercall specific cells compared to the baseline."""
    df_filtered = df_rev[df_rev['Parameter'].isin(cell_classes)]

    # Calculate mean delta (bias) and count per reviewer per parameter
    bias_df = df_filtered.groupby(['Site', 'Reviewer', 'Parameter']).agg(
        Mean_Bias=('Delta', 'mean'),
        N_Slides=('Sample', 'count')
    ).reset_index()

    # Filter out reviewers with too few slides to be statistically meaningful
    bias_df = bias_df[bias_df['N_Slides'] >= 10]

    # Pivot for easier reading: Rows = Reviewers, Columns = Parameters
    pivot_bias = bias_df.pivot_table(index=['Site', 'Reviewer'], columns='Parameter', values='Mean_Bias')
    return pivot_bias


def analyze_boundary_swaps(df_rev, adjacent_pairs):
    """Calculates if a reviewer's error in Cell A perfectly trades off with Cell B."""
    # Pivot so columns are parameters, values are Deltas for a specific Sample+Reviewer
    df_pivot = df_rev.pivot_table(index=['Sample', 'Site', 'Reviewer'], columns='Parameter',
                                  values='Delta').reset_index()

    swap_records = []
    reviewers = df_pivot['Reviewer'].unique()

    for rev in reviewers:
        df_r = df_pivot[df_pivot['Reviewer'] == rev]
        site = df_r['Site'].iloc[0] if not df_r.empty else "Unknown"

        # Need enough slides to run correlation
        if len(df_r) < 10:
            continue

        for stage1, stage2 in adjacent_pairs:
            if stage1 in df_r.columns and stage2 in df_r.columns:
                pair_data = df_r.dropna(subset=[stage1, stage2])
                if len(pair_data) >= 10:
                    r_val = pair_data[stage1].corr(pair_data[stage2])
                    swap_records.append({
                        'Site': site,
                        'Reviewer': rev,
                        'Boundary': f"{stage1} <--> {stage2}",
                        'Swap_Correlation (r)': r_val
                    })

    df_swaps = pd.DataFrame(swap_records)
    if not df_swaps.empty:
        # Pivot to make it readable: Rows = Reviewer, Columns = Boundaries
        return df_swaps.pivot_table(index=['Site', 'Reviewer'], columns='Boundary', values='Swap_Correlation (r)')
    return pd.DataFrame()


if __name__ == "__main__":
    FILE_PATH = "manual_long.xlsx"

    # 1. Define the parameters and adjacent boundaries of interest
    myeloid_lineage = ['Segmented Neutrophil', 'Band Neutrophil', 'Metamyelocyte', 'Myelocyte', 'Promyelocyte']
    lymphoid_lineage = ['Lymphocyte', 'Reactive Lymphocyte', 'Abnormal Lymphocyte', 'LGL']

    myeloid_pairs = [
        ('Segmented Neutrophil', 'Band Neutrophil'),
        ('Band Neutrophil', 'Metamyelocyte'),
        ('Metamyelocyte', 'Myelocyte'),
        ('Myelocyte', 'Promyelocyte')
    ]

    lymphoid_pairs = [
        ('Lymphocyte', 'Reactive Lymphocyte'),
        ('Lymphocyte', 'LGL'),
        ('Reactive Lymphocyte', 'Abnormal Lymphocyte')
    ]

    print("Loading and mapping reviewer data...")
    df_rev = prep_reviewer_data(FILE_PATH)

    # --- PART A: BIAS PROFILING ---
    print("\n" + "=" * 60)
    print("MYELOID MEAN BIAS BY REVIEWER (Positive = Reviewer calls more than Device)")
    print("=" * 60)
    myeloid_bias = analyze_systematic_bias(df_rev, myeloid_lineage)
    print(myeloid_bias.round(2).to_string())

    print("\n" + "=" * 60)
    print("LYMPHOID MEAN BIAS BY REVIEWER")
    print("=" * 60)
    lymphoid_bias = analyze_systematic_bias(df_rev, lymphoid_lineage)
    print(lymphoid_bias.round(2).to_string())

    # --- PART B: BOUNDARY SWAP (ADJACENCY) PROFILING ---
    # Look for strong negative correlations (-0.4 to -1.0).
    # A -0.8 means the reviewer heavily trades off one cell for the other compared to the device.

    print("\n" + "=" * 60)
    print("MYELOID 1-STEP BOUNDARY SWAPS (r < -0.4 is highly suspicious)")
    print("=" * 60)
    myeloid_swaps = analyze_boundary_swaps(df_rev, myeloid_pairs)
    print(myeloid_swaps.round(2).to_string())

    print("\n" + "=" * 60)
    print("LYMPHOID 1-STEP BOUNDARY SWAPS (r < -0.4 is highly suspicious)")
    print("=" * 60)
    lymphoid_swaps = analyze_boundary_swaps(df_rev, lymphoid_pairs)
    print(lymphoid_swaps.round(2).to_string())
