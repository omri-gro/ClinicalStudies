import pandas as pd
import numpy as np
import re
import os
import warnings

warnings.filterwarnings('ignore')


def get_site(sample_id):
    """Extracts the clinical site prefix from the sample ID."""
    match = re.match(r"^[A-Za-z]+", str(sample_id))
    return match.group(0) if match else "Unknown"


def transform_to_canonical_long(file_path, rev_names_path, output_path):
    print(f"Loading data from {file_path} and {rev_names_path}...")
    df_cbm = pd.read_excel(file_path, 'CBM')
    df_man = pd.read_excel(file_path, 'Manual Microscope')
    df_rev_names = pd.read_excel(rev_names_path, 'Sheet1')

    # Normalize Sample keys to prevent whitespace mismatches
    df_cbm['Sample'] = df_cbm['Sample'].astype(str).str.strip()
    df_man['Sample'] = df_man['Sample'].astype(str).str.strip()
    df_rev_names['Sample'] = df_rev_names['Sample'].astype(str).str.strip()

    # Keep unique Sample -> Rev1, Rev2 mapping
    df_rev_map = df_rev_names[['Sample', 'Rev1', 'Rev2']].drop_duplicates(subset=['Sample'])

    # 1. Filter out technical flags
    df_cbm_clean = df_cbm[df_cbm['Technical Flag (any type)'] == False].copy()

    # 2. Identify shared morphological parameters (excluding metadata and flags)
    exclude_cols = {'Sample', 'Reviewer', 'Total WBC', 'Technical Flag (any type)', 'WBC'}
    params = [c for c in df_cbm_clean.columns
              if c in df_man.columns
              and c not in exclude_cols
              and not c.startswith('Clinical')
              and not c.startswith('Technical')]

    records = []

    # 3. Process manual reference data per sample
    for sample, group in df_man.groupby('Sample'):
        site = get_site(sample)

        # Separate reviewers and arbitrator
        revs = group[group['Reviewer'].str.contains('Rev', case=False, na=False)].sort_values('Reviewer')
        arb = group[group['Reviewer'].str.contains('Arbitrator', case=False, na=False)]

        # Extract rows safely even if len(revs) < 2
        rev1_row = revs.iloc[0] if len(revs) > 0 else pd.Series(dtype=float)
        rev2_row = revs.iloc[1] if len(revs) > 1 else pd.Series(dtype=float)
        arb_row = arb.iloc[0] if len(arb) > 0 else pd.Series(dtype=float)

        # Force numeric conversion for WBC
        wbc_rev1 = pd.to_numeric(rev1_row.get('Total WBC', np.nan), errors='coerce')
        wbc_rev2 = pd.to_numeric(rev2_row.get('Total WBC', np.nan), errors='coerce')
        wbc_arb = pd.to_numeric(arb_row.get('Total WBC', np.nan), errors='coerce')

        # Total WBC in reference (mean of both reviewers)
        wbc_vals = [w for w in [wbc_rev1, wbc_rev2] if pd.notna(w)]
        wbc_ref = np.mean(wbc_vals) if wbc_vals else np.nan

        for param in params:
            val_rev1 = pd.to_numeric(rev1_row.get(param, np.nan), errors='coerce')
            val_rev2 = pd.to_numeric(rev2_row.get(param, np.nan), errors='coerce')
            val_arb = pd.to_numeric(arb_row.get(param, np.nan), errors='coerce')

            # Apply arbitration logic
            if pd.notna(val_arb):
                ref_val = val_arb
            else:
                rev_vals = [v for v in [val_rev1, val_rev2] if pd.notna(v)]
                ref_val = np.mean(rev_vals) if rev_vals else np.nan

            records.append({
                'Sample': sample,
                'Site': site,
                'Parameter': param,
                'Ref_Val': ref_val,
                'Rev1_Val': val_rev1,
                'Rev2_Val': val_rev2,
                'Arb_Val': val_arb,
                'Total_WBC_Ref': wbc_ref,
                'Total_WBC_Rev1': wbc_rev1,
                'Total_WBC_Rev2': wbc_rev2,
                'Total_WBC_Arb': wbc_arb
            })

    df_ref_long = pd.DataFrame(records)

    # 4. Transpose (melt) the CBM device data
    df_cbm_long = df_cbm_clean.melt(
        id_vars=['Sample', 'Total WBC'],
        value_vars=params,
        var_name='Parameter',
        value_name='Test_Val'
    )
    df_cbm_long.rename(columns={'Total WBC': 'Total_WBC_Test'}, inplace=True)
    df_cbm_long['Test_Val'] = pd.to_numeric(df_cbm_long['Test_Val'], errors='coerce')

    # 5. Merge Device, Reference, and Reviewer Names
    df_final = pd.merge(df_ref_long, df_cbm_long, on=['Sample', 'Parameter'], how='inner')
    df_final = pd.merge(df_final, df_rev_map, on='Sample', how='left')

    # Drop rows where both reference and test are completely missing for that parameter
    df_final.dropna(subset=['Ref_Val', 'Test_Val'], how='all', inplace=True)

    # 6. Reorder columns to canonical format
    col_order = [
        'Sample',
        'Site',
        'Parameter',
        'Ref_Val',
        'Test_Val',
        'Rev1_Val',
        'Rev2_Val',
        'Arb_Val',
        'Total_WBC_Test',
        'Total_WBC_Ref',
        'Total_WBC_Rev1',
        'Total_WBC_Rev2',
        'Total_WBC_Arb',
        'Rev1',
        'Rev2'
    ]
    df_final = df_final[col_order]

    # 7. Save to disk
    df_final.to_excel(output_path, index=False)
    print(f"Canonical dataset successfully saved to {output_path} ({len(df_final)} rows)")


if __name__ == "__main__":
    INPUT_FILE = "CBM Study Line Data.xlsx"
    REV_NAMES_FILE = "manul_rev_names.xlsx"
    OUTPUT_FILE = "manual_long.xlsx"
    transform_to_canonical_long(INPUT_FILE, REV_NAMES_FILE, OUTPUT_FILE)
