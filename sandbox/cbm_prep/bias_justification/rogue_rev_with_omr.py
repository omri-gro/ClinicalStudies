import pandas as pd
import numpy as np

# Comprehensive mapping of hospital OMR column names to strict CBM Parameters
OMR_PARAM_MAP = {
    'Band Neutrophil': ['Band Neutrophil', 'Bands %', 'Band %'],
    'Segmented Neutrophil': ['Segmented Neutrophil', 'Neutrophils %', 'Neutrophils', 'Neutrophils %, film'],
    'Metamyelocyte': ['Metamyelocyte', 'Metamyelocytes %', 'Metamyelocytes'],
    'Myelocyte': ['Myelocyte', 'Myelocyte %', 'Myelocytes', 'Myeloid %'],
    'Promyelocyte': ['Promyelocyte', 'Promyelocytes %', 'Promyelocytes'],
    'Blast': ['Blast', 'Blasts %', 'Blasts'],
    'Lymphocyte': ['Lymphocyte', 'Lymphocytes %', 'Lymphocytes', 'Lymphocytes %, film'],
    'Reactive Lymphocyte': ['Atypical Lymphocyte', 'Atypical Lymphocytes %', 'Atypical lymphocytes %'],
    'Abnormal Lymphocyte': ['Aberrant Lymphocyte'],
    'LGL': ['Large Granular Lymphocyte', 'Large granular lymphocytes %'],
    'Plasma Cell': ['Plasma Cell', 'Plasma Cells %', 'Plasma', 'Plasma cells %'],
    'NRBC': ['NRBC', 'nRBC per 100 WBCs', 'NRBC, film']
}


def build_column_translator():
    """Builds a reverse lookup dictionary for fast column renaming."""
    translator = {}
    for base_param, omr_variations in OMR_PARAM_MAP.items():
        translator[base_param.lower()] = base_param
        for var in omr_variations:
            translator[var.lower()] = base_param
    return translator


def analyze_rogue_with_omr(manual_file, line_data_file, target_site, parameters_of_interest, rogue_threshold=4.0,
                           concordant_threshold=1.5):
    """
    Cross-references 'Sole Outlier' cases with Original Medical Records (OMR),
    automatically translating hospital-specific LIS column names.
    """
    print(f"Analyzing Site: {target_site} for parameters: {parameters_of_interest}")

    # 1. Load baseline manual reviews
    try:
        df_manual = pd.read_excel(manual_file)
    except Exception as e:
        print(f"Error loading {manual_file}: {e}")
        return pd.DataFrame()

    df_site = df_manual[
        (df_manual['Site'] == target_site) & (df_manual['Parameter'].isin(parameters_of_interest))].copy()

    if df_site.empty:
        print(f"No manual data found for site {target_site} and specified parameters.")
        return pd.DataFrame()

    # 2. Load the matching OMR sheet
    omr_sheet_name = f"OMR - {target_site}"
    try:
        df_omr = pd.read_excel(line_data_file, sheet_name=omr_sheet_name)
    except ValueError:
        print(f"Sheet '{omr_sheet_name}' not found in {line_data_file}.")
        return pd.DataFrame()

    # 3. Translate OMR columns to CBM Base Parameters
    translator = build_column_translator()
    rename_dict = {}
    for col in df_omr.columns:
        clean_col = str(col).strip().lower()
        if clean_col in translator:
            rename_dict[col] = translator[clean_col]

    df_omr = df_omr.rename(columns=rename_dict)

    # 4. Melt OMR data to long format and merge
    # Keep only the translated columns that exist in our parameters of interest
    available_params = [p for p in parameters_of_interest if p in df_omr.columns]
    omr_long = df_omr.melt(id_vars=['Sample'], value_vars=available_params, var_name='Parameter', value_name='OMR_Val')

    df_merged = pd.merge(df_site, omr_long, on=['Sample', 'Parameter'], how='left')

    results = []

    for idx, row in df_merged.iterrows():
        sample = row['Sample']
        param = row['Parameter']
        dev_val = row['Test_Val']
        rev1_val = row['Rev1_Val']
        rev2_val = row['Rev2_Val']
        arb_val = row.get('Arb_Val', np.nan)
        omr_val = row.get('OMR_Val', np.nan)

        rev1_name = str(row['Rev1']).strip() if pd.notna(row.get('Rev1')) else f"Rev1_{target_site}"
        rev2_name = str(row['Rev2']).strip() if pd.notna(row.get('Rev2')) else f"Rev2_{target_site}"

        if pd.isna(dev_val) or pd.isna(rev1_val) or pd.isna(rev2_val):
            continue

        diff1 = abs(rev1_val - dev_val)
        diff2 = abs(rev2_val - dev_val)

        rogue_reviewer = None
        concordant_reviewer = None
        rogue_val = np.nan
        conc_val = np.nan

        # Identify Isolated Outlier
        if diff1 >= rogue_threshold and diff2 <= concordant_threshold:
            rogue_reviewer, concordant_reviewer = rev1_name, rev2_name
            rogue_val, conc_val = rev1_val, rev2_val
        elif diff2 >= rogue_threshold and diff1 <= concordant_threshold:
            rogue_reviewer, concordant_reviewer = rev2_name, rev1_name
            rogue_val, conc_val = rev2_val, rev1_val

        if rogue_reviewer:
            # Evaluate OMR Corroboration
            omr_status = "N/A (Missing OMR)"
            if pd.notna(omr_val):
                omr_diff_dev = abs(omr_val - dev_val)
                omr_diff_rogue = abs(omr_val - rogue_val)

                if omr_diff_dev <= concordant_threshold:
                    omr_status = "Vindicates Device"
                elif omr_diff_rogue <= concordant_threshold:
                    omr_status = "Agrees with Rogue"
                else:
                    omr_status = "Inconclusive (Somewhere in between)"

            results.append({
                'Sample': sample,
                'Parameter': param,
                'Rogue Reviewer': rogue_reviewer,
                'Device Val': dev_val,
                'Concordant Val': conc_val,
                'Rogue Val': rogue_val,
                'OMR Val': omr_val,
                'OMR Status': omr_status
            })

    return pd.DataFrame(results)


if __name__ == "__main__":
    MANUAL_FILE = "manual_long.xlsx"
    LINE_DATA_FILE = "CBM Study Line Data.xlsx"

    # Example Target
    TARGET_SITE = "SYN"
    PARAMS_OF_INTEREST = ['Myelocyte', 'Metamyelocyte', 'Promyelocyte']

    df_omr_rogues = analyze_rogue_with_omr(
        manual_file=MANUAL_FILE,
        line_data_file=LINE_DATA_FILE,
        target_site=TARGET_SITE,
        parameters_of_interest=PARAMS_OF_INTEREST,
        rogue_threshold=4.0,
        concordant_threshold=1.5
    )

    if not df_omr_rogues.empty:
        summary = df_omr_rogues.groupby(['Rogue Reviewer', 'Parameter', 'OMR Status']).size().reset_index(name='Count')
        print("\n--- OMR CORROBORATION SUMMARY ---")
        print(summary.to_string(index=False))

        vindicated = df_omr_rogues[df_omr_rogues['OMR Status'] == 'Vindicates Device'].copy()

        # Calculate absolute difference between Rogue and Concordant values for sorting
        vindicated['Val_Diff'] = (vindicated['Rogue Val'] - vindicated['Concordant Val']).abs()

        # Sort by Parameter (Ascending), Rogue Reviewer (Ascending), and Val_Diff (Descending)
        vindicated = vindicated.sort_values(
            by=['Parameter', 'Rogue Reviewer', 'Val_Diff'],
            ascending=[True, True, False]
        )

        print("\n--- HIGH-VALUE SLIDES (OMR VINDICATES DEVICE) ---")
        columns_to_show = ['Sample', 'Parameter', 'Rogue Reviewer', 'Device Val', 'Concordant Val', 'OMR Val',
                           'Rogue Val']
        # Show top 50 to give a fuller picture of the sorted data
        print(vindicated[columns_to_show].head(50).to_string(index=False))
    else:
        print("No rogue cases found matching the criteria.")
