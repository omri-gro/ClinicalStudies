import pandas as pd
import numpy as np


def identify_rogue_reviewers(file_path, parameters_of_interest, rogue_threshold=3.0, concordant_threshold=1.5):
    """
    Finds slides where one reviewer is an outlier (rogue) against the device,
    but the second reviewer and/or Arbitrator agree with the device.

    rogue_threshold: Minimum absolute difference (%) to be considered a 'rogue' disagreement.
    concordant_threshold: Maximum absolute difference (%) to be considered 'agreeing' with the device.
    """
    df = pd.read_excel(file_path)
    df_filtered = df[df['Parameter'].isin(parameters_of_interest)]

    rogue_cases = []

    for idx, row in df_filtered.iterrows():
        sample = row.get('Sample')
        site = row.get('Site')
        param = row.get('Parameter')
        dev_val = row.get('Test_Val')

        rev1_val = row.get('Rev1_Val')
        rev2_val = row.get('Rev2_Val')
        arb_val = row.get('Arb_Val') if 'Arb_Val' in df.columns else np.nan

        rev1_name = str(row.get('Rev1')).strip() if 'Rev1' in df.columns and pd.notna(
            row.get('Rev1')) else f"Rev1_{site}"
        rev2_name = str(row.get('Rev2')).strip() if 'Rev2' in df.columns and pd.notna(
            row.get('Rev2')) else f"Rev2_{site}"

        if pd.isna(dev_val) or pd.isna(rev1_val) or pd.isna(rev2_val):
            continue

        diff1 = abs(rev1_val - dev_val)
        diff2 = abs(rev2_val - dev_val)
        diff_arb = abs(arb_val - dev_val) if pd.notna(arb_val) else np.nan

        rogue_reviewer = None
        concordant_reviewer = None

        # Scenario A: Rev1 is Rogue, Rev2 agrees with Device
        if diff1 >= rogue_threshold and diff2 <= concordant_threshold:
            rogue_reviewer = rev1_name
            concordant_reviewer = rev2_name
            rogue_diff = diff1

        # Scenario B: Rev2 is Rogue, Rev1 agrees with Device
        elif diff2 >= rogue_threshold and diff1 <= concordant_threshold:
            rogue_reviewer = rev2_name
            concordant_reviewer = rev1_name
            rogue_diff = diff2

        if rogue_reviewer:
            # Check Arbitrator validation if available
            arb_agrees = "N/A (No Arb)"
            if pd.notna(diff_arb):
                if diff_arb <= concordant_threshold:
                    arb_agrees = "Yes (Vindicates Device)"
                else:
                    arb_agrees = "No (Agrees with Rogue or Neither)"

            rogue_cases.append({
                'Site': site,
                'Sample': sample,
                'Parameter': param,
                'Rogue Reviewer': rogue_reviewer,
                'Concordant Reviewer': concordant_reviewer,
                'Device Val': dev_val,
                'Rogue Val': rev1_val if rogue_reviewer == rev1_name else rev2_val,
                'Concordant Val': rev2_val if rogue_reviewer == rev1_name else rev1_val,
                'Arbitrator Val': arb_val,
                'Arbitrator Vindicates Device?': arb_agrees
            })

    df_rogues = pd.DataFrame(rogue_cases)
    return df_rogues


if __name__ == "__main__":
    FILE_PATH = "manual_long.xlsx"
    params = ['Band Neutrophil', 'Metamyelocyte', 'Myelocyte', 'Promyelocyte',
              'Lymphocyte', 'Reactive Lymphocyte', 'Abnormal Lymphocyte', 'LGL', 'nRBC']
    params = ['nRBC']

    print("Scanning for isolated reviewer disagreements where peer consensus validates the device...")
    rogue_df = identify_rogue_reviewers(FILE_PATH, params, rogue_threshold=4.0, concordant_threshold=1.5)

    if not rogue_df.empty:
        # Tally the worst offenders, now grouped by Parameter as well
        offender_counts = rogue_df.groupby(['Site', 'Rogue Reviewer', 'Parameter']).size().reset_index(
            name='Isolated Outlier Instances')
        offender_counts = offender_counts.sort_values(by=['Isolated Outlier Instances', 'Rogue Reviewer'],
                                                      ascending=[False, True])

        print("\n--- TOP 'ROGUE' REVIEWERS (Sole Outlier on a Slide, by Parameter) ---")
        print(offender_counts.to_string(index=False))

        print("\n--- SPECIFIC VINDICATED SLIDES (Arbitrator Agreed with Device) ---")
        vindicated = rogue_df[rogue_df['Arbitrator Vindicates Device?'] == 'Yes (Vindicates Device)']
        print(vindicated[['Sample', 'Parameter', 'Rogue Reviewer', 'Device Val', 'Concordant Val', 'Arbitrator Val',
                          'Rogue Val']].head(15).to_string(index=False))
    else:
        print("No cases found matching these thresholds.")
