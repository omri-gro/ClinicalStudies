import pandas as pd
import numpy as np
import scipy.stats as stats
import re


def get_site(sample_id):
    match = re.match(r"^[A-Za-z]+", str(sample_id))
    return match.group(0) if match else "Unknown"


# 1. Load your data (assumes df_merged is already built from the previous scripts)
# We will simulate the starting point using the basic columns: Sample, Site, Ref_Val, Device_Val, Reference_Tier
# (Replace this loading block with the df_merged output from the earlier scripts)

file_path = "CBM Study Line Data.xlsx"
df_cbm = pd.read_excel(file_path, 'CBM')
df_cbm = df_cbm[df_cbm['Technical Flag (any type)'] == False].copy()
df_man = pd.read_excel(file_path, 'Manual Microscope')

param_name = 'nRBC'  # Change this to analyze different parameters

# Build a quick reference baseline (simplified for demonstration)
records = []
for sample, group in df_man.groupby('Sample'):
    revs = group[group['Reviewer'].str.contains('Rev', case=False, na=False)]
    if len(revs) >= 2:
        val1, val2 = revs.iloc[0].get(param_name, np.nan), revs.iloc[1].get(param_name, np.nan)
        if pd.notna(val1) and pd.notna(val2):
            records.append({'Sample': sample, 'Site': get_site(sample), 'Ref_Val': (val1 + val2) / 2.0})

df_study = pd.DataFrame(records)
df_merged = pd.merge(df_study, df_cbm[['Sample', param_name]], on='Sample', how='inner')
df_merged.rename(columns={param_name: 'Device_Val'}, inplace=True)
df_merged.dropna(subset=['Device_Val', 'Ref_Val'], inplace=True)

# 2. Calculate Global Pearson r
global_r = stats.pearsonr(df_merged['Ref_Val'], df_merged['Device_Val'])[0]
print(f"Global Pearson r for {param_name}: {global_r:.4f}\n")

# 3. Leave-One-Out Analysis
loo_results = []
for idx in df_merged.index:
    # Drop the single point
    df_loo = df_merged.drop(idx)

    # Recalculate r
    loo_r = stats.pearsonr(df_loo['Ref_Val'], df_loo['Device_Val'])[0]

    # Calculate R-Drag (Negative means it pulled the global r down)
    r_drag = global_r - loo_r

    loo_results.append({
        'Sample': df_merged.loc[idx, 'Sample'],
        'Site': df_merged.loc[idx, 'Site'],
        'Ref_Val': df_merged.loc[idx, 'Ref_Val'],
        'Device_Val': df_merged.loc[idx, 'Device_Val'],
        'LOO_r': loo_r,
        'R_Drag': r_drag
    })

df_loo_results = pd.DataFrame(loo_results)

# 4. Identify the "Worst Offenders" (Samples that hurt r the most)
# Sort by R_Drag ascending (most negative values hurt the most)
df_worst = df_loo_results.sort_values(by='R_Drag', ascending=True).head(15)
print("--- Top 15 Individual Samples Dragging Down Pearson r ---")
print(df_worst[['Sample', 'Site', 'Ref_Val', 'Device_Val', 'R_Drag']].to_string(index=False))

# 5. Aggregate Net Damage by Site
print("\n--- Net Pearson r Damage by Clinical Site ---")
site_drag = df_loo_results.groupby('Site')['R_Drag'].sum().reset_index()
site_drag = site_drag.sort_values(by='R_Drag', ascending=True)
print(site_drag.to_string(index=False))
