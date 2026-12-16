import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from matplotlib.backends.backend_pdf import PdfPages
import warnings
import os

warnings.filterwarnings('ignore')


def plot_lineage_composition_bars(df_long, sample_id, site, pdf):
    """
    Creates a stacked bar chart comparing the individual named Reviewers,
    the Arbitrator (if present), and the Device for the Neutrophil maturation lineage.
    """
    lineage = ['Segmented Neutrophil', 'Band Neutrophil', 'Metamyelocyte', 'Myelocyte', 'Promyelocyte']

    df_sample = df_long[(df_long['Sample'] == sample_id) & (df_long['Parameter'].isin(lineage))]
    if df_sample.empty:
        return

    df_sample['Parameter'] = pd.Categorical(df_sample['Parameter'], categories=lineage, ordered=True)
    df_sample = df_sample.sort_values('Parameter')

    # Extract Reviewer Names safely (defaults to Rev 1 / Rev 2 if column is missing or NaN)
    rev1_name = "Reviewer 1"
    rev2_name = "Reviewer 2"

    if 'Rev1' in df_sample.columns and pd.notna(df_sample['Rev1'].iloc[0]):
        rev1_name = str(df_sample['Rev1'].iloc[0])
    if 'Rev2' in df_sample.columns and pd.notna(df_sample['Rev2'].iloc[0]):
        rev2_name = str(df_sample['Rev2'].iloc[0])

    bars = [rev1_name, rev2_name]
    data = {
        rev1_name: df_sample['Rev1_Val'].fillna(0).values,
        rev2_name: df_sample['Rev2_Val'].fillna(0).values,
    }

    # Conditionally add Arbitrator if data exists for this sample
    has_arb = 'Arb_Val' in df_sample.columns and df_sample['Arb_Val'].notna().any()
    if has_arb:
        bars.append('Arbitrator')
        data['Arbitrator'] = df_sample['Arb_Val'].fillna(0).values

    # Add Device last
    bars.append('Device')
    data['Device'] = df_sample['Test_Val'].fillna(0).values

    fig, ax = plt.subplots(figsize=(8, 6))
    bottoms = np.zeros(len(bars))
    colors = sns.color_palette("Blues_r", len(lineage))

    for i, param in enumerate(lineage):
        values = [data[bar][i] for bar in bars]
        ax.bar(bars, values, bottom=bottoms, label=param, color=colors[i], edgecolor='black')
        bottoms += np.array(values)

    plt.title(f'Neutrophil Lineage Conservation & Semantic Shift\nSample: {sample_id} | Site: {site}', fontsize=14)
    plt.ylabel('Concentration (%)', fontsize=12)

    handles, labels = ax.get_legend_handles_labels()
    ax.legend(handles[::-1], labels[::-1], title='Maturation Stage', bbox_to_anchor=(1.05, 1), loc='upper left')

    plt.tight_layout()
    pdf.savefig(fig)
    plt.close(fig)


def plot_adjacency_error_scatter_by_reviewer(df_long, param1, param2, pdf):
    """
    Plots the Adjacency Error (Delta Param1 vs Delta Param2) using Individual Reviewer
    and Arbitrator data, color-coded to identify specific subjective biases.
    """
    records = []

    # Unpool the data: Calculate the Device error relative to each specific reviewer and the Arbitrator
    for idx, row in df_long.iterrows():
        sample = row['Sample']
        site = row['Site']
        param = row['Parameter']
        dev_val = row['Test_Val']

        if pd.isna(dev_val): continue

        # Reviewer 1 Data
        if pd.notna(row['Rev1_Val']):
            rev1_name = str(row['Rev1']) if 'Rev1' in df_long.columns and pd.notna(row['Rev1']) else f"Rev1_{site}"
            records.append({
                'Sample': sample, 'Site': site, 'Reviewer': rev1_name,
                'Parameter': param, 'Delta': dev_val - row['Rev1_Val']
            })

        # Reviewer 2 Data
        if pd.notna(row['Rev2_Val']):
            rev2_name = str(row['Rev2']) if 'Rev2' in df_long.columns and pd.notna(row['Rev2']) else f"Rev2_{site}"
            records.append({
                'Sample': sample, 'Site': site, 'Reviewer': rev2_name,
                'Parameter': param, 'Delta': dev_val - row['Rev2_Val']
            })

        # Arbitrator Data
        if 'Arb_Val' in df_long.columns and pd.notna(row['Arb_Val']):
            records.append({
                'Sample': sample, 'Site': site, 'Reviewer': 'Arbitrator',
                'Parameter': param, 'Delta': dev_val - row['Arb_Val']
            })

    df_deltas = pd.DataFrame(records)
    if df_deltas.empty: return

    # Pivot to align Param1 and Param2 for the same Sample+Reviewer combination
    df_pivot = df_deltas.pivot_table(index=['Sample', 'Site', 'Reviewer'], columns='Parameter',
                                     values='Delta').reset_index()

    if param1 not in df_pivot.columns or param2 not in df_pivot.columns:
        print(f"Skipping {param1} vs {param2}: Missing data.")
        return

    df_plot = df_pivot.dropna(subset=[param1, param2])
    if df_plot.empty: return

    r = df_plot[param1].corr(df_plot[param2])

    # Find sites with multiple reviewers to prioritize coloring (Arbitrator is excluded from this count)
    site_counts = df_plot[df_plot['Reviewer'] != 'Arbitrator'].groupby('Site')['Reviewer'].nunique()
    multi_rev_sites = site_counts[site_counts > 1].index.tolist()

    if multi_rev_sites:
        # Focus plot on sites with multiple reviewers to show inter-reviewer contrast
        df_plot = df_plot[df_plot['Site'].isin(multi_rev_sites)]
        title_suffix = "(Filtered to multi-reviewer sites)"
    else:
        title_suffix = ""

    # Ensure "Arbitrator" is styled distinctly if desired, or let seaborn handle it natively
    fig, ax = plt.subplots(figsize=(12, 9))
    sns.scatterplot(
        data=df_plot, x=param1, y=param2,
        hue='Reviewer', style='Site',
        s=30, alpha=0.75, palette='tab20'  # Decreased size to 30
    )

    # Plot the perfect 1:1 swap line (y = -x)
    min_val = min(df_plot[param1].min(), df_plot[param2].min()) - 2
    max_val = max(df_plot[param1].max(), df_plot[param2].max()) + 2
    plt.plot([min_val, max_val], [-min_val, -max_val], 'r--', label='Theoretical 1:1 Boundary Swap (y = -x)')

    plt.axhline(0, color='black', linewidth=0.5)
    plt.axvline(0, color='black', linewidth=0.5)

    plt.title(f'Adjacency Error by Reviewer: {param1} vs {param2}\nError Correlation r = {r:.3f} {title_suffix}',
              fontsize=14)
    plt.xlabel(f'Device Error relative to Reviewer: $\Delta$ {param1} (%)', fontsize=12)
    plt.ylabel(f'Device Error relative to Reviewer: $\Delta$ {param2} (%)', fontsize=12)

    plt.legend(bbox_to_anchor=(1.05, 1), loc='upper left', ncol=1)
    plt.grid(True, alpha=0.3)

    plt.tight_layout()
    pdf.savefig(fig)
    plt.close(fig)


def main():
    file_path = "manual_long.xlsx"
    print(f"Loading canonical dataset: {file_path}")

    try:
        df_long = pd.read_excel(file_path)
    except FileNotFoundError:
        print(f"Data file not found. Ensure '{file_path}' is in the directory.")
        return

    # Updated output path
    output_dir = "results"
    os.makedirs(output_dir, exist_ok=True)
    output_pdf = os.path.join(output_dir, "Semantic_Drift_by_Reviewer.pdf")

    with PdfPages(output_pdf) as pdf:

        # --- Part 1: Adjacency Error Scatter Plots ---
        print("Generating Adjacency Error plots by individual reviewer and arbitrator...")
        pairs_to_plot = [
            ('Band Neutrophil', 'Segmented Neutrophil'),
            ('Metamyelocyte', 'Band Neutrophil'),
            ('Myelocyte', 'Metamyelocyte'),
            ('Promyelocyte', 'Myelocyte'),
            ('Blast', 'Promyelocyte'),
            ('Reactive Lymphocyte', 'Lymphocyte'),
            ('Abnormal Lymphocyte', 'Reactive Lymphocyte'),
            ('Reactive Lymphocyte', 'LGL')
        ]

        for p1, p2 in pairs_to_plot:
            plot_adjacency_error_scatter_by_reviewer(df_long, p1, p2, pdf)

        # --- Part 2: Lineage Composition Stacked Bars ---
        print("Generating Lineage Composition Bar Charts for highly discordant samples...")

        df_bands = df_long[df_long['Parameter'] == 'Band Neutrophil'].copy()
        df_bands['Abs_Diff'] = abs(df_bands['Test_Val'] - df_bands['Ref_Val'])
        top_discordant = df_bands.sort_values('Abs_Diff', ascending=False).head(5)

        for idx, row in top_discordant.iterrows():
            plot_lineage_composition_bars(df_long, row['Sample'], row['Site'], pdf)

    print(f"Analysis complete. Visualizations saved to {output_pdf}")


if __name__ == "__main__":
    main()
