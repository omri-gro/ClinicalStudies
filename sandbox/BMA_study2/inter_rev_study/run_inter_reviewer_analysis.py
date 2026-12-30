import ndc_inter_reviewer_analysis as ndc

cfg = ndc.AnalysisConfig(
    slopegraph_params=["Blast", "Plasma cell", "Lymphocyte", "Segmented neutrophil"],
    elevated_mean_threshold=5.0,
    decimal_places=2,
)

style = ndc.PlotStyleConfig(
    font_family="Arial",
    dpi=300,
    save_formats=("png", "pdf"),       # Exports both raster and vector figures
    color_digital_win="#005A9C",       # Custom brand/submission blue
    excel_header_bg="#1B365D",         # Custom Excel header color
)

tables = ndc.run_pipeline(
    input_csv="inter_rev_ndc_data.csv",
    output_dir="submission_figures_and_tables",
    cfg=cfg,
    style=style,
)
