import os
import sys
import pandas as pd


sys.path.append(r'C:\Users\omrig\DataAnalysisProjects\ClinicalStudies\sandbox\cbm_prep')
from objects import MethodComparator
from sandbox import add_mean_investigator, create_derived_variables_long, assign_dynamic_roles
from pipelines import medium_pipe, clv_pipe


sys.path.append(r'C:\Users\omrig\DataAnalysisProjects\ClinicalStudies')
from clinstudtools import careful_map, apply_arbitration_override
from clinstudtools.core.metadata import MetadataBundle
from clinstudtools.utils import read_to_df, write_df_to_file
from clinstudtools.transforms import filter_by_reference, filter_samples_by_condition, filter_by_condition, filter_samples_by_multiple_conditions
from clinstudtools.preprocessing import add_grade_column, add_pos_column


if __name__ == "__main__":
    suffix = ''
    save_suffix = ''
    cbm_version = 'v325'  # v317 / v319 / v325
    color = "both"   # RGB / Amber / both
    inter = True
    comp_with_cbm = True
    sen_spec = False

    min_inv = 2  # False or number
    no_scrtch = False  # True to filter scratched slides out
    crf_ssn = 'all'  # 'all', 'pre' or 'post'
    rmv_brd = False
    stain_flt = False  # inclusions parameters not reported when stain residue > stain_max
    rmv_tech_flgs = True

    """
    current filtering investigation
    min_inv=2 major improvement
    no_scrtch no major improvement
    crf_ssn not major difference between 'all' and 'post'
    rmv_brd no influence for clv (not enough borderline cases reviewed in ClV to make a difference)
    """

    stain_str = '_stain_flt' if stain_flt else ''
    color_str = '_Amber' if color == "Amber" else ''
    rmv_tech_flgs_str = '_NoTechFlgs' if rmv_tech_flgs else ''

    save_name = f'clv_cbm_{crf_ssn}-ssn_mininv-{min_inv}_no_scrtch-{no_scrtch}_brdrmv-{rmv_brd}_{cbm_version}{stain_str}{color_str}{rmv_tech_flgs_str}{suffix}{save_suffix}'

    intr_by_pair = False   # broken and returns "The following values are missing from the dictionary and will become NaN: {'Rev2', 'Rev1', 'Arbitrator'}" - needs correction of pairs dict

    exprt_long = True
    exprt_mtrx = True
    plot_reg = False
    inv_names_in_export = True  # if False investigators will appear as Rev1 and Rev2 only
    by_rev_comp = False  # perform comparison for each reviewer separately
    rbc_agg_params = True  # parameters like Oval+Ellip, Acan+Echin
    with_morph_spec = False   # still need to implement

    sites = ['BWH', 'LMU', 'TASMC']

    inv_map = {
        # Standardize typos/variations
        'Christopher Wright': 'Chris',
        'Christine Lavoie': 'Christine',
        'Chris': 'Chris',
        'Christine': 'Christine',
        'Ebikebuna Rufus': 'Ebi',
        'Ebikebuna Rufus F.': 'Ebi',
        'Ebikebuna Rufus F': 'Ebi',
        'Ebi': 'Ebi',
        'Thu Tran': 'Thu',
        'THU TRAN': 'Thu',
        'Thu': 'Thu',
        'Alina KÃƒÂ¼pper': 'Alina',
        'Alina': 'Alina',
        'Sladana Nikolic': 'Sladana',
        'Nikolic Sladana': 'Sladana',
        'Sladana': 'Sladana',
        'Sarah Pereira Rodrigues': 'Sarah',
        'Sarah': 'Sarah',
        'YAEL SAYEGH': 'Yael',
        'Yael Sayegh': 'Yael',
        'Yael S': 'Yael',
        'YAEL ASYEGH': 'Yael',
        'Yael': 'Yael',

        # Explicitly tag Arbitrators
        'Dr. med. Weigand, Michael': 'Arbitrator',
        'Dan BENISTY': 'Arbitrator',
        'Ben-Zion Katz': 'Arbitrator',
        'Christopher Hergott': 'Arbitrator',
        'Robert P Hasserjian': 'Arbitrator',

        # Preserve system/automated roles
        'ClV': 'ClV',
        'Mean Investigator': 'Mean Investigator'}

    names_map = inv_map
    pair_map = {'Alina': 'Alina&Sladana', 'Alina KÃ¼pper': 'Alina&Sladana', 'Christine Lavoie': 'Christine&Chris', 'Ebikebuna Rufus': 'Ebi&Thu', 'Sarah Pereira Rodrigues': 'Sarah&Yael',
               'Sladana': 'Alina&Sladana', 'Christopher Wright': 'Christine&Chris', 'Thu Tran': 'Ebi&Thu', 'YAEL SAYEGH': 'Sarah&Yael', 'Nikolic Sladana': 'Alina&Sladana',
               'CBM': 'CBM', 'Mean Investigator': 'Mean Investigator'}
    pairs = ['Christine&Chris', 'Ebi&Thu', 'Sarah&Yael', 'Alina&Sladana']
    by_list = pairs if intr_by_pair and inter else sites
    test_arm = 'CBM'
    ref_arm = 'ClV'

    cur_dir = os.path.abspath(os.path.dirname(__file__))
    os.chdir(os.path.join(cur_dir, ".."))

    if rbc_agg_params:
        meta_path = r'special_config_files/config_agg.yaml'
    else:
        meta_path = r'config.yaml'
    metadata = MetadataBundle(meta_path)

    # from previous attempts to quantify PLT morphologies with ClV
    vars_to_test = metadata.variable_groups.get('RBC morphology', []) + metadata.variable_groups.get('RBC combinations', [])
    # vars_to_test = metadata.variable_groups.get('RBC shape', [])
    # vars_to_test = ['Hypochromia', 'Polychromasia', 'Sickle cells', 'Stomatocytes', 'Target cells', 'Tear drop cells', 'Parasites', 'Schistocytes',
    #                 'AcanoEchino', 'RBC Shape', 'RBC Shape (no Poiki)', 'RBC Shape (no EllipOval)', 'RBC Shape (no EllipOvalPoiki)', 'RBC Shape (no EllipOvalPoikiBite)',
    #                  'RBC Shape (no EllipOvalStomaBite)', 'RBC Shape (only column A)', 'RBC Shape (no EllipOvalPoikiStomaBite)']
    vars_to_test = ['Hypochromia', 'Polychromasia', 'Sickle cells', 'Stomatocytes', 'Target cells', 'Tear drop cells', 'Parasites', 'Schistocytes',
                    'RBC Shape (no Poiki)']

    if stain_flt:
        vars_to_test = metadata.variable_groups.get('RBC inclusions', [])

    vars_to_print = vars_to_test + ['TotalRBC']
    id_vars_clv = ["SampleID", "Site", "Method", "FileName", 'Investigator']
    id_vars_cbm = ["SampleID", "Site", "Method", "FileName"]

    df_srcs_list = []
    for site in sites:
        # Currently cases with < min_inv investigators still appearing. Will be removed after mtrx_export.

        df = clv_pipe(f'{site}_ClV.csv', site, metadata, dir=r'raw/cbm_method_comparison',
                      min_inv=min_inv, mean_inv=False, drv_vars=False, only_mean=False)
        df_srcs_list.append(df)

    df = pd.concat(df_srcs_list)

    if crf_ssn in ['pre', 'post']:
        keep_pre = (crf_ssn == 'pre')
        df = filter_by_reference(df, r'flt_lists/pre_session_reviews.csv', include_rows=keep_pre)

    # Standardize names and tag the Arbitrator
    df['Investigator'] = careful_map(df['Investigator'], inv_map)
    # Isolate the Arbitrator
    arb_mask = df['Investigator'] == 'Arbitrator'
    arb_df = df[arb_mask].copy()
    regular_df = df[~arb_mask].copy()

    # Dynamically assign roles (Rev1, Rev2, etc.) ONLY to regular reviewers
    regular_df = assign_dynamic_roles(regular_df, group_cols=['Site', 'SampleID'])
    regular_df = add_mean_investigator(regular_df, mthd=ref_arm, min_inv=min_inv)
    df = pd.concat([regular_df, arb_df], ignore_index=True)

    # Load arbitration rules (which samples/variables to override) and apply Quantitative Override (Overwrites 'Mean Investigator')
    arb_rules = read_to_df('flt_lists/for_arbitration.csv', file_dir=os.getcwd())
    df_clv = apply_arbitration_override(df, arb_df, arb_rules, metadata)

    df_clv = add_grade_column(df_clv, metadata)
    df_clv = add_pos_column(df_clv, metadata)
    df_clv = df_clv.dropna(subset=["Value", "Grade"], how='all')  # drop when neither value or grade in row
    df_clv = create_derived_variables_long(df_clv, metadata)

    # don't report if stain residue flag is on
    stain_res_max = 0.3
    raw_cbm_cond = f"`Stain Residue`>={stain_res_max}" if stain_flt else None

    df_cbm = medium_pipe(f'all6_{color}_CBM_{cbm_version}{suffix}.csv', None, 'CBM', metadata, dir=r'raw/cbm_method_comparison',
                     id_vars=id_vars_cbm, check_wbc_diff=False, pre_cond=raw_cbm_cond)
    # df_cbm = medium_pipe(f'all6_{color}_CBM_{cbm_version}.csv', None, 'CBM', metadata,
    #                      dir=r'raw/cbm_method_comparison',
    #                      id_vars=id_vars_cbm, check_wbc_diff=False, pre_cond=raw_cbm_cond)
    df_cbm = add_grade_column(df_cbm, metadata)
    df_cbm = add_pos_column(df_cbm, metadata)
    df_cbm = df_cbm.dropna(subset=["Value", "Grade"], how='all')  # drop when neither value or grade in row
    df_cbm = create_derived_variables_long(df_cbm, metadata)
    df_cbm["Investigator"] = test_arm
    df_cbm["Original_Investigator"] = test_arm

    if rmv_tech_flgs:
        # max_unclass_cbm = 3
        # df_cbm = filter_samples_by_condition(df_cbm, f"Variable == 'Unclassified WBC' and Value <= {max_unclass_cbm}")
        minimal_wbc = 200
        df_cbm = filter_samples_by_condition(df_cbm, f"Variable == 'Total WBC' and Value >= {minimal_wbc}")
        maxmimal_rbc_fovs = 1000
        df_cbm = filter_samples_by_condition(df_cbm, f"Variable == 'RBC Analysis Area' and Value <= {maxmimal_rbc_fovs}")
        minimal_mono_fovs = 500
        df_cbm = filter_samples_by_condition(df_cbm, f"Variable == 'Monolayer area' and Value >= {minimal_mono_fovs}")

        maximal_agran_plt = 60
        maximal_sphero = 3
        agran_sphero_conds = [
            f"Variable == 'Agranular Platelet' and Value > {maximal_agran_plt}",
            f"Variable == 'Spherocytes' and Value > {maximal_sphero}"
        ]
        df_cbm = filter_samples_by_multiple_conditions(df_cbm, agran_sphero_conds)


    all_dfs = pd.concat([df_clv, df_cbm])


    # df = all_dfs
    df = filter_by_reference(all_dfs, r'flt_lists/fully_removed.csv')

    # df = filter_by_reference(df, r'flt_lists/wrong_analysis_area.csv')

    if rmv_brd:
        df = filter_by_reference(df, r'flt_lists/slides_to_remove_borderline.csv')

    if no_scrtch:
        df = filter_by_reference(df, r'flt_lists/scratched.csv')


    methd_comp = MethodComparator(df)

    if exprt_long:
        arb_vars = metadata.variable_groups['RBC inclusions'] + metadata.variable_groups['RBC shape'] + metadata.variable_groups['RBC color']
        df_long = methd_comp.df.query(
            f"Variable in @arb_vars and Method=='{ref_arm}'")[
            ['SampleID', 'Site', 'Investigator', 'Original_Investigator', 'Variable', 'Value', 'Grade', 'Positive']]
        write_df_to_file(df_long, rf'comp_tables/{save_name}_long_all_rev.csv')
        df_long = methd_comp.df.query(
            f"Variable in @arb_vars and Method=='{ref_arm}' and Investigator=='Mean Investigator'")[
            ['SampleID', 'Site', 'Investigator', 'Variable', 'Value', 'Grade', 'Positive']]
        df_long['Investigator'] = careful_map(df_long['Investigator'], inv_map)
        write_df_to_file(df_long, rf'comp_tables/{save_name}_long.csv')



    if inter:
        int_save_name = f'clv_inter_{crf_ssn}-ssn_no_scrtch-{no_scrtch}_arbrmv-{rmv_brd}_bypair-{intr_by_pair}'

        intr_df = filter_by_condition(methd_comp.df, f"Investigator!='Mean Investigator' and Method=='{ref_arm}'")
        if intr_by_pair:
            intr_df['Site'] = careful_map(intr_df['Investigator'], pair_map)
        # intr_df['Investigator'] = careful_map(intr_df['Investigator'], inv_map)
        intr_df['Method'] = intr_df['Investigator']
        inter_comp = MethodComparator(intr_df)
        if exprt_mtrx:
            # csv with column for each investigator
            inter_comp.export_comparison_matrix(out_path=fr'comp_tables/{int_save_name}.csv',
                                                row_identifiers=["Site", "SampleID"],
                                                comparison_dims=("Variable", "Method"),
                                                needed_vals=vars_to_print,
                                                row_completeness='any')

        inter_comp.batch_fit('Rev1', 'Rev2', vars_to_test)
        by_list = pairs if intr_by_pair else sites
        inter_comp.batch_fit('Rev1', 'Rev2', vars_to_test, site_filters=by_list)

        inter_comp.save_results(rf'results/clv/{int_save_name}_reg.csv')
        if plot_reg:
            inter_comp.plot_all_regressions(f'results/clv/{int_save_name}_reg.pdf')




    # --- comparison for each reviewer separately
    if by_rev_comp:
        methd_comp_by_rev = methd_comp.apply_to_df('query', f"Investigator!='Mean Investigator'", inplace=False)
        for rev in methd_comp_by_rev.df['Original_Investigator'].unique():
            if rev != test_arm and rev == rev:
                rev_row_filt = {"Original_Investigator": [rev, test_arm]}
                methd_comp_by_rev.batch_compare(levels_a=ref_arm, levels_b=test_arm, variables=vars_to_test,
                                                row_filters=rev_row_filt)
        methd_comp_by_rev.save_results(rf'results/clv/{save_name}_by_rev_reg.csv')
        # if plot_reg:
        #     methd_comp_by_rev.plot_all_regressions(f'results/clv/{save_name}_by_rev_reg.pdf')


    if sen_spec:
        bin_comp = methd_comp.apply_to_df('query', f"Investigator=='Mean Investigator' or Investigator=='{test_arm}'", inplace=False)
        bin_comp.batch_compare(levels_a=ref_arm, levels_b=test_arm,
                               variables=vars_to_test, comp_func='sen_spe', cis=False)
        bin_comp.batch_compare(levels_a=ref_arm, levels_b=test_arm,
                               variables=vars_to_test, comp_func='sen_spe', split_by='Site', cis=False)
        bin_comp.save_results(rf'results/clv/{save_name}_sen_spe.csv', result_type="sen_spe")


    if comp_with_cbm:
        if inv_names_in_export:
            methd_comp.df['Investigator'] = careful_map(methd_comp.df['Investigator'], inv_map)

        if exprt_mtrx:
            # csv with column for each investigator
            methd_comp.export_comparison_matrix(out_path=fr'comp_tables/{save_name}_all_inv.csv',
                                                row_identifiers=["Site", "SampleID"],
                                                comparison_dims=("Variable", "Method", "Original_Investigator"),
                                                needed_vals=vars_to_print,
                                                needed_grades=['ScanID'],
                                                row_completeness="none")

        # comparison of CBM will be only with MeanInvestigator
        methd_comp = methd_comp.apply_to_df('query', f"Investigator=='Mean Investigator' or Investigator=='{test_arm}'", inplace=False)

        if exprt_mtrx:
            # csv with column with only mean investigator and test arm
            methd_comp.export_comparison_matrix(out_path=fr'comp_tables/{save_name}_mean_inv.csv',
                                                row_identifiers=["Site", "SampleID"],
                                                comparison_dims=("Variable", "Method"),
                                                needed_vals=vars_to_print,
                                                needed_grades=['ScanID'])

        methd_comp.batch_fit(ref_arm, test_arm, vars_to_test)
        methd_comp.batch_fit(ref_arm, test_arm, vars_to_test, site_filters=by_list)
        methd_comp.calc_all_biases(metadata.crit_points)

        methd_comp.save_results(rf'results/clv/{save_name}_reg_min200WBC.csv')
        methd_comp.save_results(rf'results/clv/{save_name}_bias_min200WBC.xlsx', result_type='bias')

        if plot_reg:
            methd_comp.plot_all_regressions(f'results/clv/{save_name}_reg_min200WBC.pdf')

r"""
    # ---------------------------------------------------------
    # Generate MS Word Appendix
    # ---------------------------------------------------------
    sys.path.append(r'C:\Users\omrig\DataAnalysisProjects\ClinicalStudies\sandbox\BMA_study2')
    from appendix_generator import create_word_appendix

    appendix_order = [
        'Hypochromia',
        'Sickle cells',
        'Stomatocytes',
        'Target cells',
        'Tear drop cells',
        'Polychromasia',
        'Parasites',
        'RBC Shape (no Poiki)',
    ]

    fig_titles = {
        'Hypochromia': 'Hypochromia',
        'Sickle cells': 'Sickle cells',
        'Stomatocytes': 'Stomatocytes',
        'Target cells': 'Target cells',
        'Tear drop cells': 'Tear drop cells',
        'Polychromasia': 'Polychromasia',
        'Parasites': 'Parasites',
        'RBC Shape (no Poiki)': 'Poikilocytosis',
    }

    doc_title = {
        'Hypochromia': 'Hypochromia',
        'Sickle cells': 'Sickle cells',
        'Stomatocytes': 'Stomatocytes',
        'Target cells': 'Target cells',
        'Tear drop cells': 'Tear drop cells',
        'Polychromasia': 'Polychromasia',
        'Parasites': 'Parasites',
        'RBC Shape (no Poiki)': 'Poikilocytosis',
    }

    create_word_appendix(
        methd_comp=methd_comp,
        mk_csv_path=None,
        output_filename=f'results/clv/{save_name}_Appendix.docx',
        ordered_variables=appendix_order,
        fig_title_mapping=fig_titles,
        doc_title_mapping=doc_title,
        ref_arm_name='CellaVision Reviews [%]',
        test_arm_name='CBM Analyzer [%]',
    )
"""




