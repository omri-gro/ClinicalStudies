import pandas as pd
import os
import sys
sys.path.append(r'C:\Users\omrig\DataAnalysisProjects\ClinicalStudies\sandbox\cbm_prep')
from objects import MethodComparator
from sandbox import *
from pipelines import mean_manual_pipe, medium_pipe

sys.path.append(r'C:\Users\omrig\DataAnalysisProjects\ClinicalStudies')
from clinstudtools import careful_map, apply_arbitration_override, resolve_reference_values
from clinstudtools.transforms import filter_by_reference, filter_by_condition, filter_samples_by_condition, filter_samples_by_multiple_conditions
from clinstudtools.utils import read_to_df


if __name__ == "__main__":
    suffix = ''
    meta_path = r'config_submitted.yaml'
    test_arm = 'CBM'
    ref_arm = 'manual'
    raw_path = 'CBM Study Line Data.xlsx'

    inter = False
    by_site = True

    exprt_long = True
    exprt_mtrx = True
    plot_reg = True

    max_unclass_mnl = False  # number (0-100) or False
    min_wbc_mnl = False  # number or False
    by_inv = False  # default - False
    rmv_tech_flgs = True  # default - True
    rmv_sites = []  # default - []

    max_unclassstr = f'_maxuncls{max_unclass_mnl}' if max_unclass_mnl else ''
    min_wbcmnlstr = f'_minmnlwbc{min_wbc_mnl}' if min_wbc_mnl else ''
    rmv_tech_flgs_str = '_NoTechFlgs' if rmv_tech_flgs else ""
    sites_str = f"no_{'&'.join(rmv_sites)}" if rmv_sites else ""
    save_name = f'sub_mnl_{max_unclassstr}{min_wbcmnlstr}{rmv_tech_flgs_str}{sites_str}{suffix}'

    all_sites = ['BWH', 'CPG', 'HUP', 'LMU', 'SYN', 'TASMC']
    sites = [site for site in all_sites if site not in rmv_sites]


    cur_dir = os.path.abspath(os.path.dirname(__file__))
    os.chdir(os.path.join(cur_dir, ".."))
    raw_dir = os.path.join(cur_dir, r'raw')

    metadata = MetadataBundle(meta_path)

    raw_df = raw_to_df(raw_path, method=ref_arm, sheet_name='Manual Microscope', dir=r'raw')
    df = stnd_names(raw_df, metadata.alias_map)
    df = pivot_long(df, id_vars=["SampleID", "Site", "Method", "FileName", 'Investigator'])

    df['Value'] = pd.to_numeric(df['Value'], errors='coerce')
    if max_unclass_mnl:
        df = filter_samples_by_condition(df, f"Variable == 'Unclassified WBC' and Value < {max_unclass_mnl}")

    if min_wbc_mnl:
        df = filter_samples_by_condition(df, f"Variable == 'Total WBC' and Value >= {min_wbc_mnl}")

    # apply arbitration where needed, calculate means where not
    df = resolve_reference_values(df, only_final=False)

    # still need to deal with arbitration of binary and graded parameters

    binary_vars = ['PLT Clumps', 'Satellitisms']
    raw_grade_cond = lambda d: (
            d["Method"].isin([ref_arm])
            & d["Variable"].isin(binary_vars)
    )

    df = add_grade_column(df, metadata, raw_grade_cond=raw_grade_cond)
    df = add_pos_column(df, metadata)
    df = df.dropna(subset=["Value", "Grade", "Positive"], how='all')  # drop when neither value nor grade in row
    df = df.dropna(subset=["SampleID"])  # drop when no readable SampleID
    df = create_derived_variables_long(df, metadata)

    raw_cbm_cond = f"`Technical Flag (any type)`==True" if rmv_tech_flgs else None
    cbm_df = medium_pipe(raw_path, None, test_arm, metadata, sheet_name='CBM', dir=r'raw', check_wbc_diff=False, pre_cond=raw_cbm_cond)
    cbm_df['Investigator'] = test_arm
    cbm_df["Original_Investigator"] = test_arm

    all_dfs = pd.concat([df, cbm_df])
    methd_comp = MethodComparator(all_dfs)

    vars_to_test = metadata.variable_groups['WBC&PLT compare']
    grades_to_test = ['PLT Clumps', 'Satellitisms']
    grades_to_print = grades_to_test + ['ScanID']
    print_also = ['Unclassified WBC', "Total WBC"]
    vals_to_print = vars_to_test + print_also
    morph_vals_to_print = grades_to_test + print_also

    if exprt_long:
        include_in_export = vals_to_print + grades_to_test + print_also
        df_long = methd_comp.df.query(f"Variable in @include_in_export and Investigator!='Mean Investigator'")[['SampleID', 'Site', 'Method', 'Investigator', 'Variable', 'Value', 'Grade', 'Positive']]
        write_df_to_file(df_long, rf'comp_tables/{save_name}_long_all_revs.csv')
        df_long = methd_comp.df.query(f"Variable in @include_in_export and Investigator=='Mean Investigator'")[['SampleID', 'Site', 'Method', 'Investigator', 'Variable', 'Value', 'Grade', 'Positive']]
        write_df_to_file(df_long, rf'comp_tables/{save_name}_long_final_values.csv')

    if inter:
        methd_comp.batch_compare(levels_a='Rev1', levels_b='Rev2', variables=vars_to_test,
                                 dim_col='Investigator')
        if by_site:
            methd_comp.batch_compare(levels_a='Rev1', levels_b='Rev2', variables=vars_to_test,
                                     dim_col='Investigator', split_by='Site')
        methd_comp.save_results(rf'results/mnl/{save_name}_reg_inter.csv')
        if plot_reg:
            methd_comp.plot_all_regressions(f'results/mnl/{save_name}_reg_inter.pdf')
        methd_comp.clean_calculations()

    if by_inv:
        methd_comp_by_rev = methd_comp.apply_to_df('query', f"Investigator!='Mean Investigator'", inplace=False)
        for rev in methd_comp_by_rev.df['Original_Investigator'].unique():
            if rev != test_arm and rev == rev:
                rev_row_filt = {"Original_Investigator": [rev, test_arm]}
                methd_comp_by_rev.batch_compare(levels_a=ref_arm, levels_b=test_arm, variables=vars_to_test,
                                                row_filters=rev_row_filt)
        methd_comp_by_rev.save_results(rf'results/mnl/{save_name}_by_rev_reg.csv')
        if plot_reg:
            methd_comp_by_rev.plot_all_regressions(f'results/mnl/{save_name}_by_rev_reg.pdf')

    if exprt_mtrx:
        methd_comp.export_comparison_matrix(
            out_path=fr'comp_tables/{save_name}_vals_all_inv.csv',
            row_identifiers=["Site", "SampleID"],
            comparison_dims=("Variable", "Method", "Investigator"),
            needed_vals=vals_to_print,
            needed_grades=['ScanID'])

        if min_wbc_mnl is False:
            methd_comp.export_comparison_matrix(
                out_path=fr'comp_tables/{save_name}_grades_all_inv.csv',
                row_identifiers=["Site", "SampleID"],
                comparison_dims=("Variable", "Method", "Investigator"),
                needed_vals=vals_to_print,
                needed_grades=grades_to_print)


    # keep only mean investigator
    methd_comp = methd_comp.apply_to_df('query', "Investigator=='Mean Investigator' or Investigator=='CBM'",
                                        inplace=False)

    if exprt_mtrx:
        methd_comp.export_comparison_matrix(
            out_path=fr'comp_tables/{save_name}_vals_means.csv',
            row_identifiers=["Site", "SampleID"],
            comparison_dims=("Variable", "Method"),
            needed_vals=vals_to_print,
            needed_grades=['ScanID'])



    methd_comp.batch_fit([ref_arm], [test_arm], vars_to_test)
    if by_site:
        methd_comp.batch_fit([ref_arm], [test_arm], vars_to_test, site_filters=sites)
    methd_comp.calc_all_biases(metadata.crit_points)
    methd_comp.save_results(rf'results/mnl/{save_name}_reg.csv')
    methd_comp.save_results(rf'results/mnl/{save_name}_bias.xlsx', result_type='bias')

    if plot_reg:
        methd_comp.plot_all_regressions(f'results/mnl/{save_name}_reg.pdf')
