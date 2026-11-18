import pandas as pd
import os
import sys
sys.path.append(r'C:\Users\omrig\DataAnalysisProjects\ClinicalStudies\sandbox\cbm_prep')
from objects import MethodComparator
from sandbox import MetadataBundle, read_to_df
from pipelines import medium_pipe
from itertools import product

sys.path.append(r'C:\Users\omrig\DataAnalysisProjects\ClinicalStudies')
from clinstudtools.transforms import filter_samples_by_condition, filter_samples_by_multiple_conditions



if __name__ == "__main__":
    analysis_name = "cbm_method_comparison"
    meta_path = r'config.yaml'
    cbm_version = 'v325'  # v317 / v319 / v325

    clumping_mode = "both"  # 'only', 'both' or 'exclude'

    if clumping_mode == "only":
        include_rows = True
        filt_by_clump = True
        sub_title = "Only samples with PLT clumping"
    elif clumping_mode == "exclude":
        include_rows = False
        filt_by_clump = True
        sub_title = "Excluding samples with PLT clumping"
    else:
        filt_by_clump = False
        sub_title = "Including samples with PLT clumping"

    exprt_mtrx = True
    plot_reg = True
    bin_params = False

    remove_cases_by_list = True
    diff500 = False   # only when manual
    only_good_sites = False
    rmv_tech_flgs = True

    manual = False  # if False use OMR as reference arm

    # regression settings
    reg_mthd = 'deming'   # 'deming' | 'passing'

    if diff500 and manual:
        ref_arm_wbcs = 1000
    elif manual:
        ref_arm_wbcs = 400
    else:
        ref_arm_wbcs = 200

    test_arm_wbcs = 1000
    lambda_ = ref_arm_wbcs / test_arm_wbcs   # only relevant for deming

    ref_arm = 'manual' if manual else 'OMR'
    short_ref_arm = 'mnl' if manual else 'omr'

    if only_good_sites:
        sites = ['BWH', 'HUP', 'LMU', 'TASMC']
    else:
        sites = ['BWH', 'CPG', 'HUP', 'LMU', 'SYN', 'TASMC']

    mthd_str = f'{reg_mthd}{lambda_}' if (reg_mthd == 'deming') else f'{reg_mthd}'
    diff500_string = '_500wbc' if diff500 else ''
    good_sites_string = '_only_good_sites' if only_good_sites else ''

    save_name = f'{short_ref_arm}_cbm_{mthd_str}{diff500_string}{good_sites_string}_{cbm_version}_{clumping_mode}_plt_clumps'
    rslts_dir = rf'results/{short_ref_arm}'

    cur_dir = os.path.abspath(os.path.dirname(__file__))
    os.chdir(os.path.join(cur_dir, "..", ".."))
    raw_dir = os.path.join(cur_dir, r'raw', analysis_name)

    metadata = MetadataBundle(meta_path)

    cbm_file_name = f'all6_both_CBM_{cbm_version}.csv'
    cbm_df = medium_pipe(cbm_file_name, None, 'CBM', metadata, dir=r'raw/cbm_method_comparison')
    cbm_df.loc[cbm_df['Variable'] == 'PLT', 'Value'] *= 0.2  # converting from PLTs/50FOVs to PLTs/10FOVs

    if rmv_tech_flgs:
        # maxmimal_rbc_fovs = 80
        minimal_wbc = 200
        cbm_df = filter_samples_by_condition(cbm_df, f"Variable == 'Total WBC' and Value >= {minimal_wbc}")
        maxmimal_rbc_fovs = 1000
        cbm_df = filter_samples_by_condition(cbm_df, f"Variable == 'RBC Analysis Area' and Value <= {maxmimal_rbc_fovs}")
        minimal_mono_fovs = 500
        cbm_df = filter_samples_by_condition(cbm_df, f"Variable == 'Monolayer area' and Value >= {minimal_mono_fovs}")

        maximal_agran_plt = 60
        maximal_sphero = 3
        agran_sphero_conds = [
            f"Variable == 'Agranular Platelet' and Value > {maximal_agran_plt}",
            f"Variable == 'Spherocytes' and Value > {maximal_sphero}"
        ]
        cbm_df = filter_samples_by_multiple_conditions(cbm_df, agran_sphero_conds)

    # gather omr as usual
    srcs = {(site, ref_arm): f'{site}_{ref_arm}.csv' for site in sites}
    methd_comp = MethodComparator.from_paths_dict(srcs, metadata, dir=r'raw/cbm_method_comparison', inv=manual)

    omr_df = methd_comp.df

    # combine
    df = pd.concat([cbm_df, omr_df])
    methd_comp = MethodComparator(df)

    if remove_cases_by_list:
        rmv_file = 'flt_lists/fully_removed.csv'
        rmv_df = read_to_df(rmv_file, file_dir=os.getcwd())
        methd_comp = methd_comp.filter_by_df(rmv_df)

    if filt_by_clump:
        rmv_file = 'flt_lists/plt_clumping_positives.csv'
        rmv_df = read_to_df(rmv_file, file_dir=os.getcwd())
        methd_comp = methd_comp.filter_by_df(rmv_df, include_rows=include_rows)

    vars_to_test = ['PLT']

    grades_to_test = metadata.variable_groups['grade']
    bin_to_test = metadata.variable_groups['binary'] + grades_to_test

    grades_to_print = grades_to_test + ['ScanID']
    bin_to_print = bin_to_test + ['ScanID']
    print_also = ['Unclassified WBC', "Total WBC"]
    vals_to_print = vars_to_test + print_also

    if exprt_mtrx:
        methd_comp.export_comparison_matrix(
            out_path=fr'comp_tables/{save_name}_vals.csv',
            row_identifiers=["Site", "SampleID"],
            comparison_dims=("Variable", "Method"),
            needed_vals=vals_to_print,
            needed_grades=['ScanID'])

    methd_comp.batch_compare(levels_a=ref_arm, levels_b='CBM', variables=vars_to_test,
                             lambda_=lambda_, reg_method=reg_mthd)
    # methd_comp.batch_compare(levels_a=ref_arm, levels_b='CBM', variables=vars_to_test, split_by='Site')
    methd_comp.save_results(rf'{rslts_dir}/{save_name}_reg.csv')

    if plot_reg:
        stl_dict = {
            'title': f"PLT Estimate\n{sub_title}",
            'xlabel': "Original Medical Records [k/uL]",
            'ylabel': "CBM Analyzer [/10 FOVs]",
        }
        methd_comp.plot_all_regressions(f'{rslts_dir}/{save_name}_reg.pdf', style=stl_dict)




