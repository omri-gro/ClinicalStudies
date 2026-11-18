import pandas as pd


def parse_arbitration_rules(rules_df: pd.DataFrame, metadata: "MetadataBundle") -> pd.DataFrame:
    """
    Converts a human-readable arbitration tracking dataframe into a strict long-format dataframe.
    Optionally looks for a 'Method' column to restrict overrides.
    """
    expanded_rules = []
    has_method = 'Method' in rules_df.columns

    for _, row in rules_df.iterrows():
        target_str = row.get('Target')
        if pd.isna(target_str):
            continue

        targets = [t.strip() for t in str(target_str).split(',')]

        for target in targets:
            vars_to_apply = metadata.variable_groups.get(target, [target])

            for v in vars_to_apply:
                rule = {
                    'SampleID': str(row['SampleID']).zfill(5),
                    'Site': row['Site'],
                    'Variable': v
                }
                # If a specific method was designated in the CSV, enforce it
                if has_method and pd.notna(row['Method']):
                    rule['Method'] = row['Method']

                expanded_rules.append(rule)

    if not expanded_rules:
        cols = ['SampleID', 'Site', 'Variable'] + (['Method'] if has_method else [])
        return pd.DataFrame(columns=cols)

    return pd.DataFrame(expanded_rules).drop_duplicates()


def apply_arbitration_override(df: pd.DataFrame, arb_df: pd.DataFrame, rules_df: pd.DataFrame,
                               metadata: "MetadataBundle") -> pd.DataFrame:
    """
    Selectively replaces 'Mean Investigator' values with Arbitrator values across all methods.
    Drops 'Mean Investigator' rows if arbitration is required but data is missing.
    """

    rules_keys = parse_arbitration_rules(rules_df, metadata)
    if rules_keys.empty:
        return df

    # Determine merge keys
    idx_cols = ['SampleID', 'Site', 'Variable', 'Investigator']
    if 'Method' in rules_keys.columns:
        idx_cols.append('Method')

    rules_keys['Investigator'] = 'Mean Investigator'
    arb_prep = arb_df.copy()
    arb_prep['Investigator'] = 'Mean Investigator'

    df_out = df.set_index(idx_cols)
    rules_idx = rules_keys.set_index(idx_cols).index
    arb_idx = arb_prep.set_index(idx_cols).index

    # Set Math: Fulfilled = Rules AND Arb. Pending = Rules MINUS Arb.
    fulfilled_idx = rules_idx.intersection(arb_idx)
    pending_idx = rules_idx.difference(arb_idx)

    # Drop pending cases (errors='ignore' prevents crashes if a rule doesn't exist in df)
    df_out = df_out.drop(index=pending_idx, errors='ignore')

    # Update fulfilled cases
    df_out.update(arb_prep.set_index(idx_cols).loc[fulfilled_idx, ['Value']])

    return df_out.reset_index()


def resolve_reference_values(df, arb_name='Arbitrator', inv_col='Investigator',
                             final_name='Mean Investigator', only_final=False):
    """
    To be used when reviewer names are already standardized and arbitrator
    values only appear where arbitration is needed.
    Resolves final reference values by prioritizing arbitrator data and
    averaging regular reviewers for un-arbitrated samples.
    only_final=False to get just the final calculated/arbitrated values,
    and True to keep the raw Rev1/Rev2 rows alongside the final values.
    """
    # Dynamically identify standard grouping columns present in the dataset
    group_cols = [c for c in ['SampleID', 'Site', 'Method', 'Variable'] if c in df.columns]

    # Isolate Arbitrator rows and tag them as the final reference
    arb_mask = df[inv_col] == arb_name
    arb_df = df[arb_mask].copy()
    arb_df[inv_col] = final_name
    arb_df['ValueOrigin'] = 'Arbitrator'

    # Isolate regular reviewers
    reg_df = df[~arb_mask].copy()

    # Discard regular reviewer rows for any arbitrated group
    if not arb_df.empty:
        arb_idx = arb_df.set_index(group_cols).index
        reg_idx = reg_df.set_index(group_cols).index
        reg_df = reg_df[~reg_idx.isin(arb_idx)].copy()

    # Calculate means for the remaining regular reviewers
    reg_df['Value'] = pd.to_numeric(reg_df['Value'], errors='coerce')
    means_df = reg_df.dropna(subset=['Value']).groupby(group_cols, as_index=False)['Value'].mean()
    means_df[inv_col] = final_name
    means_df['ValueOrigin'] = 'Mean'

    # Combine the calculated means and arbitrator overrides into a single "final values" dataframe
    final_df = pd.concat([means_df, arb_df], ignore_index=True)

    # Return either just the final values or the remaining raw data + final values
    if only_final:
        return final_df

    return pd.concat([reg_df, final_df], ignore_index=True)


def get_reviewer_pair_mapping(df: pd.DataFrame, arb_rules: pd.DataFrame, metadata: "MetadataBundle",
                              inv_col: str = 'Investigator', final_name: str = 'Mean Investigator',
                              arb_name: str = 'Arbitrator') -> pd.DataFrame:
    """
    Creates a mapping DataFrame that links every [Site, SampleID, Variable] to its exact
    reference origin (either the specific Reviewer Pair or the Arbitrator), using real names.
    """
    # 1. Identify regular reviewers
    regular_mask = (df[inv_col] != final_name) & (df[inv_col] != arb_name)

    # 2. Safely use 'Original_Investigator' if assign_dynamic_roles was run, else fallback
    name_col = 'Original_Investigator' if 'Original_Investigator' in df.columns else inv_col

    # 3. Map Site & SampleID to the sorted pair of real reviewer names
    pair_mapping = df[regular_mask].groupby(['Site', 'SampleID'])[name_col].apply(
        lambda x: ' & '.join(sorted(x.dropna().unique()))
    ).reset_index()
    pair_mapping.rename(columns={name_col: 'Reviewer_Pair'}, inplace=True)

    # 4. Build full mapping for each reference value
    ref_mapping = df[df[inv_col] == final_name][['Site', 'SampleID', 'Variable']].drop_duplicates()
    ref_mapping = ref_mapping.merge(pair_mapping, on=['Site', 'SampleID'], how='left')

    # 5. Override with Arbitrator where applicable
    rules_keys = parse_arbitration_rules(arb_rules, metadata)
    if not rules_keys.empty:
        rk = rules_keys[['Site', 'SampleID', 'Variable']].copy()
        rk['Is_Arb'] = True
        ref_mapping = ref_mapping.merge(rk, on=['Site', 'SampleID', 'Variable'], how='left')
        ref_mapping.loc[ref_mapping['Is_Arb'] == True, 'Reviewer_Pair'] = arb_name
        ref_mapping.drop(columns=['Is_Arb'], inplace=True)

    return ref_mapping
