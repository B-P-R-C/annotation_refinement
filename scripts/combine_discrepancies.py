#!/usr/bin/env python3

# --------------------------------------------------------------------
# Combine annotation discrepancies
# Version 0.0.2
# Giang Le
# BPRC
#
# Workflow:
#   1. Combine decision summaries
#   2. Extract TRDD decisions, excluding same_as_flanking
#   3. Combine TRDD RSS validation summaries
#   4. Match TRDD decisions with RSS validation
#   5. Update TRDD further_action based on RSS support
#   6. Save a TRDD validation comparison table
#   7. Write the final combined decision summary
#
# Matching:
#   Primary:  target_gene_coord
#   Fallback: target_id + target_start + target_end
#
# Duplicate handling:
#   - Identical keys and RSS support: keep one record
#   - Identical keys with conflicting RSS support: raise error
#
# RSS decision rules:
#   SUPPORTED          -> add_to_sample
#   NOT_ASSESSED       -> remove_from_sample
#   LOW_RSS_SIMILARITY -> remove_from_sample
#
# NEW RULE (v0.0.2):
#   NO_MATCH + insert + VARIANT -> remove_from_sample
#
#   Other / NO_MATCH -> retain original further_action
#
# Important:
#   - Only eligible TRDD records are updated
#   - same_as_flanking records are excluded
#   - Non-TRDD records remain unchanged
#   - Final output preserves original columns and their order
#   - TRDD validation comparison is retained for future evaluation
# --------------------------------------------------------------------

import argparse
from pathlib import Path

import pandas as pd


# --------------------------------------------------------------------
# Helpers
# --------------------------------------------------------------------

def read_tsv(path, allow_empty=False):
    """
    Read a TSV file.

    Empty TRDD files can be skipped when allow_empty=True.
    """

    path = Path(path)

    if not path.exists():
        raise FileNotFoundError(
            f"Input file does not exist: {path}"
        )

    if path.stat().st_size == 0:

        if allow_empty:
            print(f"[INFO] Skipping empty file: {path}")
            return pd.DataFrame()

        raise ValueError(
            f"Input file is empty: {path}"
        )

    try:
        df = pd.read_csv(
            path,
            sep="\t",
            dtype=str,
        )

    except pd.errors.EmptyDataError:

        if allow_empty:
            print(f"[INFO] Skipping empty file: {path}")
            return pd.DataFrame()

        raise

    return df


def combine_tsv_files(paths, allow_empty=False):
    """
    Combine multiple TSV files.

    Validate that all non-empty files have identical columns
    in the same order.

    Empty TRDD files are skipped when allow_empty=True.
    """

    tables = []
    expected_columns = None

    for path in paths:

        df = read_tsv(
            path,
            allow_empty=allow_empty,
        )

        if df.empty and allow_empty:
            continue

        if expected_columns is None:
            expected_columns = list(df.columns)

        elif list(df.columns) != expected_columns:
            raise ValueError(
                f"Inconsistent column structure in: {path}\n"
                f"Expected: {expected_columns}\n"
                f"Found: {list(df.columns)}"
            )

        tables.append(df)

    if not tables:
        return pd.DataFrame()

    return pd.concat(
        tables,
        ignore_index=True,
    )


# --------------------------------------------------------------------
# Extract TRDD decisions
# --------------------------------------------------------------------

def extract_trdd_decisions(decision_df):
    """
    Extract TRDD genes from decision summaries.

    Exclude records where:
        further_action == same_as_flanking

    Preserve original decision_df row indices so that
    RSS results can be applied to the exact original rows.
    """

    required_columns = {
        "gene",
        "further_action",
        "target_gene_coord",
        "target_id",
        "target_start",
        "target_end",
    }

    missing = required_columns - set(decision_df.columns)

    if missing:
        raise ValueError(
            "Decision summary is missing required columns: "
            + ", ".join(sorted(missing))
        )

    trdd_mask = (
        decision_df["gene"]
        .fillna("")
        .str.strip()
        .str.startswith("TRDD")
    )

    same_as_flanking_mask = (
        decision_df["further_action"]
        .fillna("")
        .str.strip()
        .str.lower()
        .eq("same_as_flanking")
    )

    trdd_decision_df = decision_df[
        trdd_mask & ~same_as_flanking_mask
    ].copy()

    # Preserve original row indices explicitly.
    trdd_decision_df["_decision_row_id"] = (
        trdd_decision_df.index
    )

    return trdd_decision_df


# --------------------------------------------------------------------
# Handle duplicate RSS validation keys
# --------------------------------------------------------------------

def remove_duplicate_rss_records(rss_df, match_keys, match_name):
    """
    Remove duplicate RSS validation records when they have
    identical matching keys and identical RSS support.

    Raise an error when identical matching keys have
    conflicting RSS support values.
    """

    # Remove exact duplicates based on matching keys and RSS support.
    rss_df = rss_df.drop_duplicates(
        subset=match_keys + ["rss_support"]
    ).copy()

    # Check for remaining duplicates with conflicting RSS support.
    duplicates = rss_df[
        rss_df.duplicated(
            subset=match_keys,
            keep=False,
        )
    ]

    if not duplicates.empty:
        raise ValueError(
            f"Conflicting RSS support values for {match_name}:\n"
            + duplicates.to_string(index=False)
        )

    return rss_df


# --------------------------------------------------------------------
# Match TRDD decisions with RSS validation
# --------------------------------------------------------------------

def match_trdd_rss(trdd_decision_df, trdd_df):
    """
    Match TRDD decision records with RSS validation.

    Primary matching:
        target_gene_coord

    Fallback matching:
        target_id + target_start + target_end

    Append:
        rss_support
        rss_is_supported

    Preserve _decision_row_id for updating the original
    decision summary.

    No modifications are made to the original decision_df.
    """

    matched_df = trdd_decision_df.copy()

    matched_df = matched_df.drop(
        columns=[
            "rss_support",
            "rss_is_supported",
        ],
        errors="ignore",
    )

    matched_df["rss_support"] = pd.NA
    matched_df["rss_is_supported"] = False

    # --------------------------------------------------------------
    # Handle empty TRDD validation data
    # --------------------------------------------------------------

    if trdd_df.empty:

        print(
            "[INFO] No TRDD validation records available."
        )

        return matched_df

    # --------------------------------------------------------------
    # Validate required columns
    # --------------------------------------------------------------

    match_columns = [
        "target_gene_coord",
        "target_id",
        "target_start",
        "target_end",
    ]

    required_columns = set(
        match_columns + ["rss_support"]
    )

    for name, table in [
        ("TRDD decision", matched_df),
        ("TRDD validation", trdd_df),
    ]:

        missing = required_columns - set(table.columns)

        if name == "TRDD decision":
            missing.discard("rss_support")

        if missing:
            raise ValueError(
                f"{name} is missing required columns: "
                + ", ".join(sorted(missing))
            )

    # --------------------------------------------------------------
    # Normalize matching columns
    # --------------------------------------------------------------

    for col in match_columns:

        matched_df[col] = (
            matched_df[col]
            .astype("string")
            .str.strip()
        )

    rss_df = trdd_df[
        match_columns + ["rss_support"]
    ].copy()

    for col in match_columns:

        rss_df[col] = (
            rss_df[col]
            .astype("string")
            .str.strip()
        )

    # Normalize RSS support values.
    rss_df["rss_support"] = (
        rss_df["rss_support"]
        .astype("string")
        .str.strip()
        .str.upper()
    )

    # --------------------------------------------------------------
    # 1. Primary match using target_gene_coord
    # --------------------------------------------------------------

    coord_rss_df = rss_df[
        rss_df["target_gene_coord"].notna()
        &
        rss_df["target_gene_coord"].ne("")
    ][
        [
            "target_gene_coord",
            "rss_support",
        ]
    ].copy()

    # Remove identical duplicates and detect conflicting results.
    coord_rss_df = remove_duplicate_rss_records(
        coord_rss_df,
        match_keys=["target_gene_coord"],
        match_name="target_gene_coord",
    )

    primary_matches = matched_df.merge(
        coord_rss_df,
        on="target_gene_coord",
        how="left",
        suffixes=("", "_matched"),
        validate="many_to_one",
        sort=False,
    )

    primary_matches["rss_support"] = (
        primary_matches["rss_support_matched"]
    )

    primary_matches = primary_matches.drop(
        columns="rss_support_matched"
    )

    # --------------------------------------------------------------
    # 2. Fallback using target_id + target_start + target_end
    # --------------------------------------------------------------

    unmatched_mask = primary_matches["rss_support"].isna()

    fallback_keys = [
        "target_id",
        "target_start",
        "target_end",
    ]

    fallback_rss_df = rss_df[
        fallback_keys + ["rss_support"]
    ].copy()

    # Exclude incomplete fallback keys.
    valid_fallback = fallback_rss_df[
        fallback_keys
    ].notna().all(axis=1)

    for col in fallback_keys:
        valid_fallback &= fallback_rss_df[col].ne("")

    fallback_rss_df = fallback_rss_df[
        valid_fallback
    ].copy()

    # Remove identical duplicates and detect conflicting results.
    fallback_rss_df = remove_duplicate_rss_records(
        fallback_rss_df,
        match_keys=fallback_keys,
        match_name="fallback keys "
                   "(target_id, target_start, target_end)",
    )

    # Only attempt fallback for records with complete keys.
    unmatched_df = primary_matches.loc[
        unmatched_mask,
        fallback_keys + ["_decision_row_id"]
    ].copy()

    valid_unmatched = unmatched_df[
        fallback_keys
    ].notna().all(axis=1)

    for col in fallback_keys:
        valid_unmatched &= unmatched_df[col].ne("")

    unmatched_df = unmatched_df[
        valid_unmatched
    ].copy()

    fallback_matches = unmatched_df.merge(
        fallback_rss_df,
        on=fallback_keys,
        how="left",
        validate="many_to_one",
        sort=False,
    )

    fallback_lookup = fallback_matches.set_index(
        "_decision_row_id"
    )["rss_support"]

    primary_matches["rss_support"] = (
        primary_matches["rss_support"].combine_first(
            primary_matches["_decision_row_id"].map(
                fallback_lookup
            )
        )
    )

    # --------------------------------------------------------------
    # 3. Evaluate RSS support
    # --------------------------------------------------------------

    primary_matches["rss_is_supported"] = (
        primary_matches["rss_support"]
        .fillna("")
        .astype(str)
        .str.strip()
        .str.upper()
        .eq("SUPPORTED")
    )

    # Restore original decision order.
    primary_matches = primary_matches.sort_values(
        "_decision_row_id"
    ).reset_index(drop=True)

    return primary_matches


# --------------------------------------------------------------------
# Update TRDD further_action using RSS validation
# --------------------------------------------------------------------

def update_trdd_decisions(decision_df, trdd_matched_df):
    """
    Update further_action for eligible TRDD records.

    Decision rules:

        SUPPORTED
            -> add_to_sample

        NOT_ASSESSED
            -> remove_from_sample

        LOW_RSS_SIMILARITY
            -> remove_from_sample

        NO_MATCH + insert + VARIANT
            -> remove_from_sample

        Other RSS values / NO_MATCH combinations
            -> retain original further_action

    Important:
        - Only eligible TRDD records are processed.
        - same_as_flanking records were already excluded.
        - Non-TRDD records remain unchanged.
        - Original decision_df column structure is preserved.
        - _decision_row_id identifies the exact original row.
    """

    updated_df = decision_df.copy()

    if "further_action" not in updated_df.columns:
        raise ValueError(
            "Decision summary is missing required column: "
            "further_action"
        )

    if trdd_matched_df.empty:
        print(
            "[INFO] No eligible TRDD records to update."
        )
        return updated_df

    required_trdd_columns = {
        "_decision_row_id",
        "rss_support",
        "diff_tag",
        "verdict",
    }

    missing = (
        required_trdd_columns
        - set(trdd_matched_df.columns)
    )

    if missing:
        raise ValueError(
            "Matched TRDD table is missing required columns: "
            + ", ".join(sorted(missing))
        )

    # --------------------------------------------------------------
    # 1. Normalize RSS support values
    # --------------------------------------------------------------

    rss_values = (
        trdd_matched_df["rss_support"]
        .fillna("NO_MATCH")
        .astype(str)
        .str.strip()
        .str.upper()
    )

    # --------------------------------------------------------------
    # 2. Normalize diff_tag and verdict
    # --------------------------------------------------------------

    diff_values = (
        trdd_matched_df["diff_tag"]
        .fillna("")
        .astype(str)
        .str.strip()
        .str.lower()
    )

    verdict_values = (
        trdd_matched_df["verdict"]
        .fillna("")
        .astype(str)
        .str.strip()
        .str.upper()
    )

    # --------------------------------------------------------------
    # 3. Existing RSS-based decision rules
    # --------------------------------------------------------------

    rss_to_action = {
        "SUPPORTED": "add_to_sample",
        "NOT_ASSESSED": "remove_from_sample",
        "LOW_RSS_SIMILARITY": "remove_from_sample",
    }

    new_actions = rss_values.map(
        rss_to_action
    )

    # --------------------------------------------------------------
    # 4. NEW RULE (v0.0.2)
    #
    # NO_MATCH + insert + VARIANT
    #     -> remove_from_sample
    #
    # This includes compound diff_tags:
    #     replace>insert
    #
    # Other NO_MATCH records retain their original action.
    # --------------------------------------------------------------

    no_match_variant_insert_mask = (
        rss_values.eq("NO_MATCH")
        &
        diff_values.str.contains(
            "insert",
            regex=False,
            na=False,
        )
        &
        verdict_values.eq("VARIANT")
    )

    new_actions.loc[
        no_match_variant_insert_mask
    ] = "remove_from_sample"

    # --------------------------------------------------------------
    # 5. Identify records requiring updates
    # --------------------------------------------------------------

    update_mask = new_actions.notna()

    row_ids = trdd_matched_df.loc[
        update_mask,
        "_decision_row_id"
    ].to_numpy()

    actions = new_actions.loc[
        update_mask
    ].to_numpy()

    # --------------------------------------------------------------
    # 6. Update original decision table
    # --------------------------------------------------------------

    updated_df.loc[
        row_ids,
        "further_action"
    ] = actions

    # --------------------------------------------------------------
    # 7. Report statistics
    # --------------------------------------------------------------

    print(
        "[INFO] TRDD records assigned actions "
        f"from RSS validation: {update_mask.sum()}"
    )

    print(
        "[INFO] TRDD NO_MATCH + insert + VARIANT "
        "records assigned remove_from_sample: "
        f"{no_match_variant_insert_mask.sum()}"
    )

    return updated_df


# --------------------------------------------------------------------
# Create TRDD validation comparison table
# --------------------------------------------------------------------

def create_trdd_validation_table(
    trdd_matched_df,
    updated_decision_df,
):
    """
    Create a simplified table comparing:

        original_further_action
        updated_further_action
        rss_support
        rss_is_supported

    Preserve one row per TRDD decision record.

    This table is saved separately for future evaluation.
    """

    columns = [
        "sample",
        "ref",
        "region",
        "case_class",
        "diff_tag",
        "gene",
        "gene_event",
        "target_gene_coord",
        "target_id",
        "target_start",
        "target_end",
        "verdict",
        "further_action",
        "rss_support",
        "rss_is_supported",
    ]

    validation_df = trdd_matched_df[
        columns + ["_decision_row_id"]
    ].copy()

    # Preserve the original further_action.
    validation_df = validation_df.rename(
        columns={
            "further_action": "original_further_action"
        }
    )

    # Retrieve updated further_action from the final table.
    validation_df["updated_further_action"] = (
        validation_df["_decision_row_id"]
        .map(updated_decision_df["further_action"])
    )

    # Distinguish unmatched RSS records.
    validation_df["rss_support"] = (
        validation_df["rss_support"]
        .fillna("NO_MATCH")
    )

    validation_df = validation_df.drop(
        columns="_decision_row_id"
    )

    # Place original and updated actions next to each other.
    column_order = [
        "sample",
        "ref",
        "region",
        "case_class",
        "diff_tag",
        "gene",
        "gene_event",
        "target_gene_coord",
        "target_id",
        "target_start",
        "target_end",
        "verdict",
        "original_further_action",
        "updated_further_action",
        "rss_support",
        "rss_is_supported",
    ]

    return validation_df[column_order]


# --------------------------------------------------------------------
# Main
# --------------------------------------------------------------------

def main():

    parser = argparse.ArgumentParser(
        description=(
            "Combine annotation decision summaries "
            "and refine TRDD further_action using RSS validation."
        )
    )

    parser.add_argument(
        "--alignment-files",
        nargs="+",
        required=True,
        help="Decision summary TSV files",
    )

    parser.add_argument(
        "--trdd-files",
        nargs="+",
        required=True,
        help="TRDD summary TSV files",
    )

    parser.add_argument(
        "--output",
        required=True,
        help="Final combined decision summary TSV",
    )

    args = parser.parse_args()

    # --------------------------------------------------------------
    # 1. Combine all decision summaries
    # --------------------------------------------------------------

    decision_df = combine_tsv_files(
        args.alignment_files,
        allow_empty=False,
    )

    if decision_df.empty:
        raise ValueError(
            "No decision summary records found."
        )

    # Preserve the original output column structure.
    original_columns = list(decision_df.columns)

    print(
        f"[INFO] Combined decision records: {len(decision_df)}"
    )

    # --------------------------------------------------------------
    # 2. Extract TRDD decisions
    # --------------------------------------------------------------

    trdd_decision_df = extract_trdd_decisions(
        decision_df
    )

    print(
        f"[INFO] TRDD decision records "
        f"(excluding same_as_flanking): {len(trdd_decision_df)}"
    )

    # --------------------------------------------------------------
    # 3. Combine TRDD validation summaries
    # --------------------------------------------------------------

    trdd_df = combine_tsv_files(
        args.trdd_files,
        allow_empty=True,
    )

    print(
        f"[INFO] Combined TRDD validation records: {len(trdd_df)}"
    )

    # --------------------------------------------------------------
    # 4. Match TRDD decisions with RSS validation
    # --------------------------------------------------------------

    trdd_matched_df = match_trdd_rss(
        trdd_decision_df,
        trdd_df,
    )

    print(
        f"[INFO] TRDD matched records: {len(trdd_matched_df)}"
    )

    # --------------------------------------------------------------
    # 5. Update further_action using RSS validation
    # --------------------------------------------------------------

    updated_decision_df = update_trdd_decisions(
        decision_df,
        trdd_matched_df,
    )

    # --------------------------------------------------------------
    # 6. Create TRDD validation comparison table
    # --------------------------------------------------------------

    trdd_validation_df = create_trdd_validation_table(
        trdd_matched_df,
        updated_decision_df,
    )

    # --------------------------------------------------------------
    # 7. Save TRDD validation comparison table
    # --------------------------------------------------------------

    validation_output = (
        Path(args.output).parent
        / f"{Path(args.output).stem}_trdd_validation.tsv"
    )

    validation_output.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    trdd_validation_df.to_csv(
        validation_output,
        sep="\t",
        index=False,
    )

    print(
        f"[INFO] TRDD validation comparison written: "
        f"{validation_output}"
    )

    # --------------------------------------------------------------
    # 8. Print RSS support summary
    # --------------------------------------------------------------

    if not trdd_validation_df.empty:

        print("\n[INFO] TRDD RSS support summary:")

        print(
            trdd_validation_df["rss_support"]
            .value_counts()
            .to_string()
        )

        print("\n[INFO] RSS supported:")

        print(
            trdd_validation_df["rss_is_supported"]
            .value_counts()
            .to_string()
        )

        # Count actual changes in further_action.
        changed = (
            trdd_validation_df["original_further_action"]
            .fillna("")
            !=
            trdd_validation_df["updated_further_action"]
            .fillna("")
        ).sum()

        print(
            f"\n[INFO] TRDD further_action values changed: "
            f"{changed}"
        )

    else:

        print(
            "[INFO] No TRDD decision records available for matching."
        )

    # --------------------------------------------------------------
    # 9. Write final decision summary
    # --------------------------------------------------------------

    output = Path(args.output)

    output.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    # Preserve the original column names and order.
    updated_decision_df = updated_decision_df[
        original_columns
    ]

    updated_decision_df.to_csv(
        output,
        sep="\t",
        index=False,
    )

    print(
        f"\n[INFO] Final decision summary written: {output}"
    )


if __name__ == "__main__":
    main()