#!/usr/bin/env python3
# ver 0.0.9
# Giang Le
# Susan Ott


import argparse
import re
from pathlib import Path

import pandas as pd


# -------------------------
# Regex
# -------------------------

TARGET_GENE_COORD_RE = re.compile(r":(\d+)-(\d+)\s*$")
TARGET_COORDS_RE = re.compile(r":(\d+)-(\d+)@(\d+):(\d+)\s*$")


# -------------------------
# Excel column names
# -------------------------

EXCEL_SAMPLE_COL = "Sample"
EXCEL_REGION_COL = "Region"
EXCEL_SEGMENT_COL = "Segment"
EXCEL_START_COL = "Start coord"
EXCEL_END_COL = "End coord"
EXCEL_STRAND_COL = "Strand"

EXCEL_TARGET_NAME_COL = "Target name"
EXCEL_LIBRARY_NAME_COL = "Library name"
EXCEL_SHORT_NAME_COL = "Short name"

EXCEL_TARGET_SEQUENCE_COL = "Target sequence"
EXCEL_LIBRARY_SEQUENCE_COL = "Library sequence"
EXCEL_IDENTITY_COL = "% identity"

# Existing Excel column. Old rows keep their current value.
# Newly added rows get blastn/needle from the decision summary.
EXCEL_MAPPING_COL = "Mapping tool"

# Newly added rows get Status based on % identity:
# 100 -> Known
# <100 -> Novel
EXCEL_STATUS_COL = "Status"

# Sample-level columns to copy from an existing Excel row
# with the same normalized sample key.
EXCEL_CONTIG_COL = "Contig"
EXCEL_EXTRACTION_STATUS_COL = "Extraction status"
EXCEL_PATH_COL = "Path"
EXCEL_POPULATION_COL = "Population"

EXCEL_COPY_FROM_EXISTING_SAMPLE_COLS = [
    EXCEL_CONTIG_COL,
    EXCEL_EXTRACTION_STATUS_COL,
    EXCEL_PATH_COL,
    EXCEL_POPULATION_COL,
]

DECISION_MAPPING_TOOLS = {"blastn", "needle"}


# -------------------------
# Decision actions
# -------------------------

NO_ACTIONS = {
    "no_action",
    "same_as_flanking",
    "",
}

ADD_ACTIONS = {
    "add_to_sample",
}

REMOVE_ACTIONS = {
    "remove_from_sample",
}

REPLACE_ACTIONS = {
    "replace",
    "replace_sample",
    "replace_in_sample",
    "replace_from_sample",
    "replace_in_target",
    "replace_target",
    "update_sample",
}


# -------------------------
# Basic IO
# -------------------------

def read_decision_summary(path):
    """Read TSV, CSV, or Excel decision summary."""
    path = Path(path)

    if not path.exists():
        raise FileNotFoundError(f"File does not exist: {path}")

    suffix = path.suffix.lower()

    if suffix in [".tsv", ".txt"]:
        return pd.read_csv(path, sep="\t", dtype=str).fillna("")

    if suffix == ".csv":
        return pd.read_csv(path, dtype=str).fillna("")

    if suffix in [".xlsx", ".xls"]:
        return pd.read_excel(path, dtype=str).fillna("")

    raise ValueError(f"Unsupported decision-summary file type: {path}")


def read_excel_sheet(path, sheet_name=0):
    """Read one Excel sheet into a DataFrame."""
    return pd.read_excel(
        path,
        sheet_name=sheet_name,
        dtype=str,
    ).fillna("")


def make_output_excel_path(input_excel):
    input_path = Path(input_excel)
    return input_path.with_name(f"{input_path.stem}.updated{input_path.suffix}")


# -------------------------
# Column helpers
# -------------------------

def normalize_colname(value):
    """Normalize column names for robust matching."""
    return re.sub(r"[^a-z0-9]+", "_", str(value).strip().lower()).strip("_")


def find_column_by_candidates(columns, candidates, required=True, label="column"):
    norm_to_real = {
        normalize_colname(column): column
        for column in columns
    }

    for candidate in candidates:
        key = normalize_colname(candidate)
        if key in norm_to_real:
            return norm_to_real[key]

    if required:
        raise ValueError(
            f"Could not find required {label}. Tried: {candidates}. "
            f"Available columns: {list(columns)}"
        )

    return None


def standardize_decision_columns(decision_df):
    """
    Rename decision-summary columns internally to lowercase standard names.
    """
    col_map = {}

    sample_col = find_column_by_candidates(
        decision_df.columns,
        ["sample", "Sample"],
        required=True,
        label="decision sample column",
    )

    further_action_col = find_column_by_candidates(
        decision_df.columns,
        ["further_action", "Further action", "further action"],
        required=True,
        label="further_action column",
    )

    target_gene_coord_col = find_column_by_candidates(
        decision_df.columns,
        ["target_gene_coord", "Target gene coord", "target gene coord"],
        required=True,
        label="target_gene_coord column",
    )

    region_col = find_column_by_candidates(
        decision_df.columns,
        ["region", "Region"],
        required=False,
        label="region column",
    )

    gene_col = find_column_by_candidates(
        decision_df.columns,
        ["gene", "Gene"],
        required=False,
        label="gene column",
    )

    target_coords_col = find_column_by_candidates(
        decision_df.columns,
        ["target_coords", "Target coords", "target coords"],
        required=False,
        label="target_coords column",
    )

    strand_col = find_column_by_candidates(
        decision_df.columns,
        ["strand", "Strand", "target_strand", "Target strand"],
        required=False,
        label="strand column",
    )

    target_sequence_col = find_column_by_candidates(
        decision_df.columns,
        ["target_sequence", "Target sequence", "target sequence"],
        required=False,
        label="target_sequence column",
    )

    ref_sequence_col = find_column_by_candidates(
        decision_df.columns,
        ["ref_sequence", "Ref sequence", "reference_sequence", "Library sequence"],
        required=False,
        label="ref_sequence column",
    )

    target_pident_col = find_column_by_candidates(
        decision_df.columns,
        [
            "target_pident",
            "target_pidentity",
            "target pident",
            "target pidentity",
            "% identity",
        ],
        required=False,
        label="target_pident column",
    )

    mapping_tool_col = find_column_by_candidates(
        decision_df.columns,
        ["tool", "Tool", "mapping_tool", "Mapping tool", "mapping tool"],
        required=False,
        label="decision mapping tool column",
    )

    col_map[sample_col] = "sample"
    col_map[further_action_col] = "further_action"
    col_map[target_gene_coord_col] = "target_gene_coord"

    if region_col is not None:
        col_map[region_col] = "region"

    if gene_col is not None:
        col_map[gene_col] = "gene"

    if target_coords_col is not None:
        col_map[target_coords_col] = "target_coords"

    if strand_col is not None:
        col_map[strand_col] = "strand"

    if target_sequence_col is not None:
        col_map[target_sequence_col] = "target_sequence"

    if ref_sequence_col is not None:
        col_map[ref_sequence_col] = "ref_sequence"

    if target_pident_col is not None:
        col_map[target_pident_col] = "target_pident"

    if mapping_tool_col is not None:
        col_map[mapping_tool_col] = "mapping_tool"

    df = decision_df.rename(columns=col_map).copy()

    optional_defaults = [
        "region",
        "gene",
        "target_coords",
        "strand",
        "target_sequence",
        "ref_sequence",
        "target_pident",
        "mapping_tool",
    ]

    for col in optional_defaults:
        if col not in df.columns:
            df[col] = ""

    return df


def validate_excel_columns(excel_df):
    required_excel_cols = {
        EXCEL_SAMPLE_COL,
        EXCEL_START_COL,
        EXCEL_END_COL,
    }

    missing = required_excel_cols - set(excel_df.columns)

    if missing:
        raise ValueError(
            "Input Excel file is missing required column(s): "
            + ", ".join(sorted(missing))
        )


# -------------------------
# Sample normalization
# -------------------------

def normalize_decision_sample_series(series):
    """
    Normalize decision-summary Sample values.

    Examples:
    GCA_000001405.15_GRCh38_no_alt_analysis_set_ref_CHM13_0_chr14 GCF_009914755.1
    -> gca_000001405.15_grch38_no_alt_analysis_set

    hg00097_hap1_chm13_0_chr14
    -> hg00097_hap1

    HG00097_hap1_hprc_r2_v1.0.1
    -> hg00097_hap1

    GCA_000001405.15_GRCh38_no_alt_analysis_set.PanSN
    -> gca_000001405.15_grch38_no_alt_analysis_set

    hg01433_pat_nc_000007_14
    -> hg01433_pat

    hg002v1.1.mat_mt
    -> hg002v1.1_mat
    """
    text = series.fillna("").astype(str).str.strip()

    # Keep only the first whitespace-separated token.
    text = text.str.split().str[0]

    # Match the Excel normalization for PanSN sample names.
    text = text.str.replace(r"\.pansn$", "", regex=True, case=False)

    # Remove known suffixes.
    text = text.str.replace(r"_ref.*$", "", regex=True, case=False)
    text = text.str.replace(r"_chm13.*$", "", regex=True, case=False)
    text = text.str.replace(r"_chm.*$", "", regex=True, case=False)
    text = text.str.replace(r"_nc.*$", "", regex=True, case=False)

    # Match the Excel normalization for haplotype sample names whose
    # source/version suffix is not one of the known suffixes above.
    text = text.str.replace(
        r"^(.+?_(?:hap[12]|mat|pat))(?:_|$).*$",
        r"\1",
        regex=True,
        case=False,
    )

    # Convert dot-separated mat/pat suffixes to underscore style.
    text = text.str.replace(
        r"\.(mat|pat)(?:_mt)?$",
        r"_\1",
        regex=True,
        case=False,
    )

    return text.str.lower()


def normalize_excel_sample_series(series):
    """
    Normalize Excel Sample values.

    Examples:
    GCA_000001405.15_GRCh38_no_alt_analysis_set.PanSN
    -> gca_000001405.15_grch38_no_alt_analysis_set

    hg00097_hap1_hprc_r2_v1.0.1
    -> hg00097_hap1

    hg002v1.1.mat_mt
    -> hg002v1.1_mat

    hg002v1.1.pat
    -> hg002v1.1_pat
    """
    text = series.fillna("").astype(str).str.strip()

    # Remove PanSN suffix.
    text = text.str.replace(r"\.pansn$", "", regex=True, case=False)

    # Convert dot-separated mat/pat suffixes to underscore style.
    text = text.str.replace(
        r"\.(mat|pat)(?:_mt)?$",
        r"_\1",
        regex=True,
        case=False,
    )

    # For haplotype-style samples, keep sample + hap/mat/pat only.
    text = text.str.replace(
        r"^(.+?_(?:hap[12]|mat|pat))(?:_|$).*$",
        r"\1",
        regex=True,
        case=False,
    )

    return text.str.lower()


# -------------------------
# Coordinate parsing
# -------------------------

def parse_target_gene_coord(value):
    """
    Parse original/current coordinate from target_gene_coord.

    Example:
    GCA_...__TRA:134678-134686
    -> 134678, 134686
    """
    value = str(value).strip()
    if not value:
        return None

    match = TARGET_GENE_COORD_RE.search(value)
    if not match:
        return None

    return int(match.group(1)), int(match.group(2))


def parse_target_coords(value):
    """
    Convert coordinates after ``@`` from target-relative coordinates to
    absolute Excel coordinates using the start of the extracted region.

    Example:
    SAMPLE|...:276291-298693@14186:14444

    Start coord = 276291 + 14186 - 1 = 290476
    End coord   = 276291 + 14444     = 290735

    Returns:
        (290476, 290735)
    """
    value = str(value).strip()
    if not value:
        return None

    match = TARGET_COORDS_RE.search(value)
    if not match:
        return None

    region_start = int(match.group(1))
    relative_start = int(match.group(3))
    relative_end = int(match.group(4))

    absolute_start = region_start + relative_start - 1
    absolute_end = region_start + relative_end

    return absolute_start, absolute_end


def normalize_excel_coord_series(series):
    """
    Convert Excel coordinate column to nullable integer.

    Handles:
    134678
    134678.0
    "134678"
    """
    return pd.to_numeric(series, errors="coerce").astype("Int64")


# -------------------------
# Matching summary
# -------------------------

def report_matching_summary(decision_df, excel_df):
    decision_keys = set(
        decision_df.loc[
            decision_df["__sample_key"] != "",
            "__sample_key",
        ].unique()
    )

    excel_keys = set(
        excel_df.loc[
            excel_df["__sample_key"] != "",
            "__sample_key",
        ].unique()
    )

    matched = decision_keys.intersection(excel_keys)
    unmatched = decision_keys.difference(excel_keys)

    if decision_keys:
        pct = len(matched) / len(decision_keys) * 100
    else:
        pct = 0

    print("\n" + "=" * 80)
    print("TOTAL UNIQUE MATCHING SUMMARY")
    print("=" * 80)
    print(f"Unique decision-summary keys: {len(decision_keys)}")
    print(f"Unique Excel Sample keys: {len(excel_keys)}")
    print(f"Matched decision-summary keys: {len(matched)}")
    print(f"Unmatched decision-summary keys: {len(unmatched)}")
    print(f"Match percentage: {pct:.2f}%")

    print("\nFirst 20 unmatched decision-summary keys:")
    for key in sorted(unmatched)[:20]:
        print(f"  - {key}")


# -------------------------
# Removal logic
# -------------------------

def apply_removals(action_df, excel_df):
    """
    Fast pandas removal.

    For remove_from_sample:
    remove rows where:
    - normalized sample matches
    - Start coord matches parsed target_gene_coord start
    - End coord matches parsed target_gene_coord end
    """
    sub = action_df[
        action_df["further_action"].isin(REMOVE_ACTIONS)
    ].copy()

    if sub.empty:
        print("\nNo remove_from_sample rows found.")
        return excel_df

    parsed = sub["target_gene_coord"].map(parse_target_gene_coord)

    sub["remove_start"] = parsed.map(lambda x: x[0] if x is not None else pd.NA)
    sub["remove_end"] = parsed.map(lambda x: x[1] if x is not None else pd.NA)

    bad_rows = sub[
        sub["remove_start"].isna() | sub["remove_end"].isna()
    ]

    if not bad_rows.empty:
        print("\nCould not parse target_gene_coord for these remove rows; skipping first 20:")
        print(
            bad_rows[
                ["sample", "further_action", "target_gene_coord"]
            ].head(20).to_string(index=False)
        )

    sub = sub.dropna(subset=["remove_start", "remove_end"]).copy()

    sub["remove_start"] = sub["remove_start"].astype(int)
    sub["remove_end"] = sub["remove_end"].astype(int)

    sub = sub.drop_duplicates(
        subset=["__sample_key", "remove_start", "remove_end"]
    ).copy()

    print("\n" + "=" * 80)
    print("REMOVAL SUMMARY")
    print("=" * 80)
    print(f"Unique removal requests: {len(sub)}")

    if len(sub) > 0:
        print("\nFirst 20 removal requests:")
        print(
            sub[
                ["sample", "__sample_key", "remove_start", "remove_end"]
            ].head(20).to_string(index=False)
        )

    before = len(excel_df)

    removal_keys = sub[
        ["__sample_key", "remove_start", "remove_end"]
    ].rename(
        columns={
            "remove_start": "__start_int",
            "remove_end": "__end_int",
        }
    )

    excel_with_index = excel_df.reset_index().rename(columns={"index": "__row_id"})

    matched_rows = excel_with_index.merge(
        removal_keys,
        on=["__sample_key", "__start_int", "__end_int"],
        how="inner",
    )

    row_ids_to_remove = set(matched_rows["__row_id"].tolist())

    removed_count = len(row_ids_to_remove)

    print(f"Excel rows matched for removal: {removed_count}")

    if removed_count > 0:
        print("\nFirst 20 Excel rows that will be removed:")
        cols_to_show = [
            EXCEL_SAMPLE_COL,
            "__sample_key",
            EXCEL_START_COL,
            EXCEL_END_COL,
        ]
        existing_cols = [col for col in cols_to_show if col in matched_rows.columns]
        print(matched_rows[existing_cols].head(20).to_string(index=False))

    excel_df = excel_with_index.loc[
        ~excel_with_index["__row_id"].isin(row_ids_to_remove)
    ].drop(columns=["__row_id"]).copy()

    after = len(excel_df)

    print(f"Rows before removal: {before}")
    print(f"Rows after removal: {after}")
    print(f"Rows removed: {before - after}")

    return excel_df


# -------------------------
# Add / replace logic
# -------------------------

def infer_segment_from_gene(gene):
    """
    Optional helper for Segment column.

    TRAV/TRBV/TRGV/TRDV -> V
    TRAJ/TRBJ/TRGJ/TRDJ -> J
    TRAC/TRBC/TRGC/TRDC -> C
    TRBD/TRDD -> D
    """
    gene = str(gene)

    if len(gene) >= 4:
        segment_letter = gene[3]
        if segment_letter in {"V", "D", "J", "C"}:
            return segment_letter

    return ""


def choose_excel_sample_name(excel_df, sample_key):
    """
    Pick an existing Excel Sample value for a normalized sample key.
    """
    mask = excel_df["__sample_key"] == sample_key

    if mask.any():
        return excel_df.loc[mask, EXCEL_SAMPLE_COL].iloc[0]

    return sample_key


def copy_existing_sample_values(excel_source_df, sample_key, region, new_row, columns_to_copy):
    """
    Copy selected sample-level values from an existing Excel row
    with the same normalized sample key.

    This is used for columns such as:
    - Contig
    - Extraction status
    - Population

    The source dataframe should be the original Excel dataframe before
    add/replace removals, so values are still available even if old rows
    are removed before new rows are appended.
    """
    if "__sample_key" not in excel_source_df.columns:
        return new_row

    mask = ((excel_source_df["__sample_key"] == sample_key) & (excel_source_df["Region"] == region))

    if not mask.any():
        return new_row

    existing_row = excel_source_df.loc[mask].iloc[0]

    for col in columns_to_copy:
        if col in excel_source_df.columns:
            new_row[col] = existing_row.get(col, "")

    return new_row


def infer_status_from_identity(identity_value):
    """
    Infer Status from % identity.

    100% identity -> Known
    below 100%   -> Novel
    blank/invalid -> blank
    """
    value = str(identity_value).strip().replace("%", "")

    if value == "":
        return ""

    try:
        identity = float(value)
    except ValueError:
        return ""

    if identity == 100:
        return "Known"

    if identity < 100:
        return "Novel"

    return ""


def infer_strand_from_existing_region(excel_source_df, sample_key, region):
    """Infer added-row strand from existing sample-region annotations.

    BLAST hit direction is an alignment property, not necessarily the strand
    convention used by the sample annotation. For new rows, prefer the
    dominant existing Excel Strand for the same normalized sample and region.
    """
    required = {"__sample_key", EXCEL_REGION_COL, EXCEL_STRAND_COL}
    if not required.issubset(excel_source_df.columns):
        return ""

    mask = (
        (excel_source_df["__sample_key"] == sample_key)
        & (excel_source_df[EXCEL_REGION_COL] == region)
    )
    strands = (
        excel_source_df.loc[mask, EXCEL_STRAND_COL]
        .astype(str)
        .str.strip()
    )
    strands = strands[strands.isin(["+", "-"])]

    if strands.empty:
        return ""

    counts = strands.value_counts()
    if len(counts) > 1 and counts.iloc[0] == counts.iloc[1]:
        return ""

    return counts.index[0]


def get_gene_mask(excel_df, gene):
    """
    Optional gene matching for removing stale rows before add/replace.
    """
    gene = str(gene)

    if gene == "":
        return pd.Series(False, index=excel_df.index)

    if EXCEL_TARGET_NAME_COL in excel_df.columns:
        return excel_df[EXCEL_TARGET_NAME_COL].astype(str) == gene

    return excel_df.astype(str).apply(
        lambda row: gene in row.values,
        axis=1,
    )


def remove_old_rows_before_add(excel_df, sample_key, gene):
    """
    Remove existing rows for the same normalized sample + gene before add/replace.
    This prevents duplicate stale annotations.
    """
    sample_mask = excel_df["__sample_key"] == sample_key
    gene_mask = get_gene_mask(excel_df, gene)

    remove_mask = sample_mask & gene_mask

    removed = int(remove_mask.sum())

    if removed > 0:
        excel_df = excel_df.loc[~remove_mask].copy()

    return excel_df, removed


def make_clean_excel_row(excel_df, excel_source_df, decision_row, start, end):
    """
    Build a new row from scratch.

    Only fills fields that are safe/known.
    Everything else remains blank.

    Newly added rows get Mapping tool from the decision summary.

    Selected sample-level columns are copied from the original input Excel
    row with the same normalized sample key:
    - Contig
    - Extraction status
    - Population

    Newly added rows get Status based on % identity:
    - 100 -> Known
    - below 100 -> Novel
    """
    new_row = {col: "" for col in excel_df.columns}

    sample_key = decision_row["__sample_key"]
    gene = decision_row.get("gene", "")
    region = decision_row.get("region", "")

    new_row[EXCEL_SAMPLE_COL] = choose_excel_sample_name(excel_source_df, sample_key)
    new_row[EXCEL_START_COL] = int(start)
    new_row[EXCEL_END_COL] = int(end)

    new_row = copy_existing_sample_values(
        excel_source_df=excel_source_df,
        sample_key=sample_key, region=region,
        new_row=new_row,
        columns_to_copy=EXCEL_COPY_FROM_EXISTING_SAMPLE_COLS,
    )

    if EXCEL_REGION_COL in excel_df.columns:
        new_row[EXCEL_REGION_COL] = region

    if EXCEL_SEGMENT_COL in excel_df.columns:
        new_row[EXCEL_SEGMENT_COL] = infer_segment_from_gene(gene)

    if EXCEL_STRAND_COL in excel_df.columns:
        new_row[EXCEL_STRAND_COL] = (infer_strand_from_existing_region(excel_source_df, sample_key, region)
            or decision_row.get("strand", ""))

    if EXCEL_TARGET_NAME_COL in excel_df.columns:
        new_row[EXCEL_TARGET_NAME_COL] = gene

    if EXCEL_LIBRARY_NAME_COL in excel_df.columns:
        new_row[EXCEL_LIBRARY_NAME_COL] = gene

    if EXCEL_SHORT_NAME_COL in excel_df.columns:
        new_row[EXCEL_SHORT_NAME_COL] = gene

    if EXCEL_TARGET_SEQUENCE_COL in excel_df.columns:
        new_row[EXCEL_TARGET_SEQUENCE_COL] = decision_row.get("target_sequence", "")

    if EXCEL_LIBRARY_SEQUENCE_COL in excel_df.columns:
        new_row[EXCEL_LIBRARY_SEQUENCE_COL] = decision_row.get("ref_sequence", "")

    # Decision summary target_pident -> Excel % identity
    if EXCEL_IDENTITY_COL in excel_df.columns:
        new_row[EXCEL_IDENTITY_COL] = decision_row.get("target_pident", "")

    # Newly added rows:
    # 100% identity -> Known
    # below 100% -> Novel
    if EXCEL_STATUS_COL in excel_df.columns:
        new_row[EXCEL_STATUS_COL] = infer_status_from_identity(
            decision_row.get("target_pident", "")
        )

    # Use the decision-summary tool for newly added rows.
    # Existing rows are not changed. Unsupported values stay blank.
    if EXCEL_MAPPING_COL in excel_df.columns:
        mapping_tool = str(decision_row.get("mapping_tool", "")).strip().lower()
        if mapping_tool in DECISION_MAPPING_TOOLS:
            new_row[EXCEL_MAPPING_COL] = mapping_tool

    return new_row


def apply_adds_and_replacements(action_df, excel_df, excel_source_df):
    """
    Fast pandas add / replace.

    For add_to_sample and replace-like actions:
    1. parse corrected coordinates from target_coords
    2. remove old rows for same normalized sample + gene
    3. add one clean new row

    excel_source_df is the original input Excel after helper columns were added.
    It is used only as a stable source for copying sample-level columns such as:
    Contig, Extraction status, and Population.
    """
    sub = action_df[
        action_df["further_action"].isin(ADD_ACTIONS | REPLACE_ACTIONS)
    ].copy()

    if sub.empty:
        print("\nNo add_to_sample or replace rows found.")
        return excel_df

    parsed = sub["target_coords"].map(parse_target_coords)

    sub["new_start"] = parsed.map(lambda x: x[0] if x is not None else pd.NA)
    sub["new_end"] = parsed.map(lambda x: x[1] if x is not None else pd.NA)

    bad_rows = sub[
        sub["new_start"].isna() | sub["new_end"].isna()
    ]

    if not bad_rows.empty:
        print("\nCould not parse target_coords for these add/replace rows; skipping first 20:")
        print(
            bad_rows[
                ["sample", "further_action", "target_coords"]
            ].head(20).to_string(index=False)
        )

    sub = sub.dropna(subset=["new_start", "new_end"]).copy()

    sub["new_start"] = sub["new_start"].astype(int)
    sub["new_end"] = sub["new_end"].astype(int)

    sub = sub.drop_duplicates(
        subset=["__sample_key", "gene", "new_start", "new_end"]
    ).copy()

    print("\n" + "=" * 80)
    print("ADD / REPLACE SUMMARY")
    print("=" * 80)
    print(f"Unique add/replace requests: {len(sub)}")

    if len(sub) > 0:
        print("\nFirst 20 add/replace requests:")
        cols_to_show = [
            "sample",
            "__sample_key",
            "gene",
            "new_start",
            "new_end",
            "target_pident",
            "mapping_tool",
        ]
        existing_cols = [col for col in cols_to_show if col in sub.columns]
        print(sub[existing_cols].head(20).to_string(index=False))

    rows_to_add = []
    total_old_rows_removed = 0

    for _, row in sub.iterrows():
        sample_key = row["__sample_key"]
        gene = row.get("gene", "")

        excel_df, removed_count = remove_old_rows_before_add(
            excel_df=excel_df,
            sample_key=sample_key,
            gene=gene,
        )

        total_old_rows_removed += removed_count

        new_row = make_clean_excel_row(
            excel_df=excel_df,
            excel_source_df=excel_source_df,
            decision_row=row,
            start=row["new_start"],
            end=row["new_end"],
        )

        rows_to_add.append(new_row)

    if rows_to_add:
        add_df = pd.DataFrame(rows_to_add, columns=excel_df.columns)
        excel_df = pd.concat([excel_df, add_df], ignore_index=True)

    print(f"Old rows removed before add/replace: {total_old_rows_removed}")
    print(f"New rows added: {len(rows_to_add)}")

    return excel_df


# -------------------------
# Main workflow
# -------------------------

def main():
    parser = argparse.ArgumentParser(
        description=(
            "Fast pandas update of annotation Excel using decision summary. "
            "Handles remove_from_sample and add_to_sample/replace actions."
        )
    )

    parser.add_argument(
        "--decision-summary",
        required=True,
        help="Path to final decision summary TSV/CSV/XLSX file.",
    )

    parser.add_argument(
        "--input-excel",
        required=True,
        help="Input Excel file.",
    )

    parser.add_argument(
        "--output-excel",
        default=None,
        help=(
            "Output Excel file. "
            "If omitted, writes next to input as '<input>.updated.xlsx'."
        ),
    )

    parser.add_argument(
        "--sheet-name",
        default=0,
        help="Excel sheet name or index to read. Default: first sheet.",
    )

    args = parser.parse_args()

    input_excel = Path(args.input_excel)

    if args.output_excel is None:
        output_excel = make_output_excel_path(input_excel)
    else:
        output_excel = Path(args.output_excel)

    print("\n[1] Loading decision summary...")
    decision_df = read_decision_summary(args.decision_summary)
    decision_df = standardize_decision_columns(decision_df)

    print("[2] Loading Excel annotation file...")
    sheet_name = args.sheet_name

    if isinstance(sheet_name, str) and sheet_name.isdigit():
        sheet_name = int(sheet_name)

    excel_df = read_excel_sheet(
        args.input_excel,
        sheet_name=sheet_name,
    )

    validate_excel_columns(excel_df)

    print("[3] Preparing normalized keys and coordinates...")

    decision_df["further_action"] = (
        decision_df["further_action"]
        .fillna("")
        .astype(str)
        .str.strip()
        .str.lower()
    )

    decision_df["__sample_key"] = normalize_decision_sample_series(
        decision_df["sample"]
    )

    excel_df["__sample_key"] = normalize_excel_sample_series(
        excel_df[EXCEL_SAMPLE_COL]
    )

    excel_df["__start_int"] = normalize_excel_coord_series(
        excel_df[EXCEL_START_COL]
    )

    excel_df["__end_int"] = normalize_excel_coord_series(
        excel_df[EXCEL_END_COL]
    )

    # Keep a stable copy of the original Excel values after helper columns
    # are created. This is used for copying Contig, Extraction status,
    # and Population into newly added rows. Path intentionally remains blank.
    excel_source_df = excel_df.copy()

    report_matching_summary(decision_df, excel_df)

    action_df = decision_df[
        ~decision_df["further_action"].isin(NO_ACTIONS)
    ].copy()

    print("\n" + "=" * 80)
    print("ACTION SUMMARY")
    print("=" * 80)
    print(f"Decision rows requiring action: {len(action_df)}")

    known_actions = ADD_ACTIONS | REMOVE_ACTIONS | REPLACE_ACTIONS | NO_ACTIONS

    unknown_actions = sorted(
        set(decision_df["further_action"].unique()) - known_actions
    )

    if unknown_actions:
        print(
            "\nWarning: these further_action values are not handled and will be skipped:"
        )
        for action in unknown_actions:
            print(f"  - {action}")

    print("\n[4] Applying removals...")
    excel_df = apply_removals(action_df, excel_df)

    print("\n[5] Applying add/replacement actions...")
    excel_df = apply_adds_and_replacements(
        action_df=action_df,
        excel_df=excel_df,
        excel_source_df=excel_source_df,
    )

    print("\n[6] Sorting output...")

    sort_cols = [
        col for col in [
            EXCEL_SAMPLE_COL,
            EXCEL_REGION_COL,
            "__start_int",
            "__end_int",
        ]
        if col in excel_df.columns
    ]

    if sort_cols:
        excel_df = excel_df.sort_values(
            by=sort_cols,
            kind="stable",
        ).reset_index(drop=True)

    helper_cols = [
        "__sample_key",
        "__start_int",
        "__end_int",
    ]

    excel_df = excel_df.drop(
        columns=[col for col in helper_cols if col in excel_df.columns]
    )

    print("[7] Writing output Excel...")
    output_excel.parent.mkdir(parents=True, exist_ok=True)

    excel_df.to_excel(
        output_excel,
        header=True,
        index=False,
        na_rep="",
    )

    print(f"\nWrote updated Excel to: {output_excel}")


if __name__ == "__main__":
    main()