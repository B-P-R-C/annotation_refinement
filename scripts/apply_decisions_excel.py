#!/usr/bin/env python3
# ver 0.0.25
# Giang Le
# Susan Ott

import argparse
import re
from pathlib import Path

import pandas as pd


# =============================================================================
# Constants
# =============================================================================

TARGET_GENE_COORD_RE = re.compile(
    r":(\d+)-(\d+)\s*$"
)

TARGET_COORDS_RE = re.compile(
    r":(\d+)-(\d+)@(\d+):(\d+)\s*$"
)


# Excel columns
SAMPLE_COL = "Sample"
REGION_COL = "Region"
SEGMENT_COL = "Segment"
START_COL = "Start coord"
END_COL = "End coord"
STRAND_COL = "Strand"

TARGET_NAME_COL = "Target name"
LIBRARY_NAME_COL = "Library name"
SHORT_NAME_COL = "Short name"

TARGET_SEQUENCE_COL = "Target sequence"
LIBRARY_SEQUENCE_COL = "Library sequence"
IDENTITY_COL = "% identity"

MAPPING_COL = "Mapping tool"
STATUS_COL = "Status"

CONTIG_COL = "Contig"
EXTRACTION_STATUS_COL = "Extraction status"
PATH_COL = "Path"
POPULATION_COL = "Population"


COPY_FROM_EXISTING_SAMPLE_COLS = [
    CONTIG_COL,
    EXTRACTION_STATUS_COL,
    PATH_COL,
    POPULATION_COL,
]


DECISION_MAPPING_TOOLS = {
    "blastn",
    "needle",
}


NO_ACTIONS = {
    "",
    "no_action",
    "same_as_flanking",
}

ADD_ACTIONS = {
    "add_to_sample",
}

REMOVE_ACTIONS = {
    "remove_from_sample",
}

ACTIONABLE_ACTIONS = (
    ADD_ACTIONS
    | REMOVE_ACTIONS
)


COORD_KEY_COLS = [
    "__sample_key",
    "region",
    "__coord_start",
    "__coord_end",
]


# =============================================================================
# IO
# =============================================================================

def read_decision_summary(path):
    """Read TSV, CSV, XLSX, or XLS decision summary."""

    path = Path(path)

    if not path.exists():
        raise FileNotFoundError(
            f"File does not exist: {path}"
        )

    suffix = path.suffix.lower()

    if suffix in {".tsv", ".txt"}:
        return pd.read_csv(
            path,
            sep="\t",
            dtype=str,
        ).fillna("")

    if suffix == ".csv":
        return pd.read_csv(
            path,
            dtype=str,
        ).fillna("")

    if suffix in {".xlsx", ".xls"}:
        return pd.read_excel(
            path,
            dtype=str,
        ).fillna("")

    raise ValueError(
        f"Unsupported decision-summary file type: {path}"
    )


def read_sample_list(path):
    """
    Read sample/ref/region TSV produced from discovered FASTA/BED files.
    """

    path = Path(path)

    if not path.exists():
        raise FileNotFoundError(
            f"Sample list does not exist: {path}"
        )

    df = pd.read_csv(
        path,
        sep="\t",
        dtype=str,
    ).fillna("")

    required = {
        "sample",
        "ref",
        "region",
    }

    missing = required - set(df.columns)

    if missing:
        raise ValueError(
            "Sample list is missing required column(s): "
            + ", ".join(sorted(missing))
        )

    df["sample"] = (
        df["sample"]
        .astype(str)
        .str.strip()
    )

    df["ref"] = (
        df["ref"]
        .astype(str)
        .str.strip()
    )

    df["region"] = (
        df["region"]
        .astype(str)
        .str.strip()
        .str.upper()
    )

    df["__sample_key"] = (
        normalize_sample_series(
            df["sample"]
        )
    )

    return df


def read_excel_sheet(
    path,
    sheet_name=0,
):
    """Read one Excel sheet."""

    return pd.read_excel(
        path,
        sheet_name=sheet_name,
        dtype=str,
    ).fillna("")


def make_output_path(input_excel):
    """Create default output filename."""

    path = Path(input_excel)

    return path.with_name(
        f"{path.stem}.updated{path.suffix}"
    )


def make_conflict_report_path(output_excel):
    """Create conflict report filename."""

    path = Path(output_excel)

    return path.with_name(
        f"{path.stem}.decision_conflicts.tsv"
    )


# =============================================================================
# Column handling
# =============================================================================

def normalize_colname(value):
    """Normalize column name for matching."""

    return re.sub(
        r"[^a-z0-9]+",
        "_",
        str(value).strip().lower(),
    ).strip("_")


def find_column(
    columns,
    candidates,
    required=True,
    label="column",
):
    """Find a column using normalized candidate names."""

    lookup = {
        normalize_colname(col): col
        for col in columns
    }

    for candidate in candidates:

        key = normalize_colname(
            candidate
        )

        if key in lookup:
            return lookup[key]

    if required:
        raise ValueError(
            f"Could not find required {label}. "
            f"Tried: {candidates}. "
            f"Available columns: {list(columns)}"
        )

    return None


def standardize_decision_columns(df):
    """
    Rename decision-summary columns to standard internal names.
    """

    candidates = {
        "sample": (
            ["sample"],
            True,
        ),
        "further_action": (
            [
                "further_action",
                "further action",
            ],
            True,
        ),
        "target_gene_coord": (
            [
                "target_gene_coord",
                "target gene coord",
            ],
            True,
        ),
        "region": (
            ["region"],
            False,
        ),
        "gene": (
            ["gene"],
            False,
        ),
        "target_coords": (
            [
                "target_coords",
                "target coords",
            ],
            False,
        ),
        "strand": (
            [
                "strand",
                "target_strand",
                "target strand",
            ],
            False,
        ),
        "target_sequence": (
            [
                "target_sequence",
                "target sequence",
            ],
            False,
        ),
        "ref_sequence": (
            [
                "ref_sequence",
                "ref sequence",
                "reference_sequence",
                "library sequence",
            ],
            False,
        ),
        "target_pident": (
            [
                "target_pident",
                "target_pidentity",
                "target pident",
                "target pidentity",
                "% identity",
            ],
            False,
        ),
        "mapping_tool": (
            [
                "tool",
                "mapping_tool",
                "mapping tool",
            ],
            False,
        ),
        "fasta_path": (
            [
                "fasta_path",
                "fasta path",
            ],
            False,
        ),
        "diff_tag": (
            [
                "diff_tag",
                "diff tag",
            ],
            False,
        ),
    }

    rename_map = {}

    for standard_name, (
        possible_names,
        required,
    ) in candidates.items():

        actual = find_column(
            df.columns,
            possible_names,
            required=required,
            label=standard_name,
        )

        if actual is not None:
            rename_map[actual] = standard_name

    df = df.rename(
        columns=rename_map
    ).copy()

    for col in candidates:
        if col not in df.columns:
            df[col] = ""

    return df


def validate_excel_columns(df):
    """Validate minimum required Excel columns."""

    required = {
        SAMPLE_COL,
        REGION_COL,
        START_COL,
        END_COL,
    }

    missing = required - set(df.columns)

    if missing:
        raise ValueError(
            "Input Excel is missing required column(s): "
            + ", ".join(sorted(missing))
        )


# =============================================================================
# Normalization
# =============================================================================

def normalize_sample_series(series):
    """
    Normalize sample names for internal matching.

    Original Sample display value is preserved separately.
    """

    text = (
        series
        .fillna("")
        .astype(str)
        .str.strip()
    )

    text = text.str.split().str[0]

    text = text.str.replace(
        r"\.pansn$",
        "",
        regex=True,
        case=False,
    )

    text = text.str.replace(
        r"_ref.*$",
        "",
        regex=True,
        case=False,
    )

    text = text.str.replace(
        r"_chm13.*$",
        "",
        regex=True,
        case=False,
    )

    text = text.str.replace(
        r"_chm.*$",
        "",
        regex=True,
        case=False,
    )

    text = text.str.replace(
        r"_nc.*$",
        "",
        regex=True,
        case=False,
    )

    text = text.str.replace(
        r"^(.+?_(?:hap[12]|mat|pat))(?:_|$).*$",
        r"\1",
        regex=True,
        case=False,
    )

    text = text.str.replace(
        r"\.(mat|pat)(?:_mt)?$",
        r"_\1",
        regex=True,
        case=False,
    )

    return text.str.lower()


def clean_text_series(series):
    """Strip whitespace and non-breaking spaces."""

    return (
        series
        .fillna("")
        .astype(str)
        .str.replace(
            "\u00a0",
            " ",
            regex=False,
        )
        .str.strip()
    )


def normalize_identity_series(series):
    """Convert identity values to numeric."""

    return pd.to_numeric(
        clean_text_series(
            series
        )
        .str.replace(
            "%",
            "",
            regex=False,
        ),
        errors="coerce",
    )


def normalize_excel(df):
    """
    Normalize only columns actually used by the workflow.

    Large sequence/text columns are intentionally left untouched.
    """

    df = df.copy()

    df[SAMPLE_COL] = (
        df[SAMPLE_COL]
        .fillna("")
        .astype(str)
        .str.strip()
    )

    df["__sample_key"] = (
        normalize_sample_series(
            df[SAMPLE_COL]
        )
    )

    df[REGION_COL] = (
        df[REGION_COL]
        .fillna("")
        .astype(str)
        .str.strip()
        .str.upper()
    )

    if SEGMENT_COL in df.columns:
        df[SEGMENT_COL] = (
            df[SEGMENT_COL]
            .fillna("")
            .astype(str)
            .str.strip()
            .str.upper()
        )

    if STRAND_COL in df.columns:
        df[STRAND_COL] = (
            df[STRAND_COL]
            .fillna("")
            .astype(str)
            .str.strip()
        )

    if TARGET_NAME_COL in df.columns:
        df[TARGET_NAME_COL] = (
            df[TARGET_NAME_COL]
            .fillna("")
            .astype(str)
            .str.strip()
        )

    df["__start_int"] = pd.to_numeric(
        df[START_COL],
        errors="coerce",
    ).astype("Int64")

    df["__end_int"] = pd.to_numeric(
        df[END_COL],
        errors="coerce",
    ).astype("Int64")

    df[START_COL] = df["__start_int"]
    df[END_COL] = df["__end_int"]

    if IDENTITY_COL in df.columns:
        df[IDENTITY_COL] = (
            normalize_identity_series(
                df[IDENTITY_COL]
            )
        )

    return df


def normalize_decisions(df):
    """Normalize decision-summary fields used by the workflow."""

    df = df.copy()

    df["further_action"] = (
        clean_text_series(
            df["further_action"]
        )
        .str.lower()
    )

    df["__sample_key"] = (
        normalize_sample_series(
            df["sample"]
        )
    )

    df["region"] = (
        clean_text_series(
            df["region"]
        )
        .str.upper()
    )

    df["gene"] = (
        clean_text_series(
            df["gene"]
        )
    )

    df["strand"] = (
        clean_text_series(
            df["strand"]
        )
    )

    df["mapping_tool"] = (
        clean_text_series(
            df["mapping_tool"]
        )
        .str.lower()
    )

    df["fasta_path"] = (
        clean_text_series(
            df["fasta_path"]
        )
    )

    df["diff_tag"] = (
        clean_text_series(
            df["diff_tag"]
        )
        .str.lower()
    )

    return df


# =============================================================================
# Sample-list filtering
# =============================================================================

def filter_excel_to_sample_list(
    excel_df,
    sample_list_df,
):
    """
    Retain only Excel rows whose normalized sample + region
    occur in the discovered FASTA/BED sample list.
    """

    print("\n" + "=" * 80)
    print("SAMPLE LIST FILTER")
    print("=" * 80)

    allowed = (
        sample_list_df[
            [
                "__sample_key",
                "region",
            ]
        ]
        .drop_duplicates()
        .rename(
            columns={
                "region": REGION_COL,
            }
        )
    )

    allowed = (
        allowed.loc[
            (
                allowed["__sample_key"] != ""
            )
            &
            (
                allowed[REGION_COL] != ""
            )
        ]
        .copy()
    )

    if allowed.empty:
        raise ValueError(
            "Sample list contains no valid sample/region combinations."
        )

    before_rows = len(excel_df)

    before_sample_regions = (
        excel_df[
            [
                "__sample_key",
                REGION_COL,
            ]
        ]
        .drop_duplicates()
    )

    excel_df = (
        excel_df.merge(
            allowed.assign(
                __keep_from_sample_list=True
            ),
            on=[
                "__sample_key",
                REGION_COL,
            ],
            how="left",
        )
    )

    keep_mask = (
        excel_df[
            "__keep_from_sample_list"
        ]
        .fillna(False)
        .eq(True)
    )

    removed_df = (
        excel_df.loc[
            ~keep_mask
        ]
        .copy()
    )

    excel_df = (
        excel_df.loc[
            keep_mask
        ]
        .drop(
            columns=[
                "__keep_from_sample_list",
            ]
        )
        .copy()
    )

    after_rows = len(excel_df)

    after_sample_regions = (
        excel_df[
            [
                "__sample_key",
                REGION_COL,
            ]
        ]
        .drop_duplicates()
    )

    print(
        f"Allowed sample/region combinations: "
        f"{len(allowed)}"
    )

    print(
        f"Excel sample/region combinations before: "
        f"{len(before_sample_regions)}"
    )

    print(
        f"Excel sample/region combinations retained: "
        f"{len(after_sample_regions)}"
    )

    print(
        f"Excel rows before: "
        f"{before_rows}"
    )

    print(
        f"Excel rows retained: "
        f"{after_rows}"
    )

    print(
        f"Excel rows removed: "
        f"{before_rows - after_rows}"
    )

    if not removed_df.empty:

        removed_pairs = (
            removed_df[
                [
                    SAMPLE_COL,
                    REGION_COL,
                ]
            ]
            .drop_duplicates()
        )

        print(
            "\nFirst 20 removed sample/region combinations:"
        )

        print(
            removed_pairs
            .head(20)
            .to_string(index=False)
        )

    return excel_df


# =============================================================================
# Path updates
# =============================================================================

def update_paths_from_decision_summary(
    decision_df,
    excel_df,
):
    """
    Update Path using fasta_path from decision summary.

    Matching:
      normalized sample + region

    Path updating is independent of further_action.
    """

    if PATH_COL not in excel_df.columns:

        print(
            f"\nWarning: '{PATH_COL}' "
            "not found. Path update skipped."
        )

        return excel_df

    print("\n" + "=" * 80)
    print("PATH UPDATE FROM DECISION SUMMARY")
    print("=" * 80)

    path_rows = (
        decision_df.loc[
            (
                decision_df["__sample_key"] != ""
            )
            &
            (
                decision_df["region"] != ""
            )
            &
            (
                decision_df["fasta_path"] != ""
            ),
            [
                "__sample_key",
                "region",
                "fasta_path",
            ],
        ]
        .drop_duplicates()
        .copy()
    )

    if path_rows.empty:

        print(
            "No valid sample/region/fasta_path "
            "combinations found in decision summary."
        )

        return excel_df

    excel_sample_regions = (
        excel_df.loc[
            (
                excel_df["__sample_key"] != ""
            )
            &
            (
                excel_df[REGION_COL] != ""
            ),
            [
                "__sample_key",
                REGION_COL,
            ],
        ]
        .drop_duplicates()
        .copy()
    )

    updated_sample_regions = 0
    updated_rows = 0
    missing_path_count = 0
    multiple_path_count = 0

    for _, excel_key in excel_sample_regions.iterrows():

        sample_key = excel_key["__sample_key"]
        region = excel_key[REGION_COL]

        sample_region_paths = (
            path_rows.loc[
                (
                    path_rows["__sample_key"]
                    == sample_key
                )
                &
                (
                    path_rows["region"]
                    == region
                ),
                "fasta_path",
            ]
            .drop_duplicates()
            .tolist()
        )

        if not sample_region_paths:

            missing_path_count += 1

            print(
                f"Warning: {sample_key} / {region} "
                "has no matching fasta_path. "
                "Existing Path retained."
            )

            continue

        path = sample_region_paths[0]

        if len(sample_region_paths) > 1:

            multiple_path_count += 1

            print(
                f"Warning: {sample_key} / {region} "
                f"has {len(sample_region_paths)} different "
                "fasta_path values. "
                f"Using first: {path}"
            )

        mask = (
            (
                excel_df["__sample_key"]
                == sample_key
            )
            &
            (
                excel_df[REGION_COL]
                == region
            )
        )

        count = int(mask.sum())

        if count == 0:
            continue

        excel_df.loc[
            mask,
            PATH_COL,
        ] = path

        updated_sample_regions += 1
        updated_rows += count

    print(
        f"Retained Excel sample/region combinations: "
        f"{len(excel_sample_regions)}"
    )

    print(
        f"Sample/region combinations updated: "
        f"{updated_sample_regions}"
    )

    print(
        f"Excel rows with Path updated: "
        f"{updated_rows}"
    )

    print(
        f"Sample/region combinations without fasta_path: "
        f"{missing_path_count}"
    )

    print(
        f"Sample/region combinations with multiple fasta_path values: "
        f"{multiple_path_count}"
    )

    return excel_df


# =============================================================================
# Coordinate parsing
# =============================================================================

def parse_target_gene_coord(value):
    """
    Parse current coordinates from target_gene_coord.

    Example:
      GCA_...__TRA:134678-134686
      -> (134678, 134686)
    """

    match = TARGET_GENE_COORD_RE.search(
        str(value).strip()
    )

    if not match:
        return None

    return (
        int(match.group(1)),
        int(match.group(2)),
    )


def parse_target_coords(value):
    """
    Convert target-relative coordinates to absolute coordinates.

    Example:
      SAMPLE|...:276291-298693@14186:14444

    Start = 276291 + 14186 - 1
    End   = 276291 + 14444
    """

    match = TARGET_COORDS_RE.search(
        str(value).strip()
    )

    if not match:
        return None

    region_start = int(match.group(1))
    relative_start = int(match.group(3))
    relative_end = int(match.group(4))

    return (
        region_start + relative_start - 1,
        region_start + relative_end,
    )


# =============================================================================
# Reporting
# =============================================================================

def report_matching_summary(
    decision_df,
    excel_df,
):
    """Print sample matching statistics."""

    decision_keys = set(
        decision_df.loc[
            decision_df["__sample_key"] != "",
            "__sample_key",
        ]
    )

    excel_keys = set(
        excel_df.loc[
            excel_df["__sample_key"] != "",
            "__sample_key",
        ]
    )

    matched = decision_keys & excel_keys
    unmatched = decision_keys - excel_keys

    pct = (
        100 * len(matched) / len(decision_keys)
        if decision_keys
        else 0
    )

    print("\n" + "=" * 80)
    print("MATCHING SUMMARY")
    print("=" * 80)

    print(f"Decision samples: {len(decision_keys)}")
    print(f"Excel samples: {len(excel_keys)}")
    print(f"Matched: {len(matched)}")
    print(f"Unmatched: {len(unmatched)}")
    print(f"Match percentage: {pct:.2f}%")

    if unmatched:

        print("\nFirst 20 unmatched samples:")

        for key in sorted(unmatched)[:20]:
            print(f"  - {key}")


# =============================================================================
# Prepare actionable decisions
# =============================================================================

def prepare_actionable_decisions(decision_df):
    """
    Parse coordinates for remove_from_sample and add_to_sample.

    remove_from_sample:
      target_gene_coord -> absolute start/end

    add_to_sample:
      target_coords -> absolute start/end

    Replacement actions are not processed.
    diff_tag is retained only for reporting.
    """

    print("\n" + "=" * 80)
    print("PREPARING ACTIONABLE DECISIONS")
    print("=" * 80)

    sub = (
        decision_df.loc[
            decision_df["further_action"].isin(
                ACTIONABLE_ACTIONS
            )
        ]
        .copy()
    )

    if sub.empty:

        print("No actionable decisions found.")

        sub["__coord_start"] = pd.Series(
            dtype="Int64"
        )

        sub["__coord_end"] = pd.Series(
            dtype="Int64"
        )

        return sub

    remove_mask = (
        sub["further_action"].isin(
            REMOVE_ACTIONS
        )
    )

    add_mask = (
        sub["further_action"].isin(
            ADD_ACTIONS
        )
    )

    parsed = pd.Series(
        [None] * len(sub),
        index=sub.index,
        dtype=object,
    )

    parsed.loc[remove_mask] = (
        sub.loc[
            remove_mask,
            "target_gene_coord",
        ]
        .map(parse_target_gene_coord)
    )

    parsed.loc[add_mask] = (
        sub.loc[
            add_mask,
            "target_coords",
        ]
        .map(parse_target_coords)
    )

    sub["__coord_start"] = (
        parsed.map(
            lambda x: x[0] if x else pd.NA
        )
        .astype("Int64")
    )

    sub["__coord_end"] = (
        parsed.map(
            lambda x: x[1] if x else pd.NA
        )
        .astype("Int64")
    )

    invalid_mask = (
        sub["__coord_start"].isna()
        |
        sub["__coord_end"].isna()
        |
        sub["__sample_key"].eq("")
        |
        sub["region"].eq("")
    )

    invalid = sub.loc[
        invalid_mask
    ].copy()

    if not invalid.empty:

        print(
            f"\nWarning: {len(invalid)} actionable "
            "decisions have invalid coordinates "
            "or missing sample/region."
        )

        display_cols = [
            "sample",
            "region",
            "gene",
            "further_action",
            "target_gene_coord",
            "target_coords",
            "diff_tag",
        ]

        print(
            invalid[
                display_cols
            ]
            .head(20)
            .to_string(index=False)
        )

    sub = (
        sub.loc[
            ~invalid_mask
        ]
        .copy()
    )

    if sub.empty:

        print(
            "No valid actionable decisions remain."
        )

        return sub

    sub = (
        sub.drop_duplicates(
            subset=[
                "further_action",
                "__sample_key",
                "region",
                "gene",
                "__coord_start",
                "__coord_end",
            ]
        )
        .copy()
    )

    remove_count = int(
        sub["further_action"].isin(
            REMOVE_ACTIONS
        ).sum()
    )

    add_count = int(
        sub["further_action"].isin(
            ADD_ACTIONS
        ).sum()
    )

    print(
        f"Valid remove_from_sample requests: "
        f"{remove_count}"
    )

    print(
        f"Valid add_to_sample requests: "
        f"{add_count}"
    )

    print(
        f"Invalid requests skipped: "
        f"{len(invalid)}"
    )

    return sub


# =============================================================================
# Conflict detection
# =============================================================================

def check_decision_conflicts(
    actionable_df,
    excel_source_df,
    conflict_report_path,
):
    """
    Identify coordinates targeted by both:
      remove_from_sample
      add_to_sample

    Matching:
      normalized sample
      region
      absolute start
      absolute end

    Conflict resolution:

    If coordinate exists in original filtered Excel:
      - preserve existing Excel annotation
      - skip removal
      - skip addition

    If coordinate does not exist:
      - removal does nothing
      - addition proceeds

    Write conflict TSV only if conflicts exist.

    Returns:
      protected_keys:
        DataFrame of conflicting coordinates that exist
        in original Excel.

      conflict_df:
        DataFrame describing all detected conflicts.
    """

    print("\n" + "=" * 80)
    print("DECISION CONFLICT CHECK")
    print("=" * 80)

    empty_keys = pd.DataFrame(
        columns=COORD_KEY_COLS
    )

    if actionable_df.empty:

        print("No actionable decisions to compare.")

        return empty_keys, pd.DataFrame()

    remove_df = (
        actionable_df.loc[
            actionable_df["further_action"].isin(
                REMOVE_ACTIONS
            )
        ]
        .copy()
    )

    add_df = (
        actionable_df.loc[
            actionable_df["further_action"].isin(
                ADD_ACTIONS
            )
        ]
        .copy()
    )

    print(
        f"Remove requests: {len(remove_df)}"
    )

    print(
        f"Add requests: {len(add_df)}"
    )

    if remove_df.empty or add_df.empty:

        print(
            "Overlapping remove/add coordinates: 0"
        )

        print(
            "No conflicting decisions detected."
        )

        return empty_keys, pd.DataFrame()

    # -----------------------------------------------------------------
    # Prepare removal-side report information.
    # -----------------------------------------------------------------

    remove_info = (
        remove_df[
            COORD_KEY_COLS
            + [
                "sample",
                "gene",
                "diff_tag",
                "target_gene_coord",
            ]
        ]
        .rename(
            columns={
                "sample": "remove_sample",
                "gene": "remove_gene",
                "diff_tag": "remove_diff_tag",
                "target_gene_coord":
                    "remove_target_gene_coord",
            }
        )
    )

    # -----------------------------------------------------------------
    # Prepare addition-side report information.
    # -----------------------------------------------------------------

    add_info = (
        add_df[
            COORD_KEY_COLS
            + [
                "sample",
                "gene",
                "diff_tag",
                "target_coords",
            ]
        ]
        .rename(
            columns={
                "sample": "add_sample",
                "gene": "add_gene",
                "diff_tag": "add_diff_tag",
                "target_coords":
                    "add_target_coords",
            }
        )
    )

    # -----------------------------------------------------------------
    # Find coordinates present in both decision groups.
    # -----------------------------------------------------------------

    conflict_df = (
        remove_info.merge(
            add_info,
            on=COORD_KEY_COLS,
            how="inner",
        )
    )

    if conflict_df.empty:

        print(
            "Overlapping remove/add coordinates: 0"
        )

        print(
            "No conflicting decisions detected."
        )

        return empty_keys, conflict_df

    # -----------------------------------------------------------------
    # Check which conflicting coordinates exist in Excel.
    # -----------------------------------------------------------------

    existing_coordinates = (
        excel_source_df.loc[
            excel_source_df["__start_int"].notna()
            &
            excel_source_df["__end_int"].notna(),
            [
                "__sample_key",
                REGION_COL,
                "__start_int",
                "__end_int",
            ],
        ]
        .drop_duplicates()
        .rename(
            columns={
                REGION_COL: "region",
                "__start_int": "__coord_start",
                "__end_int": "__coord_end",
            }
        )
    )

    conflict_df = (
        conflict_df.merge(
            existing_coordinates.assign(
                __exists_in_excel=True
            ),
            on=COORD_KEY_COLS,
            how="left",
        )
    )

    conflict_df["__exists_in_excel"] = (
        conflict_df["__exists_in_excel"]
        .fillna(False)
        .astype(bool)
    )

    conflict_df["resolution"] = (
        conflict_df["__exists_in_excel"].map(
            {
                True:
                    "Keep existing Excel annotation; "
                    "skip removal and addition",

                False:
                    "No existing annotation; "
                    "ignore removal and add annotation",
            }
        )
    )

    # -----------------------------------------------------------------
    # Protected coordinates:
    # conflicts that already exist in original Excel.
    # -----------------------------------------------------------------

    protected_keys = (
        conflict_df.loc[
            conflict_df["__exists_in_excel"],
            COORD_KEY_COLS,
        ]
        .drop_duplicates()
        .copy()
    )

    # -----------------------------------------------------------------
    # Prepare readable conflict report.
    # -----------------------------------------------------------------

    report_df = (
        conflict_df.rename(
            columns={
                "__sample_key": "Normalized sample",
                "region": "Region",
                "__coord_start": "Start coord",
                "__coord_end": "End coord",
                "remove_sample": "Remove sample",
                "remove_gene": "Remove gene",
                "remove_diff_tag": "Remove diff_tag",
                "remove_target_gene_coord":
                    "Remove target_gene_coord",
                "add_sample": "Add sample",
                "add_gene": "Add gene",
                "add_diff_tag": "Add diff_tag",
                "add_target_coords":
                    "Add target_coords",
                "__exists_in_excel":
                    "Exists in original Excel",
                "resolution": "Resolution",
            }
        )
    )

    report_cols = [
        "Normalized sample",
        "Region",
        "Start coord",
        "End coord",
        "Remove sample",
        "Remove gene",
        "Remove diff_tag",
        "Remove target_gene_coord",
        "Add sample",
        "Add gene",
        "Add diff_tag",
        "Add target_coords",
        "Exists in original Excel",
        "Resolution",
    ]

    report_df = (
        report_df[
            report_cols
        ]
        .copy()
    )

    report_df = (
        report_df.sort_values(
            by=[
                "Normalized sample",
                "Region",
                "Start coord",
                "End coord",
            ],
            kind="stable",
        )
        .reset_index(drop=True)
    )

    # -----------------------------------------------------------------
    # Write report only when conflicts exist.
    # -----------------------------------------------------------------

    conflict_report_path = Path(
        conflict_report_path
    )

    conflict_report_path.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    report_df.to_csv(
        conflict_report_path,
        sep="\t",
        index=False,
    )

    unique_conflicts = (
        conflict_df[
            COORD_KEY_COLS
        ]
        .drop_duplicates()
    )

    existing_conflicts = int(
        conflict_df.loc[
            conflict_df["__exists_in_excel"],
            COORD_KEY_COLS,
        ]
        .drop_duplicates()
        .shape[0]
    )

    missing_conflicts = (
        len(unique_conflicts)
        - existing_conflicts
    )

    print(
        "Overlapping remove/add coordinates: "
        f"{len(unique_conflicts)}"
    )

    print(
        "Conflicts with existing Excel annotations: "
        f"{existing_conflicts}"
    )

    print(
        "Conflicts without existing Excel annotations: "
        f"{missing_conflicts}"
    )

    print(
        f"Conflict report rows: {len(report_df)}"
    )

    print(
        "\nConflict report written to:"
    )

    print(
        conflict_report_path
    )

    print(
        "\nFirst 20 conflicts:"
    )

    print(
        report_df
        .head(20)
        .to_string(index=False)
    )

    return protected_keys, conflict_df


# =============================================================================
# Remove actions
# =============================================================================

def apply_removals(
    actionable_df,
    excel_df,
    protected_keys,
):
    """
    Apply remove_from_sample decisions.

    Matching:
      normalized sample + region + start + end

    diff_tag is ignored.

    Exception:
      If the same coordinate has both remove_from_sample
      and add_to_sample decisions AND the annotation
      exists in the original Excel, preserve it.

    Otherwise, remove matching Excel annotations.
    """

    sub = (
        actionable_df.loc[
            actionable_df["further_action"].isin(
                REMOVE_ACTIONS
            )
        ]
        .copy()
    )

    if sub.empty:

        print(
            "\nNo remove_from_sample rows."
        )

        return excel_df

    # -----------------------------------------------------------------
    # Exclude protected conflicting coordinates.
    # -----------------------------------------------------------------

    protected_remove_count = 0

    if not protected_keys.empty:

        sub = (
            sub.merge(
                protected_keys.assign(
                    __protected=True
                ),
                on=COORD_KEY_COLS,
                how="left",
            )
        )

        protected_mask = (
            sub["__protected"]
            .fillna(False)
            .eq(True)
        )

        protected_remove_count = int(
            protected_mask.sum()
        )

        sub = (
            sub.loc[
                ~protected_mask
            ]
            .drop(
                columns=[
                    "__protected"
                ]
            )
            .copy()
        )

    if sub.empty:

        print("\n" + "=" * 80)
        print("REMOVAL SUMMARY")
        print("=" * 80)

        print(
            "Removal requests remaining: 0"
        )

        print(
            "Protected conflicting removal requests: "
            f"{protected_remove_count}"
        )

        print(
            "Excel rows removed: 0"
        )

        return excel_df

    # -----------------------------------------------------------------
    # Build removal keys.
    # -----------------------------------------------------------------

    removal_keys = (
        sub[
            COORD_KEY_COLS
        ]
        .drop_duplicates()
        .rename(
            columns={
                "region": REGION_COL,
                "__coord_start": "__start_int",
                "__coord_end": "__end_int",
            }
        )
    )

    before = len(excel_df)

    excel_df = (
        excel_df.merge(
            removal_keys.assign(
                __remove=True
            ),
            on=[
                "__sample_key",
                REGION_COL,
                "__start_int",
                "__end_int",
            ],
            how="left",
        )
    )

    remove_mask = (
        excel_df["__remove"]
        .fillna(False)
        .eq(True)
    )

    excel_df = (
        excel_df.loc[
            ~remove_mask
        ]
        .drop(
            columns=[
                "__remove"
            ]
        )
        .copy()
    )

    removed = (
        before
        - len(excel_df)
    )

    print("\n" + "=" * 80)
    print("REMOVAL SUMMARY")
    print("=" * 80)

    print(
        f"Removal requests: {len(removal_keys)}"
    )

    print(
        "Protected conflicting removal requests: "
        f"{protected_remove_count}"
    )

    print(
        f"Excel rows removed: {removed}"
    )

    return excel_df


# =============================================================================
# Add helpers
# =============================================================================

def infer_segment_from_gene(gene):
    """Infer V/D/J/C from gene name."""

    gene = (
        str(gene)
        .strip()
        .upper()
    )

    if len(gene) >= 4:

        segment = gene[3]

        if segment in {
            "V",
            "D",
            "J",
            "C",
        }:
            return segment

    return ""


def infer_status_from_identity(value):
    """100 -> Known; below 100 -> Novel."""

    if pd.isna(value):
        return ""

    try:
        value = float(value)

    except (
        TypeError,
        ValueError,
    ):
        return ""

    if value == 100:
        return "Known"

    if value < 100:
        return "Novel"

    return ""


def choose_sample_name(
    excel_source_df,
    sample_key,
):
    """Preserve existing displayed Sample value."""

    rows = excel_source_df.loc[
        excel_source_df["__sample_key"]
        == sample_key
    ]

    if not rows.empty:

        return rows[
            SAMPLE_COL
        ].iloc[0]

    return sample_key


def infer_region_strand(
    excel_source_df,
    sample_key,
    region,
):
    """Infer strand from existing sample/region rows."""

    required = {
        "__sample_key",
        REGION_COL,
        STRAND_COL,
    }

    if not required.issubset(
        excel_source_df.columns
    ):
        return ""

    strands = (
        excel_source_df.loc[
            (
                excel_source_df["__sample_key"]
                == sample_key
            )
            &
            (
                excel_source_df[REGION_COL]
                == region
            ),
            STRAND_COL,
        ]
    )

    strands = strands[
        strands.isin(
            [
                "+",
                "-",
            ]
        )
    ]

    if strands.empty:
        return ""

    counts = (
        strands.value_counts()
    )

    if (
        len(counts) > 1
        and counts.iloc[0]
        == counts.iloc[1]
    ):
        return ""

    return counts.index[0]


def copy_existing_values(
    new_row,
    excel_source_df,
    sample_key,
    region,
):
    """
    Copy sample-level metadata from one
    existing row for the same sample+region.
    """

    if REGION_COL not in excel_source_df.columns:
        return new_row

    rows = excel_source_df.loc[
        (
            excel_source_df["__sample_key"]
            == sample_key
        )
        &
        (
            excel_source_df[REGION_COL]
            == region
        )
    ]

    if rows.empty:
        return new_row

    existing = rows.iloc[0]

    for col in COPY_FROM_EXISTING_SAMPLE_COLS:

        if col in excel_source_df.columns:

            new_row[col] = (
                existing.get(
                    col,
                    "",
                )
            )

    return new_row


def build_new_row(
    excel_df,
    excel_source_df,
    decision_row,
    start,
    end,
):
    """Build one new Excel annotation row."""

    new_row = {
        col: ""
        for col in excel_df.columns
    }

    sample_key = (
        decision_row["__sample_key"]
    )

    gene = (
        str(
            decision_row.get(
                "gene",
                "",
            )
        )
        .strip()
    )

    region = (
        str(
            decision_row.get(
                "region",
                "",
            )
        )
        .strip()
        .upper()
    )

    identity = (
        normalize_identity_series(
            pd.Series(
                [
                    decision_row.get(
                        "target_pident",
                        "",
                    )
                ]
            )
        )
        .iloc[0]
    )

    new_row[SAMPLE_COL] = (
        choose_sample_name(
            excel_source_df,
            sample_key,
        )
    )

    new_row[START_COL] = int(start)
    new_row[END_COL] = int(end)

    new_row["__sample_key"] = sample_key
    new_row["__start_int"] = int(start)
    new_row["__end_int"] = int(end)

    new_row = (
        copy_existing_values(
            new_row,
            excel_source_df,
            sample_key,
            region,
        )
    )

    if REGION_COL in excel_df.columns:
        new_row[REGION_COL] = region

    if SEGMENT_COL in excel_df.columns:
        new_row[SEGMENT_COL] = (
            infer_segment_from_gene(gene)
        )

    if STRAND_COL in excel_df.columns:

        new_row[STRAND_COL] = (
            infer_region_strand(
                excel_source_df,
                sample_key,
                region,
            )
            or str(
                decision_row.get(
                    "strand",
                    "",
                )
            ).strip()
        )

    for col in [
        TARGET_NAME_COL,
        LIBRARY_NAME_COL,
        SHORT_NAME_COL,
    ]:

        if col in excel_df.columns:
            new_row[col] = gene

    if TARGET_SEQUENCE_COL in excel_df.columns:

        new_row[TARGET_SEQUENCE_COL] = (
            decision_row.get(
                "target_sequence",
                "",
            )
        )

    if LIBRARY_SEQUENCE_COL in excel_df.columns:

        new_row[LIBRARY_SEQUENCE_COL] = (
            decision_row.get(
                "ref_sequence",
                "",
            )
        )

    if IDENTITY_COL in excel_df.columns:
        new_row[IDENTITY_COL] = identity

    if STATUS_COL in excel_df.columns:
        new_row[STATUS_COL] = (
            infer_status_from_identity(identity)
        )

    if MAPPING_COL in excel_df.columns:

        mapping_tool = (
            str(
                decision_row.get(
                    "mapping_tool",
                    "",
                )
            )
            .strip()
            .lower()
        )

        if mapping_tool in DECISION_MAPPING_TOOLS:
            new_row[MAPPING_COL] = mapping_tool

    return new_row


# =============================================================================
# Add actions
# =============================================================================

def apply_additions(
    actionable_df,
    excel_df,
    excel_source_df,
    protected_keys,
):
    """
    Apply add_to_sample decisions.

    Matching:
      normalized sample + region + start + end

    Rules:

    1. If coordinates already exist in original Excel:
       preserve existing annotation and skip addition.

    2. If coordinates are protected by a remove/add
       conflict with an existing Excel annotation:
       skip addition.

    3. If coordinates do not exist:
       add new annotation.

    4. If multiple add requests target identical
       coordinates, add only the first.

    No existing annotation is removed based on gene name.
    """

    sub = (
        actionable_df.loc[
            actionable_df["further_action"].isin(
                ADD_ACTIONS
            )
        ]
        .copy()
    )

    if sub.empty:

        print(
            "\nNo add_to_sample rows."
        )

        return excel_df

    total_requests = len(sub)

    # -----------------------------------------------------------------
    # Build coordinate set from original Excel.
    #
    # This is checked independently of removal operations.
    # -----------------------------------------------------------------

    original_coordinates = set()

    valid_original = (
        excel_source_df.loc[
            excel_source_df["__start_int"].notna()
            &
            excel_source_df["__end_int"].notna(),
            [
                "__sample_key",
                REGION_COL,
                "__start_int",
                "__end_int",
            ],
        ]
    )

    for sample_key, region, start, end in (
        valid_original.itertuples(
            index=False,
            name=None,
        )
    ):

        original_coordinates.add(
            (
                sample_key,
                region,
                int(start),
                int(end),
            )
        )

    # -----------------------------------------------------------------
    # Build protected coordinate set.
    # -----------------------------------------------------------------

    protected_coordinates = set()

    if not protected_keys.empty:

        for sample_key, region, start, end in (
            protected_keys[
                COORD_KEY_COLS
            ]
            .itertuples(
                index=False,
                name=None,
            )
        ):

            protected_coordinates.add(
                (
                    sample_key,
                    region,
                    int(start),
                    int(end),
                )
            )

    # -----------------------------------------------------------------
    # Track coordinates already present after removals.
    # -----------------------------------------------------------------

    occupied_coordinates = set()

    valid_current = (
        excel_df.loc[
            excel_df["__start_int"].notna()
            &
            excel_df["__end_int"].notna(),
            [
                "__sample_key",
                REGION_COL,
                "__start_int",
                "__end_int",
            ],
        ]
    )

    for sample_key, region, start, end in (
        valid_current.itertuples(
            index=False,
            name=None,
        )
    ):

        occupied_coordinates.add(
            (
                sample_key,
                region,
                int(start),
                int(end),
            )
        )

    # -----------------------------------------------------------------
    # Process additions.
    # -----------------------------------------------------------------

    rows_to_add = []

    skipped_existing = 0
    skipped_protected = 0
    skipped_duplicate = 0

    skipped_rows = []

    for _, row in sub.iterrows():

        coord_key = (
            row["__sample_key"],
            row["region"],
            int(row["__coord_start"]),
            int(row["__coord_end"]),
        )

        # Existing original Excel annotation takes priority.
        if coord_key in original_coordinates:

            skipped_existing += 1

            skipped_rows.append(
                {
                    "sample": row["sample"],
                    "region": row["region"],
                    "gene": row["gene"],
                    "start": coord_key[2],
                    "end": coord_key[3],
                    "reason":
                        "Coordinate exists in original Excel",
                }
            )

            continue

        # Additional protection for conflicts.
        if coord_key in protected_coordinates:

            skipped_protected += 1

            continue

        # Avoid duplicate additions.
        if coord_key in occupied_coordinates:

            skipped_duplicate += 1

            continue

        new_row = build_new_row(
            excel_df,
            excel_source_df,
            row,
            row["__coord_start"],
            row["__coord_end"],
        )

        rows_to_add.append(
            new_row
        )

        occupied_coordinates.add(
            coord_key
        )

    # -----------------------------------------------------------------
    # Append new annotations.
    # -----------------------------------------------------------------

    if rows_to_add:

        add_df = pd.DataFrame(
            rows_to_add,
            columns=excel_df.columns,
        )

        excel_df = pd.concat(
            [
                excel_df,
                add_df,
            ],
            ignore_index=True,
        )

    # -----------------------------------------------------------------
    # Summary.
    # -----------------------------------------------------------------

    print("\n" + "=" * 80)
    print("ADDITION SUMMARY")
    print("=" * 80)

    print(
        f"add_to_sample requests: {total_requests}"
    )

    print(
        "Skipped because coordinates exist "
        "in original Excel: "
        f"{skipped_existing}"
    )

    print(
        "Skipped due to protected conflicts: "
        f"{skipped_protected}"
    )

    print(
        "Skipped duplicate addition coordinates: "
        f"{skipped_duplicate}"
    )

    print(
        f"New annotations added: {len(rows_to_add)}"
    )

    if skipped_rows:

        print(
            "\nFirst 20 additions skipped because "
            "coordinates already exist:"
        )

        print(
            pd.DataFrame(
                skipped_rows
            )
            .head(20)
            .to_string(index=False)
        )

    return excel_df


# =============================================================================
# Duplicate cleanup
# =============================================================================

def remove_duplicate_annotations_by_identity(
    excel_df,
):
    """
    Resolve duplicate annotations efficiently.

    Duplicate definition:
      Sample
      Region
      Segment
      Start coord
      End coord

    Keep only the row with the highest % identity.

    Only duplicated rows are sorted.
    """

    required = [
        "__sample_key",
        REGION_COL,
        SEGMENT_COL,
        "__start_int",
        "__end_int",
        IDENTITY_COL,
    ]

    missing = [
        col
        for col in required
        if col not in excel_df.columns
    ]

    if missing:

        print(
            "\nWarning: duplicate cleanup skipped. "
            f"Missing columns: {missing}"
        )

        return excel_df

    key_cols = [
        "__sample_key",
        REGION_COL,
        SEGMENT_COL,
        "__start_int",
        "__end_int",
    ]

    duplicate_mask = (
        excel_df.duplicated(
            subset=key_cols,
            keep=False,
        )
    )

    duplicate_count = int(
        duplicate_mask.sum()
    )

    if duplicate_count == 0:

        print(
            "\nNo duplicate coordinate annotations found."
        )

        return excel_df

    unique_df = (
        excel_df.loc[
            ~duplicate_mask
        ]
        .copy()
    )

    duplicate_df = (
        excel_df.loc[
            duplicate_mask
        ]
        .copy()
    )

    duplicate_df["__identity_numeric"] = (
        pd.to_numeric(
            duplicate_df[IDENTITY_COL],
            errors="coerce",
        )
    )

    duplicate_groups = (
        duplicate_df[
            key_cols
        ]
        .drop_duplicates()
    )

    duplicate_df = (
        duplicate_df.sort_values(
            by=(
                key_cols
                + [
                    "__identity_numeric"
                ]
            ),
            ascending=[
                True,
                True,
                True,
                True,
                True,
                False,
            ],
            kind="stable",
            na_position="last",
        )
    )

    kept_duplicates = (
        duplicate_df.drop_duplicates(
            subset=key_cols,
            keep="first",
        )
        .drop(
            columns=[
                "__identity_numeric"
            ]
        )
    )

    removed = (
        len(duplicate_df)
        - len(kept_duplicates)
    )

    print("\n" + "=" * 80)
    print("DUPLICATE COORDINATE SUMMARY")
    print("=" * 80)

    print(
        f"Duplicate groups: {len(duplicate_groups)}"
    )

    print(
        f"Rows involved: {len(duplicate_df)}"
    )

    print(
        f"Duplicate rows removed: {removed}"
    )

    display_cols = [
        SAMPLE_COL,
        REGION_COL,
        SEGMENT_COL,
        START_COL,
        END_COL,
        TARGET_NAME_COL,
        IDENTITY_COL,
    ]

    display_cols = [
        col
        for col in display_cols
        if col in kept_duplicates.columns
    ]

    print(
        "\nRows retained from duplicate groups:"
    )

    print(
        kept_duplicates[
            display_cols
        ]
        .head(50)
        .to_string(index=False)
    )

    return pd.concat(
        [
            unique_df,
            kept_duplicates,
        ],
        ignore_index=True,
    )


# =============================================================================
# Main
# =============================================================================

def main():

    parser = argparse.ArgumentParser(
        description=(
            "Update annotation Excel from a decision summary. "
            "Retain only sample/region combinations in the sample list. "
            "Update Path from fasta_path. "
            "Process remove_from_sample and add_to_sample decisions. "
            "Check for overlapping remove/add coordinates before "
            "modifying annotations. "
            "Preserve existing Excel annotations when additions "
            "target identical sample/region/start/end coordinates. "
            "Write a conflict TSV only when overlapping decisions "
            "are detected. "
            "Resolve duplicate coordinate annotations by keeping "
            "the highest % identity."
        )
    )

    parser.add_argument(
        "--decision-summary",
        required=True,
        help=(
            "Decision summary TSV, CSV, XLSX, or XLS."
        ),
    )

    parser.add_argument(
        "--sample-list",
        required=True,
        help=(
            "TSV containing sample, ref, and region columns."
        ),
    )

    parser.add_argument(
        "--input-excel",
        required=True,
        help="Input annotation Excel file.",
    )

    parser.add_argument(
        "--output-excel",
        default=None,
        help=(
            "Output Excel file. "
            "Default: <input>.updated.xlsx"
        ),
    )

    parser.add_argument(
        "--sheet-name",
        default=0,
        help=(
            "Excel sheet name or index. "
            "Default: first sheet."
        ),
    )

    args = parser.parse_args()

    input_excel = Path(
        args.input_excel
    )

    output_excel = (
        Path(args.output_excel)
        if args.output_excel
        else make_output_path(input_excel)
    )

    conflict_report_path = (
        make_conflict_report_path(
            output_excel
        )
    )

    sheet_name = args.sheet_name

    if (
        isinstance(sheet_name, str)
        and sheet_name.isdigit()
    ):
        sheet_name = int(sheet_name)

    # -----------------------------------------------------------------
    # 1. Load decision summary
    # -----------------------------------------------------------------

    print(
        "\n[1] Loading decision summary..."
    )

    decision_df = (
        read_decision_summary(
            args.decision_summary
        )
    )

    decision_df = (
        standardize_decision_columns(
            decision_df
        )
    )

    decision_df = (
        normalize_decisions(
            decision_df
        )
    )

    # -----------------------------------------------------------------
    # 2. Load sample list
    # -----------------------------------------------------------------

    print(
        "[2] Loading sample list..."
    )

    sample_list_df = (
        read_sample_list(
            args.sample_list
        )
    )

    print(
        f"Sample-list rows: "
        f"{len(sample_list_df)}"
    )

    print(
        f"Unique sample/region combinations: "
        f"{len(sample_list_df[['__sample_key', 'region']].drop_duplicates())}"
    )

    # -----------------------------------------------------------------
    # 3. Load Excel
    # -----------------------------------------------------------------

    print(
        "[3] Loading Excel..."
    )

    excel_df = read_excel_sheet(
        args.input_excel,
        sheet_name=sheet_name,
    )

    validate_excel_columns(
        excel_df
    )

    # -----------------------------------------------------------------
    # 4. Normalize matching columns
    # -----------------------------------------------------------------

    print(
        "[4] Normalizing matching columns..."
    )

    excel_df = normalize_excel(
        excel_df
    )

    # -----------------------------------------------------------------
    # 5. Filter Excel using sample list
    # -----------------------------------------------------------------

    print(
        "[5] Filtering Excel using sample list..."
    )

    excel_df = (
        filter_excel_to_sample_list(
            excel_df,
            sample_list_df,
        )
    )

    # -----------------------------------------------------------------
    # 6. Update paths
    # -----------------------------------------------------------------

    print(
        "\n[6] Updating paths from decision summary..."
    )

    excel_df = (
        update_paths_from_decision_summary(
            decision_df,
            excel_df,
        )
    )

    # Stable original annotation reference after filtering
    # and path updates, before annotation modifications.
    excel_source_df = excel_df.copy()

    report_matching_summary(
        decision_df,
        excel_df,
    )

    # -----------------------------------------------------------------
    # Validate action names
    # -----------------------------------------------------------------

    known_actions = (
        NO_ACTIONS
        | ACTIONABLE_ACTIONS
    )

    unknown_actions = sorted(
        set(
            decision_df["further_action"]
        )
        - known_actions
    )

    if unknown_actions:

        print(
            "\nWarning: unknown actions "
            "will be skipped:"
        )

        for action in unknown_actions:
            print(f"  - {action}")

    # -----------------------------------------------------------------
    # 7. Prepare actionable decisions
    # -----------------------------------------------------------------

    print(
        "\n[7] Preparing actionable decisions..."
    )

    actionable_df = (
        prepare_actionable_decisions(
            decision_df
        )
    )

    # -----------------------------------------------------------------
    # 8. Check conflicts before modifying annotations
    # -----------------------------------------------------------------

    print(
        "\n[8] Checking decision conflicts..."
    )

    protected_keys, conflict_df = (
        check_decision_conflicts(
            actionable_df,
            excel_source_df,
            conflict_report_path,
        )
    )

    # -----------------------------------------------------------------
    # 9. Apply removals
    # -----------------------------------------------------------------

    print(
        "\n[9] Applying removals..."
    )

    excel_df = (
        apply_removals(
            actionable_df,
            excel_df,
            protected_keys,
        )
    )

    # -----------------------------------------------------------------
    # 10. Apply additions
    # -----------------------------------------------------------------

    print(
        "\n[10] Applying additions..."
    )

    excel_df = (
        apply_additions(
            actionable_df,
            excel_df,
            excel_source_df,
            protected_keys,
        )
    )

    # -----------------------------------------------------------------
    # 11. Resolve duplicates
    # -----------------------------------------------------------------

    print(
        "\n[11] Resolving duplicate annotations..."
    )

    excel_df = (
        remove_duplicate_annotations_by_identity(
            excel_df
        )
    )

    # -----------------------------------------------------------------
    # 12. Sort output
    # -----------------------------------------------------------------

    print(
        "\n[12] Sorting output..."
    )

    sort_cols = [
        col
        for col in [
            SAMPLE_COL,
            REGION_COL,
            "__start_int",
            "__end_int",
        ]
        if col in excel_df.columns
    ]

    if sort_cols:

        excel_df = (
            excel_df.sort_values(
                by=sort_cols,
                kind="stable",
            )
            .reset_index(drop=True)
        )

    # -----------------------------------------------------------------
    # 13. Remove internal helper columns
    # -----------------------------------------------------------------

    excel_df = (
        excel_df.drop(
            columns=[
                "__sample_key",
                "__start_int",
                "__end_int",
            ],
            errors="ignore",
        )
    )

    # -----------------------------------------------------------------
    # 14. Write output
    # -----------------------------------------------------------------

    print(
        "\n[13] Writing output..."
    )

    output_excel.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    excel_df.to_excel(
        output_excel,
        index=False,
        na_rep="",
    )

    print(
        f"\nWrote updated Excel to:\n"
        f"{output_excel}"
    )

    print("\n" + "=" * 80)
    print("FINAL SUMMARY")
    print("=" * 80)

    print(
        f"Final Excel rows: {len(excel_df)}"
    )

    if not conflict_df.empty:

        print(
            "Decision conflicts detected: "
            f"{len(conflict_df)} report rows"
        )

        print(
            f"Conflict report: {conflict_report_path}"
        )

    else:

        print(
            "Decision conflicts detected: 0"
        )

        print(
            "No conflict report generated."
        )

    print(
        "\nProcessing completed."
    )


if __name__ == "__main__":
    main()