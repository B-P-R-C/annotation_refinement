#!/usr/bin/env python3
# ver 0.0.23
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

REPLACE_ACTIONS = {
    "replace",
    "replace_sample",
    "replace_in_sample",
    "replace_from_sample",
    "replace_in_target",
    "replace_target",
    "update_sample",
}

ACTIONABLE_ACTIONS = (
    ADD_ACTIONS
    | REMOVE_ACTIONS
    | REPLACE_ACTIONS
)


PROTECTED_REMOVE_DIFF_TAGS = {
    "replace>insert",
    "replace>delete",
}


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
            + ", ".join(
                sorted(missing)
            )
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
            rename_map[
                actual
            ] = standard_name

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
        START_COL,
        END_COL,
    }

    missing = (
        required
        - set(df.columns)
    )

    if missing:
        raise ValueError(
            "Input Excel is missing required column(s): "
            + ", ".join(
                sorted(missing)
            )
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

    Large sequence/text columns are intentionally left untouched
    for performance.
    """

    df = df.copy()

    # Sample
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

    # Region
    if REGION_COL in df.columns:
        df[REGION_COL] = (
            df[REGION_COL]
            .fillna("")
            .astype(str)
            .str.strip()
            .str.upper()
        )

    # Segment
    if SEGMENT_COL in df.columns:
        df[SEGMENT_COL] = (
            df[SEGMENT_COL]
            .fillna("")
            .astype(str)
            .str.strip()
            .str.upper()
        )

    # Strand
    if STRAND_COL in df.columns:
        df[STRAND_COL] = (
            df[STRAND_COL]
            .fillna("")
            .astype(str)
            .str.strip()
        )

    # Target name
    if TARGET_NAME_COL in df.columns:
        df[TARGET_NAME_COL] = (
            df[TARGET_NAME_COL]
            .fillna("")
            .astype(str)
            .str.strip()
        )

    # Coordinates
    df["__start_int"] = pd.to_numeric(
        df[START_COL],
        errors="coerce",
    ).astype("Int64")

    df["__end_int"] = pd.to_numeric(
        df[END_COL],
        errors="coerce",
    ).astype("Int64")

    df[START_COL] = (
        df["__start_int"]
    )

    df[END_COL] = (
        df["__end_int"]
    )

    # Identity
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

    if REGION_COL not in excel_df.columns:
        raise ValueError(
            f"Input Excel must contain '{REGION_COL}' "
            "when --sample-list is supplied."
        )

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

        display_cols = [
            SAMPLE_COL,
            REGION_COL,
        ]

        display_cols = [
            col
            for col in display_cols
            if col in removed_df.columns
        ]

        removed_pairs = (
            removed_df[
                display_cols
            ]
            .drop_duplicates()
        )

        print(
            "\nFirst 20 removed sample/region combinations:"
        )

        print(
            removed_pairs
            .head(20)
            .to_string(
                index=False
            )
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
    Update Path for retained Excel rows using fasta_path
    from the decision summary.

    Matching rule:
      normalized sample + region

    Path updating is independent of further_action.

    For each retained Excel sample/region combination:
      - find matching decision-summary rows
      - collect non-empty fasta_path values
      - if exactly one path exists, use it
      - if multiple paths exist, warn and use the first
      - if no path exists, leave the current Path unchanged
    """

    if PATH_COL not in excel_df.columns:

        print(
            f"\nWarning: '{PATH_COL}' "
            "not found. Path update skipped."
        )

        return excel_df

    if REGION_COL not in excel_df.columns:

        print(
            f"\nWarning: '{REGION_COL}' "
            "not found. Path update skipped."
        )

        return excel_df

    print("\n" + "=" * 80)
    print("PATH UPDATE FROM DECISION SUMMARY")
    print("=" * 80)

    # -----------------------------------------------------------------
    # Build unique sample + region + fasta_path combinations
    # from decision summary.
    # -----------------------------------------------------------------

    path_rows = (
        decision_df.loc[
            (
                decision_df[
                    "__sample_key"
                ]
                != ""
            )
            &
            (
                decision_df[
                    "region"
                ]
                != ""
            )
            &
            (
                decision_df[
                    "fasta_path"
                ]
                != ""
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

    # -----------------------------------------------------------------
    # Determine retained Excel sample/region combinations.
    # -----------------------------------------------------------------

    excel_sample_regions = (
        excel_df.loc[
            (
                excel_df[
                    "__sample_key"
                ]
                != ""
            )
            &
            (
                excel_df[
                    REGION_COL
                ]
                != ""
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

    # -----------------------------------------------------------------
    # Update each sample + region separately.
    # -----------------------------------------------------------------

    for _, excel_key in excel_sample_regions.iterrows():

        sample_key = (
            excel_key[
                "__sample_key"
            ]
        )

        region = (
            excel_key[
                REGION_COL
            ]
        )

        sample_region_paths = (
            path_rows.loc[
                (
                    path_rows[
                        "__sample_key"
                    ]
                    == sample_key
                )
                &
                (
                    path_rows[
                        "region"
                    ]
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
                "has no matching fasta_path in "
                "decision summary. Existing Path retained."
            )

            continue

        path = (
            sample_region_paths[0]
        )

        if len(
            sample_region_paths
        ) > 1:

            multiple_path_count += 1

            print(
                f"Warning: {sample_key} / {region} "
                f"has {len(sample_region_paths)} different "
                "fasta_path values. "
                f"Using first: {path}"
            )

        mask = (
            (
                excel_df[
                    "__sample_key"
                ]
                == sample_key
            )
            &
            (
                excel_df[
                    REGION_COL
                ]
                == region
            )
        )

        count = int(
            mask.sum()
        )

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
    Parse current coordinate from target_gene_coord.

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

    region_start = int(
        match.group(1)
    )

    relative_start = int(
        match.group(3)
    )

    relative_end = int(
        match.group(4)
    )

    return (
        region_start
        + relative_start
        - 1,

        region_start
        + relative_end,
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
            decision_df[
                "__sample_key"
            ] != "",
            "__sample_key",
        ]
    )

    excel_keys = set(
        excel_df.loc[
            excel_df[
                "__sample_key"
            ] != "",
            "__sample_key",
        ]
    )

    matched = (
        decision_keys
        & excel_keys
    )

    unmatched = (
        decision_keys
        - excel_keys
    )

    pct = (
        100
        * len(matched)
        / len(decision_keys)
        if decision_keys
        else 0
    )

    print("\n" + "=" * 80)
    print("MATCHING SUMMARY")
    print("=" * 80)

    print(
        f"Decision samples: "
        f"{len(decision_keys)}"
    )

    print(
        f"Excel samples: "
        f"{len(excel_keys)}"
    )

    print(
        f"Matched: "
        f"{len(matched)}"
    )

    print(
        f"Unmatched: "
        f"{len(unmatched)}"
    )

    print(
        f"Match percentage: "
        f"{pct:.2f}%"
    )

    if unmatched:

        print(
            "\nFirst 20 unmatched samples:"
        )

        for key in sorted(
            unmatched
        )[:20]:

            print(
                f"  - {key}"
            )


# =============================================================================
# Remove actions
# =============================================================================

def apply_removals(
    decision_df,
    excel_df,
):
    """
    Apply remove_from_sample actions.

    Normally an Excel annotation is removed when the normalized sample,
    start coordinate, and end coordinate match a remove_from_sample
    decision.

    Exception:
      If diff_tag is replace>insert or replace>delete AND that same
      sample/start/end coordinate already exists in Excel, the existing
      Excel annotation is protected and is not removed.
    """

    sub = decision_df[
        decision_df[
            "further_action"
        ].isin(
            REMOVE_ACTIONS
        )
    ].copy()

    if sub.empty:
        print(
            "\nNo remove_from_sample rows."
        )
        return excel_df

    parsed = (
        sub[
            "target_gene_coord"
        ]
        .map(
            parse_target_gene_coord
        )
    )

    sub["__remove_start"] = (
        parsed.map(
            lambda x:
            x[0]
            if x
            else pd.NA
        )
    )

    sub["__remove_end"] = (
        parsed.map(
            lambda x:
            x[1]
            if x
            else pd.NA
        )
    )

    invalid = sub[
        sub["__remove_start"].isna()
        | sub["__remove_end"].isna()
    ]

    if not invalid.empty:

        print(
            "\nWarning: could not parse "
            "target_gene_coord for:"
        )

        display_cols = [
            "sample",
            "target_gene_coord",
            "diff_tag",
        ]

        display_cols = [
            col
            for col in display_cols
            if col in invalid.columns
        ]

        print(
            invalid[
                display_cols
            ]
            .head(20)
            .to_string(
                index=False
            )
        )

    sub = (
        sub.dropna(
            subset=[
                "__remove_start",
                "__remove_end",
            ]
        )
        .copy()
    )

    if sub.empty:
        return excel_df

    sub["__remove_start"] = (
        sub["__remove_start"]
        .astype("Int64")
    )

    sub["__remove_end"] = (
        sub["__remove_end"]
        .astype("Int64")
    )

    # -----------------------------------------------------------------
    # Protect replace>insert / replace>delete coordinates that already
    # exist in Excel.
    # -----------------------------------------------------------------

    protected_count = 0

    protected_candidates = (
        sub[
            sub[
                "diff_tag"
            ].isin(
                PROTECTED_REMOVE_DIFF_TAGS
            )
        ]
        .copy()
    )

    if not protected_candidates.empty:

        existing_coordinates = (
            excel_df[
                [
                    "__sample_key",
                    "__start_int",
                    "__end_int",
                ]
            ]
            .dropna(
                subset=[
                    "__start_int",
                    "__end_int",
                ]
            )
            .drop_duplicates()
            .rename(
                columns={
                    "__start_int":
                        "__remove_start",
                    "__end_int":
                        "__remove_end",
                }
            )
        )

        protected_keys = (
            protected_candidates[
                [
                    "__sample_key",
                    "__remove_start",
                    "__remove_end",
                ]
            ]
            .merge(
                existing_coordinates,
                on=[
                    "__sample_key",
                    "__remove_start",
                    "__remove_end",
                ],
                how="inner",
            )
            .drop_duplicates()
        )

        if not protected_keys.empty:

            sub = (
                sub.merge(
                    protected_keys.assign(
                        __protect_remove=True
                    ),
                    on=[
                        "__sample_key",
                        "__remove_start",
                        "__remove_end",
                    ],
                    how="left",
                )
            )

            protect_mask = (
                sub[
                    "__protect_remove"
                ]
                .fillna(False)
                .eq(True)
                &
                sub[
                    "diff_tag"
                ].isin(
                    PROTECTED_REMOVE_DIFF_TAGS
                )
            )

            protected_count = int(
                protect_mask.sum()
            )

            protected_rows = (
                sub.loc[
                    protect_mask,
                    [
                        "sample",
                        "diff_tag",
                        "target_gene_coord",
                    ],
                ]
                .copy()
            )

            print("\n" + "=" * 80)
            print("PROTECTED REMOVAL SUMMARY")
            print("=" * 80)

            print(
                "Protected remove requests: "
                f"{protected_count}"
            )

            if not protected_rows.empty:

                print(
                    "\nFirst 20 protected rows:"
                )

                print(
                    protected_rows
                    .head(20)
                    .to_string(
                        index=False
                    )
                )

            sub = (
                sub.loc[
                    ~protect_mask
                ]
                .drop(
                    columns=[
                        "__protect_remove"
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
            f"Protected removal requests: "
            f"{protected_count}"
        )

        print(
            "Excel rows removed: 0"
        )

        return excel_df

    # -----------------------------------------------------------------
    # Build normal removal keys.
    # -----------------------------------------------------------------

    removal_keys = (
        sub[
            [
                "__sample_key",
                "__remove_start",
                "__remove_end",
            ]
        ]
        .drop_duplicates()
        .rename(
            columns={
                "__remove_start":
                    "__start_int",

                "__remove_end":
                    "__end_int",
            }
        )
    )

    before = len(
        excel_df
    )

    excel_df = (
        excel_df.merge(
            removal_keys.assign(
                __remove=True
            ),
            on=[
                "__sample_key",
                "__start_int",
                "__end_int",
            ],
            how="left",
        )
    )

    excel_df = (
        excel_df.loc[
            excel_df[
                "__remove"
            ].isna()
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
        f"Removal requests: "
        f"{len(removal_keys)}"
    )

    print(
        f"Protected removal requests: "
        f"{protected_count}"
    )

    print(
        f"Excel rows removed: "
        f"{removed}"
    )

    return excel_df


# =============================================================================
# Add / replacement helpers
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
        value = float(
            value
        )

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
        excel_source_df[
            "__sample_key"
        ]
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
                excel_source_df[
                    "__sample_key"
                ]
                == sample_key
            )
            &
            (
                excel_source_df[
                    REGION_COL
                ]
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
            excel_source_df[
                "__sample_key"
            ]
            == sample_key
        )
        &
        (
            excel_source_df[
                REGION_COL
            ]
            == region
        )
    ]

    if rows.empty:
        return new_row

    existing = (
        rows.iloc[0]
    )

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
        decision_row[
            "__sample_key"
        ]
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

    new_row[
        SAMPLE_COL
    ] = choose_sample_name(
        excel_source_df,
        sample_key,
    )

    new_row[
        START_COL
    ] = int(
        start
    )

    new_row[
        END_COL
    ] = int(
        end
    )

    new_row[
        "__sample_key"
    ] = sample_key

    new_row[
        "__start_int"
    ] = int(
        start
    )

    new_row[
        "__end_int"
    ] = int(
        end
    )

    new_row = (
        copy_existing_values(
            new_row,
            excel_source_df,
            sample_key,
            region,
        )
    )

    if REGION_COL in excel_df.columns:

        new_row[
            REGION_COL
        ] = region

    if SEGMENT_COL in excel_df.columns:

        new_row[
            SEGMENT_COL
        ] = infer_segment_from_gene(
            gene
        )

    if STRAND_COL in excel_df.columns:

        new_row[
            STRAND_COL
        ] = (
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

        new_row[
            TARGET_SEQUENCE_COL
        ] = decision_row.get(
            "target_sequence",
            "",
        )

    if LIBRARY_SEQUENCE_COL in excel_df.columns:

        new_row[
            LIBRARY_SEQUENCE_COL
        ] = decision_row.get(
            "ref_sequence",
            "",
        )

    if IDENTITY_COL in excel_df.columns:

        new_row[
            IDENTITY_COL
        ] = identity

    if STATUS_COL in excel_df.columns:

        new_row[
            STATUS_COL
        ] = infer_status_from_identity(
            identity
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

            new_row[
                MAPPING_COL
            ] = mapping_tool

    return new_row


# =============================================================================
# Add / replace
# =============================================================================

def apply_adds_and_replacements(
    decision_df,
    excel_df,
    excel_source_df,
):
    """
    Apply add and replacement actions.

    Existing sample+gene rows are removed in one vectorized operation.
    """

    sub = decision_df[
        decision_df[
            "further_action"
        ].isin(
            ADD_ACTIONS
            | REPLACE_ACTIONS
        )
    ].copy()

    if sub.empty:

        print(
            "\nNo add/replace rows."
        )

        return excel_df

    parsed = (
        sub[
            "target_coords"
        ]
        .map(
            parse_target_coords
        )
    )

    sub["__new_start"] = (
        parsed.map(
            lambda x:
            x[0]
            if x
            else pd.NA
        )
    )

    sub["__new_end"] = (
        parsed.map(
            lambda x:
            x[1]
            if x
            else pd.NA
        )
    )

    invalid = sub[
        sub["__new_start"].isna()
        | sub["__new_end"].isna()
    ]

    if not invalid.empty:

        print(
            "\nWarning: could not parse "
            "target_coords for:"
        )

        print(
            invalid[
                [
                    "sample",
                    "gene",
                    "target_coords",
                ]
            ]
            .head(20)
            .to_string(
                index=False
            )
        )

    sub = (
        sub.dropna(
            subset=[
                "__new_start",
                "__new_end",
            ]
        )
        .copy()
    )

    if sub.empty:
        return excel_df

    sub["__new_start"] = (
        sub["__new_start"]
        .astype("Int64")
    )

    sub["__new_end"] = (
        sub["__new_end"]
        .astype("Int64")
    )

    sub["gene"] = (
        sub["gene"]
        .fillna("")
        .astype(str)
        .str.strip()
    )

    sub = (
        sub.drop_duplicates(
            subset=[
                "__sample_key",
                "gene",
                "__new_start",
                "__new_end",
            ]
        )
        .copy()
    )

    # -----------------------------------------------------------------
    # Remove stale sample+gene rows in one operation.
    # -----------------------------------------------------------------

    old_rows_removed = 0

    if TARGET_NAME_COL in excel_df.columns:

        stale_keys = (
            sub.loc[
                sub[
                    "gene"
                ] != "",
                [
                    "__sample_key",
                    "gene",
                ],
            ]
            .drop_duplicates()
            .rename(
                columns={
                    "gene":
                        TARGET_NAME_COL,
                }
            )
        )

        if not stale_keys.empty:

            excel_df = (
                excel_df.merge(
                    stale_keys.assign(
                        __remove_old=True
                    ),
                    on=[
                        "__sample_key",
                        TARGET_NAME_COL,
                    ],
                    how="left",
                )
            )

            remove_mask = (
                excel_df[
                    "__remove_old"
                ]
                .fillna(False)
                .eq(True)
            )

            old_rows_removed = int(
                remove_mask.sum()
            )

            excel_df = (
                excel_df.loc[
                    ~remove_mask
                ]
                .drop(
                    columns=[
                        "__remove_old"
                    ]
                )
                .copy()
            )

    # -----------------------------------------------------------------
    # Build new rows.
    # -----------------------------------------------------------------

    rows_to_add = []

    for _, row in sub.iterrows():

        rows_to_add.append(
            build_new_row(
                excel_df,
                excel_source_df,
                row,
                row[
                    "__new_start"
                ],
                row[
                    "__new_end"
                ],
            )
        )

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

    print("\n" + "=" * 80)
    print("ADD / REPLACE SUMMARY")
    print("=" * 80)

    print(
        f"Add/replace requests: "
        f"{len(sub)}"
    )

    print(
        f"Old rows removed: "
        f"{old_rows_removed}"
    )

    print(
        f"New rows added: "
        f"{len(rows_to_add)}"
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

    duplicate_df[
        "__identity_numeric"
    ] = pd.to_numeric(
        duplicate_df[
            IDENTITY_COL
        ],
        errors="coerce",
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
        f"Duplicate groups: "
        f"{len(duplicate_groups)}"
    )

    print(
        f"Rows involved: "
        f"{len(duplicate_df)}"
    )

    print(
        f"Duplicate rows removed: "
        f"{removed}"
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
        .to_string(
            index=False
        )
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
            "Only sample/region combinations found in the supplied "
            "sample list are retained. Path is updated from fasta_path "
            "in the decision summary immediately after sample filtering. "
            "Supports remove, add and replace actions, and resolves "
            "duplicate coordinate annotations by keeping the highest "
            "% identity."
        )
    )

    parser.add_argument(
        "--decision-summary",
        required=True,
        help=(
            "Decision summary TSV, CSV, "
            "XLSX, or XLS."
        ),
    )

    parser.add_argument(
        "--sample-list",
        required=True,
        help=(
            "TSV containing sample, ref, and region columns. "
            "Only sample/region combinations in this file "
            "will be retained in the output Excel."
        ),
    )

    parser.add_argument(
        "--input-excel",
        required=True,
        help=(
            "Input annotation Excel file."
        ),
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
        Path(
            args.output_excel
        )
        if args.output_excel
        else make_output_path(
            input_excel
        )
    )

    sheet_name = (
        args.sheet_name
    )

    if (
        isinstance(
            sheet_name,
            str,
        )
        and sheet_name.isdigit()
    ):
        sheet_name = int(
            sheet_name
        )

    # -----------------------------------------------------------------
    # Load decision summary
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
    # Load sample list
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
    # Load Excel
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
    # Normalize workflow-critical columns
    # -----------------------------------------------------------------

    print(
        "[4] Normalizing matching columns..."
    )

    excel_df = normalize_excel(
        excel_df
    )

    # -----------------------------------------------------------------
    # Retain only samples/regions found from FASTA + BED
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
    # Update Path from decision summary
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

    # Stable reference after filtering and path update,
    # before decision modifications.
    excel_source_df = (
        excel_df.copy()
    )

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
            decision_df[
                "further_action"
            ]
        )
        - known_actions
    )

    if unknown_actions:

        print(
            "\nWarning: unknown actions "
            "will be skipped:"
        )

        for action in unknown_actions:
            print(
                f"  - {action}"
            )

    # -----------------------------------------------------------------
    # Removals
    # -----------------------------------------------------------------

    print(
        "\n[7] Applying removals..."
    )

    excel_df = apply_removals(
        decision_df,
        excel_df,
    )

    # -----------------------------------------------------------------
    # Adds and replacements
    # -----------------------------------------------------------------

    print(
        "\n[8] Applying adds/replacements..."
    )

    excel_df = (
        apply_adds_and_replacements(
            decision_df,
            excel_df,
            excel_source_df,
        )
    )

    # -----------------------------------------------------------------
    # Resolve duplicates
    # -----------------------------------------------------------------

    print(
        "\n[9] Resolving duplicate annotations..."
    )

    excel_df = (
        remove_duplicate_annotations_by_identity(
            excel_df
        )
    )

    # -----------------------------------------------------------------
    # Final sort
    # -----------------------------------------------------------------

    print(
        "\n[10] Sorting output..."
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
            .reset_index(
                drop=True
            )
        )

    # -----------------------------------------------------------------
    # Remove internal helper columns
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
    # Write output
    # -----------------------------------------------------------------

    print(
        "\n[11] Writing output..."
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


if __name__ == "__main__":
    main()