#!/usr/bin/env python3
"""Add VDJ-Insights-derived fields to a refined annotation workbook.

The VDJ-Insights modules expect to run from a directory containing
annotation/annotation_report_all.xlsx and write their results there.

This wrapper gives them an isolated staging directory, so neither the
original VDJ-Insights run nor the notebook output is modified in place.

RSS.py expects its configuration at:

    <cwd>/tmp/config/config.yaml

This wrapper therefore accepts --config and copies that file into the
temporary staging directory before running the VDJ-Insights modules.

This version includes detailed stage-by-stage diagnostics so it is easier
to determine whether functionality, RSS/MEME/FIMO, and CDR processing
actually produced data.
"""

# ver 0.0.3
# Susan Ott

from __future__ import annotations

import argparse
import os
import shutil
import sys
import tempfile
from pathlib import Path

import pandas as pd


KEY_COLUMNS = [
    "Sample",
    "Region",
    "Segment",
    "Start coord",
    "End coord",
    "Strand",
    "Contig",
]

DERIVED_COLUMNS = [
    "Function",
    "Function_messenger",
    "Protein",
    "L-PART1",
    "L-PART2",
    "L-PART",
    "L-PART+V-EXON",
    "DONOR-SPLICE",
    "ACCEPTOR-SPLICE",
    "5'-RSS",
    "5'-RSS seq",
    "5'-p-value",
    "5'-q-value",
    "5'-score",
    "3'-RSS",
    "3'-RSS seq",
    "3'-p-value",
    "3'-q-value",
    "3'-score",
    "CDR1_start",
    "CDR1_stop",
    "CDR2_start",
    "CDR2_stop",
]


# ----------------------------------------------------------------------
# CLI
# ----------------------------------------------------------------------

def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Run VDJ-Insights functionality/RSS/CDR enrichment on a refined "
            "annotation workbook inside an isolated temporary directory."
        )
    )

    parser.add_argument(
        "--input",
        required=True,
        type=Path,
        help="Refined workbook produced by the comparison notebook.",
    )

    parser.add_argument(
        "--vdj-output",
        required=True,
        type=Path,
        help="VDJ-Insights run directory.",
    )

    parser.add_argument(
        "--vdj-source",
        required=True,
        type=Path,
        help="Local VDJ-Insights source checkout.",
    )

    parser.add_argument(
        "--config",
        required=True,
        type=Path,
        help=(
            "Path to the VDJ-Insights config.yaml file. "
            "It will be copied to tmp/config/config.yaml in the temporary "
            "staging directory."
        ),
    )

    parser.add_argument(
        "--output",
        required=True,
        type=Path,
        help="Output enriched workbook.",
    )

    parser.add_argument(
        "--species",
        default="Homo sapiens",
    )

    parser.add_argument(
        "--receptor-type",
        default="TR",
        choices=["TR", "IG"],
    )

    parser.add_argument(
        "--threads",
        type=int,
        default=4,
    )

    parser.add_argument(
        "--verbose",
        action="store_true",
    )

    return parser.parse_args()


# ----------------------------------------------------------------------
# Diagnostic helpers
# ----------------------------------------------------------------------

def print_banner(title: str) -> None:
    print("\n" + "=" * 80)
    print(title)
    print("=" * 80)


def print_path_status(label: str, path: Path) -> None:
    if path.exists():
        if path.is_dir():
            print(f"[OK] {label}: {path} [directory]")
        else:
            print(f"[OK] {label}: {path} [file]")
    else:
        print(f"[MISSING] {label}: {path}")


def dataframe_summary(label: str, df: pd.DataFrame) -> None:
    """
    Print basic diagnostics for a dataframe.
    """
    print_banner(label)

    print(f"Rows: {len(df)}")
    print(f"Columns: {len(df.columns)}")
    print(f"Empty dataframe: {df.empty}")

    if df.empty:
        return

    print("\nColumns:")
    print(", ".join(map(str, df.columns)))

    if "Segment" in df.columns:
        counts = (
            df["Segment"]
            .fillna("")
            .astype(str)
            .value_counts(dropna=False)
        )

        print("\nSegment counts:")
        print(counts.to_string())

    if "Region" in df.columns:
        counts = (
            df["Region"]
            .fillna("")
            .astype(str)
            .value_counts(dropna=False)
        )

        print("\nRegion counts:")
        print(counts.to_string())


def report_derived_columns(df: pd.DataFrame, stage: str) -> None:
    """
    Report whether expected derived columns exist and contain values.
    """
    print_banner(f"DERIVED COLUMN STATUS AFTER {stage}")

    present = [
        col
        for col in DERIVED_COLUMNS
        if col in df.columns
    ]

    missing = [
        col
        for col in DERIVED_COLUMNS
        if col not in df.columns
    ]

    print(f"Derived columns present: {len(present)}")
    print(f"Derived columns missing: {len(missing)}")

    if missing:
        print("\nMissing derived columns:")
        for col in missing:
            print(f"  - {col}")

    if not present:
        return

    print("\nPresent derived columns:")

    for col in present:
        series = df[col]

        nonempty_mask = (
            series.notna()
            & (series.astype(str).str.strip() != "")
        )

        nonempty = int(nonempty_mask.sum())

        print(
            f"  {col}: "
            f"non-empty={nonempty}/{len(df)}"
        )


def report_rss_columns(df: pd.DataFrame, stage: str) -> None:
    rss_columns = [
        "5'-RSS",
        "5'-RSS seq",
        "5'-p-value",
        "5'-q-value",
        "5'-score",
        "3'-RSS",
        "3'-RSS seq",
        "3'-p-value",
        "3'-q-value",
        "3'-score",
    ]

    print_banner(f"RSS RESULT STATUS AFTER {stage}")

    found_any_column = False

    for col in rss_columns:
        if col not in df.columns:
            print(f"[MISSING COLUMN] {col}")
            continue

        found_any_column = True

        nonempty = int(
            (
                df[col].notna()
                & (df[col].astype(str).str.strip() != "")
            ).sum()
        )

        print(
            f"{col}: non-empty={nonempty}/{len(df)}"
        )

    if not found_any_column:
        print("No RSS result columns are present.")


def inspect_annotation_report(
    annotation_path: Path,
    stage: str,
) -> pd.DataFrame | None:
    """
    Read and report the staged annotation workbook if it exists.
    """
    print_banner(f"CHECKING ANNOTATION REPORT AFTER {stage}")

    print_path_status(
        "annotation_report_all.xlsx",
        annotation_path,
    )

    if not annotation_path.exists():
        return None

    try:
        df = pd.read_excel(annotation_path)
    except Exception as exc:
        print(
            f"[ERROR] Could not read annotation report after "
            f"{stage}: {exc}"
        )
        return None

    dataframe_summary(
        f"ANNOTATION DATAFRAME AFTER {stage}",
        df,
    )

    report_derived_columns(
        df,
        stage,
    )

    return df


def inspect_rss_output_dirs(work: Path) -> None:
    """
    Inspect directories expected from RSS.py.
    """
    print_banner("RSS / MEME / FIMO OUTPUT DIRECTORY STATUS")

    paths = {
        "RSS base": work / "tmp" / "RSS",
        "RSS fasta": work / "tmp" / "RSS" / "fasta",
        "RSS fasta_gaps": work / "tmp" / "RSS" / "fasta_gaps",
        "RSS meme_output": work / "tmp" / "RSS" / "meme_output",
        "RSS fimo_output": work / "tmp" / "RSS" / "fimo_output",
    }

    for label, path in paths.items():
        print_path_status(label, path)

        if path.exists() and path.is_dir():
            entries = list(path.iterdir())

            print(
                f"    entries: {len(entries)}"
            )

            for entry in entries[:20]:
                print(
                    f"      - {entry.name}"
                )

            if len(entries) > 20:
                print(
                    f"      ... {len(entries) - 20} more"
                )


def inspect_specific_rss_files(work: Path) -> None:
    """
    Look for actual MEME/FIMO files beneath tmp/RSS.
    """
    print_banner("RSS / MEME / FIMO FILE CHECK")

    rss_root = work / "tmp" / "RSS"

    if not rss_root.exists():
        print(
            f"[MISSING] RSS root directory does not exist: {rss_root}"
        )
        return

    meme_files = list(
        rss_root.rglob("meme.txt")
    )

    fimo_files = list(
        rss_root.rglob("fimo.tsv")
    )

    fasta_files = list(
        rss_root.rglob("*.fasta")
    )

    print(
        f"FASTA files found: {len(fasta_files)}"
    )
    print(
        f"MEME meme.txt files found: {len(meme_files)}"
    )
    print(
        f"FIMO fimo.tsv files found: {len(fimo_files)}"
    )

    if meme_files:
        print("\nFirst MEME outputs:")
        for path in meme_files[:20]:
            print(f"  - {path}")

    if fimo_files:
        print("\nFirst FIMO outputs:")
        for path in fimo_files[:20]:
            print(f"  - {path}")


# ----------------------------------------------------------------------
# File preparation helpers
# ----------------------------------------------------------------------

def copy_tree(
    src: Path,
    dst: Path,
    label: str | None = None,
) -> None:
    """
    Copy a directory tree when the source exists.
    """
    if label is None:
        label = str(src)

    if src.exists():
        shutil.copytree(
            src,
            dst,
            dirs_exist_ok=True,
        )

        print(
            f"[COPIED] {label}"
        )
        print(
            f"         {src}"
        )
        print(
            f"      -> {dst}"
        )

    else:
        print(
            f"[SOURCE MISSING] {label}: {src}"
        )


def prepare_config(
    config_path: Path,
    work: Path,
) -> None:
    """
    Copy config.yaml into the exact location expected by VDJ-Insights.

    RSS.py loads:

        cwd / "tmp/config" / "config.yaml"
    """
    config_path = config_path.resolve()

    if not config_path.exists():
        raise FileNotFoundError(
            f"VDJ-Insights config file does not exist: {config_path}"
        )

    if not config_path.is_file():
        raise ValueError(
            f"VDJ-Insights config path is not a file: {config_path}"
        )

    config_dir = (
        work
        / "tmp"
        / "config"
    )

    config_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    destination = (
        config_dir
        / "config.yaml"
    )

    shutil.copy2(
        config_path,
        destination,
    )

    if not destination.exists():
        raise FileNotFoundError(
            f"Failed to prepare staged config file: {destination}"
        )

    print(
        f"Using VDJ-Insights config: {config_path}"
    )

    print(
        f"Staged config as: {destination}"
    )


# ----------------------------------------------------------------------
# Report preparation
# ----------------------------------------------------------------------

def prepare_report(
    report: pd.DataFrame,
) -> pd.DataFrame:
    """
    Prepare refined annotation report for reprocessing.
    """
    report = report.copy()

    for column in (
        "Target sequence",
        "Library sequence",
    ):
        if column in report.columns:
            report[column] = report[column].map(
                lambda value: (
                    value.upper()
                    if isinstance(value, str)
                    else value
                )
            )

    removed_columns = []

    for column in DERIVED_COLUMNS:
        if column in report.columns:
            report.drop(
                columns=column,
                inplace=True,
            )

            removed_columns.append(
                column
            )

    print_banner("PREPARE INPUT REPORT")

    print(
        f"Rows entering enrichment: {len(report)}"
    )

    print(
        "Removed derived columns before recalculation: "
        f"{len(removed_columns)}"
    )

    if removed_columns:
        for col in removed_columns:
            print(f"  - {col}")

    return report


# ----------------------------------------------------------------------
# Enrichment
# ----------------------------------------------------------------------

def enrich(
    report: pd.DataFrame,
    vdj_output: Path,
    vdj_source: Path,
    config_path: Path,
    species: str,
    receptor_type: str,
    threads: int,
    verbose: bool,
) -> pd.DataFrame:

    vdj_output = vdj_output.resolve()
    vdj_source = vdj_source.resolve()
    config_path = config_path.resolve()

    if not vdj_output.exists():
        raise FileNotFoundError(
            f"VDJ-Insights output directory does not exist: {vdj_output}"
        )

    if not vdj_source.exists():
        raise FileNotFoundError(
            f"VDJ-Insights source directory does not exist: {vdj_source}"
        )

    print_banner("ENRICHMENT INPUTS")

    print(f"VDJ output: {vdj_output}")
    print(f"VDJ source: {vdj_source}")
    print(f"Config: {config_path}")
    print(f"Species: {species}")
    print(f"Receptor type: {receptor_type}")
    print(f"Threads: {threads}")
    print(f"Verbose: {verbose}")

    with tempfile.TemporaryDirectory(
        prefix="vdj_refinement_"
    ) as temp:

        work = Path(temp)

        print_banner("STAGING DIRECTORY")

        print(
            f"Temporary staging directory: {work}"
        )

        annotation = (
            work
            / "annotation"
        )

        annotation.mkdir(
            parents=True,
            exist_ok=True,
        )

        annotation_report = (
            annotation
            / "annotation_report_all.xlsx"
        )

        prepared_report = prepare_report(
            report
        )

        prepared_report.to_excel(
            annotation_report,
            index=False,
        )

        print_path_status(
            "Staged annotation report",
            annotation_report,
        )

        inspect_annotation_report(
            annotation_report,
            "INITIAL STAGING",
        )

        # -------------------------------------------------------------
        # Reuse files/directories from original VDJ-Insights run
        # -------------------------------------------------------------

        print_banner("COPYING VDJ-INSIGHTS SUPPORT DATA")

        copy_tree(
            vdj_output / "tmp" / "region",
            work / "tmp" / "region",
            label="region data",
        )

        prepare_config(
            config_path=config_path,
            work=work,
        )

        copy_tree(
            vdj_output
            / "tmp"
            / "functionality"
            / "library",
            work
            / "tmp"
            / "functionality"
            / "library",
            label="functionality library",
        )

        copy_tree(
            vdj_output
            / "tmp"
            / "CDR"
            / "library",
            work
            / "tmp"
            / "CDR"
            / "library",
            label="CDR library",
        )

        copy_tree(
            vdj_output / "library",
            work / "library",
            label="main VDJ library",
        )

        print_banner("STAGING PATH CHECK")

        check_paths = {
            "annotation": work / "annotation",
            "config": work / "tmp" / "config",
            "region": work / "tmp" / "region",
            "functionality library":
                work / "tmp" / "functionality" / "library",
            "CDR library":
                work / "tmp" / "CDR" / "library",
            "library": work / "library",
        }

        for label, path in check_paths.items():
            print_path_status(
                label,
                path,
            )

        # -------------------------------------------------------------
        # Import VDJ-Insights
        # -------------------------------------------------------------

        vdj_source_string = str(
            vdj_source
        )

        if vdj_source_string not in sys.path:
            sys.path.insert(
                0,
                vdj_source_string,
            )

        print_banner("IMPORTING VDJ-INSIGHTS MODULES")

        from vdj_insights.scripts.functionality import main_functionality
        from vdj_insights.scripts.RSS import main_rss
        from vdj_insights.scripts.CDR import main_cdr

        print(
            "[OK] Imported main_functionality"
        )

        print(
            "[OK] Imported main_rss"
        )

        print(
            "[OK] Imported main_cdr"
        )

        old_cwd = Path.cwd()

        try:
            os.chdir(work)

            expected_config = (
                Path.cwd()
                / "tmp"
                / "config"
                / "config.yaml"
            )

            if not expected_config.exists():
                raise FileNotFoundError(
                    "VDJ-Insights staging config is missing immediately "
                    f"before execution: {expected_config}"
                )

            print_banner("STARTING VDJ-INSIGHTS")

            print(
                f"Running VDJ-Insights from staging directory: "
                f"{Path.cwd()}"
            )

            print(
                f"RSS configuration available at: "
                f"{expected_config}"
            )

            # ---------------------------------------------------------
            # Functionality
            # ---------------------------------------------------------

            print_banner(
                "STAGE 1/3: FUNCTIONALITY"
            )

            print(
                "Calling main_functionality..."
            )

            main_functionality(
                receptor_type,
                species,
                threads,
                verbose,
            )

            print(
                "main_functionality finished."
            )

            functionality_df = (
                inspect_annotation_report(
                    annotation_report,
                    "FUNCTIONALITY",
                )
            )

            if functionality_df is None:
                print(
                    "[WARNING] No annotation dataframe "
                    "available after functionality."
                )

            # ---------------------------------------------------------
            # RSS / MEME / FIMO
            # ---------------------------------------------------------

            print_banner(
                "STAGE 2/3: RSS / MEME / FIMO"
            )

            print(
                "Calling main_rss..."
            )

            main_rss(
                threads,
                verbose,
            )

            print(
                "main_rss finished."
            )

            rss_df = (
                inspect_annotation_report(
                    annotation_report,
                    "RSS",
                )
            )

            if rss_df is not None:
                report_rss_columns(
                    rss_df,
                    "RSS",
                )

            inspect_rss_output_dirs(
                work
            )

            inspect_specific_rss_files(
                work
            )

            # ---------------------------------------------------------
            # CDR
            # ---------------------------------------------------------

            print_banner(
                "STAGE 3/3: CDR"
            )

            print(
                "Calling main_cdr..."
            )

            main_cdr(
                species,
                receptor_type,
                threads,
                verbose,
            )

            print(
                "main_cdr finished."
            )

            cdr_df = (
                inspect_annotation_report(
                    annotation_report,
                    "CDR",
                )
            )

            if cdr_df is None:
                print(
                    "[WARNING] No annotation dataframe "
                    "available after CDR."
                )

        finally:
            os.chdir(
                old_cwd
            )

            print_banner(
                "RESTORED WORKING DIRECTORY"
            )

            print(
                f"Current working directory: "
                f"{Path.cwd()}"
            )

        # -------------------------------------------------------------
        # Final staged report
        # -------------------------------------------------------------

        print_banner(
            "FINAL STAGED ENRICHMENT RESULT"
        )

        if not annotation_report.exists():
            raise FileNotFoundError(
                "VDJ-Insights did not produce the expected enriched "
                f"annotation report: {annotation_report}"
            )

        enriched = pd.read_excel(
            annotation_report
        )

        dataframe_summary(
            "FINAL ENRICHED ANNOTATION",
            enriched,
        )

        report_derived_columns(
            enriched,
            "FINAL ENRICHMENT",
        )

        report_rss_columns(
            enriched,
            "FINAL ENRICHMENT",
        )

        if enriched.empty:
            print(
                "[WARNING] Final enriched dataframe is EMPTY."
            )
        else:
            print(
                f"[OK] Final enriched dataframe contains "
                f"{len(enriched)} rows."
            )

        restored = restore_non_vdj_rows(
            report,
            enriched,
        )

        dataframe_summary(
            "AFTER RESTORING NON-VDJ ROWS",
            restored,
        )

        return restored


# ----------------------------------------------------------------------
# Merge derived columns
# ----------------------------------------------------------------------

def add_derived_columns(
    original: pd.DataFrame,
    enriched: pd.DataFrame,
) -> pd.DataFrame:

    available_keys = [
        column
        for column in KEY_COLUMNS
        if (
            column in original.columns
            and column in enriched.columns
        )
    ]

    derived = [
        column
        for column in DERIVED_COLUMNS
        if column in enriched.columns
    ]

    if not available_keys:
        print(
            "[WARNING] Cannot merge derived columns: "
            "no shared key columns."
        )
        return original

    print_banner(
        "MERGING DERIVED COLUMNS INTO SECONDARY SHEET"
    )

    print(
        "Merge keys: "
        + ", ".join(available_keys)
    )

    print(
        "Derived columns available: "
        + ", ".join(derived)
    )

    lookup = (
        enriched[
            available_keys + derived
        ]
        .drop_duplicates(
            available_keys
        )
    )

    result = original.merge(
        lookup,
        on=available_keys,
        how="left",
        sort=False,
        suffixes=("", "_vdj"),
    )

    for column in derived:

        new_column = (
            f"{column}_vdj"
        )

        if new_column not in result.columns:
            continue

        if column in result.columns:

            result[column] = (
                result[column]
                .where(
                    result[column].notna(),
                    result[new_column],
                )
            )

            result.drop(
                columns=new_column,
                inplace=True,
            )

        else:

            result.rename(
                columns={
                    new_column: column
                },
                inplace=True,
            )

    for column in (
        "Target sequence",
        "Library sequence",
    ):
        if column in result.columns:

            result[column] = result[column].map(
                lambda value: (
                    value.upper()
                    if isinstance(value, str)
                    else value
                )
            )

    return result


# ----------------------------------------------------------------------
# Restore non-VDJ rows
# ----------------------------------------------------------------------

def restore_non_vdj_rows(
    base: pd.DataFrame,
    enriched: pd.DataFrame,
) -> pd.DataFrame:

    if (
        "Segment" not in base.columns
        or "Segment" not in enriched.columns
    ):
        return enriched

    keys = [
        column
        for column in KEY_COLUMNS
        if (
            column in base.columns
            and column in enriched.columns
        )
    ]

    if not keys:
        return enriched

    non_vdj = base[
        ~base["Segment"]
        .astype(str)
        .str.upper()
        .isin(["V", "D", "J"])
    ].copy()

    existing = set(
        map(
            tuple,
            enriched[keys]
            .astype(str)
            .to_numpy(),
        )
    )

    missing_mask = ~(
        non_vdj[keys]
        .astype(str)
        .apply(
            tuple,
            axis=1,
        )
        .isin(existing)
    )

    missing = (
        non_vdj[
            missing_mask
        ]
        .copy()
    )

    print_banner(
        "RESTORE NON-VDJ ROWS"
    )

    print(
        f"Non-VDJ rows in original: "
        f"{len(non_vdj)}"
    )

    print(
        f"Non-VDJ rows missing from enriched: "
        f"{len(missing)}"
    )

    if missing.empty:
        return enriched

    restored = pd.concat(
        [
            enriched,
            missing,
        ],
        ignore_index=True,
        sort=False,
    )

    sort_columns = [
        column
        for column in [
            "Sample",
            "Region",
            "Start coord",
        ]
        if column in restored.columns
    ]

    if sort_columns:
        restored = (
            restored
            .sort_values(
                sort_columns,
                kind="stable",
            )
            .reset_index(
                drop=True
            )
        )

    return restored


# ----------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------

def main() -> None:
    args = parse_args()

    print_banner(
        "ENRICH VDJ-INSIGHTS START"
    )

    print(f"Input: {args.input}")
    print(f"VDJ output: {args.vdj_output}")
    print(f"VDJ source: {args.vdj_source}")
    print(f"Config: {args.config}")
    print(f"Output: {args.output}")

    if not args.input.exists():
        raise FileNotFoundError(
            f"Input workbook does not exist: {args.input}"
        )

    if not args.config.exists():
        raise FileNotFoundError(
            f"Config file does not exist: {args.config}"
        )

    sheets = pd.read_excel(
        args.input,
        sheet_name=None,
    )

    if not sheets:
        raise ValueError(
            f"No worksheets found in input workbook: {args.input}"
        )

    print_banner(
        "INPUT WORKBOOK SHEETS"
    )

    for name, sheet in sheets.items():
        print(
            f"{name}: "
            f"rows={len(sheet)}, "
            f"columns={len(sheet.columns)}, "
            f"empty={sheet.empty}"
        )

    if "Updated annotation report" in sheets:
        report_sheet = (
            "Updated annotation report"
        )
    else:
        report_sheet = (
            list(sheets)[0]
        )

    print(
        f"\nUsing annotation report sheet: "
        f"{report_sheet}"
    )

    dataframe_summary(
        "INPUT REPORT BEFORE ENRICHMENT",
        sheets[report_sheet],
    )

    enriched = enrich(
        report=sheets[report_sheet],
        vdj_output=args.vdj_output,
        vdj_source=args.vdj_source,
        config_path=args.config,
        species=args.species,
        receptor_type=args.receptor_type,
        threads=args.threads,
        verbose=args.verbose,
    )

    sheets[report_sheet] = (
        enriched
    )

    for name, sheet in sheets.items():

        if name != report_sheet:

            print_banner(
                f"ADDING DERIVED COLUMNS TO SHEET: {name}"
            )

            sheets[name] = (
                add_derived_columns(
                    sheet,
                    enriched,
                )
            )

    for name, sheet in sheets.items():

        for column in (
            "Target sequence",
            "Library sequence",
        ):

            if column in sheet.columns:

                sheet[column] = (
                    sheet[column]
                    .map(
                        lambda value: (
                            value.upper()
                            if isinstance(value, str)
                            else value
                        )
                    )
                )

    print_banner(
        "FINAL WORKBOOK SHEET STATUS"
    )

    for name, sheet in sheets.items():

        print(
            f"{name}: "
            f"rows={len(sheet)}, "
            f"columns={len(sheet.columns)}, "
            f"empty={sheet.empty}"
        )

        report_derived_columns(
            sheet,
            f"OUTPUT SHEET {name}",
        )

    args.output.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    print_banner(
        "WRITING FINAL WORKBOOK"
    )

    with pd.ExcelWriter(
        args.output,
        engine="openpyxl",
    ) as writer:

        for name, sheet in sheets.items():

            print(
                f"Writing sheet: {name}"
            )

            sheet.to_excel(
                writer,
                sheet_name=name[:31],
                index=False,
            )

    print_banner(
        "COMPLETE"
    )

    print(
        f"Saved enriched workbook: "
        f"{args.output}"
    )


if __name__ == "__main__":
    main()