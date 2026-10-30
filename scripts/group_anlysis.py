#!/usr/bin/env python3

# Group analysis
# Ver 0.0.18
# Giang Le
# BPRC

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path
from typing import Iterator

import pandas as pd


INPUT_REQUIRED_COLUMNS = {
    "sample",
    "ref",
    "region",
    "diff_tag",
    "gene_event",
    "flanking_ref_genes",
    "flanking_sample_genes",
    "verdict",
    "ref_id",
    "ref_start",
    "ref_end",
    "ref_length",
    "target_id",
    "target_start",
    "target_end",
    "target_length",
    "target_sequence",
    "target_gene_coord",
}

INVALID_FILENAME_CHARS = re.compile(r"[^A-Za-z0-9._-]+")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Combine one or more blast_summary TSV files into a single dataframe, "
            "filter rows by diff_tag, summarize grouped patterns, and build "
            "FASTA/BED files for normalized reference-coordinate groups."
        )
    )

    parser.add_argument(
        "inputs",
        nargs="+",
        help="One or more blast_summary.tsv files.",
    )

    parser.add_argument(
        "-o",
        "--output",
        default="-",
        help="Write summary TSV here. Use '-' for stdout (default).",
    )

    parser.add_argument(
        "--no-replace-tag",
        action="store_true",
        help=(
            "Exclude pure replace rows where diff_tag is exactly 'replace'. "
            "Tags like 'replace>insert' and 'replace>delete' are still kept."
        ),
    )

    parser.add_argument(
        "--results-root",
        default="results/analysis",
        help="Root directory containing reference-region subdirectories.",
    )

    parser.add_argument(
        "--fasta-output-dir",
        default="combined_fastas_beds",
        help="Output directory for combined FASTA/BED files.",
    )

    parser.add_argument(
        "--proximity-threshold",
        type=int,
        default=500,
        help="Unused legacy option retained for compatibility.",
    )

    return parser.parse_args()


def normalize_series(series: pd.Series) -> pd.Series:
    return series.fillna("").astype(str).str.strip()


def classify_diff_tag(tag: str) -> str | None:
    tag = (tag or "").strip().lower()

    if "insert" in tag:
        return "insert"

    if "delete" in tag:
        return "delete"

    if tag == "replace":
        return "replace"

    return None


def join_unique(series: pd.Series, sep: str = ";") -> str:
    values = sorted({
        str(v).strip()
        for v in series.dropna()
        if str(v).strip()
    })

    return sep.join(values)


def join_ordered(series: pd.Series, sep: str = ";") -> str:
    values = [
        str(v).strip()
        for v in series
        if str(v).strip()
    ]

    return sep.join(values)


def load_file(path: Path) -> pd.DataFrame:
    df = pd.read_csv(
        path,
        sep="\t",
        dtype=str,
    )

    missing = INPUT_REQUIRED_COLUMNS - set(df.columns)

    if missing:
        raise ValueError(
            f"{path}: missing required columns: "
            f"{', '.join(sorted(missing))}"
        )

    df = df.copy()

    for col in INPUT_REQUIRED_COLUMNS:
        df[col] = normalize_series(df[col])

    return df


def _extract_gene_families(value: str) -> str:
    if pd.isna(value):
        return value

    families = []

    for gene in str(value).split("|"):
        gene = gene.strip()

        if not gene:
            continue

        family = gene.split("-")[0].split("*")[0]
        families.append(family)

    return "|".join(families)


def build_flanking_columns(df: pd.DataFrame) -> pd.DataFrame:
    df = df.copy()

    df["flanking_ref_gene_families"] = (
        df["flanking_ref_genes"].map(_extract_gene_families)
    )

    df["flanking_sample_gene_families"] = (
        df["flanking_sample_genes"].map(_extract_gene_families)
    )

    same_mask = (
        df["flanking_ref_gene_families"]
        == df["flanking_sample_gene_families"]
    )

    df["same_flanking_gene_families"] = same_mask.map({
        True: "Yes",
        False: "No",
    })

    df["flanking_genes"] = df["flanking_ref_gene_families"]

    df.loc[~same_mask, "flanking_genes"] = (
        df.loc[~same_mask, "flanking_ref_gene_families"]
        + ":"
        + df.loc[~same_mask, "flanking_sample_gene_families"]
    )

    return df


def sample_fasta_locations(
    sample_headers: list[str] | str,
    refs: list[str] | str,
    results_root: Path,
) -> list[Path]:

    if isinstance(sample_headers, str):
        sample_headers = [sample_headers]

    if isinstance(refs, str):
        refs = [refs]

    sample_headers = [
        str(x).strip()
        for x in sample_headers
        if str(x).strip()
    ]

    refs = [
        str(x).strip()
        for x in refs
        if str(x).strip()
    ]

    if not sample_headers or not refs:
        return []

    if len(refs) == 1:
        ref_values = refs * len(sample_headers)

    elif len(refs) == len(sample_headers):
        ref_values = refs

    else:
        raise ValueError(
            f"Length mismatch: "
            f"sample_headers={len(sample_headers)}, "
            f"refs={len(refs)}"
        )

    fasta_paths: list[Path] = []

    for sample_header, ref in zip(sample_headers, ref_values):
        parts = sample_header.split("|")

        if len(parts) < 2 or parts[0] != "SAMPLE":
            continue

        sample_prefix = parts[1].strip()
        sample_case = re.sub(r"_case\d+$", "", sample_prefix)

        ref_parts = ref.split("|")

        if len(ref_parts) < 2:
            continue

        ref_region = ref_parts[1].split(":")[0].strip()

        fasta_path = (
            results_root
            / ref_region
            / f"{sample_case}_{ref_region}"
            / "cases"
            / f"{sample_prefix}_regions.fa"
        )

        fasta_paths.append(fasta_path)

    return fasta_paths


def read_fasta(fasta_path: Path) -> Iterator[tuple[str, str]]:
    header = None
    seq_lines: list[str] = []

    with fasta_path.open() as fh:
        for line in fh:
            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(seq_lines)

                header = line[1:]
                seq_lines = []

            else:
                seq_lines.append(line)

    if header is not None:
        yield header, "".join(seq_lines)


def normalize_ref_header(header: str) -> str:
    parts = header.split("|")

    if len(parts) >= 3 and parts[0].strip() == "REF":
        coord = parts[-1].strip()

        if coord:
            return f"REF|{coord}"

    return header


def bed_fields_from_input(
    entry: str,
    gene_event: str,
) -> tuple[str, int, int, str] | None:

    entry = str(entry).strip()

    if not entry or entry == "@:" or "@" not in entry:
        return None

    seq_name, coord_part = entry.rsplit("@", 1)

    if ":" not in coord_part:
        return None

    start_s, end_s = coord_part.split(":", 1)

    if not start_s.strip() or not end_s.strip():
        return None

    try:
        start = int(start_s) - 1
        end = int(end_s)

    except ValueError:
        return None

    return seq_name, start, end, gene_event


def ref_tag_from_list(ref_list: list[str]) -> str:
    if not ref_list or not ref_list[0]:
        return "NA"

    ref = ref_list[0]

    if ref.startswith("REF|"):
        ref = ref.split("|", 1)[1]

    return ref.split(":", 1)[0]


def sanitize_filename_part(text: str) -> str:
    text = str(text)

    text = text.replace("*", "_")
    text = text.replace("-", "_")
    text = text.replace(">", "_")
    text = text.replace("/", "_")
    text = text.replace("|", "_")

    text = INVALID_FILENAME_CHARS.sub("_", text)
    text = re.sub(r"_+", "_", text)

    return text.strip("_")


def build_combined_fasta_bed(
    gene_event: str,
    diff_tag: str,
    sample_list: list[str],
    ref_list: list[str],
    region_list: list[str],
    verdict: str,
    results_root: Path,
    fasta_bed_out: Path,
    flanking_genes: str = "",
    file_suffix: str = "",
) -> dict:

    fasta_paths = sample_fasta_locations(
        sample_list,
        ref_list,
        results_root=results_root,
    )

    all_fasta_records: list[tuple[str, str]] = []
    all_bed_records: list[tuple[str, int, int, str]] = []

    ref_headers: set[str] = set()
    seen_ref_headers: set[str] = set()
    seen_sample_headers: set[str] = set()

    seen_fasta_records: set[tuple[str, str]] = set()
    seen_bed_records: set[tuple[str, int, int, str]] = set()

    missing_samples: list[str] = []

    fasta_bed_out.mkdir(
        parents=True,
        exist_ok=True,
    )

    for sample_header, fasta_path in zip(sample_list, fasta_paths):
        if not fasta_path.exists():
            print(
                f"WARNING: missing FASTA file for "
                f"sample={sample_header}: {fasta_path}",
                file=sys.stderr,
            )

            missing_samples.append(sample_header)
            continue

        for header, seq in read_fasta(fasta_path):
            record_type = header.split("|", 1)[0].strip()

            if record_type == "REF":
                norm_header = normalize_ref_header(header)
                ref_headers.add(norm_header)

                fasta_key = (norm_header, seq)

                if fasta_key not in seen_fasta_records:
                    all_fasta_records.append((norm_header, seq))
                    seen_fasta_records.add(fasta_key)
                    seen_ref_headers.add(norm_header)

            else:
                fasta_key = (header, seq)

                if fasta_key not in seen_fasta_records:
                    all_fasta_records.append((header, seq))
                    seen_fasta_records.add(fasta_key)
                    seen_sample_headers.add(header)

    for sample_entry in sample_list:
        bed_key = bed_fields_from_input(
            sample_entry,
            gene_event,
        )

        if bed_key is not None and bed_key not in seen_bed_records:
            all_bed_records.append(bed_key)
            seen_bed_records.add(bed_key)

    for ref_entry in ref_list:
        bed_key = bed_fields_from_input(
            ref_entry,
            gene_event,
        )

        if bed_key is not None and bed_key not in seen_bed_records:
            all_bed_records.append(bed_key)
            seen_bed_records.add(bed_key)

    suffix_part = (
        f"_{sanitize_filename_part(file_suffix)}"
        if file_suffix
        else ""
    )

    ref_tag = ref_tag_from_list(ref_list)
    gene_tag = sanitize_filename_part(gene_event)
    flank_tag = sanitize_filename_part(flanking_genes)
    diff_tag_clean = sanitize_filename_part(diff_tag)
    verdict_tag = sanitize_filename_part(verdict)

    fasta_out = fasta_bed_out / (
        f"{ref_tag}_{gene_tag}_{flank_tag}_"
        f"{diff_tag_clean}_{verdict_tag}{suffix_part}.fa"
    )

    bed_out = fasta_bed_out / (
        f"{ref_tag}_{gene_tag}_{flank_tag}_"
        f"{diff_tag_clean}_{verdict_tag}{suffix_part}.bed"
    )

    with fasta_out.open("w") as fasta_handle:
        for header, seq in all_fasta_records:
            fasta_handle.write(f">{header}\n{seq}\n")

    with bed_out.open("w") as bed_handle:
        for chrom, start, end, name in all_bed_records:
            bed_handle.write(
                f"{chrom}\t{start}\t{end}\t{name}\n"
            )

    return {
        "gene_event": gene_event,
        "diff_tag": diff_tag,
        "verdict": verdict,
        "fasta_out": fasta_out,
        "bed_out": bed_out,
        "n_fasta_records": len(all_fasta_records),
        "n_bed_records": len(all_bed_records),
        "n_ref_headers": len(ref_headers),
        "n_seen_ref_headers": len(seen_ref_headers),
        "n_seen_sample_headers": len(seen_sample_headers),
        "missing_samples": missing_samples,
    }


def gene_to_family(value: str) -> str:
    value = (value or "").strip()

    if not value:
        return ""

    return value.split("-")[0].split("*")[0]


# ============================================================
# FURTHER ACTION CLASSIFICATION
# Version 0.0.18
# ============================================================

def determine_further_action(
    diff_tag: str,
    verdict: str,
    gene_event: str,
    flanking_genes: str,
    ref_length: str,
    target_length: str,
) -> str:
    """
    Determine the action required for a gene event.

    Rules:

    1. If the gene belongs to the flanking gene families:
       same_as_flanking

    2. Deleted genes:
       IDENTICAL or VARIANT -> add_to_sample

    3. Inserted genes:
       IDENTICAL -> remove_from_sample

       MISSING -> remove_from_sample

       VARIANT and reference length < 10 bp
           -> remove_from_sample

       DIVERGENT and reference length < 10 bp
           -> remove_from_sample

       VARIANT or DIVERGENT and reference length >= 10 bp
           -> no_action

    4. All other cases:
       no_action

    The reference gene length determines the short-gene rule.

    Version 0.0.18:
        Added MISSING inserted genes -> remove_from_sample.
    """

    diff_lower = (diff_tag or "").strip().lower()
    verdict_upper = (verdict or "").strip().upper()

    gene_event_family = gene_to_family(gene_event)

    flanking_tokens = {
        token.strip()
        for token in str(flanking_genes or "")
        .replace(":", "|")
        .split("|")
        if token.strip()
    }

    # --------------------------------------------------------
    # Rule 1: Same family as flanking genes
    # --------------------------------------------------------

    if gene_event_family and gene_event_family in flanking_tokens:
        return "same_as_flanking"

    if not verdict_upper:
        return "no_action"

    # --------------------------------------------------------
    # Rule 2: Deleted genes
    # --------------------------------------------------------

    if "delete" in diff_lower and verdict_upper in {
        "IDENTICAL",
        "VARIANT",
    }:
        return "add_to_sample"

    # --------------------------------------------------------
    # Rule 3: Inserted genes
    # --------------------------------------------------------

    if "insert" in diff_lower:

        # IDENTICAL inserted genes are always removed.
        if verdict_upper == "IDENTICAL":
            return "remove_from_sample"

        # NEW in version 0.0.18:
        # MISSING inserted genes that would otherwise
        # have no_action are removed from sample.
        if verdict_upper == "MISSING":
            return "remove_from_sample"

        # Short inserted VARIANT or DIVERGENT genes
        if verdict_upper in {"VARIANT", "DIVERGENT"}:

            try:
                gene_length = int(ref_length)

            except (ValueError, TypeError):
                gene_length = None

            if gene_length is not None and 0 < gene_length < 10:
                return "remove_from_sample"

            return "no_action"

    # --------------------------------------------------------
    # Rule 4: Default
    # --------------------------------------------------------

    return "no_action"


def target_coords_from_region_offset(row: pd.Series) -> str:
    target_id = str(row.get("target_id", "")).strip()
    target_start_s = str(row.get("target_start", "")).strip()
    target_end_s = str(row.get("target_end", "")).strip()

    if not target_id or not target_start_s or not target_end_s:
        return ""

    match = re.search(r":(\d+)-(\d+)$", target_id)

    if not match:
        return ""

    try:
        region_left = int(match.group(1))
        target_start = int(target_start_s)
        target_end = int(target_end_s)

    except ValueError:
        return ""

    corrected_start = region_left + target_start - 1
    corrected_end = region_left + target_end

    return f"{target_id}@{corrected_start}:{corrected_end}"


# ============================================================
# MAIN
# ============================================================

def main() -> int:
    args = parse_args()

    results_root = Path(args.results_root)
    fasta_output_dir = Path(args.fasta_output_dir)

    if args.proximity_threshold < 0:
        print(
            "ERROR: --proximity-threshold must be >= 0",
            file=sys.stderr,
        )
        return 1

    frames = []

    for input_path in args.inputs:
        path = Path(input_path)

        if not path.exists():
            print(
                f"ERROR: file not found: {path}",
                file=sys.stderr,
            )
            return 1

        try:
            frames.append(load_file(path))

        except ValueError as exc:
            print(
                f"ERROR: {exc}",
                file=sys.stderr,
            )
            return 1

    combined_df = pd.concat(
        frames,
        ignore_index=True,
    )

    allowed_classes = {
        "insert",
        "delete",
        "replace",
    }

    if args.no_replace_tag:
        allowed_classes.remove("replace")

    combined_df["diff_class"] = (
        combined_df["diff_tag"].map(classify_diff_tag)
    )

    filtered_df = combined_df.loc[
        combined_df["diff_class"].isin(allowed_classes)
    ].copy()

    if filtered_df.empty:
        print(
            "WARNING: no rows matched the diff_tag filter classes: "
            f"{', '.join(sorted(allowed_classes))}",
            file=sys.stderr,
        )

    filtered_df = build_flanking_columns(filtered_df)

    # --------------------------------------------------------
    # Reference coordinates
    # --------------------------------------------------------

    filtered_df["ref_coords"] = (
        filtered_df["ref_id"]
        + "@"
        + filtered_df["ref_start"].astype(str)
        + ":"
        + filtered_df["ref_end"].astype(str)
    )

    # --------------------------------------------------------
    # Determine further action
    #
    # Version 0.0.18:
    # Inserted MISSING genes -> remove_from_sample,
    # unless same_as_flanking applies.
    # --------------------------------------------------------

    filtered_df["further_action"] = filtered_df.apply(
        lambda row: determine_further_action(
            row["diff_tag"],
            row["verdict"],
            row["gene_event"],
            row["flanking_genes"],
            row["ref_length"],
            row["target_length"],
        ),
        axis=1,
    )

    # --------------------------------------------------------
    # Target coordinates
    # --------------------------------------------------------

    filtered_df["target_coords"] = (
        filtered_df["target_gene_coord"]
    )

    # Remove rows without BLAST/Needle hits.
    filtered_df = filtered_df.loc[
        filtered_df["ref_id"].ne("")
        & filtered_df["target_id"].ne("")
    ].copy()

    filtered_df["target_coords"] = (
        filtered_df["target_id"]
        + "@"
        + filtered_df["target_start"].astype(str)
        + ":"
        + filtered_df["target_end"].astype(str)
    )

    # --------------------------------------------------------
    # Group summary
    # --------------------------------------------------------

    summary_df = (
        filtered_df.groupby(
            [
                "gene_event",
                "diff_tag",
                "flanking_genes",
                "same_flanking_gene_families",
                "ref",
                "region",
            ],
            dropna=False,
            sort=True,
        )
        .agg(
            number_of_cases=("sample", "size"),
            samples=(
                "sample",
                lambda s: join_ordered(s, sep=";"),
            ),
            verdict=(
                "verdict",
                lambda s: join_unique(s, sep="/"),
            ),
            further_action=(
                "further_action",
                lambda s: join_unique(s, sep="/"),
            ),
            ref_coords=(
                "ref_coords",
                lambda s: join_ordered(s, sep=";"),
            ),
            target_coords=(
                "target_coords",
                lambda s: join_ordered(s, sep=";"),
            ),
        )
        .reset_index()
    )

    filtered_df = filtered_df.copy()

    filtered_df["normalized_ref_coord"] = (
        filtered_df["ref_coords"].map(normalize_ref_header)
    )

    # --------------------------------------------------------
    # Build combined FASTA/BED files
    # --------------------------------------------------------

    for row in summary_df.itertuples(index=False):

        normalized_ref_coords = sorted({
            normalize_ref_header(x.strip())
            for x in row.ref_coords.split(";")
            if x.strip()
        })

        matched_cases_df = filtered_df[
            filtered_df["normalized_ref_coord"].isin(
                normalized_ref_coords
            )
        ].copy()

        grouped = matched_cases_df.groupby(
            "normalized_ref_coord",
            sort=True,
            dropna=False,
        )

        for group_num, (_, group_df) in enumerate(
            grouped,
            start=1,
        ):

            subgrouped = group_df.groupby(
                [
                    "gene_event",
                    "diff_tag",
                    "flanking_genes",
                    "region",
                ],
                dropna=False,
                sort=True,
            )

            for sub_num, (
                (
                    gene_event,
                    diff_tag,
                    flanking_genes,
                    region,
                ),
                sub_df,
            ) in enumerate(
                subgrouped,
                start=1,
            ):

                sample_list = (
                    sub_df["target_coords"]
                    .astype(str)
                    .drop_duplicates()
                    .tolist()
                )

                ref_list = (
                    sub_df["normalized_ref_coord"]
                    .astype(str)
                    .drop_duplicates()
                    .tolist()
                )

                region_list = (
                    sub_df["region"]
                    .astype(str)
                    .drop_duplicates()
                    .tolist()
                )

                build_combined_fasta_bed(
                    gene_event=gene_event,
                    diff_tag=diff_tag,
                    sample_list=sample_list,
                    ref_list=ref_list,
                    region_list=region_list,
                    verdict=join_unique(
                        sub_df["verdict"],
                        sep="/",
                    ),
                    results_root=results_root,
                    fasta_bed_out=fasta_output_dir,
                    flanking_genes=flanking_genes,
                    file_suffix=(
                        f"group{group_num}_sub{sub_num}"
                    ),
                )

    # --------------------------------------------------------
    # Statistics
    # --------------------------------------------------------

    stats_df = (
        filtered_df.groupby(
            [
                "diff_tag",
                "gene_event",
                "verdict",
                "further_action",
            ],
            dropna=False,
            sort=True,
        )
        .size()
        .reset_index(name="number_of_cases")
    )

    # --------------------------------------------------------
    # Final output
    # --------------------------------------------------------

    output_df = filtered_df.drop(
        columns=["diff_class"],
        errors="ignore",
    )

    if args.output == "-":
        output_df.to_csv(
            sys.stdout,
            sep="\t",
            index=False,
        )

    else:
        output_path = Path(args.output)

        output_path.parent.mkdir(
            parents=True,
            exist_ok=True,
        )

        output_df.to_csv(
            output_path,
            sep="\t",
            index=False,
        )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())