#!/usr/bin/env python3

"""Overlay minimal Needle join rows onto BLAST summary rows."""

from __future__ import annotations

import argparse
import csv
import sys
from collections import Counter
from pathlib import Path
from typing import Any, Optional


__version__ = "0.0.4"

SUMMARY_HEADER = [
    "sample",
    "ref",
    "region",
    "case_class",
    "diff_tag",
    "gene",
    "gene_event",
    "flanking_ref_genes",
    "flanking_sample_genes",
    "ref_region_len",
    "target_region_len",
    "target_gene_coord",
    "ref_id",
    "ref_start",
    "ref_end",
    "ref_strand",
    "ref_length",
    "target_id",
    "target_start",
    "target_end",
    "target_strand",
    "target_pident",
    "target_length",
    "target_evalue",
    "target_bitscore",
    "target_coverage",
    "target_btop",
    "tool",
    "verdict",
    "ref_sequence",
    "target_sequence",
    "fasta_path",
]

BLAST_REQUIRED = {
    "row_id",
    *[col for col in SUMMARY_HEADER if col != "fasta_path"],
}

NEEDLE_REQUIRED = {
    "row_id",
    "qseqid",
    "sseqid",
    "pident",
    "gene_pident",
    "length",
    "sstart",
    "send",
    "target_sequence",
    "qcov",
    "btop",
    "score",
}

CASES_REQUIRED = {
    "sample",
    "ref",
    "region",
    "gene_event",
    "fasta_path",
}


def percentage(value: str) -> float:
    try:
        number = float(value)
    except ValueError as error:
        raise argparse.ArgumentTypeError(
            "must be a number"
        ) from error

    if not 0.0 <= number <= 100.0:
        raise argparse.ArgumentTypeError(
            "must be between 0 and 100"
        )

    return number


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Keep every BLAST summary row, overlay matching minimal "
            "run_needle.py results by row_id, and transfer fasta_path "
            "from barcode_similarity cases_summary.tsv. "
            "Preserve original Needle subject coordinates."
        )
    )

    parser.add_argument(
        "--blast",
        required=True,
        help="BLAST result TSV.",
    )

    parser.add_argument(
        "--needle",
        required=True,
        help="Needle join TSV.",
    )

    parser.add_argument(
        "--cases-summary",
        required=True,
        help="cases_summary.tsv produced by barcode_similarity.py.",
    )

    parser.add_argument(
        "--output",
        required=True,
        help="Final summary TSV.",
    )

    parser.add_argument(
        "--min-pident",
        type=percentage,
        default=85.0,
        help="Minimum percent identity for VARIANT (default: 85.0).",
    )

    parser.add_argument(
        "--min-cov",
        type=percentage,
        default=90.0,
        help="Minimum query coverage for an accepted call (default: 90.0).",
    )

    return parser.parse_args()


def eprint(*values: Any) -> None:
    print(*values, file=sys.stderr)


def optional_float(value: Any) -> Optional[float]:
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def optional_int(value: Any) -> Optional[int]:
    try:
        return int(value)
    except (TypeError, ValueError):
        return None


def read_rows(
    path: Path,
    required: set[str],
    label: str,
) -> list[dict[str, str]]:

    with path.open(newline="") as handle:
        reader = csv.DictReader(
            handle,
            delimiter="\t",
        )

        fieldnames = set(reader.fieldnames or [])
        missing = required - fieldnames

        if reader.fieldnames is None or missing:
            raise ValueError(
                f"{label} TSV is missing columns: "
                + ", ".join(sorted(missing))
            )

        rows = list(reader)

    counts = Counter(
        row["row_id"]
        for row in rows
    )

    duplicates = sorted(
        key
        for key, count in counts.items()
        if count > 1
    )

    if duplicates:
        raise ValueError(
            f"{label} TSV contains duplicate row_id values: "
            + ", ".join(duplicates)
        )

    return rows


def read_cases_summary(
    path: Path,
) -> dict[tuple[str, str, str, str], str]:
    """
    Read barcode_similarity cases_summary.tsv and create
    a lookup for fasta_path.

    Lookup key:
        sample, ref, region, gene_event
    """

    with path.open(newline="") as handle:
        reader = csv.DictReader(
            handle,
            delimiter="\t",
        )

        fieldnames = set(reader.fieldnames or [])
        missing = CASES_REQUIRED - fieldnames

        if reader.fieldnames is None or missing:
            raise ValueError(
                "Cases summary TSV is missing columns: "
                + ", ".join(sorted(missing))
            )

        lookup: dict[
            tuple[str, str, str, str], str
        ] = {}

        for row in reader:
            key = (
                row.get("sample", "").strip(),
                row.get("ref", "").strip(),
                row.get("region", "").strip(),
                row.get("gene_event", "").strip(),
            )

            fasta_path = row.get(
                "fasta_path", ""
            ).strip()

            if key in lookup:
                previous = lookup[key]

                if previous != fasta_path:
                    raise ValueError(
                        "Cases summary contains conflicting "
                        "fasta_path values for key "
                        f"{key}: "
                        f"{previous!r} versus {fasta_path!r}"
                    )

            lookup[key] = fasta_path

    return lookup


def call_verdict(
    pident: Optional[float],
    coverage: Optional[float],
    ref_length: Optional[int],
    target_length: Optional[int],
    min_pident: float,
    min_cov: float,
) -> str:

    if (
        pident is None
        or coverage is None
        or ref_length is None
        or target_length is None
        or ref_length <= 0
        or target_length <= 0
    ):
        return "MISSING"

    if (
        ref_length == target_length
        and abs(pident - 100.0) < 1e-6
        and abs(coverage - 100.0) < 1e-6
    ):
        return "IDENTICAL"

    if coverage < min_cov:
        return "MISSING"

    return (
        "VARIANT"
        if pident >= min_pident
        else "DIVERGENT"
    )


def overlay_needle(
    blast: dict[str, str],
    needle: dict[str, str],
    min_pident: float,
    min_cov: float,
) -> dict[str, Any]:
    """
    Overlay Needle alignment results onto a BLAST summary row.

    IMPORTANT:
    target_start and target_end are taken directly from
    Needle sstart and send.

    No genomic coordinate conversion is performed.

    Example:
        Needle sseqid: 1018222-1027735
        Needle sstart: 466
        Needle send:   474

    Output:
        target_start: 466
        target_end:   474
    """

    # Read original Needle subject coordinates.
    local_start = optional_int(
        needle.get("sstart")
    )

    local_end = optional_int(
        needle.get("send")
    )

    if local_start is None or local_end is None:
        raise ValueError(
            f"{blast['row_id']}: "
            "Needle subject coordinates are missing"
        )

    # Read Needle target sequence.
    target_sequence = needle.get(
        "target_sequence", ""
    ).strip()

    if not target_sequence:
        raise ValueError(
            f"{blast['row_id']}: "
            "Needle target_sequence is missing"
        )

    # Use global reference-to-target gene identity.
    gene_pident = optional_float(
        needle.get("gene_pident")
    )

    if (
        gene_pident is None
        or not 0.0 <= gene_pident <= 100.0
    ):
        raise ValueError(
            f"{blast['row_id']}: "
            "Needle gene_pident is missing or invalid"
        )

    # Preserve the original BLAST summary information.
    result: dict[str, Any] = dict(blast)

    # Preserve the existing target identifier.
    target_id = (
        blast.get("target_id")
        or needle.get("sseqid", "")
    )

    # --------------------------------------------------
    # FIX: Preserve original Needle subject coordinates.
    #
    # Previous versions converted local coordinates
    # into genomic coordinates using target_id.
    #
    # Version 0.0.4 uses Needle sstart/send directly.
    # --------------------------------------------------

    target_start = local_start
    target_end = local_end

    # Determine strand from original Needle coordinates.
    target_strand = (
        "+"
        if target_start <= target_end
        else "-"
    )

    # Update BLAST row with Needle alignment results.
    result.update(
        {
            "target_id": target_id,

            "target_start": target_start,
            "target_end": target_end,
            "target_strand": target_strand,

            # Use gene_pident rather than Needle pident.
            "target_pident": f"{gene_pident:.3f}",

            "target_length": needle.get(
                "length", ""
            ),

            "target_evalue": "",

            "target_bitscore": needle.get(
                "score", ""
            ),

            "target_coverage": needle.get(
                "qcov", ""
            ),

            "target_btop": needle.get(
                "btop", ""
            ),

            "target_sequence": target_sequence,

            "tool": "needle",
        }
    )

    # Recalculate verdict using Needle alignment values.
    result["verdict"] = call_verdict(
        pident=gene_pident,

        coverage=optional_float(
            result["target_coverage"]
        ),

        ref_length=optional_int(
            result["ref_length"]
        ),

        target_length=optional_int(
            result["target_length"]
        ),

        min_pident=min_pident,
        min_cov=min_cov,
    )

    return result


def write_output(
    path: Path,
    rows: list[dict[str, Any]],
) -> None:

    path.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=SUMMARY_HEADER,
            delimiter="\t",
            extrasaction="ignore",
            lineterminator="\n",
        )

        writer.writeheader()
        writer.writerows(rows)


def main() -> int:
    args = parse_args()

    try:
        blast_rows = read_rows(
            Path(args.blast),
            BLAST_REQUIRED,
            "BLAST",
        )

        needle_rows = read_rows(
            Path(args.needle),
            NEEDLE_REQUIRED,
            "Needle",
        )

        cases_lookup = read_cases_summary(
            Path(args.cases_summary)
        )

    except (OSError, ValueError) as error:
        eprint(f"ERROR: {error}")
        return 2

    # Collect BLAST row IDs.
    blast_ids = {
        row["row_id"]
        for row in blast_rows
    }

    # Check that every Needle row has a matching BLAST row.
    unknown = sorted(
        row["row_id"]
        for row in needle_rows
        if row["row_id"] not in blast_ids
    )

    if unknown:
        eprint(
            "ERROR: Needle row_id values absent "
            "from BLAST TSV: "
            + ", ".join(unknown)
        )
        return 2

    # Create Needle lookup by row_id.
    needle_by_id = {
        row["row_id"]: row
        for row in needle_rows
    }

    combined: list[dict[str, Any]] = []

    missing_fasta_paths = 0

    try:
        for blast_row in blast_rows:

            # Match fasta_path using cases_summary.tsv.
            cases_key = (
                blast_row.get(
                    "sample", ""
                ).strip(),

                blast_row.get(
                    "ref", ""
                ).strip(),

                blast_row.get(
                    "region", ""
                ).strip(),

                blast_row.get(
                    "gene_event", ""
                ).strip(),
            )

            fasta_path = cases_lookup.get(
                cases_key, ""
            )

            if not fasta_path:
                missing_fasta_paths += 1

            blast_row["fasta_path"] = fasta_path

            # Find corresponding Needle alignment.
            needle_row = needle_by_id.get(
                blast_row["row_id"]
            )

            # Keep original BLAST row if no Needle match.
            if needle_row is None:
                combined.append(blast_row)
                continue

            # Replace alignment information with Needle.
            combined.append(
                overlay_needle(
                    blast_row,
                    needle_row,
                    args.min_pident,
                    args.min_cov,
                )
            )

    except ValueError as error:
        eprint(f"ERROR: {error}")
        return 2

    # Write final combined summary.
    write_output(
        Path(args.output),
        combined,
    )

    # Count final alignment tools.
    blast_count = sum(
        row.get("tool") == "blastn"
        for row in combined
    )

    needle_count = sum(
        row.get("tool") == "needle"
        for row in combined
    )

    eprint(
        f"BLAST rows: {len(blast_rows)}; "
        f"Needle updates: {len(needle_rows)}; "
        f"final rows: {len(combined)}."
    )

    eprint(
        f"Final tools: "
        f"blastn={blast_count}, "
        f"needle={needle_count}."
    )

    eprint(
        f"Rows without matching fasta_path: "
        f"{missing_fasta_paths}."
    )

    eprint(
        f"Final summary: {args.output}"
    )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())