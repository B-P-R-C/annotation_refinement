#!/usr/bin/env python3

"""Overlay minimal Needle join rows onto BLAST summary rows."""

from __future__ import annotations

import argparse
import csv
import re
import sys
from collections import Counter
from pathlib import Path
from typing import Any, Optional


__version__ = "0.3.0"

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
]

BLAST_REQUIRED = {"row_id", *SUMMARY_HEADER}
NEEDLE_REQUIRED = {
    "row_id",
    "qseqid",
    "sseqid",
    "pident",
    "length",
    "sstart",
    "send",
    "qcov",
    "btop",
    "score",
}
COORDINATE_RE = re.compile(r"(?::|^)(\d+)-(\d+)$")


def percentage(value: str) -> float:
    try:
        number = float(value)
    except ValueError as error:
        raise argparse.ArgumentTypeError("must be a number") from error
    if not 0.0 <= number <= 100.0:
        raise argparse.ArgumentTypeError("must be between 0 and 100")
    return number


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Keep every BLAST summary row and overlay matching minimal "
            "run_needle.py results by row_id."
        )
    )
    parser.add_argument("--blast", required=True, help="BLAST result TSV.")
    parser.add_argument("--needle", required=True, help="Needle join TSV.")
    parser.add_argument("--output", required=True, help="Final summary TSV.")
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
        reader = csv.DictReader(handle, delimiter="\t")
        missing = required - set(reader.fieldnames or [])
        if reader.fieldnames is None or missing:
            raise ValueError(
                f"{label} TSV is missing columns: "
                + ", ".join(sorted(missing))
            )
        rows = list(reader)

    counts = Counter(row["row_id"] for row in rows)
    duplicates = sorted(key for key, count in counts.items() if count > 1)
    if duplicates:
        raise ValueError(
            f"{label} TSV contains duplicate row_id values: "
            + ", ".join(duplicates)
        )
    return rows


def coordinate_origin(seqid: str) -> Optional[int]:
    match = COORDINATE_RE.search(str(seqid or "").strip())
    return int(match.group(1)) if match else None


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
    return "VARIANT" if pident >= min_pident else "DIVERGENT"


def overlay_needle(
    blast: dict[str, str],
    needle: dict[str, str],
    min_pident: float,
    min_cov: float,
) -> tuple[dict[str, Any], bool]:
    local_start = optional_int(needle.get("sstart"))
    local_end = optional_int(needle.get("send"))
    if local_start is None or local_end is None:
        raise ValueError(
            f"{blast['row_id']}: Needle subject coordinates are missing"
        )

    result: dict[str, Any] = dict(blast)
    target_id = blast.get("target_id") or needle.get("sseqid", "")
    origin = coordinate_origin(target_id)
    target_start = (
        local_start if origin is None else origin + local_start - 1
    )
    target_end = local_end if origin is None else origin + local_end - 1

    old_start = optional_int(blast.get("target_start"))
    old_end = optional_int(blast.get("target_end"))
    coordinates_changed = (
        old_start != target_start or old_end != target_end
    )

    result.update(
        {
            "target_id": target_id,
            "target_start": target_start,
            "target_end": target_end,
            "target_strand": "+" if target_start <= target_end else "-",
            "target_pident": needle.get("pident", ""),
            "target_length": needle.get("length", ""),
            "target_evalue": "",
            "target_bitscore": needle.get("score", ""),
            "target_coverage": needle.get("qcov", ""),
            "target_btop": needle.get("btop", ""),
            "tool": "needle",
        }
    )

    # The minimal Needle table has no subject sequence. A BLAST-derived
    # sequence is valid only when the reported placement did not change.
    if coordinates_changed:
        result["target_sequence"] = ""

    result["verdict"] = call_verdict(
        pident=optional_float(result["target_pident"]),
        coverage=optional_float(result["target_coverage"]),
        ref_length=optional_int(result["ref_length"]),
        target_length=optional_int(result["target_length"]),
        min_pident=min_pident,
        min_cov=min_cov,
    )
    return result, coordinates_changed


def write_output(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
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
    except (OSError, ValueError) as error:
        eprint(f"ERROR: {error}")
        return 2

    blast_ids = {row["row_id"] for row in blast_rows}
    unknown = sorted(
        row["row_id"] for row in needle_rows
        if row["row_id"] not in blast_ids
    )
    if unknown:
        eprint(
            "ERROR: Needle row_id values absent from BLAST TSV: "
            + ", ".join(unknown)
        )
        return 2

    needle_by_id = {row["row_id"]: row for row in needle_rows}
    combined: list[dict[str, Any]] = []
    cleared_sequences = 0

    try:
        for blast_row in blast_rows:
            needle_row = needle_by_id.get(blast_row["row_id"])
            if needle_row is None:
                combined.append(blast_row)
                continue

            updated, coordinates_changed = overlay_needle(
                blast_row,
                needle_row,
                args.min_pident,
                args.min_cov,
            )
            combined.append(updated)
            cleared_sequences += int(coordinates_changed)
    except ValueError as error:
        eprint(f"ERROR: {error}")
        return 2

    write_output(Path(args.output), combined)

    blast_count = sum(row.get("tool") == "blastn" for row in combined)
    needle_count = sum(row.get("tool") == "needle" for row in combined)
    eprint(
        f"BLAST rows: {len(blast_rows)}; "
        f"Needle updates: {len(needle_rows)}; "
        f"final rows: {len(combined)}."
    )
    eprint(
        f"Final tools: blastn={blast_count}, needle={needle_count}."
    )
    if cleared_sequences:
        eprint(
            f"Cleared {cleared_sequences} stale BLAST target_sequence "
            "values because Needle changed the placement."
        )
    eprint(f"Final summary: {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())