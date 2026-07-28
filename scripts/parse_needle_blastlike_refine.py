#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import re
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Optional


HEADER_ID_RE = re.compile(r"^#\s*([12]):\s*(\S+)\s*$")
STAT_RE = re.compile(
    r"^#\s*(Length|Identity|Similarity|Gaps|Score):\s*(.+?)\s*$"
)
SEQ_RE = re.compile(
    r"^\s*(\S+)\s+(\d+)\s+([A-Za-z.*-]+)\s+(\d+)\s*$"
)


@dataclass
class AlignmentSection:
    query_id: str
    subject_id: str
    query_aligned: str
    subject_aligned: str
    query_coords: list[Optional[int]]
    subject_coords: list[Optional[int]]
    stats: dict[str, str]


def split_sections(text: str) -> list[list[str]]:
    """Split EMBOSS needle/needleall pair output into alignment sections."""
    sections: list[list[str]] = []
    current: list[str] = []
    in_alignment = False

    for line in text.splitlines():
        if line.startswith("# Aligned_sequences:"):
            if current:
                sections.append(current)
            current = [line]
            in_alignment = True
        elif in_alignment:
            current.append(line)

    if current:
        sections.append(current)

    return sections


def parse_section(lines: list[str]) -> AlignmentSection:
    query_id: Optional[str] = None
    subject_id: Optional[str] = None
    stats: dict[str, str] = {}
    seq_rows: list[tuple[str, int, str, int]] = []

    for line in lines:
        header = HEADER_ID_RE.match(line)
        if header:
            number, seq_id = header.groups()
            if number == "1":
                query_id = seq_id
            else:
                subject_id = seq_id
            continue

        stat = STAT_RE.match(line)
        if stat:
            key, value = stat.groups()
            stats[key.lower()] = value.strip()
            continue

        seq_match = SEQ_RE.match(line)
        if seq_match:
            display_id, start, sequence, end = seq_match.groups()
            seq_rows.append(
                (display_id, int(start), sequence.upper(), int(end))
            )

    if not query_id or not subject_id:
        raise ValueError("Missing full '# 1:' or '# 2:' sequence names")

    if len(seq_rows) < 2 or len(seq_rows) % 2 != 0:
        raise ValueError(
            f"Unexpected number of alignment sequence rows: {len(seq_rows)}"
        )

    # EMBOSS pair output alternates query and subject rows per block.
    query_rows = seq_rows[0::2]
    subject_rows = seq_rows[1::2]

    query_parts: list[str] = []
    subject_parts: list[str] = []
    query_coords: list[Optional[int]] = []
    subject_coords: list[Optional[int]] = []

    for query_row, subject_row in zip(query_rows, subject_rows):
        _, query_start, query_seq, _ = query_row
        _, subject_start, subject_seq, _ = subject_row

        if len(query_seq) != len(subject_seq):
            raise ValueError("Query and subject block lengths differ")

        query_parts.append(query_seq)
        subject_parts.append(subject_seq)

        query_position = query_start - 1
        subject_position = subject_start - 1

        for query_base, subject_base in zip(query_seq, subject_seq):
            if query_base == "-":
                query_coords.append(None)
            else:
                query_position += 1
                query_coords.append(query_position)

            if subject_base == "-":
                subject_coords.append(None)
            else:
                subject_position += 1
                subject_coords.append(subject_position)

    return AlignmentSection(
        query_id=query_id,
        subject_id=subject_id,
        query_aligned="".join(query_parts),
        subject_aligned="".join(subject_parts),
        query_coords=query_coords,
        subject_coords=subject_coords,
        stats=stats,
    )


def analyse(section: AlignmentSection) -> dict:
    """
    Return one BLAST-like row for one Needle alignment.

    Terminal subject flanks are ignored. Only columns between the first and
    last non-gap query bases are treated as the mapped gene alignment.
    """
    query = section.query_aligned
    subject = section.subject_aligned
    query_coords = section.query_coords
    subject_coords = section.subject_coords

    query_columns = [
        index for index, base in enumerate(query) if base != "-"
    ]
    if not query_columns:
        raise ValueError("Query contains no aligned bases")

    first_column = query_columns[0]
    last_column = query_columns[-1]

    query_positions = [
        coord
        for coord in query_coords[first_column:last_column + 1]
        if coord is not None
    ]
    subject_positions = [
        coord
        for coord in subject_coords[first_column:last_column + 1]
        if coord is not None
    ]

    if not query_positions:
        raise ValueError("No query coordinates found in mapped span")
    if not subject_positions:
        raise ValueError("No subject coordinates overlap the query span")

    qstart = min(query_positions)
    qend = max(query_positions)
    sstart = min(subject_positions)
    send = max(subject_positions)

    matches = 0
    mismatches = 0
    insertion_bases = 0
    deletion_bases = 0
    gap_openings = 0
    event_strings: list[str] = []
    btop_parts: list[str] = []
    match_run = 0

    def flush_matches() -> None:
        nonlocal match_run
        if match_run:
            btop_parts.append(str(match_run))
            match_run = 0

    i = first_column
    while i <= last_column:
        query_base = query[i]
        subject_base = subject[i]

        if query_base != "-" and subject_base != "-":
            if query_base == subject_base:
                matches += 1
                match_run += 1
            else:
                flush_matches()
                mismatches += 1
                btop_parts.append(f"{query_base}{subject_base}")
                event_strings.append(
                    f"mismatch:q{query_coords[i]}:"
                    f"{query_base}>{subject_base}@s{subject_coords[i]}"
                )
            i += 1
            continue

        if query_base == "-" and subject_base != "-":
            # Extra bases in subject relative to query.
            gap_openings += 1
            inserted: list[str] = []
            positions: list[int] = []

            left_query_position = next(
                (
                    query_coords[j]
                    for j in range(i - 1, first_column - 1, -1)
                    if query_coords[j] is not None
                ),
                None,
            )

            while (
                i <= last_column
                and query[i] == "-"
                and subject[i] != "-"
            ):
                inserted.append(subject[i])
                if subject_coords[i] is not None:
                    positions.append(subject_coords[i])
                i += 1

            flush_matches()
            insertion_bases += len(inserted)
            btop_parts.extend(f"-{base}" for base in inserted)
            event_strings.append(
                f"insertion:q{left_query_position}:"
                f"-{''.join(inserted)}@s{min(positions)}-{max(positions)}"
            )
            continue

        if query_base != "-" and subject_base == "-":
            # Query/reference bases absent from subject.
            gap_openings += 1
            deleted: list[str] = []
            query_gap_positions: list[int] = []

            left_subject = next(
                (
                    subject_coords[j]
                    for j in range(i - 1, first_column - 1, -1)
                    if subject_coords[j] is not None
                ),
                None,
            )

            while (
                i <= last_column
                and query[i] != "-"
                and subject[i] == "-"
            ):
                deleted.append(query[i])
                if query_coords[i] is not None:
                    query_gap_positions.append(query_coords[i])
                i += 1

            right_subject = next(
                (
                    subject_coords[j]
                    for j in range(i, last_column + 1)
                    if subject_coords[j] is not None
                ),
                None,
            )

            flush_matches()
            deletion_bases += len(deleted)
            btop_parts.extend(f"{base}-" for base in deleted)
            subject_location = (
                f"{left_subject}-{right_subject}"
                if left_subject is not None and right_subject is not None
                else str(left_subject if left_subject is not None else right_subject)
            )
            event_strings.append(
                f"deletion:q{min(query_gap_positions)}-"
                f"{max(query_gap_positions)}:"
                f"{''.join(deleted)}>-@s{subject_location}"
            )
            continue

        # Gap-gap should not normally occur.
        i += 1

    flush_matches()
    alignment_length = last_column - first_column + 1
    total_gap_bases = insertion_bases + deletion_bases

    pident = (
        100.0 * matches / alignment_length
        if alignment_length
        else 0.0
    )

    query_length = len(
        [base for base in query[first_column:last_column + 1] if base != "-"]
    )
    query_coverage = (
        100.0 * (qend - qstart + 1) / query_length
        if query_length
        else 0.0
    )

    differences = ";".join(event_strings) if event_strings else "."

    return {
        # BLAST-like fields
        "qseqid": section.query_id,
        "sseqid": section.subject_id,
        "pident": f"{pident:.3f}",
        "length": alignment_length,
        "mismatch": mismatches,
        "gapopen": gap_openings,
        "qstart": qstart,
        "qend": qend,
        "sstart": sstart,
        "send": send,
        # Additional useful fields
        "matches": matches,
        "gaps": total_gap_bases,
        "insertions": insertion_bases,
        "deletions": deletion_bases,
        "qcov": f"{query_coverage:.3f}",
        "btop": "".join(btop_parts) or "0",
        "score": section.stats.get("score", ""),
        "differences": differences,
    }


def write_tsv(path: Path, rows: list[dict], fields: list[str]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fields,
            delimiter="\t",
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Convert EMBOSS needle/needleall pair output into one "
            "BLAST-like tabular TSV."
        )
    )
    parser.add_argument(
        "--needle",
        required=True,
        help="Needle/needleall output generated with -aformat3 pair",
    )
    parser.add_argument(
        "--output",
        required=True,
        help="Combined BLAST-like output TSV",
    )
    args = parser.parse_args()

    text = Path(args.needle).read_text(errors="replace")
    raw_sections = split_sections(text)

    if not raw_sections:
        sys.exit("No Needle alignment sections found")

    rows: list[dict] = []

    for alignment_number, raw_section in enumerate(raw_sections, start=1):
        try:
            section = parse_section(raw_section)
            row = analyse(section)
            row["alignment_number"] = alignment_number
            rows.append(row)
        except ValueError as error:
            print(
                f"Warning: skipped alignment {alignment_number}: {error}",
                file=sys.stderr,
            )

    fields = [
        "qseqid",
        "sseqid",
        "pident",
        "length",
        "mismatch",
        "gapopen",
        "qstart",
        "qend",
        "sstart",
        "send",
        "matches",
        "gaps",
        "insertions",
        "deletions",
        "qcov",
        "btop",
        "score",
        "differences",
        "alignment_number",
    ]

    output_path = Path(args.output)
    write_tsv(output_path, rows, fields)

    print(f"Parsed {len(rows)} alignments")
    print(f"Wrote combined BLAST-like TSV: {output_path}")


if __name__ == "__main__":
    main()


