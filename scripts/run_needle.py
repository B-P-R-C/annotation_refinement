#!/usr/bin/env python3

"""Run Needle for incomplete BLAST rows and emit parsed join records.

In addition to the existing Needle alignment statistics, calculate
global sequence identity between ref_sequence and target_sequence
from the candidate TSV.

Gene identity includes terminal insertions and deletions.
"""

from __future__ import annotations

import argparse
import csv
import re
import shlex
import shutil
import subprocess
import sys

from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Optional

from Bio.Align import PairwiseAligner


__version__ = "0.0.3"


REQUIRED_INPUT_FIELDS = {
    "row_id",
    "case_label",
    "qseqid",
    "target_id",
    "target_fasta",
    "region_fasta",
    "target_coverage",
    "ref_sequence",
    "target_sequence",
}


PARSED_FIELDS = [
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
    "target_sequence",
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


GENE_FIELDS = [
    "gene_pident",
    "gene_matches",
    "gene_alignment_length",
]


OUTPUT_FIELDS = [
    "row_id",
    *PARSED_FIELDS,
    *GENE_FIELDS,
]


COORDINATE_RE = re.compile(r"(?::|^)(\d+-\d+)$")

HEADER_ID_RE = re.compile(
    r"^#\s*([12]):\s*(\S+)\s*$"
)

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


def parse_args() -> argparse.Namespace:

    parser = argparse.ArgumentParser(
        description=(
            "Select incomplete rows from a Needle-candidate TSV, "
            "run Needle once per case, parse the results, "
            "and calculate global reference-to-target gene identity."
        )
    )

    parser.add_argument(
        "candidates",
        help="Needle candidate TSV produced by blastn_summary.py.",
    )

    parser.add_argument(
        "--output",
        required=True,
        help="Parsed Needle TSV keyed by row_id.",
    )

    parser.add_argument(
        "--outdir",
        default="needle_out",
        help="Directory for per-case Needle and parsed files.",
    )

    parser.add_argument(
        "--needle-bin",
        default="needleall",
        help="Needle executable (default: needleall).",
    )

    parser.add_argument(
        "--gap-open",
        type=float,
        default=10.0,
        help="Needle gap-open penalty (default: 10.0).",
    )

    parser.add_argument(
        "--gap-extend",
        type=float,
        default=0.5,
        help="Needle gap-extension penalty (default: 0.5).",
    )

    return parser.parse_args()


def eprint(*values: Any) -> None:
    print(*values, file=sys.stderr)


def optional_float(value: Any) -> Optional[float]:

    try:
        return float(value)

    except (TypeError, ValueError):
        return None


def needs_needle(row: dict[str, str]) -> bool:

    coverage = optional_float(
        row.get("target_coverage")
    )

    if coverage is None:
        return True

    if not 0.0 <= coverage <= 100.0:
        raise ValueError(
            f"{row.get('row_id')}: coverage must be "
            f"between 0 and 100; received {coverage}"
        )

    return coverage < 100.0


def read_tsv(
    path: Path,
    required_fields: set[str],
) -> list[dict[str, str]]:

    with path.open(newline="") as handle:

        reader = csv.DictReader(
            handle,
            delimiter="\t",
        )

        missing = required_fields - set(
            reader.fieldnames or []
        )

        if reader.fieldnames is None or missing:
            raise ValueError(
                f"{path} is missing columns: "
                + ", ".join(sorted(missing))
            )

        return list(reader)


def read_candidates(
    path: Path,
) -> list[dict[str, str]]:

    rows = read_tsv(
        path,
        REQUIRED_INPUT_FIELDS,
    )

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
            "Duplicate row_id values: "
            + ", ".join(duplicates)
        )

    return [
        row
        for row in rows
        if needs_needle(row)
    ]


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
            fieldnames=OUTPUT_FIELDS,
            delimiter="\t",
            extrasaction="ignore",
            lineterminator="\n",
        )

        writer.writeheader()
        writer.writerows(rows)


def one_value(
    rows: list[dict[str, str]],
    field: str,
    case_label: str,
) -> str:

    values = {
        row[field]
        for row in rows
    }

    if len(values) != 1:
        raise ValueError(
            f"{case_label}: expected one {field}; found "
            + ", ".join(sorted(values))
        )

    return next(iter(values))


def run(
    command: list[str],
    label: str,
) -> None:

    eprint(
        f"{label}: {shlex.join(command)}"
    )

    result = subprocess.run(
        command,
        text=True,
        capture_output=True,
    )

    if result.returncode == 0:
        return

    message = (
        result.stderr.strip()
        or result.stdout.strip()
    )

    raise RuntimeError(
        f"{label} failed with exit code "
        f"{result.returncode}"
        + (
            f":\n{message}"
            if message
            else ""
        )
    )


# ============================================================
# GLOBAL REFERENCE-TO-TARGET GENE IDENTITY
# ============================================================

def calculate_gene_identity(
    ref_sequence: str,
    target_sequence: str,
    gap_open: float = 10.0,
    gap_extend: float = 0.5,
) -> dict[str, Any]:
    """
    Calculate global sequence identity between reference and target genes.

    Includes terminal insertions and deletions.

    Identity = 100 * matches / alignment_length

    Example:
        REF:     -CTATTTC
        TARGET:  ACTATTTC

        Matches: 7
        Alignment length: 8
        Identity: 87.500%
    """

    reference = str(ref_sequence or "").strip().upper()
    target = str(target_sequence or "").strip().upper()

    if not reference:
        raise ValueError("empty ref_sequence")

    if not target:
        raise ValueError("empty target_sequence")

    valid_bases = set("ACGTURYSWKMBDHVN")

    for name, sequence in (
        ("ref_sequence", reference),
        ("target_sequence", target),
    ):
        invalid = set(sequence) - valid_bases

        if invalid:
            raise ValueError(
                f"{name} contains invalid bases: "
                + ", ".join(sorted(invalid))
            )

    aligner = PairwiseAligner()

    aligner.mode = "global"

    aligner.match_score = 1.0
    aligner.mismatch_score = -1.0

    aligner.open_gap_score = -abs(gap_open)
    aligner.extend_gap_score = -abs(gap_extend)

    # Global alignment includes terminal gaps.
    alignment = aligner.align(reference, target)[0]

    counts = alignment.counts()

    matches = counts.identities
    mismatches = counts.mismatches
    gaps = counts.gaps

    alignment_length = matches + mismatches + gaps

    pident = (
        100.0 * matches / alignment_length
        if alignment_length
        else 0.0
    )

    return {
        "gene_pident": f"{pident:.3f}",
        "gene_matches": matches,
        "gene_alignment_length": alignment_length,
    }


# ============================================================
# NEEDLE OUTPUT PARSING
# ============================================================

def split_sections(
    text: str,
) -> list[list[str]]:

    """Split EMBOSS pair output into alignment sections."""

    sections: list[list[str]] = []

    current: list[str] = []

    in_alignment = False

    for line in text.splitlines():

        if line.startswith(
            "# Aligned_sequences:"
        ):

            if current:
                sections.append(current)

            current = [line]

            in_alignment = True

        elif in_alignment:
            current.append(line)

    if current:
        sections.append(current)

    return sections


def parse_section(
    lines: list[str],
) -> AlignmentSection:

    query_id: Optional[str] = None

    subject_id: Optional[str] = None

    stats: dict[str, str] = {}

    sequence_rows: list[
        tuple[str, int, str, int]
    ] = []

    for line in lines:

        header = HEADER_ID_RE.match(line)

        if header:

            number, sequence_id = header.groups()

            if number == "1":
                query_id = sequence_id

            else:
                subject_id = sequence_id

            continue

        statistic = STAT_RE.match(line)

        if statistic:

            name, value = statistic.groups()

            stats[name.lower()] = value.strip()

            continue

        sequence_match = SEQ_RE.match(line)

        if sequence_match:

            display_id, start, sequence, end = (
                sequence_match.groups()
            )

            sequence_rows.append(
                (
                    display_id,
                    int(start),
                    sequence.upper(),
                    int(end),
                )
            )

    if not query_id or not subject_id:
        raise ValueError(
            "missing full '# 1:' or '# 2:' sequence names"
        )

    if (
        len(sequence_rows) < 2
        or len(sequence_rows) % 2
    ):
        raise ValueError(
            "unexpected number of sequence rows: "
            f"{len(sequence_rows)}"
        )

    query_parts: list[str] = []

    subject_parts: list[str] = []

    query_coords: list[Optional[int]] = []

    subject_coords: list[Optional[int]] = []

    for query_row, subject_row in zip(
        sequence_rows[0::2],
        sequence_rows[1::2],
    ):

        _, query_start, query_sequence, _ = query_row

        _, subject_start, subject_sequence, _ = subject_row

        if len(query_sequence) != len(subject_sequence):
            raise ValueError(
                "query and subject block lengths differ"
            )

        query_parts.append(
            query_sequence
        )

        subject_parts.append(
            subject_sequence
        )

        query_position = query_start - 1

        subject_position = subject_start - 1

        for query_base, subject_base in zip(
            query_sequence,
            subject_sequence,
        ):

            if query_base == "-":
                query_coords.append(None)

            else:
                query_position += 1
                query_coords.append(
                    query_position
                )

            if subject_base == "-":
                subject_coords.append(None)

            else:
                subject_position += 1
                subject_coords.append(
                    subject_position
                )

    return AlignmentSection(
        query_id=query_id,
        subject_id=subject_id,
        query_aligned="".join(query_parts),
        subject_aligned="".join(subject_parts),
        query_coords=query_coords,
        subject_coords=subject_coords,
        stats=stats,
    )


def analyse_alignment(
    section: AlignmentSection,
) -> dict[str, Any]:

    """Convert one Needle alignment into BLAST-like fields."""

    query = section.query_aligned

    subject = section.subject_aligned

    query_coords = section.query_coords

    subject_coords = section.subject_coords

    query_columns = [
        index
        for index, base in enumerate(query)
        if base != "-"
    ]

    if not query_columns:
        raise ValueError(
            "query contains no aligned bases"
        )

    first_column = query_columns[0]

    last_column = query_columns[-1]

    query_positions = [
        coordinate
        for coordinate in query_coords[
            first_column:last_column + 1
        ]
        if coordinate is not None
    ]

    subject_positions = [
        coordinate
        for coordinate in subject_coords[
            first_column:last_column + 1
        ]
        if coordinate is not None
    ]

    if not query_positions:
        raise ValueError(
            "no query coordinates in mapped span"
        )

    if not subject_positions:
        raise ValueError(
            "no subject coordinates overlap the query"
        )

    qstart = min(query_positions)

    qend = max(query_positions)

    sstart = min(subject_positions)

    send = max(subject_positions)

    target_sequence = "".join(
        base
        for base in subject[
            first_column:last_column + 1
        ]
        if base != "-"
    )

    matches = 0
    mismatches = 0

    insertion_bases = 0
    deletion_bases = 0

    gap_openings = 0

    differences: list[str] = []

    btop: list[str] = []

    match_run = 0

    def flush_matches() -> None:

        nonlocal match_run

        if match_run:
            btop.append(str(match_run))
            match_run = 0

    index = first_column

    while index <= last_column:

        query_base = query[index]

        subject_base = subject[index]

        # ----------------------------------------------------
        # Match or mismatch
        # ----------------------------------------------------

        if (
            query_base != "-"
            and subject_base != "-"
        ):

            if query_base == subject_base:

                matches += 1

                match_run += 1

            else:

                flush_matches()

                mismatches += 1

                btop.append(
                    query_base + subject_base
                )

                differences.append(
                    f"mismatch:q{query_coords[index]}:"
                    f"{query_base}>{subject_base}@s"
                    f"{subject_coords[index]}"
                )

            index += 1

            continue

        # ----------------------------------------------------
        # Insertion
        # ----------------------------------------------------

        if (
            query_base == "-"
            and subject_base != "-"
        ):

            flush_matches()

            gap_openings += 1

            inserted: list[str] = []

            positions: list[int] = []

            left_query = next(
                (
                    query_coords[position]
                    for position in range(
                        index - 1,
                        first_column - 1,
                        -1,
                    )
                    if query_coords[position] is not None
                ),
                None,
            )

            while (
                index <= last_column
                and query[index] == "-"
                and subject[index] != "-"
            ):

                inserted.append(
                    subject[index]
                )

                if subject_coords[index] is not None:
                    positions.append(
                        subject_coords[index]
                    )

                index += 1

            insertion_bases += len(inserted)

            btop.extend(
                "-" + base
                for base in inserted
            )

            differences.append(
                f"insertion:q{left_query}:-"
                f"{''.join(inserted)}"
                f"@s{min(positions)}-{max(positions)}"
            )

            continue

        # ----------------------------------------------------
        # Deletion
        # ----------------------------------------------------

        if (
            query_base != "-"
            and subject_base == "-"
        ):

            flush_matches()

            gap_openings += 1

            deleted: list[str] = []

            query_gap_positions: list[int] = []

            left_subject = next(
                (
                    subject_coords[position]
                    for position in range(
                        index - 1,
                        first_column - 1,
                        -1,
                    )
                    if subject_coords[position] is not None
                ),
                None,
            )

            while (
                index <= last_column
                and query[index] != "-"
                and subject[index] == "-"
            ):

                deleted.append(
                    query[index]
                )

                if query_coords[index] is not None:
                    query_gap_positions.append(
                        query_coords[index]
                    )

                index += 1

            right_subject = next(
                (
                    subject_coords[position]
                    for position in range(
                        index,
                        last_column + 1,
                    )
                    if subject_coords[position] is not None
                ),
                None,
            )

            deletion_bases += len(deleted)

            btop.extend(
                base + "-"
                for base in deleted
            )

            subject_location = (
                f"{left_subject}-{right_subject}"
                if (
                    left_subject is not None
                    and right_subject is not None
                )
                else str(
                    left_subject
                    if left_subject is not None
                    else right_subject
                )
            )

            differences.append(
                f"deletion:q{min(query_gap_positions)}-"
                f"{max(query_gap_positions)}:"
                f"{''.join(deleted)}>-"
                f"@s{subject_location}"
            )

            continue

        index += 1

    flush_matches()

    alignment_length = (
        last_column - first_column + 1
    )

    query_length = sum(
        base != "-"
        for base in query[
            first_column:last_column + 1
        ]
    )

    pident = (
        100.0 * matches / alignment_length
        if alignment_length
        else 0.0
    )

    # Existing Needle-span coverage metric is retained
    # for compatibility with previous output.
    query_coverage = (
        100.0 * (qend - qstart + 1) / query_length
        if query_length
        else 0.0
    )

    return {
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
        "target_sequence": target_sequence,
        "matches": matches,
        "gaps": insertion_bases + deletion_bases,
        "insertions": insertion_bases,
        "deletions": deletion_bases,
        "qcov": f"{query_coverage:.3f}",
        "btop": "".join(btop) or "0",
        "score": section.stats.get(
            "score",
            "",
        ),
        "differences": (
            ";".join(differences)
            if differences
            else "."
        ),
    }


def parse_needle(
    path: Path,
) -> list[dict[str, Any]]:

    sections = split_sections(
        path.read_text(errors="replace")
    )

    if not sections:
        raise ValueError(
            f"{path}: no Needle alignment sections found"
        )

    rows: list[dict[str, Any]] = []

    for alignment_number, lines in enumerate(
        sections,
        start=1,
    ):

        try:

            row = analyse_alignment(
                parse_section(lines)
            )

            row["alignment_number"] = (
                alignment_number
            )

            rows.append(row)

        except ValueError as error:

            eprint(
                "WARNING: skipped Needle alignment "
                f"{alignment_number}: {error}"
            )

    if not rows:
        raise ValueError(
            f"{path}: no valid Needle alignments parsed"
        )

    return rows


def write_parsed(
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
            fieldnames=PARSED_FIELDS,
            delimiter="\t",
            extrasaction="ignore",
            lineterminator="\n",
        )

        writer.writeheader()

        writer.writerows(rows)


# ============================================================
# ALIGNMENT MATCHING
# ============================================================

def coordinate_id(
    seqid: Any,
) -> str:

    value = str(
        seqid or ""
    ).strip()

    match = COORDINATE_RE.search(
        value
    )

    return (
        match.group(1)
        if match
        else value.rsplit(":", 1)[-1]
    )


def score(
    row: dict[str, Any],
) -> float:

    value = optional_float(
        row.get("score")
    )

    return (
        value
        if value is not None
        else float("-inf")
    )


def build_index(
    rows: list[dict[str, Any]],
) -> tuple[
    dict[tuple[str, str], dict[str, Any]],
    dict[tuple[str, str], dict[str, Any]],
]:

    exact: dict[
        tuple[str, str],
        dict[str, Any],
    ] = {}

    coordinates: dict[
        tuple[str, str],
        dict[str, Any],
    ] = {}

    for row in rows:

        keys = (
            (
                exact,
                (
                    row["qseqid"],
                    row["sseqid"],
                ),
            ),
            (
                coordinates,
                (
                    coordinate_id(
                        row["qseqid"]
                    ),
                    coordinate_id(
                        row["sseqid"]
                    ),
                ),
            ),
        )

        for index, key in keys:

            previous = index.get(key)

            if (
                previous is None
                or score(row) > score(previous)
            ):

                index[key] = row

    return exact, coordinates


def find_alignment(
    candidate: dict[str, str],
    exact: dict[
        tuple[str, str],
        dict[str, Any],
    ],
    coordinates: dict[
        tuple[str, str],
        dict[str, Any],
    ],
) -> dict[str, Any]:

    exact_key = (
        candidate["qseqid"],
        candidate["target_id"],
    )

    alignment = exact.get(
        exact_key
    )

    if alignment is not None:
        return alignment

    coordinate_key = (
        coordinate_id(
            candidate["qseqid"]
        ),
        coordinate_id(
            candidate["target_id"]
        ),
    )

    alignment = coordinates.get(
        coordinate_key
    )

    if alignment is None:
        raise ValueError(
            f"{candidate['row_id']}: "
            "no parsed Needle alignment for "
            f"{exact_key[0]} vs {exact_key[1]}"
        )

    return alignment


# ============================================================
# MAIN
# ============================================================

def main() -> int:

    args = parse_args()

    output_path = Path(
        args.output
    )

    outdir = Path(
        args.outdir
    )

    try:

        candidates = read_candidates(
            Path(args.candidates)
        )

    except (OSError, ValueError) as error:

        eprint(
            f"ERROR: {error}"
        )

        return 2

    if not candidates:

        write_output(
            output_path,
            [],
        )

        eprint(
            "No incomplete BLAST rows require Needle."
        )

        return 0

    needle = shutil.which(
        args.needle_bin
    )

    if needle is None:

        eprint(
            "ERROR: Needle executable not found: "
            f"{args.needle_bin}"
        )

        return 2

    outdir.mkdir(
        parents=True,
        exist_ok=True,
    )

    by_case: dict[
        str,
        list[dict[str, str]],
    ] = defaultdict(list)

    for candidate in candidates:

        by_case[
            candidate["case_label"]
        ].append(candidate)

    matched: dict[
        str,
        dict[str, Any],
    ] = {}

    try:

        for case_label in sorted(
            by_case
        ):

            case_rows = by_case[
                case_label
            ]

            target_fasta = Path(
                one_value(
                    case_rows,
                    "target_fasta",
                    case_label,
                )
            )

            region_fasta = Path(
                one_value(
                    case_rows,
                    "region_fasta",
                    case_label,
                )
            )

            for path in (
                target_fasta,
                region_fasta,
            ):

                if not path.is_file():
                    raise FileNotFoundError(
                        path
                    )

            needle_path = (
                outdir
                / f"{case_label}.needle"
            )

            parsed_path = (
                outdir
                / f"{case_label}.parsed_needle.tsv"
            )

            # ------------------------------------------------
            # Run Needle
            # ------------------------------------------------

            run(
                [
                    needle,
                    "-asequence",
                    str(target_fasta),
                    "-bsequence",
                    str(region_fasta),
                    "-aformat3",
                    "pair",
                    "-gapopen",
                    str(args.gap_open),
                    "-gapextend",
                    str(args.gap_extend),
                    "-outfile",
                    str(needle_path),
                    "-auto",
                ],
                f"Needle {case_label}",
            )

            # ------------------------------------------------
            # Parse Needle alignments
            # ------------------------------------------------

            parsed_rows = parse_needle(
                needle_path
            )

            write_parsed(
                parsed_path,
                parsed_rows,
            )

            exact, coordinates = build_index(
                parsed_rows
            )

            # ------------------------------------------------
            # Match Needle results to candidate rows
            # and calculate reference-to-target identity
            # ------------------------------------------------

            for candidate in case_rows:

                alignment = find_alignment(
                    candidate,
                    exact,
                    coordinates,
                )

                try:

                    gene_stats = calculate_gene_identity(
                        ref_sequence=candidate[
                            "ref_sequence"
                        ],
                        target_sequence=candidate[
                            "target_sequence"
                        ],
                        gap_open=args.gap_open,
                        gap_extend=args.gap_extend,
                    )

                except ValueError as error:

                    raise ValueError(
                        f"{candidate['row_id']}: "
                        f"gene identity calculation failed: "
                        f"{error}"
                    ) from error

                matched[
                    candidate["row_id"]
                ] = {
                    "row_id": candidate["row_id"],

                    **{
                        field: alignment.get(
                            field,
                            "",
                        )
                        for field in PARSED_FIELDS
                    },

                    **gene_stats,
                }

    except (
        OSError,
        RuntimeError,
        ValueError,
    ) as error:

        eprint(
            f"ERROR: {error}"
        )

        return 1

    output_rows = [
        matched[
            row["row_id"]
        ]
        for row in candidates
    ]

    write_output(
        output_path,
        output_rows,
    )

    eprint(
        f"Needle candidates: {len(candidates)}; "
        f"matched parsed rows: {len(output_rows)}."
    )

    eprint(
        f"Needle join table: {output_path}"
    )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())