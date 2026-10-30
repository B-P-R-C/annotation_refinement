#!/usr/bin/env python3

"""Run sensitive BLASTN and emit BLAST summaries and Needle candidates."""

# ver 0.0.3
# Giang Le
# Susan Ott

from __future__ import annotations

import argparse
import csv
import shlex
import subprocess
import sys

from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Set, Tuple


# ============================================================
# BLASTN DEFAULT SETTINGS
# ============================================================

DEFAULT_TASK = "blastn-short"

# Sensitive BLASTN settings for short nucleotide sequences.
#
# NOTE:
# BLASTN requires an exact seed of at least the configured
# word size. Therefore, very short sequences containing
# mismatches may still be missed.
#
# For example:
#
# REF:     CCTTCGTAC
# SAMPLE:  CCTTCATAC
#
# A 9-bp query with one mismatch may not contain a
# 7-bp exact seed.
#
# A direct alignment fallback is recommended for such cases.

DEFAULT_WORD_SIZE = 7
DEFAULT_REWARD = 1
DEFAULT_PENALTY = -3
DEFAULT_GAPOPEN = 5
DEFAULT_GAPEXTEND = 2
DEFAULT_EVALUE = 10000.0
DEFAULT_DUST = "no"
DEFAULT_SOFT_MASKING = "false"

DEFAULT_OUTFMT = (
    "6 qseqid sseqid pident length mismatch gapopen "
    "qstart qend sstart send evalue bitscore qlen slen qcovhsp btop"
)

CATEGORIES = ("REF", "SAMPLE")

BlastRow = List[str]
BlastGroups = Dict[Tuple[str, str], List[BlastRow]]

# A gene may have multiple BED intervals.
BedCoordinates = Dict[Tuple[str, str], List[Tuple[int, int]]]


# ============================================================
# OUTPUT HEADERS
# ============================================================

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

BLAST_OUTPUT_HEADER = ["row_id", *SUMMARY_HEADER]

NEEDLE_CANDIDATE_HEADER = [
    "row_id",
    "case_label",
    "qseqid",
    "target_fasta",
    "region_fasta",
    *SUMMARY_HEADER,
]


# ============================================================
# BLAST COLUMN INDEXES
# ============================================================

QSEQID_I = 0
SSEQID_I = 1
PID_I = 2
LEN_I = 3
SSTART_I = 8
SEND_I = 9
EVALUE_I = 10
BITS_I = 11
QCOVHSP_I = 14
BTOP_I = 15


# ============================================================
# DATA CLASSES
# ============================================================

@dataclass
class EventRow:
    case_id: str
    diff_tag: str

    sample: str = ""
    ref: str = ""
    ref_coord: str = ""
    region: str = ""
    gene: str = ""
    gene_event: str = ""

    left_ref_gene: str = ""
    right_ref_gene: str = ""

    left_sample_gene: str = ""
    right_sample_gene: str = ""

    ref_region_len: str = ""
    target_region_len: str = ""
    target_gene_coord: str = ""


@dataclass
class CaseGroup:
    case_label: str
    target_fa: Path
    region_fa: Path

    bed_paths: List[Path] = field(default_factory=list)
    events: List[EventRow] = field(default_factory=list)


@dataclass
class BranchResult:
    ref_confirm: bool
    best_hit: Optional[BlastRow]
    sanity: Dict[str, List[BlastRow]]


# ============================================================
# ARGUMENT PARSING
# ============================================================

def percentage(value: str) -> float:
    """Parse a percentage between 0 and 100."""

    try:
        parsed = float(value)
    except ValueError as error:
        raise argparse.ArgumentTypeError(
            "must be a number"
        ) from error

    if not 0.0 <= parsed <= 100.0:
        raise argparse.ArgumentTypeError(
            "must be between 0 and 100"
        )

    return parsed


def parse_args() -> argparse.Namespace:

    ap = argparse.ArgumentParser(
        description=(
            "Run sensitive per-case BLASTN from summary TSV "
            "and perform BED-based sanity checks.\n\n"
            "Call rules:\n"
            "  IDENTICAL: same length + 100% identity + 100% coverage\n"
            "  VARIANT: >= min-pident AND >= min-cov\n"
            "  DIVERGENT: sufficient coverage but identity < min-pident\n"
            "  MISSING: missing metrics or coverage < min-cov\n"
        ),
        formatter_class=argparse.RawTextHelpFormatter,
    )

    ap.add_argument(
        "summary_tsv",
        help="Input summary TSV."
    )

    ap.add_argument(
        "--outdir",
        default="blast_out",
        help="Output directory."
    )

    ap.add_argument(
        "--task",
        default=DEFAULT_TASK,
        help="BLASTN task."
    )

    ap.add_argument(
        "--outfmt",
        default=DEFAULT_OUTFMT,
        help="BLASTN output format."
    )

    ap.add_argument(
        "--threads",
        type=int,
        default=1,
        help="Number of BLASTN threads."
    )

    # --------------------------------------------------------
    # Sensitive BLASTN parameters
    # --------------------------------------------------------

    ap.add_argument(
        "--word-size",
        type=int,
        default=DEFAULT_WORD_SIZE,
        help="BLASTN word size (default: 7)."
    )

    ap.add_argument(
        "--reward",
        type=int,
        default=DEFAULT_REWARD,
        help="Match reward (default: 1)."
    )

    ap.add_argument(
        "--penalty",
        type=int,
        default=DEFAULT_PENALTY,
        help="Mismatch penalty (default: -3)."
    )

    ap.add_argument(
        "--gapopen",
        type=int,
        default=DEFAULT_GAPOPEN,
        help="Gap opening penalty (default: 5)."
    )

    ap.add_argument(
        "--gapextend",
        type=int,
        default=DEFAULT_GAPEXTEND,
        help="Gap extension penalty (default: 2)."
    )

    ap.add_argument(
        "--evalue",
        type=float,
        default=DEFAULT_EVALUE,
        help="BLASTN E-value threshold (default: 10000)."
    )

    ap.add_argument(
        "--dust",
        choices=["yes", "no"],
        default=DEFAULT_DUST,
        help="DUST filtering (default: no)."
    )

    ap.add_argument(
        "--soft-masking",
        choices=["true", "false"],
        default=DEFAULT_SOFT_MASKING,
        help="Soft masking (default: false)."
    )

    # --------------------------------------------------------
    # Classification parameters
    # --------------------------------------------------------

    ap.add_argument(
        "--min-pident",
        "--min_pident",
        dest="min_pident",
        type=percentage,
        default=85.0,
        help="Minimum percent identity (default: 85)."
    )

    ap.add_argument(
        "--min-cov",
        "--min_cov",
        dest="min_cov",
        type=percentage,
        default=90.0,
        help="Minimum coverage (default: 90)."
    )

    ap.add_argument(
        "--needle-min-cov",
        type=percentage,
        default=85.0,
        help="Minimum coverage for Needle candidates."
    )

    ap.add_argument(
        "--blast-output",
        help="BLAST summary TSV."
    )

    ap.add_argument(
        "--needle-candidates",
        help="Needle candidate TSV."
    )

    return ap.parse_args()


# ============================================================
# UTILITIES
# ============================================================

def eprint(*args, **kwargs):
    print(*args, file=sys.stderr, **kwargs)


def _cell(row, name):
    return (row.get(name) or "").strip()


def _unique_paths(paths):
    return list(dict.fromkeys(paths))


def run_cmd(cmd):

    proc = subprocess.run(
        cmd,
        text=True,
        capture_output=True
    )

    return proc.returncode, proc.stdout, proc.stderr


def check_blastn_available():

    try:
        rc, _, err = run_cmd(["blastn", "-version"])
    except FileNotFoundError as error:
        raise RuntimeError(
            "blastn executable not found on PATH."
        ) from error

    if rc != 0:
        raise RuntimeError(
            f"blastn is not runnable: {err}"
        )


def parse_optional_float(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def parse_optional_int(x):
    try:
        return int(x)
    except (TypeError, ValueError):
        return None


def _to_float(x, default=float("nan")):
    try:
        return float(x)
    except (TypeError, ValueError):
        return default


def _to_int(x, default):
    try:
        return int(x)
    except (TypeError, ValueError):
        return default


def case_class_from_events(events):
    return "single" if len(events) == 1 else "multiple"


# ============================================================
# VERDICT CLASSIFICATION
# ============================================================

def call_from_metrics(
    pident,
    coverage,
    ref_len,
    tgt_len,
    min_pident,
    min_cov,
):

    if (
        pident is None
        or coverage is None
        or ref_len is None
        or tgt_len is None
    ):
        return "MISSING"

    if ref_len <= 0 or tgt_len <= 0:
        return "MISSING"

    if (
        ref_len == tgt_len
        and abs(pident - 100.0) < 1e-6
        and abs(coverage - 100.0) < 1e-6
    ):
        return "IDENTICAL"

    if coverage < min_cov:
        return "MISSING"

    if pident >= min_pident:
        return "VARIANT"

    return "DIVERGENT"


# ============================================================
# CASE GROUPING
# ============================================================

def infer_case_label_from_row(row):

    case_label = (row.get("case_label") or "").strip()

    if case_label:
        return case_label

    region_path = (
        row.get("targeted_region_path") or ""
    ).strip()

    if not region_path:
        return ""

    name = Path(region_path).name

    if name.endswith("_regions.fa"):
        return name[:-len("_regions.fa")]

    return Path(name).stem


def row_case_key(row, row_index):

    case_label = infer_case_label_from_row(row).strip()

    if not case_label:

        cid = (row.get("case_id") or "").strip()
        n = parse_optional_int(cid)

        case_label = (
            f"case{(n if n is not None else row_index):04d}"
        )

    target_fa = (
        row.get("target_genes_path") or ""
    ).strip()

    region_fa = (
        row.get("targeted_region_path") or ""
    ).strip()

    bed = (
        row.get("ref_samp_original_bed_path") or ""
    ).strip()

    return case_label, target_fa, region_fa, bed


# ============================================================
# FASTA AND BED
# ============================================================

def classify_sseqid(sseqid):

    prefix = sseqid.split("|", 1)[0]

    return prefix if prefix in CATEGORIES else "OTHER"


def gene_from_qseqid(qseqid):

    parts = qseqid.split("|")

    if (
        len(parts) >= 3
        and parts[0] in {"SAMPLE_DIFF", "REF_DIFF"}
    ):
        return parts[2]

    return parts[1] if len(parts) >= 2 else qseqid


def join_flanking_genes(left, right, sep="|"):

    vals = [
        x.strip()
        for x in (left, right)
        if x and x.strip()
    ]

    return sep.join(vals)


def read_fasta_dict(path):

    seqs = {}
    cur_id = None

    with path.open("r") as fh:

        for line in fh:

            line = line.rstrip("\n")

            if not line:
                continue

            if line.startswith(">"):

                cur_id = line[1:].split()[0]
                seqs.setdefault(cur_id, [])

            elif cur_id is not None:

                seqs[cur_id].append(line.strip())

    return {
        k: "".join(v)
        for k, v in seqs.items()
    }


def read_bed_coords(bed_path):

    coords = {}

    with bed_path.open("r") as fh:

        for raw in fh:

            line = raw.strip()

            if not line or line.startswith("#"):
                continue

            parts = line.split("\t")

            if len(parts) < 4:
                continue

            seqid, start_s, end_s, gene = parts[:4]

            cat = classify_sseqid(seqid)

            if cat not in CATEGORIES:
                continue

            start0 = parse_optional_int(start_s)
            end0 = parse_optional_int(end_s)

            if start0 is None or end0 is None:
                continue

            coords.setdefault(
                (cat, gene), []
            ).append(
                (start0 + 1, end0)
            )

    return coords


def merge_bed_coords(destination, source):
    """Merge BED intervals without overwriting duplicate gene keys."""

    for key, intervals in source.items():
        destination.setdefault(key, []).extend(intervals)


# ============================================================
# BLAST RESULT PARSING
# ============================================================

def parse_blast_raw(raw_tsv):

    rows = {}

    with raw_tsv.open("r") as fh:

        for raw in fh:

            line = raw.rstrip("\n")

            if not line.strip():
                continue

            parts = line.split("\t")

            if len(parts) < 16:
                continue

            qseqid = parts[0]
            cat = classify_sseqid(parts[1])

            if cat not in CATEGORIES:
                continue

            rows.setdefault(
                (qseqid, cat), []
            ).append(parts)

    return rows


def _norm_interval(a, b):
    return (a, b) if a <= b else (b, a)


def _row_s_interval(row):

    try:
        return _norm_interval(
            int(row[SSTART_I]),
            int(row[SEND_I])
        )

    except (ValueError, IndexError, TypeError):
        return None


def _best_row(rows):

    if not rows:
        return None

    def key(r):

        bits = _to_float(
            r[BITS_I],
            default=-1.0
        )

        ev = _to_float(
            r[EVALUE_I],
            default=float("inf")
        )

        return bits, -ev

    return max(rows, key=key)


def _bucket_from_row(row, fallback=None):

    if row and len(row) > 1 and row[1]:

        prefix = row[1].split("|", 1)[0]

        if prefix in CATEGORIES:
            return prefix

    if fallback in CATEGORIES:
        return fallback

    return None


def strand_from_row(row):

    if not row:
        return ""

    try:

        sstart = int(row[SSTART_I])
        send = int(row[SEND_I])

    except (ValueError, IndexError, TypeError):
        return ""

    if sstart < send:
        return "+"

    if sstart > send:
        return "-"

    return "."


def _slice_subject_sequence(
    row,
    region_sequences,
    sstart_i=SSTART_I,
    send_i=SEND_I,
):

    if row is None:
        return None, None, None, "", ""

    sseqid = row[SSEQID_I]

    sstart = int(row[sstart_i])
    send = int(row[send_i])

    strand = strand_from_row(row)

    full_seq = region_sequences.get(
        sseqid, ""
    )

    lo, hi = sorted((sstart, send))

    seq = full_seq[lo - 1:hi]

    return (
        sseqid,
        sstart,
        send,
        strand,
        seq
    )


def coord_from_qseqid(qseqid):

    parts = qseqid.split("|")

    return parts[-1] if len(parts) >= 3 else None


# ============================================================
# BLAST HIT MATCHING
# ============================================================

def check_blastn_results(
    gene_event,
    blastn_result,
    expected_coord=None,
):

    if not gene_event:
        return [], []

    all_qseqids = {
        q
        for q, _cat in blastn_result.keys()
    }

    matching_qseqids = {
        q
        for q in all_qseqids
        if gene_from_qseqid(q) == gene_event
    }

    if not matching_qseqids:

        matching_qseqids = {
            q
            for q in all_qseqids
            if gene_event in q
        }

    if expected_coord and len(matching_qseqids) > 1:

        narrowed = {
            q
            for q in matching_qseqids
            if coord_from_qseqid(q) == expected_coord
        }

        if narrowed:
            matching_qseqids = narrowed

    ref_hits = []
    sample_hits = []

    for (qseqid, cat), rows in blastn_result.items():

        if qseqid not in matching_qseqids:
            continue

        for row in rows:

            bucket = _bucket_from_row(
                row,
                fallback=cat
            )

            if bucket == "REF":
                ref_hits.append(row)

            elif bucket == "SAMPLE":
                sample_hits.append(row)

    return ref_hits, sample_hits


# ============================================================
# BED SANITY CHECK
# ============================================================

def sanity_check_expected_bed(
    gene_event,
    op_tag,
    ref_hits,
    sample_hits,
    bed_expected,
):

    if op_tag == "delete":
        cats_to_check = ["REF"]

    elif op_tag == "insert":
        cats_to_check = ["SAMPLE"]

    else:
        cats_to_check = ["REF", "SAMPLE"]

    out = {}

    for cat in cats_to_check:

        expected_coords = (
            bed_expected.get((cat, gene_event)) or []
        )

        if not expected_coords:

            eprint(
                f"WARNING: expected BED missing "
                f"for ({cat}, {gene_event})"
            )

            out[cat] = []
            continue

        exp_ivs = [
            _norm_interval(c[0], c[1])
            for c in expected_coords
        ]

        hits = (
            ref_hits
            if cat == "REF"
            else sample_hits
        )

        matched = []

        for row in hits:

            row_iv = _row_s_interval(row)

            if (
                row_iv is not None
                and row_iv in exp_ivs
            ):
                matched.append(row)

        if not matched:

            eprint(
                f"WARNING: Sanity coord NOT found "
                f"for ({cat}, {gene_event}). "
                f"Expected={exp_ivs}, "
                f"hits_checked={len(hits)}"
            )

        out[cat] = matched

    return out


# ============================================================
# OPPOSITE HIT SELECTION
# ============================================================

def extract_opposite_hits_near_sanity(
    gene_event,
    op_tag,
    ref_hits,
    sample_hits,
    sanity_matches,
    bed_expected,
    tol_bp=25,
):

    if op_tag == "delete":

        present_cat = "REF"
        opposite_cat = "SAMPLE"

    elif op_tag == "insert":

        present_cat = "SAMPLE"
        opposite_cat = "REF"

    else:

        present_cat = "REF"
        opposite_cat = "SAMPLE"

    opposite_hits = (
        sample_hits
        if opposite_cat == "SAMPLE"
        else ref_hits
    )

    exp_candidates = (
        bed_expected.get(
            (present_cat, gene_event)
        ) or []
    )

    exp_ivs = [
        _norm_interval(c[0], c[1])
        for c in exp_candidates
    ]

    sanity_rows = (
        sanity_matches.get(present_cat, [])
    )

    sanity_best = _best_row(sanity_rows)

    if sanity_best is None:

        eprint(
            f"WARNING: no sanity anchor "
            f"for ({present_cat}, {gene_event})"
        )

        return False, _best_row(opposite_hits)

    anchor_iv = _row_s_interval(sanity_best)

    sanity_same = (
        anchor_iv is not None
        and anchor_iv in exp_ivs
    )

    a0, a1 = anchor_iv

    def dist(row):

        iv = _row_s_interval(row)

        if iv is None:
            return float("inf")

        s0, s1 = iv

        return max(
            abs(s0 - a0),
            abs(s1 - a1)
        )

    near = [
        r
        for r in opposite_hits
        if dist(r) <= tol_bp
    ]

    if not near:
        return sanity_same, _best_row(opposite_hits)

    near_sorted = sorted(
        near,
        key=lambda r: (
            dist(r),
            -_to_float(
                r[BITS_I],
                default=-1.0
            ),
            _to_float(
                r[EVALUE_I],
                default=float("inf")
            ),
        ),
    )

    return sanity_same, near_sorted[0]


# ============================================================
# REPLACE EVENT HANDLING
# ============================================================

def infer_ref_sample_genes_for_replace(
    gene_event,
    bed_expected,
):

    warnings = []

    if ">" not in gene_event:

        warnings.append(
            f"Replace event '{gene_event}' "
            "does not contain '>'."
        )

        return gene_event, gene_event, warnings

    from_gene, to_gene = [
        x.strip()
        for x in gene_event.split(">", 1)
    ]

    from_in_ref = (
        "REF", from_gene
    ) in bed_expected

    from_in_sam = (
        "SAMPLE", from_gene
    ) in bed_expected

    to_in_ref = (
        "REF", to_gene
    ) in bed_expected

    to_in_sam = (
        "SAMPLE", to_gene
    ) in bed_expected

    ref_gene = None
    sample_gene = None

    if from_in_ref and not from_in_sam:
        ref_gene = from_gene

    if from_in_sam and not from_in_ref:
        sample_gene = from_gene

    if to_in_ref and not to_in_sam and ref_gene is None:
        ref_gene = to_gene

    if to_in_sam and not to_in_ref and sample_gene is None:
        sample_gene = to_gene

    if (
        ref_gene is None
        and sample_gene is None
        and from_in_ref
        and to_in_sam
    ):
        ref_gene = from_gene
        sample_gene = to_gene

    if ref_gene is None and sample_gene is None:

        ref_gene = from_gene
        sample_gene = to_gene

        warnings.append(
            f"Ambiguous replace event: {gene_event}. "
            "Assuming left=REF, right=SAMPLE."
        )

    if ref_gene is None:
        warnings.append(
            f"REF gene not identified: {gene_event}"
        )

    if sample_gene is None:
        warnings.append(
            f"SAMPLE gene not identified: {gene_event}"
        )

    return ref_gene, sample_gene, warnings


def evaluate_gene_event_branch(
    gene_event,
    op_tag,
    blastn_result,
    bed_expected,
    expected_coord=None,
):

    ref_hits, sample_hits = check_blastn_results(
        gene_event,
        blastn_result,
        expected_coord=expected_coord,
    )

    sanity = sanity_check_expected_bed(
        gene_event,
        op_tag,
        ref_hits,
        sample_hits,
        bed_expected,
    )

    ref_confirm, best_hit = (
        extract_opposite_hits_near_sanity(
            gene_event,
            op_tag,
            ref_hits,
            sample_hits,
            sanity,
            bed_expected,
            tol_bp=25,
        )
    )

    return BranchResult(
        ref_confirm=ref_confirm,
        best_hit=best_hit,
        sanity=sanity,
    )


def pick_best_branch_result(a, b):

    candidates = [
        x
        for x in (a, b)
        if x.best_hit is not None
    ]

    if not candidates:

        return BranchResult(
            ref_confirm=False,
            best_hit=None,
            sanity={},
        )

    if len(candidates) == 1:
        return candidates[0]

    def key(res):

        row = res.best_hit

        pid = _to_float(
            row[PID_I],
            default=float("-inf")
        )

        alen = _to_int(
            row[LEN_I],
            default=-1
        )

        ev = _to_float(
            row[EVALUE_I],
            default=float("inf")
        )

        return pid, alen, -ev

    return max(candidates, key=key)


def normalize_op_tag(op_tag):

    op_tag_map = {
        "replace>insert": "insert",
        "replace>delete": "delete",
        "insert": "insert",
        "delete": "delete",
    }

    return op_tag_map.get(op_tag)


def best_hit_for_gene_event(
    gene_event,
    op_tag,
    blastn_result,
    bed_expected,
    expected_coord=None,
):

    if op_tag == "replace":

        ref_gene, sample_gene, warnings = (
            infer_ref_sample_genes_for_replace(
                gene_event,
                bed_expected,
            )
        )

        ref_branch = evaluate_gene_event_branch(
            gene_event=ref_gene,
            op_tag="delete",
            blastn_result=blastn_result,
            bed_expected=bed_expected,
        )

        sample_branch = evaluate_gene_event_branch(
            gene_event=sample_gene,
            op_tag="insert",
            blastn_result=blastn_result,
            bed_expected=bed_expected,
        )

        for warning in warnings:
            eprint("WARNING:", warning)

        winner = pick_best_branch_result(
            ref_branch,
            sample_branch,
        )

        return (
            winner.ref_confirm,
            winner.best_hit,
            winner.sanity,
        )

    normalized_op_tag = normalize_op_tag(op_tag)

    if normalized_op_tag is None:

        eprint(
            f"WARNING: unsupported op_tag "
            f"'{op_tag}' for '{gene_event}'"
        )

        return False, None, {}

    result = evaluate_gene_event_branch(
        gene_event=gene_event,
        op_tag=normalized_op_tag,
        blastn_result=blastn_result,
        bed_expected=bed_expected,
        expected_coord=expected_coord,
    )

    return (
        result.ref_confirm,
        result.best_hit,
        result.sanity,
    )


# ============================================================
# SEQUENCE EXTRACTION
# ============================================================

def resolve_final_gene(best_hit, fallback=""):

    if not best_hit:
        return fallback

    return gene_from_qseqid(
        best_hit[QSEQID_I]
    )


def extract_sequence_from_coordinates(
    sanity,
    opposite_hit,
    diff_tag,
    region_sequences,
):

    anchor_category = {
        "delete": "REF",
        "replace>delete": "REF",
        "insert": "SAMPLE",
        "replace>insert": "SAMPLE",
    }.get(diff_tag)

    if anchor_category is None:
        return None

    anchor_rows = (
        sanity.get(anchor_category) or []
    )

    if not anchor_rows:
        return None

    anchor_slice = _slice_subject_sequence(
        anchor_rows[0],
        region_sequences,
    )

    opposite_slice = _slice_subject_sequence(
        opposite_hit,
        region_sequences,
    )

    empty_slice = (
        None, None, None, "", ""
    )

    if anchor_category == "REF":

        ref_slice = anchor_slice

        target_slice = (
            opposite_slice
            if opposite_hit
            else empty_slice
        )

    else:

        ref_slice = (
            opposite_slice
            if opposite_hit
            else empty_slice
        )

        target_slice = anchor_slice

        if opposite_hit is None:

            target_slice = (
                *target_slice[:4],
                ""
            )

    return (
        *ref_slice,
        *target_slice
    )


def interval_length(start, end):

    if start is None or end is None:
        return None

    return abs(end - start) + 1


def hit_metrics(hit):

    if hit is None:
        return "", "", "", "", ""

    return (
        hit[PID_I],
        hit[EVALUE_I],
        hit[BITS_I],
        hit[QCOVHSP_I],
        hit[BTOP_I],
    )


# ============================================================
# SUMMARY ROW
# ============================================================

def build_summary_row(
    sample,
    ref,
    region,
    case_class,
    ev,
    best_hit,
    sanity,
    region_sequences,
    min_pident,
    min_cov,
):

    final_gene = resolve_final_gene(
        best_hit,
        fallback=ev.gene,
    )

    coords_result = extract_sequence_from_coordinates(
        sanity,
        best_hit,
        ev.diff_tag,
        region_sequences,
    )

    if coords_result is None:
        return []

    (
        ref_sseqid,
        ref_start,
        ref_end,
        ref_strand,
        ref_sequence,
        target_sseqid,
        target_start,
        target_end,
        target_strand,
        target_sequence,
    ) = coords_result

    ref_length = interval_length(
        ref_start,
        ref_end,
    )

    target_length = interval_length(
        target_start,
        target_end,
    )

    (
        target_pident,
        target_evalue,
        target_bitscore,
        target_coverage,
        target_btop,
    ) = hit_metrics(best_hit)

    verdict = call_from_metrics(
        pident=parse_optional_float(
            target_pident
        ),
        coverage=parse_optional_float(
            target_coverage
        ),
        ref_len=ref_length,
        tgt_len=target_length,
        min_pident=min_pident,
        min_cov=min_cov,
    )

    flanking_ref_genes = join_flanking_genes(
        ev.left_ref_gene,
        ev.right_ref_gene,
    )

    flanking_sample_genes = join_flanking_genes(
        ev.left_sample_gene,
        ev.right_sample_gene,
    )

    return [
        sample,
        ref,
        region,
        case_class,
        ev.diff_tag,
        final_gene,
        ev.gene_event,
        flanking_ref_genes,
        flanking_sample_genes,
        ev.ref_region_len,
        ev.target_region_len,
        ev.target_gene_coord,
        ref_sseqid,
        ref_start,
        ref_end,
        ref_strand,
        ref_length,
        target_sseqid,
        target_start,
        target_end,
        target_strand,
        target_pident,
        target_length,
        target_evalue,
        target_bitscore,
        target_coverage,
        target_btop,
        "blastn",
        verdict,
        ref_sequence,
        target_sequence,
    ]


# ============================================================
# NEEDLE CANDIDATES
# ============================================================

def should_run_needle(
    row,
    minimum_coverage,
):

    coverage = parse_optional_float(
        row.get("target_coverage")
    )

    if coverage is None:
        return False

    if not 0.0 <= coverage <= 100.0:

        raise ValueError(
            f"{row.get('row_id')}: "
            f"invalid BLAST coverage {coverage}"
        )

    if not str(
        row.get("qseqid", "")
    ).strip():
        return False

    if not str(
        row.get("target_id", "")
    ).strip():
        return False

    return (
        minimum_coverage <= coverage < 100.0
    )


# ============================================================
# MAIN
# ============================================================

def main() -> int:

    args = parse_args()

    check_blastn_available()

    outdir = Path(args.outdir)
    outdir.mkdir(
        parents=True,
        exist_ok=True
    )

    summary_path = Path(
        args.summary_tsv
    )

    blast_output = (
        Path(args.blast_output)
        if args.blast_output
        else outdir / "blast_results.tsv"
    )

    candidate_output = (
        Path(args.needle_candidates)
        if args.needle_candidates
        else outdir / "needle_candidates.tsv"
    )

    blast_output.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    candidate_output.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    # --------------------------------------------------------
    # Read summary TSV
    # --------------------------------------------------------

    with summary_path.open(
        "r",
        newline=""
    ) as f_in:

        reader = csv.DictReader(
            f_in,
            delimiter="\t"
        )

        if reader.fieldnames is None:

            eprint(
                "ERROR: summary TSV has no header."
            )

            return 2

        required = {
            "sample",
            "ref",
            "region",
            "case_id",
            "diff_tag",
            "targeted_region_path",
            "target_genes_path",
            "ref_samp_original_bed_path",
            "sample_gene_coord",
            "ref_gene_coord",
        }

        missing = required - set(
            reader.fieldnames
        )

        if missing:

            eprint(
                "ERROR: Missing columns: "
                + ", ".join(sorted(missing))
            )

            return 2

        groups = {}

        for row_index, row in enumerate(
            reader,
            start=1
        ):

            (
                case_label,
                target_fa,
                region_fa,
                bed_path,
            ) = row_case_key(
                row,
                row_index
            )

            event = EventRow(
                case_id=_cell(row, "case_id"),
                diff_tag=_cell(row, "diff_tag"),
                sample=_cell(row, "sample"),
                ref=_cell(row, "ref"),
                ref_coord=_cell(row, "ref_gene_coord"),
                region=_cell(row, "region"),
                gene=_cell(row, "gene"),
                gene_event=_cell(row, "gene_event"),
                left_ref_gene=_cell(row, "left_ref_gene"),
                right_ref_gene=_cell(row, "right_ref_gene"),
                left_sample_gene=_cell(row, "left_sample_gene"),
                right_sample_gene=_cell(row, "right_sample_gene"),
                ref_region_len=_cell(row, "ref_region_len"),
                target_region_len=_cell(row, "target_region_len"),
                target_gene_coord=_cell(row, "sample_gene_coord"),
            )

            group = groups.setdefault(
                case_label,
                CaseGroup(
                    case_label,
                    Path(target_fa),
                    Path(region_fa),
                )
            )

            group.bed_paths.append(
                Path(bed_path)
            )

            group.events.append(event)

    # --------------------------------------------------------
    # Run BLASTN
    # --------------------------------------------------------

    summary_rows = []
    n_ok = 0

    for case_label in sorted(groups):

        group = groups[case_label]

        needed = [
            group.target_fa,
            group.region_fa,
            *_unique_paths(group.bed_paths),
        ]

        missing_paths = [
            path
            for path in needed
            if not path.exists()
        ]

        if missing_paths:

            eprint(
                f"ERROR: case {case_label}: "
                f"Missing files: {missing_paths}"
            )

            return 2

        raw_tsv = (
            outdir /
            f"{case_label}.blast.tsv"
        )

        log_path = (
            outdir /
            f"{case_label}.blast.log"
        )

        # ----------------------------------------------------
        # SENSITIVE BLASTN COMMAND
        # ----------------------------------------------------

        cmd = [
            "blastn",

            "-task",
            args.task,

            "-query",
            str(group.target_fa),

            "-subject",
            str(group.region_fa),

            "-word_size",
            str(args.word_size),

            "-reward",
            str(args.reward),

            "-penalty",
            str(args.penalty),

            "-gapopen",
            str(args.gapopen),

            "-gapextend",
            str(args.gapextend),

            "-dust",
            args.dust,

            "-soft_masking",
            args.soft_masking,

            "-evalue",
            str(args.evalue),

            "-outfmt",
            args.outfmt,

            "-num_threads",
            str(args.threads),

            "-out",
            str(raw_tsv),
        ]

        eprint(
            f"Running BLASTN: {case_label}"
        )

        eprint(
            shlex.join(cmd)
        )

        started = datetime.now().isoformat(
            timespec="seconds"
        )

        rc, stdout, stderr = run_cmd(cmd)

        ended = datetime.now().isoformat(
            timespec="seconds"
        )

        # Always write a log.
        log_path.write_text(
            f"start\t{started}\n"
            f"end\t{ended}\n"
            f"cmd\t{shlex.join(cmd)}\n"
            f"exit_code\t{rc}\n"
            f"summary_rows_in_group\t{len(group.events)}\n"
            f"\n[stdout]\n{stdout}\n"
            f"\n[stderr]\n{stderr}\n"
        )

        if rc != 0 or not raw_tsv.exists():

            eprint(
                f"ERROR: BLASTN failed "
                f"for case {case_label}. "
                f"See {log_path}"
            )

            continue

        # ----------------------------------------------------
        # BED and BLAST parsing
        # ----------------------------------------------------

        bed_expected = {}

        for bed_path in _unique_paths(
            group.bed_paths
        ):

            merge_bed_coords(
                bed_expected,
                read_bed_coords(bed_path)
            )

        blastn_result = parse_blast_raw(
            raw_tsv
        )

        region_sequences = read_fasta_dict(
            group.region_fa
        )

        case_class = case_class_from_events(
            group.events
        )

        # ----------------------------------------------------
        # Process events
        # ----------------------------------------------------

        for event in group.events:

            if event.diff_tag in (
                "insert",
                "replace>insert",
            ):

                event_expected_coord = (
                    event.target_gene_coord
                )

            else:

                event_expected_coord = (
                    event.ref_coord
                )

            (
                _,
                best_hit,
                sanity,
            ) = best_hit_for_gene_event(
                event.gene_event,
                event.diff_tag,
                blastn_result,
                bed_expected,
                expected_coord=event_expected_coord,
            )

            values = build_summary_row(
                sample=event.sample or case_label,
                ref=event.ref,
                region=event.region,
                case_class=case_class,
                ev=event,
                best_hit=best_hit,
                sanity=sanity,
                region_sequences=region_sequences,
                min_pident=args.min_pident,
                min_cov=args.min_cov,
            )

            if not values:
                continue

            row = dict(
                zip(
                    SUMMARY_HEADER,
                    values
                )
            )

            row["case_label"] = case_label

            row["qseqid"] = (
                best_hit[QSEQID_I]
                if best_hit
                else ""
            )

            row["target_fasta"] = str(
                group.target_fa
            )

            row["region_fasta"] = str(
                group.region_fa
            )

            summary_rows.append(row)

        n_ok += 1

    # --------------------------------------------------------
    # Assign row IDs
    # --------------------------------------------------------

    for row_number, row in enumerate(
        summary_rows,
        start=1
    ):

        row["row_id"] = (
            f"row{row_number:08d}"
        )

    # --------------------------------------------------------
    # Needle candidate selection
    # --------------------------------------------------------

    candidates = [
        row
        for row in summary_rows
        if should_run_needle(
            row,
            args.needle_min_cov
        )
    ]

    # --------------------------------------------------------
    # Write BLAST summary
    # --------------------------------------------------------

    with blast_output.open(
        "w",
        newline=""
    ) as handle:

        writer = csv.DictWriter(
            handle,
            fieldnames=BLAST_OUTPUT_HEADER,
            delimiter="\t",
            extrasaction="ignore",
            lineterminator="\n",
        )

        writer.writeheader()
        writer.writerows(
            summary_rows
        )

    # --------------------------------------------------------
    # Write Needle candidates
    # --------------------------------------------------------

    with candidate_output.open(
        "w",
        newline=""
    ) as handle:

        writer = csv.DictWriter(
            handle,
            fieldnames=NEEDLE_CANDIDATE_HEADER,
            delimiter="\t",
            extrasaction="ignore",
            lineterminator="\n",
        )

        writer.writeheader()
        writer.writerows(
            candidates
        )

    # --------------------------------------------------------
    # Final report
    # --------------------------------------------------------

    eprint(
        f"Done. Outputs: {outdir}"
    )

    eprint(
        f"Unique cases: {len(groups)}"
    )

    eprint(
        f"Successful BLASTN runs: {n_ok}"
    )

    eprint(
        f"BLAST summary rows: "
        f"{len(summary_rows)}"
    )

    eprint(
        f"Needle candidates: "
        f"{len(candidates)}"
    )

    eprint(
        f"BLAST results: {blast_output}"
    )

    eprint(
        f"Needle candidate manifest: "
        f"{candidate_output}"
    )

    return (
        0
        if n_ok == len(groups)
        else 1
    )


if __name__ == "__main__":
    raise SystemExit(main())