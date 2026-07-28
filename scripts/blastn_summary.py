#!/usr/bin/env python3

# Blastn summary
# ver 0.0.19

"""Run BLASTN, create and parse Needle refinements, and summarize events."""

from __future__ import annotations

import argparse
import csv
import os
import re
import shlex
import shutil
import subprocess
import sys
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Set, Tuple


__version__ = "0.0.23"

DEFAULT_TASK = "blastn-short"
DEFAULT_OUTFMT = (
    "6 qseqid sseqid pident length mismatch gapopen "
    "qstart qend sstart send evalue bitscore qlen slen qcovhsp btop"
)

CATEGORIES = ("REF", "SAMPLE")
BlastRow = List[str]
BlastGroups = Dict[Tuple[str, str], List[BlastRow]]
BedCoordinates = Dict[Tuple[str, str], Tuple[int, int]]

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

# BLAST outfmt 6 column indexes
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


@dataclass
class EventRow:
    case_id: str
    diff_tag: str
    sample: str = ""
    ref: str = ""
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


def parse_args() -> argparse.Namespace:
    ap = argparse.ArgumentParser(
        description=(
            "Run per-case blastn from summary TSV and perform BED-based sanity checks.\n\n"
            "Call rules:\n"
            "  IDENTICAL: same length + 100% identity\n"
            "  VARIANT:   >= min_pident_variant AND >= min_len_ratio_variant\n"
            "  DIVERGENT: otherwise\n"
            "  MISSING:   missing pident/lengths\n"
        ),
        formatter_class=argparse.RawTextHelpFormatter,
    )
    ap.add_argument("summary_tsv", help="Input summary TSV (tab-delimited).")
    ap.add_argument(
        "--outdir",
        default="blast_out",
        help="Output directory (default: blast_out).",
    )
    ap.add_argument(
        "--task",
        default=DEFAULT_TASK,
        help=f"blastn -task (default: {DEFAULT_TASK}).",
    )
    ap.add_argument(
        "--outfmt",
        default=DEFAULT_OUTFMT,
        help="blastn -outfmt.",
    )
    ap.add_argument(
        "--min_pident_variant",
        type=float,
        default=85.0,
        help=(
            "Minimum percent identity to retain a hit and call VARIANT "
            "(default: 85.0)"
        ),
    )
    ap.add_argument(
        "--min_len_ratio_variant",
        type=float,
        default=0.85,
        help="Minimum target/ref length ratio to call VARIANT (default: 0.85)",
    )
    ap.add_argument(
        "--needle-bin",
        default="needleall",
        help="EMBOSS needleall executable used for incomplete BLAST hits.",
    )
    ap.add_argument(
        "--needle-parser",
        default="scripts/parse_needle_blastlike_refine.py",
        help=(
            "Needle parser script. It must accept --needle and --output "
            "(default: scripts/parse_needle_blastlike_refine.py)."
        ),
    )
    return ap.parse_args()


def eprint(*args, **kwargs) -> None:
    print(*args, file=sys.stderr, **kwargs)


def _cell(row: Dict[str, str], name: str) -> str:
    """Return a stripped TSV cell, treating missing values as empty."""
    return (row.get(name) or "").strip()


def _unique_paths(paths: Iterable[Path]) -> List[Path]:
    return list(dict.fromkeys(paths))


def run_cmd(cmd: List[str]) -> Tuple[int, str, str]:
    proc = subprocess.run(cmd, text=True, capture_output=True)
    return proc.returncode, proc.stdout, proc.stderr


def check_blastn_available() -> None:
    rc, _, err = run_cmd(["blastn", "-version"])
    if rc != 0:
        raise RuntimeError(
            "blastn not found or not runnable. Install NCBI BLAST+ and "
            "ensure 'blastn' is on your PATH.\n"
            f"Details: {err.strip()}"
        )


def parse_optional_float(x: Any) -> Optional[float]:
    try:
        return float(x)
    except Exception:
        return None


def parse_optional_int(x: Any) -> Optional[int]:
    try:
        return int(x)
    except Exception:
        return None


def _to_float(x: Any, default: float = float("nan")) -> float:
    try:
        return float(x)
    except Exception:
        return default


def _to_int(x: Any, default: int) -> int:
    try:
        return int(x)
    except Exception:
        return default


def case_class_from_events(events: List[EventRow]) -> str:
    return "single" if len(events) == 1 else "multiple"


def call_from_metrics(
    pident: Optional[float],
    ref_len: Optional[int],
    tgt_len: Optional[int],
    min_pident_variant: float,
    min_len_ratio_variant: float = 0.70,
) -> str:
    if pident is None or ref_len is None or tgt_len is None:
        return "MISSING"

    if ref_len <= 0 or tgt_len <= 0:
        return "MISSING"

    if ref_len == tgt_len and abs(pident - 100.0) < 1e-6:
        return "IDENTICAL"

    ratio = min(ref_len, tgt_len) / max(ref_len, tgt_len)
    if ratio < min_len_ratio_variant:
        return "MISSING"

    if pident >= min_pident_variant:
        return "VARIANT"

    return "DIVERGENT"


def infer_case_label_from_row(row: Dict[str, str]) -> str:
    case_label = (row.get("case_label") or "").strip()
    if case_label:
        return case_label

    region_path = (row.get("targeted_region_path") or "").strip()
    if not region_path:
        return ""

    name = Path(region_path).name
    if name.endswith("_regions.fa"):
        return name[: -len("_regions.fa")]
    return Path(name).stem


def row_case_key(row: Dict[str, str], row_index: int) -> Tuple[str, str, str, str]:
    case_label = infer_case_label_from_row(row).strip()
    if not case_label:
        cid = (row.get("case_id") or "").strip()
        n = parse_optional_int(cid)
        case_label = f"case{(n if n is not None else row_index):04d}"

    target_fa = (row.get("target_genes_path") or "").strip()
    region_fa = (row.get("targeted_region_path") or "").strip()
    bed = (row.get("ref_samp_original_bed_path") or "").strip()
    return case_label, target_fa, region_fa, bed


def classify_sseqid(sseqid: str) -> str:
    prefix = sseqid.split("|", 1)[0]
    return prefix if prefix in CATEGORIES else "OTHER"


def gene_from_qseqid(qseqid: str) -> str:
    parts = qseqid.split("|")
    if len(parts) >= 3 and parts[0] in {"SAMPLE_DIFF", "REF_DIFF"}:
        return parts[2]
    return parts[1] if len(parts) >= 2 else qseqid


def join_flanking_genes(left: str, right: str, sep: str = "|") -> str:
    vals = [x.strip() for x in (left, right) if x and x.strip()]
    return sep.join(vals)


def read_fasta_dict(path: Path) -> Dict[str, str]:
    seqs: Dict[str, List[str]] = {}
    cur_id: Optional[str] = None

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

    return {k: "".join(v) for k, v in seqs.items()}


def read_bed_coords(bed_path: Path) -> BedCoordinates:
    """
    4-column BED:
      seqid start end gene

    Returns dict[(category, gene)] = (expected_start_blast, expected_end_blast)
    where BLAST coords are 1-based inclusive.
    """
    coords: BedCoordinates = {}

    with bed_path.open("r") as fh:
        for raw in fh:
            line = raw.strip()
            if not line or line.startswith("#"):
                continue

            parts = line.split("\t")
            if len(parts) < 4:
                continue

            seqid, start_s, end_s, gene = parts[0], parts[1], parts[2], parts[3]
            cat = classify_sseqid(seqid)
            if cat not in CATEGORIES:
                continue

            start0 = parse_optional_int(start_s)
            end0 = parse_optional_int(end_s)
            if start0 is None or end0 is None:
                continue

            coords[(cat, gene)] = (start0 + 1, end0)

    return coords


def parse_blast_raw(raw_tsv: Path) -> BlastGroups:
    """rows[(qseqid, category)] = BLAST rows for REF and SAMPLE only."""
    rows: BlastGroups = {}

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

            rows.setdefault((qseqid, cat), []).append(parts)

    return rows


def _norm_interval(a: int, b: int) -> Tuple[int, int]:
    return (a, b) if a <= b else (b, a)


def _row_s_interval(row: List[str]) -> Optional[Tuple[int, int]]:
    try:
        return _norm_interval(int(row[SSTART_I]), int(row[SEND_I]))
    except (ValueError, IndexError, TypeError):
        return None


def _best_row(rows: List[BlastRow]) -> Optional[BlastRow]:
    """Best = highest bitscore; tie-breaker = lowest evalue."""
    if not rows:
        return None

    def key(r: List[str]) -> Tuple[float, float]:
        bits = _to_float(r[BITS_I], default=-1.0)
        ev = _to_float(r[EVALUE_I], default=float("inf"))
        return (bits, -ev)

    return max(rows, key=key)


def _bucket_from_row(row: Optional[BlastRow], fallback: Optional[str] = None) -> Optional[str]:
    if row and len(row) > 1 and row[1]:
        prefix = row[1].split("|", 1)[0]
        if prefix in {"REF", "SAMPLE"}:
            return prefix
    if fallback in {"REF", "SAMPLE"}:
        return fallback
    return None


def strand_from_row(row: Optional[BlastRow]) -> str:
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
    row: Optional[BlastRow],
    region_sequences: Dict[str, str],
    sstart_i: int = SSTART_I,
    send_i: int = SEND_I,
) -> Tuple[Optional[str], Optional[int], Optional[int], str, str]:
    """
    Keep original behavior:
      - return raw subject slice using sorted subject coordinates
      - do not reverse-complement minus-strand hits
    """
    if row is None:
        return None, None, None, "", ""

    sseqid = row[SSEQID_I]
    sstart = int(row[sstart_i])
    send = int(row[send_i])
    strand = strand_from_row(row)

    full_seq = region_sequences.get(sseqid, "")
    lo, hi = sorted((sstart, send))
    seq = full_seq[lo - 1 : hi]

    return sseqid, sstart, send, strand, seq


def check_blastn_results(
    gene_event: Optional[str],
    blastn_result: BlastGroups,
) -> Tuple[List[BlastRow], List[BlastRow]]:
    if not gene_event:
        return [], []

    all_qseqids: Set[str] = {q for (q, _cat) in blastn_result.keys()}

    matching_qseqids = {q for q in all_qseqids if gene_from_qseqid(q) == gene_event}
    if not matching_qseqids:
        matching_qseqids = {q for q in all_qseqids if gene_event in q}

    matched_entries = {
        (qseqid, cat): rows
        for (qseqid, cat), rows in blastn_result.items()
        if qseqid in matching_qseqids
    }

    ref_hits: List[BlastRow] = []
    sample_hits: List[BlastRow] = []

    for (_qseqid, cat), rows in matched_entries.items():
        for row in rows:
            bucket = _bucket_from_row(row, fallback=cat)
            if bucket == "REF":
                ref_hits.append(row)
            elif bucket == "SAMPLE":
                sample_hits.append(row)

    return ref_hits, sample_hits


def sanity_check_expected_bed(
    gene_event: str,
    op_tag: str,
    ref_hits: List[BlastRow],
    sample_hits: List[BlastRow],
    bed_expected: BedCoordinates,
) -> Dict[str, List[BlastRow]]:
    if op_tag == "delete":
        cats_to_check = ["REF"]
    elif op_tag == "insert":
        cats_to_check = ["SAMPLE"]
    else:
        cats_to_check = ["REF", "SAMPLE"]

    out: Dict[str, List[BlastRow]] = {}

    for cat in cats_to_check:
        expected_coord = bed_expected.get((cat, gene_event))
        if not expected_coord:
            print(f"WARNING: expected BED missing for ({cat}, {gene_event})")
            out[cat] = []
            continue

        exp_iv = _norm_interval(expected_coord[0], expected_coord[1])
        hits = ref_hits if cat == "REF" else sample_hits

        matched = []
        for row in hits:
            row_iv = _row_s_interval(row)
            if row_iv is not None and row_iv == exp_iv:
                matched.append(row)

        if not matched:
            print(
                f"WARNING: Sanity coord NOT found in BLAST hits for ({cat}, {gene_event}). "
                f"Expected {exp_iv}, hits_checked={len(hits)}"
            )

        out[cat] = matched

    return out


def extract_opposite_hits_near_sanity(
    gene_event: str,
    op_tag: str,
    ref_hits: List[BlastRow],
    sample_hits: List[BlastRow],
    sanity_matches: Dict[str, List[BlastRow]],
    bed_expected: BedCoordinates,
    tol_bp: int = 25,
) -> Tuple[bool, Optional[BlastRow]]:
    if op_tag == "delete":
        present_cat, opposite_cat = "REF", "SAMPLE"
    elif op_tag == "insert":
        present_cat, opposite_cat = "SAMPLE", "REF"
    else:
        present_cat, opposite_cat = "REF", "SAMPLE"

    opposite_hits = sample_hits if opposite_cat == "SAMPLE" else ref_hits

    exp = bed_expected.get((present_cat, gene_event))
    exp_iv = _norm_interval(exp[0], exp[1]) if exp else None

    sanity_rows = sanity_matches.get(present_cat, [])
    sanity_best = _best_row(sanity_rows)

    if sanity_best is None:
        if exp_iv is None:
            print(
                f"WARNING: expected BED missing for ({present_cat}, {gene_event}); "
                f"cannot sanity-check anchor."
            )
        else:
            print(
                f"WARNING: anchor coord not found in BLAST for ({present_cat}, {gene_event}) "
                f"at expected {exp_iv}; returning best opposite hit overall."
            )
        return False, _best_row(opposite_hits)

    anchor_iv = _row_s_interval(sanity_best)
    sanity_same = exp_iv is not None and anchor_iv == exp_iv
    if not sanity_same:
        print(
            f"WARNING: sanity coord != expected for ({present_cat}, {gene_event}). "
            f"Expected {exp_iv}, sanity {anchor_iv}"
        )

    a0, a1 = anchor_iv

    def dist(row: List[str]) -> float:
        iv = _row_s_interval(row)
        if iv is None:
            return float("inf")
        s0, s1 = iv
        return max(abs(s0 - a0), abs(s1 - a1))

    near = [r for r in opposite_hits if dist(r) <= tol_bp]
    if not near:
        return sanity_same, _best_row(opposite_hits)

    near_sorted = sorted(
        near,
        key=lambda r: (
            dist(r),
            -_to_float(r[BITS_I], default=-1.0),
            _to_float(r[EVALUE_I], default=float("inf")),
        ),
    )
    return sanity_same, near_sorted[0]


def infer_ref_sample_genes_for_replace(
    gene_event: str,
    bed_expected: BedCoordinates,
) -> Tuple[Optional[str], Optional[str], List[str]]:
    warnings: List[str] = []

    if ">" not in gene_event:
        warnings.append(
            f"Replace event '{gene_event}' does not contain '>'; cannot infer REF/SAMPLE genes reliably."
        )
        return gene_event, gene_event, warnings

    from_gene, to_gene = [x.strip() for x in gene_event.split(">", 1)]

    from_in_ref = ("REF", from_gene) in bed_expected
    from_in_sam = ("SAMPLE", from_gene) in bed_expected
    to_in_ref = ("REF", to_gene) in bed_expected
    to_in_sam = ("SAMPLE", to_gene) in bed_expected

    ref_gene: Optional[str] = None
    sample_gene: Optional[str] = None

    if from_in_ref and not from_in_sam:
        ref_gene = from_gene
    if from_in_sam and not from_in_ref:
        sample_gene = from_gene
    if to_in_ref and not to_in_sam and ref_gene is None:
        ref_gene = to_gene
    if to_in_sam and not to_in_ref and sample_gene is None:
        sample_gene = to_gene

    if ref_gene is None and sample_gene is None and from_in_ref and to_in_sam:
        ref_gene, sample_gene = from_gene, to_gene

    if ref_gene is None and sample_gene is None:
        ref_gene, sample_gene = from_gene, to_gene
        warnings.append(
            f"Ambiguous REF/SAMPLE inference for replace '{gene_event}' from bed_expected; "
            f"assumed left=REF, right=SAMPLE."
        )

    if ref_gene is None:
        warnings.append(f"REF gene not identified for replace '{gene_event}'.")
    if sample_gene is None:
        warnings.append(f"SAMPLE gene not identified for replace '{gene_event}'.")

    return ref_gene, sample_gene, warnings


def evaluate_gene_event_branch(
    gene_event: str,
    op_tag: str,
    blastn_result: BlastGroups,
    bed_expected: BedCoordinates,
) -> BranchResult:
    ref_hits, sample_hits = check_blastn_results(gene_event, blastn_result)

    sanity = sanity_check_expected_bed(
        gene_event=gene_event,
        op_tag=op_tag,
        ref_hits=ref_hits,
        sample_hits=sample_hits,
        bed_expected=bed_expected,
    )

    ref_confirm, best_hit = extract_opposite_hits_near_sanity(
        gene_event=gene_event,
        op_tag=op_tag,
        ref_hits=ref_hits,
        sample_hits=sample_hits,
        sanity_matches=sanity,
        bed_expected=bed_expected,
        tol_bp=25,
    )

    return BranchResult(ref_confirm=ref_confirm, best_hit=best_hit, sanity=sanity)


def pick_best_branch_result(a: BranchResult, b: BranchResult) -> BranchResult:
    candidates = [x for x in (a, b) if x.best_hit is not None]
    if not candidates:
        return BranchResult(ref_confirm=False, best_hit=None, sanity={})
    if len(candidates) == 1:
        return candidates[0]

    def key(res: BranchResult) -> Tuple[float, int, float]:
        row = res.best_hit
        pid = _to_float(row[PID_I], default=float("-inf"))
        alen = _to_int(row[LEN_I], default=-1)
        ev = _to_float(row[EVALUE_I], default=float("inf"))
        return pid, alen, -ev

    return max(candidates, key=key)


def normalize_op_tag(op_tag: str) -> Optional[str]:
    op_tag_map = {
        "replace>insert": "insert",
        "replace>delete": "delete",
        "insert": "insert",
        "delete": "delete",
    }
    return op_tag_map.get(op_tag)


def best_hit_for_gene_event(
    gene_event: str,
    op_tag: str,
    blastn_result: BlastGroups,
    bed_expected: BedCoordinates,
) -> Tuple[bool, Optional[BlastRow], Dict[str, List[BlastRow]]]:
    if op_tag == "replace":
        ref_gene, sample_gene, warnings = infer_ref_sample_genes_for_replace(
            gene_event, bed_expected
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
            print("WARNING:", warning)

        winner = pick_best_branch_result(ref_branch, sample_branch)
        return winner.ref_confirm, winner.best_hit, winner.sanity

    normalized_op_tag = normalize_op_tag(op_tag)
    if normalized_op_tag is None:
        print(f"WARNING: unsupported op_tag '{op_tag}' for gene_event '{gene_event}'")
        return False, None, {}

    result = evaluate_gene_event_branch(
        gene_event=gene_event,
        op_tag=normalized_op_tag,
        blastn_result=blastn_result,
        bed_expected=bed_expected,
    )
    return result.ref_confirm, result.best_hit, result.sanity


def resolve_final_gene(best_hit: Optional[BlastRow], fallback: str = "") -> str:
    if not best_hit:
        return fallback
    try:
        return gene_from_qseqid(best_hit[QSEQID_I])
    except Exception:
        return fallback


def extract_sequence_from_coordinates(
    sanity: Dict[str, List[BlastRow]],
    opposite_hit: Optional[BlastRow],
    diff_tag: str,
    region_sequences: Dict[str, str],
) -> Optional[Tuple[
    Optional[str], Optional[int], Optional[int], str, str,
    Optional[str], Optional[int], Optional[int], str, str,
]]:
    """Return REF and SAMPLE slices for insert/delete-style events."""
    anchor_category = {
        "delete": "REF",
        "replace>delete": "REF",
        "insert": "SAMPLE",
        "replace>insert": "SAMPLE",
    }.get(diff_tag)
    if anchor_category is None:
        return None

    anchor_rows = sanity.get(anchor_category) or []
    if not anchor_rows:
        return None

    anchor_slice = _slice_subject_sequence(anchor_rows[0], region_sequences)
    opposite_slice = _slice_subject_sequence(opposite_hit, region_sequences)

    empty_slice = (None, None, None, "", "")
    if anchor_category == "REF":
        ref_slice = anchor_slice
        target_slice = opposite_slice if opposite_hit else empty_slice
    else:
        ref_slice = opposite_slice if opposite_hit else empty_slice
        target_slice = anchor_slice
        if opposite_hit is None:
            # Preserve original behavior: sample anchor sequence is omitted
            # when no opposite REF hit exists.
            target_slice = (*target_slice[:4], "")

    return (*ref_slice, *target_slice)

def interval_length(start: Optional[int], end: Optional[int]) -> Optional[int]:
    return None if start is None or end is None else abs(end - start) + 1


def hit_metrics(hit: Optional[BlastRow]) -> Tuple[str, str, str, str, str]:
    if hit is None:
        return "", "", "", "", ""
    return (
        hit[PID_I],
        hit[EVALUE_I],
        hit[BITS_I],
        hit[QCOVHSP_I],
        hit[BTOP_I],
    )


def build_summary_row(
    sample: str,
    ref: str,
    region: str,
    case_class: str,
    ev: EventRow,
    best_hit: Optional[BlastRow],
    sanity: Dict[str, List[BlastRow]],
    region_sequences: Dict[str, str],
    min_pident_variant: float,
    min_len_ratio_variant: float,
) -> List[str]:
    final_gene = resolve_final_gene(best_hit, fallback=ev.gene)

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

    ref_length = interval_length(ref_start, ref_end)
    target_length = interval_length(target_start, target_end)

    (
        target_pident,
        target_evalue,
        target_bitscore,
        target_coverage,
        target_btop,
    ) = hit_metrics(best_hit)

    verdict = call_from_metrics(
        pident=parse_optional_float(target_pident),
        ref_len=parse_optional_int(ref_length),
        tgt_len=parse_optional_int(target_length),
        min_pident_variant=min_pident_variant,
        min_len_ratio_variant=min_len_ratio_variant,
    )

    flanking_ref_genes = join_flanking_genes(ev.left_ref_gene, ev.right_ref_gene)
    flanking_sample_genes = join_flanking_genes(ev.left_sample_gene, ev.right_sample_gene)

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



def coverage_is_complete(value: Any) -> bool:
    coverage = parse_optional_float(value)
    return coverage is not None and abs(coverage - 100.0) < 1e-6


def resolve_executable(program: str) -> Optional[str]:
    """Resolve an executable using the active Snakemake/Conda PATH."""
    return shutil.which(program)


def run_needle_refinement(
    case_label: str,
    target_fa: Path,
    region_fa: Path,
    outdir: Path,
    needle_bin: str,
) -> Optional[Path]:
    """
    Run Needle once for a case and return the verified .needle output path.

    This function does not parse Needle output. A separate program should
    consume the returned .needle file.
    """
    needle_out = outdir / f"{case_label}.needle"
    log_out = outdir / f"{case_label}.needle.log"
    resolved = resolve_executable(needle_bin)

    if resolved is None:
        log_out.write_text(
            "status\tFAILED\n"
            "reason\texecutable_not_found\n"
            f"requested_executable\t{needle_bin}\n"
            f"PATH\t{os.environ.get('PATH', '')}\n"
        )
        eprint(
            f"WARNING: Needle executable '{needle_bin}' was not found for "
            f"{case_label}. See {log_out}"
        )
        return None

    version_rc, version_stdout, version_stderr = run_cmd([resolved, "-version"])
    version_text = (version_stdout or version_stderr).strip()

    cmd = [
        resolved,
        "-asequence", str(target_fa),
        "-bsequence", str(region_fa),
        "-aformat3", "pair",
        "-outfile", str(needle_out),
        "-auto",
    ]

    eprint(f"Running Needle for {case_label}")
    eprint(f"  executable: {resolved}")
    eprint(f"  output: {needle_out}")
    eprint(f"  command: {shlex.join(cmd)}")

    rc, stdout, stderr = run_cmd(cmd)
    output_exists = needle_out.is_file()
    output_size = needle_out.stat().st_size if output_exists else 0
    success = rc == 0 and output_size > 0

    log_lines = [
        f"status\t{'SUCCESS' if success else 'FAILED'}",
        f"requested_executable\t{needle_bin}",
        f"resolved_executable\t{resolved}",
        f"version_exit_code\t{version_rc}",
        f"version\t{version_text}",
        f"cmd\t{shlex.join(cmd)}",
        f"exit_code\t{rc}",
        f"target_fasta\t{target_fa}",
        f"region_fasta\t{region_fa}",
        f"needle_output\t{needle_out}",
        f"output_exists\t{output_exists}",
        f"output_size\t{output_size}",
    ]
    if stdout:
        log_lines.extend(["", "[stdout]", stdout.rstrip()])
    if stderr:
        log_lines.extend(["", "[stderr]", stderr.rstrip()])
    log_out.write_text("\n".join(log_lines) + "\n")

    if not success:
        eprint(
            f"WARNING: Needle did not produce a non-empty output for "
            f"{case_label}. See {log_out}"
        )
        return None

    eprint(
        f"Needle output detected for {case_label}: "
        f"{needle_out} ({output_size} bytes)"
    )
    return needle_out



_COORD_SUFFIX_RE = re.compile(r"(?::|^)(\d+-\d+)$")


def coordinate_id(seqid: Any) -> str:
    """
    Return the trailing coordinate identifier used by parse_needle.py.

    Examples:
      REF_DIFF|...|TRB:98990-99280 -> 98990-99280
      SAMPLE|...|TRB:113270-115397 -> 113270-115397
      98990-99280                  -> 98990-99280
    """
    value = str(seqid or "").strip()
    match = _COORD_SUFFIX_RE.search(value)
    return match.group(1) if match else value.rsplit(":", 1)[-1]


def run_needle_parser(
    case_label: str,
    needle_file: Path,
    outdir: Path,
    parser_script: Path,
) -> Optional[Path]:
    """Run the external Needle parser and return its non-empty TSV output."""
    parsed_out = outdir / f"{case_label}.parsed_needle.tsv"
    log_out = outdir / f"{case_label}.parsed_needle.log"

    if not parser_script.is_file():
        log_out.write_text(
            "status\tFAILED\n"
            "reason\tparser_not_found\n"
            f"parser\t{parser_script}\n"
        )
        eprint(f"WARNING: Needle parser not found: {parser_script}")
        return None

    cmd = [
        sys.executable,
        str(parser_script),
        "--needle", str(needle_file),
        "--output", str(parsed_out),
    ]
    eprint(f"Parsing Needle for {case_label}")
    eprint(f"  command: {shlex.join(cmd)}")

    rc, stdout, stderr = run_cmd(cmd)
    exists = parsed_out.is_file()
    size = parsed_out.stat().st_size if exists else 0
    success = rc == 0 and size > 0

    log_lines = [
        f"status\t{'SUCCESS' if success else 'FAILED'}",
        f"cmd\t{shlex.join(cmd)}",
        f"exit_code\t{rc}",
        f"needle_input\t{needle_file}",
        f"parsed_output\t{parsed_out}",
        f"output_exists\t{exists}",
        f"output_size\t{size}",
    ]
    if stdout:
        log_lines.extend(["", "[stdout]", stdout.rstrip()])
    if stderr:
        log_lines.extend(["", "[stderr]", stderr.rstrip()])
    log_out.write_text("\n".join(log_lines) + "\n")

    if not success:
        eprint(
            f"WARNING: Needle parser failed for {case_label}. "
            f"See {log_out}"
        )
        return None

    return parsed_out


def read_parsed_needle(path: Path) -> Dict[Tuple[str, str], Dict[str, str]]:
    """Index parsed Needle rows by coordinate-only query/subject IDs."""
    index: Dict[Tuple[str, str], Dict[str, str]] = {}
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"qseqid", "sseqid", "pident", "length", "sstart", "send", "qcov"}
        if reader.fieldnames is None or not required.issubset(reader.fieldnames):
            missing = required - set(reader.fieldnames or [])
            raise ValueError(
                "Parsed Needle TSV is missing columns: "
                + ", ".join(sorted(missing))
            )

        for row in reader:
            key = (
                coordinate_id(row.get("qseqid")),
                coordinate_id(row.get("sseqid")),
            )
            previous = index.get(key)
            if previous is None:
                index[key] = row
                continue

            # Prefer the higher-scoring duplicate alignment.
            old_score = _to_float(previous.get("score"), default=float("-inf"))
            new_score = _to_float(row.get("score"), default=float("-inf"))
            if new_score > old_score:
                index[key] = row

    return index



_MISMATCH_RE = re.compile(
    r"^mismatch:q(\d+):([A-Za-z])>([A-Za-z])@s\d+$"
)
_INSERTION_RE = re.compile(
    r"^insertion:q(\d+):-([A-Za-z]+)@s[\d-]+$"
)
_DELETION_RE = re.compile(
    r"^deletion:q(\d+)-(\d+):([A-Za-z]+)>-@s[\d-]+$"
)


def needle_differences_to_btop(needle_row: Dict[str, str]) -> str:
    """
    Convert parse_needle.py's differences field to BLAST BTOP.

    Returns an empty string when the event string cannot be converted safely.
    """
    differences = (needle_row.get("differences") or "").strip()
    qstart = parse_optional_int(needle_row.get("qstart"))
    qend = parse_optional_int(needle_row.get("qend"))

    if qstart is None or qend is None or qend < qstart:
        return ""

    if not differences or differences == ".":
        return str(qend - qstart + 1)

    btop: List[str] = []
    next_query_position = qstart

    def add_matches(count: int) -> bool:
        if count < 0:
            return False
        if count:
            btop.append(str(count))
        return True

    for event in differences.split(";"):
        event = event.strip()

        mismatch = _MISMATCH_RE.match(event)
        if mismatch:
            query_position = int(mismatch.group(1))
            if not add_matches(query_position - next_query_position):
                return ""
            btop.append(mismatch.group(2).upper() + mismatch.group(3).upper())
            next_query_position = query_position + 1
            continue

        insertion = _INSERTION_RE.match(event)
        if insertion:
            left_query_position = int(insertion.group(1))
            if not add_matches(left_query_position - next_query_position + 1):
                return ""
            btop.extend("-" + base.upper() for base in insertion.group(2))
            next_query_position = left_query_position + 1
            continue

        deletion = _DELETION_RE.match(event)
        if deletion:
            deletion_start = int(deletion.group(1))
            deletion_end = int(deletion.group(2))
            deleted_sequence = deletion.group(3).upper()

            if deletion_end < deletion_start:
                return ""
            if len(deleted_sequence) != deletion_end - deletion_start + 1:
                return ""
            if not add_matches(deletion_start - next_query_position):
                return ""

            btop.extend(base + "-" for base in deleted_sequence)
            next_query_position = deletion_end + 1
            continue

        return ""

    if not add_matches(qend - next_query_position + 1):
        return ""

    return "".join(btop)


def btop_starts_with_identity(btop: str) -> bool:
    """Return True when BTOP begins with one or more identical bases."""
    match = re.match(r"^(\d+)", str(btop or "").strip())
    return match is not None and int(match.group(1)) > 0


def coordinate_origin(seqid: str) -> Optional[int]:
    """Return the first coordinate from a trailing ``start-end`` FASTA ID."""
    coord = coordinate_id(seqid)
    match = re.fullmatch(r"(\d+)-(\d+)", coord)
    return int(match.group(1)) if match else None


def apply_parsed_needle_result(
    summary_row: Dict[str, Any],
    needle_row: Dict[str, str],
    region_sequences: Dict[str, str],
    min_pident_variant: float,
    min_len_ratio_variant: float,
) -> None:
    """Update placement metrics while preserving full FASTA identifiers."""
    local_start = parse_optional_int(needle_row.get("sstart"))
    local_end = parse_optional_int(needle_row.get("send"))
    target_id = str(summary_row.get("target_id", ""))
    ref_length = parse_optional_int(summary_row.get("ref_length"))
    needle_length = parse_optional_int(needle_row.get("length"))
    btop = needle_differences_to_btop(needle_row)

    # If Needle begins in an identical stretch but extends beyond the reference,
    # retain a reference-length, 1-based inclusive placement from that start.
    capped = (
        local_start is not None
        and local_end is not None
        and ref_length is not None
        and ref_length > 0
        and needle_length is not None
        and needle_length > ref_length
        and btop_starts_with_identity(btop)
    )
    if capped:
        local_end = (
            local_start + ref_length - 1
            if local_start <= local_end
            else local_start - ref_length + 1
        )

    # Needle coordinates are local to the region FASTA. Report genomic-style
    # coordinates when its ID ends in start-end (local position 1 = origin).
    origin = coordinate_origin(target_id)
    start = (
        None if local_start is None
        else local_start if origin is None
        else origin + local_start - 1
    )
    end = (
        None if local_end is None
        else local_end if origin is None
        else origin + local_end - 1
    )

    summary_row["target_start"] = "" if start is None else start
    summary_row["target_end"] = "" if end is None else end
    summary_row["target_strand"] = (
        "" if start is None or end is None
        else ("+" if start <= end else "-")
    )
    summary_row["target_pident"] = needle_row.get("pident", "")
    summary_row["target_length"] = (
        ref_length if capped else needle_row.get("length", "")
    )
    summary_row["target_evalue"] = ""
    summary_row["target_bitscore"] = needle_row.get("score", "")
    summary_row["target_coverage"] = needle_row.get("qcov", "")
    summary_row["target_btop"] = btop
    summary_row["tool"] = "needle"

    if local_start is not None and local_end is not None:
        lo, hi = sorted((local_start, local_end))
        # Keep the original target_gene_coord from the input summary.
        summary_row["target_sequence"] = region_sequences.get(target_id, "")[
            lo - 1:hi
        ]

    summary_row["verdict"] = call_from_metrics(
        pident=parse_optional_float(summary_row["target_pident"]),
        ref_len=parse_optional_int(summary_row["ref_length"]),
        tgt_len=parse_optional_int(summary_row["target_length"]),
        min_pident_variant=min_pident_variant,
        min_len_ratio_variant=min_len_ratio_variant,
    )


def refine_with_parsed_needle(
    rows: List[Dict[str, Any]],
    groups: Dict[str, CaseGroup],
    outdir: Path,
    args: argparse.Namespace,
) -> None:
    """
    Run Needle and the external parser for non-100% coverage rows.

    Full sequence IDs in the summary are matched to parser output by their
    trailing coordinate IDs, for example:
      ...:98990-99280 vs ...:113270-115397
      becomes
      98990-99280 vs 113270-115397
    """
    by_case: Dict[str, List[Dict[str, Any]]] = {}

    for row in rows:
#        if row.get("verdict") == "MISSING":
#            continue
        if coverage_is_complete(row.get("target_coverage")):
            continue

        case_label = str(row.get("_case_label", ""))
        by_case.setdefault(case_label, []).append(row)
        eprint(
            f"Needle candidate: case={case_label}, "
            f"coverage={row.get('target_coverage')}, "
            f"query_coord={coordinate_id(row.get('_qseqid'))}, "
            f"subject_coord={coordinate_id(row.get('target_id'))}"
        )

    parser_script = Path(args.needle_parser)

    for case_label, case_rows in by_case.items():
        group = groups.get(case_label)
        if group is None:
            eprint(f"WARNING: no case group found for Needle case {case_label}")
            continue

        needle_file = run_needle_refinement(
            case_label=case_label,
            target_fa=group.target_fa,
            region_fa=group.region_fa,
            outdir=outdir,
            needle_bin=args.needle_bin,
        )
        if needle_file is None:
            continue

        parsed_file = run_needle_parser(
            case_label=case_label,
            needle_file=needle_file,
            outdir=outdir,
            parser_script=parser_script,
        )
        if parsed_file is None:
            continue

        try:
            needle_index = read_parsed_needle(parsed_file)
        except (OSError, ValueError) as error:
            eprint(
                f"WARNING: cannot read parsed Needle output for "
                f"{case_label}: {error}"
            )
            continue

        region_sequences = read_fasta_dict(group.region_fa)

        for row in case_rows:
            key = (
                coordinate_id(row.get("_qseqid")),
                coordinate_id(row.get("target_id")),
            )
            needle_row = needle_index.get(key)

            if needle_row is None:
                eprint(
                    f"WARNING: no parsed Needle match for {case_label}: "
                    f"{key[0]} vs {key[1]}"
                )
                continue

            apply_parsed_needle_result(
                row,
                needle_row,
                region_sequences,
                args.min_pident_variant,
                args.min_len_ratio_variant,
            )
            eprint(
                f"Updated {case_label} from parsed Needle: "
                f"{key[0]} vs {key[1]}"
            )


def main() -> int:
    args = parse_args()
    check_blastn_available()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    summary_path = Path(args.summary_tsv)
    blast_summary_out = outdir / "blast_summary.tsv"

    with summary_path.open("r", newline="") as f_in:
        reader = csv.DictReader(f_in, delimiter="\t")
        if reader.fieldnames is None:
            eprint("ERROR: summary TSV has no header.")
            return 2

        required = {
            "sample", "ref", "region", "case_id", "diff_tag",
            "targeted_region_path", "target_genes_path",
            "ref_samp_original_bed_path", "sample_gene_coord",
        }
        missing = required - set(reader.fieldnames)
        if missing:
            eprint(f"ERROR: Missing columns in summary TSV: {', '.join(sorted(missing))}")
            eprint(f"Found columns: {', '.join(reader.fieldnames)}")
            return 2

        groups: Dict[str, CaseGroup] = {}
        for row_index, row in enumerate(reader, start=1):
            case_label, target_fa, region_fa, bed_path = row_case_key(row, row_index)
            event = EventRow(
                case_id=_cell(row, "case_id"),
                diff_tag=_cell(row, "diff_tag"),
                sample=_cell(row, "sample"),
                ref=_cell(row, "ref"),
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
                CaseGroup(case_label, Path(target_fa), Path(region_fa)),
            )
            group.bed_paths.append(Path(bed_path))
            group.events.append(event)

    summary_rows: List[Dict[str, Any]] = []
    n_ok = 0

    for case_label in sorted(groups):
        group = groups[case_label]
        needed = [group.target_fa, group.region_fa, *_unique_paths(group.bed_paths)]
        missing_paths = [path for path in needed if not path.exists()]
        if missing_paths:
            eprint(f"ERROR: case {case_label}: Missing file(s): " + ", ".join(map(str, missing_paths)))
            return 2

        raw_tsv = outdir / f"{case_label}.blast.tsv"
        log_path = outdir / f"{case_label}.blast.log"
        cmd = [
            "blastn", "-task", args.task,
            "-query", str(group.target_fa),
            "-subject", str(group.region_fa),
            "-outfmt", args.outfmt,
            "-out", str(raw_tsv),
        ]
        started = datetime.now().isoformat(timespec="seconds")
        rc, _, stderr = run_cmd(cmd)
        ended = datetime.now().isoformat(timespec="seconds")
        if rc != 0 or not raw_tsv.exists():
            log_path.write_text(
                f"start\t{started}\nend\t{ended}\ncmd\t{shlex.join(cmd)}\n"
                f"exit_code\t{rc}\nsummary_rows_in_group\t{len(group.events)}\n"
                + (f"\n[stderr]\n{stderr}" if stderr else "")
            )
            eprint(f"ERROR: blastn failed for case {case_label}. See log: {log_path}")
            continue

        bed_expected: BedCoordinates = {}
        for bed_path in _unique_paths(group.bed_paths):
            bed_expected.update(read_bed_coords(bed_path))
        blastn_result = parse_blast_raw(raw_tsv)
        region_sequences = read_fasta_dict(group.region_fa)
        case_class = case_class_from_events(group.events)

        for event in group.events:
            _, best_hit, sanity = best_hit_for_gene_event(
                event.gene_event, event.diff_tag, blastn_result, bed_expected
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
                min_pident_variant=args.min_pident_variant,
                min_len_ratio_variant=args.min_len_ratio_variant,
            )
            if not values:
                continue
            row = dict(zip(SUMMARY_HEADER, values))
            row["_case_label"] = case_label
            row["_qseqid"] = best_hit[QSEQID_I] if best_hit else ""
            summary_rows.append(row)
        n_ok += 1

    refine_with_parsed_needle(summary_rows, groups, outdir, args)

    # Only accepted identity calls belong in the final summary. DIVERGENT rows
    # are below --min_pident_variant; MISSING rows failed required metrics or
    # the minimum length-ratio check.
    final_rows = [
        row for row in summary_rows
        if row.get("verdict") in {"IDENTICAL", "VARIANT"}
    ]
    with blast_summary_out.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=SUMMARY_HEADER, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(final_rows)

    eprint(f"Done. Outputs: {outdir}")
    eprint(f"Unique cases: {len(groups)}. Successful blastn runs: {n_ok}.")
    needle_rows = sum(row.get("tool") == "needle" for row in final_rows)
    blastn_rows = sum(row.get("tool") == "blastn" for row in final_rows)
    eprint(
        f"Rows before verdict filter: {len(summary_rows)}; "
        f"accepted IDENTICAL/VARIANT rows: {len(final_rows)}."
    )
    eprint(f"Final tools: blastn={blastn_rows}, needle={needle_rows}.")
    eprint(f"Global summary: {blast_summary_out}")
    return 0 if n_ok == len(groups) else 1


if __name__ == "__main__":
    raise SystemExit(main())
