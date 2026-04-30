#!/usr/bin/env python3

from __future__ import annotations

import argparse
import csv
import shlex
import subprocess
import sys
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple


DEFAULT_TASK = "blastn-short"
DEFAULT_OUTFMT = (
    "6 qseqid sseqid pident length mismatch gapopen "
    "qstart qend sstart send evalue bitscore qlen slen"
)

CATS = ("REF", "SAMPLE")

SUMMARY_HEADER = [
    "sample",
    "ref",
    "region",
    "case_class",
    "diff_tag",
    "ref_confirm",
    "gene",
    "gene_event",
    "flanking_ref_genes",
    "flanking_sample_genes",
    "ref_region_len",
    "target_region_len",
    "target_gene_coord",   # <-- add this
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
    best_hit: Optional[List[str]]
    sanity: Dict[str, List[List[str]]]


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
    ap.add_argument("--outdir", default="blast_out", help="Output directory (default: blast_out).")
    ap.add_argument("--task", default=DEFAULT_TASK, help=f"blastn -task (default: {DEFAULT_TASK}).")
    ap.add_argument("--outfmt", default=DEFAULT_OUTFMT, help="blastn -outfmt.")
    ap.add_argument(
        "--min_pident_variant",
        type=float,
        default=90.0,
        help="Minimum percent identity to call VARIANT (default: 90.0)",
    )
    ap.add_argument(
        "--min_len_ratio_variant",
        type=float,
        default=0.90,
        help="Minimum target/ref length ratio to call VARIANT (default: 0.90)",
    )
    return ap.parse_args()


def eprint(*args, **kwargs) -> None:
    print(*args, file=sys.stderr, **kwargs)


def run_cmd(cmd: List[str]) -> Tuple[int, str, str]:
    proc = subprocess.run(cmd, text=True, capture_output=True)
    return proc.returncode, proc.stdout, proc.stderr


def check_blastn_available() -> None:
    rc, _, err = run_cmd(["blastn", "-version"])
    if rc != 0:
        raise RuntimeError(
            "blastn not found or not runnable. Install NCBI BLAST+ and ensure 'blastn' is on your PATH.\n"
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
    return prefix if prefix in CATS else "OTHER"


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


def read_bed_coords(bed_path: Path) -> Dict[Tuple[str, str], Tuple[int, int]]:
    """
    4-column BED:
      seqid start end gene

    Returns dict[(category, gene)] = (expected_start_blast, expected_end_blast)
    where BLAST coords are 1-based inclusive.
    """
    coords: Dict[Tuple[str, str], Tuple[int, int]] = {}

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
            if cat not in CATS:
                continue

            start0 = parse_optional_int(start_s)
            end0 = parse_optional_int(end_s)
            if start0 is None or end0 is None:
                continue

            coords[(cat, gene)] = (start0 + 1, end0)

    return coords


def parse_blast_raw(raw_tsv: Path) -> Dict[Tuple[str, str], List[List[str]]]:
    """rows[(qseqid, category)] = BLAST rows for REF and SAMPLE only."""
    rows: Dict[Tuple[str, str], List[List[str]]] = {}

    with raw_tsv.open("r") as fh:
        for raw in fh:
            line = raw.rstrip("\n")
            if not line.strip():
                continue

            parts = line.split("\t")
            if len(parts) < 14:
                continue

            qseqid = parts[0]
            cat = classify_sseqid(parts[1])
            if cat not in CATS:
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


def _best_row(rows: List[List[str]]) -> Optional[List[str]]:
    """Best = highest bitscore; tie-breaker = lowest evalue."""
    if not rows:
        return None

    def key(r: List[str]) -> Tuple[float, float]:
        bits = _to_float(r[BITS_I], default=-1.0)
        ev = _to_float(r[EVALUE_I], default=float("inf"))
        return (bits, -ev)

    return max(rows, key=key)


def _bucket_from_row(row: Optional[List[str]], fallback: Optional[str] = None) -> Optional[str]:
    if row and len(row) > 1 and row[1]:
        prefix = row[1].split("|", 1)[0]
        if prefix in {"REF", "SAMPLE"}:
            return prefix
    if fallback in {"REF", "SAMPLE"}:
        return fallback
    return None


def strand_from_row(row: Optional[List[str]]) -> str:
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
    row: Optional[List[str]],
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
    blastn_result: Dict[Tuple[str, str], List[List[str]]],
) -> Tuple[List[List[str]], List[List[str]]]:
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

    ref_hits: List[List[str]] = []
    sample_hits: List[List[str]] = []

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
    ref_hits: List[List[str]],
    sample_hits: List[List[str]],
    bed_expected: Dict[Tuple[str, str], Tuple[int, int]],
) -> Dict[str, List[List[str]]]:
    if op_tag == "delete":
        cats_to_check = ["REF"]
    elif op_tag == "insert":
        cats_to_check = ["SAMPLE"]
    else:
        cats_to_check = ["REF", "SAMPLE"]

    out: Dict[str, List[List[str]]] = {}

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
    ref_hits: List[List[str]],
    sample_hits: List[List[str]],
    sanity_matches: Dict[str, List[List[str]]],
    bed_expected: Dict[Tuple[str, str], Tuple[int, int]],
    tol_bp: int = 25,
) -> Tuple[bool, Optional[List[str]]]:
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
    bed_expected: Dict[Tuple[str, str], Tuple[int, int]],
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
    blastn_result: Dict[Tuple[str, str], List[List[str]]],
    bed_expected: Dict[Tuple[str, str], Tuple[int, int]],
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
    blastn_result: Dict[Tuple[str, str], List[List[str]]],
    bed_expected: Dict[Tuple[str, str], Tuple[int, int]],
) -> Tuple[bool, Optional[List[str]], Dict[str, List[List[str]]]]:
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


def resolve_final_gene(best_hit: Optional[List[str]], fallback: str = "") -> str:
    if not best_hit:
        return fallback
    try:
        return gene_from_qseqid(best_hit[QSEQID_I])
    except Exception:
        return fallback


def extract_sequence_from_coordinates(
    ref_coords: Dict[str, List[List[str]]],
    samp_coords: Optional[List[str]],
    ev_diff_tag: str,
    region_sequences: Dict[str, str],
    sstart_i: int = SSTART_I,
    send_i: int = SEND_I,
) -> Optional[
    Tuple[
        Optional[str], Optional[int], Optional[int], str, str,
        Optional[str], Optional[int], Optional[int], str, str
    ]
]:
    """
    Extract subject subsequences using BLAST coordinates.

    Original behavior preserved:
      - delete / replace>delete: REF sanity row is the anchor
      - insert / replace>insert: SAMPLE sanity row is the anchor
      - replace: ignored here
      - minus-strand slices are NOT reverse-complemented
    """
    if ev_diff_tag == "replace":
        return None

    is_delete = ev_diff_tag in {"delete", "replace>delete"}
    is_insert = ev_diff_tag in {"insert", "replace>insert"}

    if is_delete:
        anchor_row = (ref_coords.get("REF") or [None])[0]
        if anchor_row is None:
            return None

        ref_sseqid, ref_start, ref_end, ref_strand, ref_sequence = _slice_subject_sequence(
            anchor_row, region_sequences, sstart_i, send_i
        )

        if samp_coords is None:
            return (
                ref_sseqid,
                ref_start,
                ref_end,
                ref_strand,
                ref_sequence,
                None,
                None,
                None,
                "",
                "",
            )

        target_sseqid, target_start, target_end, target_strand, target_sequence = _slice_subject_sequence(
            samp_coords, region_sequences, sstart_i, send_i
        )

        return (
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
        )

    if is_insert:
        anchor_row = (ref_coords.get("SAMPLE") or [None])[0]
        if anchor_row is None:
            return None

        target_sseqid, target_start, target_end, target_strand, target_sequence = _slice_subject_sequence(
            anchor_row, region_sequences, sstart_i, send_i
        )

        if samp_coords is None:
            return (
                None,
                None,
                None,
                "",
                "",
                target_sseqid,
                target_start,
                target_end,
                target_strand,
                "",
            )

        ref_sseqid, ref_start, ref_end, ref_strand, ref_sequence = _slice_subject_sequence(
            samp_coords, region_sequences, sstart_i, send_i
        )

        return (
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
        )

    return None


def build_summary_row(
    sample: str,
    ref: str,
    region: str,
    case_class: str,
    ev: EventRow,
    ref_confirm: bool,
    best_hit: Optional[List[str]],
    sanity: Dict[str, List[List[str]]],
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

    ref_length = None if ref_start is None or ref_end is None else abs(ref_end - ref_start) + 1
    target_length = None if target_start is None or target_end is None else abs(target_end - target_start) + 1

    if best_hit is None:
        target_pident = ""
        target_evalue = ""
        target_bitscore = ""
    else:
        target_pident = best_hit[PID_I]
        target_evalue = best_hit[EVALUE_I]
        target_bitscore = best_hit[BITS_I]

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
        str(ref_confirm),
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
        verdict,
        ref_sequence,
        target_sequence,
    ]


def main() -> int:
    args = parse_args()
    check_blastn_available()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    summary_path = Path(args.summary_tsv)
    blast_summary_out = outdir / "blast_summary.tsv"

    with blast_summary_out.open("w", newline="") as f_sum:
        wsum = csv.writer(f_sum, delimiter="\t")
        wsum.writerow(SUMMARY_HEADER)

        with summary_path.open("r", newline="") as f_in:
            reader = csv.DictReader(f_in, delimiter="\t")
            if reader.fieldnames is None:
                eprint("ERROR: summary TSV has no header.")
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
                "sample_gene_coord",  # optional: add only if it must exist
            }

            missing = required - set(reader.fieldnames)
            if missing:
                eprint(f"ERROR: Missing columns in summary TSV: {', '.join(sorted(missing))}")
                eprint(f"Found columns: {', '.join(reader.fieldnames)}")
                return 2

            groups: Dict[str, CaseGroup] = {}

            row_count = 0
            for row in reader:
                row_count += 1
                case_label, tfa_s, rfa_s, bed_s = row_case_key(row, row_count)

                tfa = Path(tfa_s) if tfa_s else Path("")
                rfa = Path(rfa_s) if rfa_s else Path("")
                bedp = Path(bed_s) if bed_s else Path("")

                ev = EventRow(
                    case_id=(row.get("case_id") or "").strip(),
                    diff_tag=(row.get("diff_tag") or "").strip(),
                    sample=(row.get("sample") or "").strip(),
                    ref=(row.get("ref") or "").strip(),
                    region=(row.get("region") or "").strip(),
                    gene=(row.get("gene") or "").strip(),
                    gene_event=(row.get("gene_event") or "").strip(),
                    left_ref_gene=(row.get("left_ref_gene") or "").strip(),
                    right_ref_gene=(row.get("right_ref_gene") or "").strip(),
                    left_sample_gene=(row.get("left_sample_gene") or "").strip(),
                    right_sample_gene=(row.get("right_sample_gene") or "").strip(),
                    ref_region_len=(row.get("ref_region_len") or "").strip(),
                    target_region_len=(row.get("target_region_len") or "").strip(),
                    target_gene_coord=(row.get("sample_gene_coord") or "").strip(),  # <-- add this
                )

                if case_label not in groups:
                    groups[case_label] = CaseGroup(
                        case_label=case_label,
                        target_fa=tfa,
                        region_fa=rfa,
                        bed_paths=[bedp],
                        events=[ev],
                    )
                else:
                    groups[case_label].bed_paths.append(bedp)
                    groups[case_label].events.append(ev)

            n_groups = len(groups)
            n_ok = 0

            for case_label in sorted(groups):
                group = groups[case_label]
                case_class = case_class_from_events(group.events)

                needed = [group.target_fa, group.region_fa] + group.bed_paths
                missing_paths = [p for p in needed if not p.exists()]
                if missing_paths:
                    msg = "Missing file(s): " + ", ".join(str(p) for p in missing_paths)
                    eprint(f"ERROR: case {case_label}: {msg}")
                    return 2

                raw_tsv = outdir / f"{case_label}.blast.tsv"
                log_path = outdir / f"{case_label}.blast.log"

                cmd = [
                    "blastn",
                    "-task",
                    args.task,
                    "-query",
                    str(group.target_fa),
                    "-subject",
                    str(group.region_fa),
                    "-outfmt",
                    args.outfmt,
                    "-out",
                    str(raw_tsv),
                ]

                start = datetime.now().isoformat(timespec="seconds")
                rc, _, stderr = run_cmd(cmd)
                end = datetime.now().isoformat(timespec="seconds")

                if rc != 0 or not raw_tsv.exists():
                    with log_path.open("w") as flog:
                        flog.write(f"start\t{start}\n")
                        flog.write(f"end\t{end}\n")
                        flog.write("cmd\t" + shlex.join(cmd) + "\n")
                        flog.write(f"exit_code\t{rc}\n")
                        flog.write(f"summary_rows_in_group\t{len(group.events)}\n")
                        if stderr:
                            flog.write("\n[stderr]\n")
                            flog.write(stderr)
                    eprint(f"ERROR: blastn failed for case {case_label}. See log: {log_path}")
                    continue

                unique_beds: List[Path] = []
                seen_beds: Set[Path] = set()
                for bp in group.bed_paths:
                    if bp not in seen_beds:
                        unique_beds.append(bp)
                        seen_beds.add(bp)

                bed_expected: Dict[Tuple[str, str], Tuple[int, int]] = {}
                for bp in unique_beds:
                    bed_expected.update(read_bed_coords(bp))

                blastn_result = parse_blast_raw(raw_tsv)
                region_seqs = read_fasta_dict(group.region_fa)

                for ev in group.events:
                    ref_confirm, best_hit, sanity = best_hit_for_gene_event(
                        gene_event=ev.gene_event,
                        op_tag=ev.diff_tag,
                        blastn_result=blastn_result,
                        bed_expected=bed_expected,
                    )

                    row = build_summary_row(
                        sample=ev.sample or group.case_label,
                        ref=ev.ref,
                        region=ev.region,
                        case_class=case_class,
                        ev=ev,
                        ref_confirm=ref_confirm,
                        best_hit=best_hit,
                        sanity=sanity,
                        region_sequences=region_seqs,
                        min_pident_variant=args.min_pident_variant,
                        min_len_ratio_variant=args.min_len_ratio_variant,
                    )
                    if row:
                        wsum.writerow(row)

                n_ok += 1

    eprint(f"Done. Outputs: {outdir}")
    eprint(f"Unique cases (grouped): {n_groups}. Successful blastn runs: {n_ok}.")
    eprint(f"Global summary: {blast_summary_out}")
    return 0 if n_ok == n_groups else 1


if __name__ == "__main__":
    raise SystemExit(main())
