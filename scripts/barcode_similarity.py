#!/usr/bin/env python3

# Barcode similarity
# Ver 0.0.22
# Giang Le
# Susan Ott

from Bio import SeqIO
import argparse
from pathlib import Path
import difflib
import bisect
import pandas as pd
import re


def read_bed_records(bed_path: str):
    """Read BED records and sort them in genomic order."""
    records = []

    with open(bed_path, "r") as f:
        for line in f:
            if not line.strip() or line.startswith(("track", "#")):
                continue

            parts = line.strip().split()
            if len(parts) < 4:
                continue

            contig, start, end, name = parts[:4]

            records.append({
                "contig": contig,
                "start": int(start),
                "end": int(end),
                "name": name,
            })

    records.sort(
        key=lambda r: (
            r["contig"],
            r["start"],
            r["end"],
        )
    )

    return records


def load_fasta_dict(fasta_path: str):
    """Load FASTA sequences into a dictionary keyed by record ID."""
    return {
        rec.id: str(rec.seq)
        for rec in SeqIO.parse(fasta_path, "fasta")
    }


def get_seq_for_contig(fasta_dict: dict, contig: str):
    """
    Return sequence for a contig.

    If the FASTA contains only one sequence, allow that sequence
    to be used even when the BED contig name differs.
    """
    if contig in fasta_dict:
        return fasta_dict[contig]

    if len(fasta_dict) == 1:
        return next(iter(fasta_dict.values()))

    return None


def gene_family(name: str) -> str:
    """
    Convert annotation names to family-level names.

    Examples:
      TRGV1*01              -> TRGV1
      TRGV1-mamu*01         -> TRGV1
      TRGV10-Jais-like_3    -> TRGV10
      TRGC2*01_5-like       -> TRGC2
    """
    s = (name or "").strip()

    if not s:
        return ""

    s = re.sub(r"_\d+$", "", s)

    m = re.match(r"^(TR[A-Z]{1,3}\d+)", s)

    if m:
        return m.group(1)

    return s.split("*", 1)[0]


def fmt_coord(rec):
    """Format a BED-like record as contig:start-end."""
    return (
        f"{rec['contig']}:"
        f"{int(rec['start'])}-"
        f"{int(rec['end'])}"
    )


def build_alignment_dataframe(ref_records, sample_records):
    """
    Align ordered reference and sample annotations by gene family.

    SequenceMatcher operates on normalized family names.

    Important:
    A SequenceMatcher 'replace' opcode describes a block-level
    difference. It does not prove one-to-one correspondence between
    individual records inside the two blocks.

    Therefore replacement blocks are expanded as:

      reference records -> replace->delete
      sample records    -> replace->insert

    No positional gene-to-gene replacement is inferred.
    """
    ref_names = [
        r["name"]
        for r in ref_records
    ]

    sample_names = [
        r["name"]
        for r in sample_records
    ]

    ref_families = [
        gene_family(name)
        for name in ref_names
    ]

    sample_families = [
        gene_family(name)
        for name in sample_names
    ]

    sm = difflib.SequenceMatcher(
        a=ref_families,
        b=sample_families,
        autojunk=False,
    )

    rows = []

    def make_row(status, opcode, ri=None, sj=None):
        rr = (
            ref_records[ri]
            if ri is not None
            else None
        )

        sr = (
            sample_records[sj]
            if sj is not None
            else None
        )

        return {
            "status": status,
            "opcode": opcode,

            "ref_index": ri,
            "ref_name": (
                ref_names[ri]
                if ri is not None
                else None
            ),
            "ref_family": (
                ref_families[ri]
                if ri is not None
                else None
            ),
            "ref_coord": (
                fmt_coord(rr)
                if rr is not None
                else None
            ),
            "ref_contig": (
                rr["contig"]
                if rr is not None
                else None
            ),
            "ref_start": (
                rr["start"]
                if rr is not None
                else None
            ),
            "ref_end": (
                rr["end"]
                if rr is not None
                else None
            ),

            "sample_index": sj,
            "sample_name": (
                sample_names[sj]
                if sj is not None
                else None
            ),
            "sample_family": (
                sample_families[sj]
                if sj is not None
                else None
            ),
            "sample_coord": (
                fmt_coord(sr)
                if sr is not None
                else None
            ),
            "sample_contig": (
                sr["contig"]
                if sr is not None
                else None
            ),
            "sample_start": (
                sr["start"]
                if sr is not None
                else None
            ),
            "sample_end": (
                sr["end"]
                if sr is not None
                else None
            ),
        }

    for tag, i1, i2, j1, j2 in sm.get_opcodes():

        if tag == "equal":
            for k in range(i2 - i1):
                ri = i1 + k
                sj = j1 + k

                # Families are equal because SequenceMatcher returned
                # an "equal" block. Distinguish identical full names
                # from different annotations in the same family.
                status = (
                    "EXACT_MATCH"
                    if ref_names[ri] == sample_names[sj]
                    else "MATCH"
                )

                rows.append(
                    make_row(
                        status,
                        "equal",
                        ri,
                        sj,
                    )
                )

        elif tag == "delete":
            for ri in range(i1, i2):
                rows.append(
                    make_row(
                        "MISSING_IN_SAMPLE",
                        "delete",
                        ri,
                        None,
                    )
                )

        elif tag == "insert":
            for sj in range(j1, j2):
                rows.append(
                    make_row(
                        "MISSING_IN_REF",
                        "insert",
                        None,
                        sj,
                    )
                )

        elif tag == "replace":
            # Do not pair records positionally inside a replacement
            # block. SequenceMatcher only establishes that these
            # blocks differ.

            for ri in range(i1, i2):
                rows.append(
                    make_row(
                        "MISSING_IN_SAMPLE",
                        "replace->delete",
                        ri,
                        None,
                    )
                )

            for sj in range(j1, j2):
                rows.append(
                    make_row(
                        "MISSING_IN_REF",
                        "replace->insert",
                        None,
                        sj,
                    )
                )

    df = pd.DataFrame(rows)

    if df.empty:
        return df

    # Kept for compatibility with the existing bed_alignment.tsv.
    df["order_key"] = df["ref_index"].where(
        df["ref_index"].notna(),
        df["sample_index"],
    )

    cols = [
        "status",
        "opcode",

        "ref_index",
        "ref_name",
        "ref_family",
        "ref_coord",

        "sample_index",
        "sample_name",
        "sample_family",
        "sample_coord",

        "order_key",

        "ref_contig",
        "ref_start",
        "ref_end",

        "sample_contig",
        "sample_start",
        "sample_end",
    ]

    return df[cols]


def find_diff_contexts(df_align: pd.DataFrame):
    """
    Find contiguous blocks of differences and their closest
    matching anchors.

    Terminal blocks are allowed:
      - left anchor only
      - right anchor only
      - no anchors if the entire locus differs
    """
    if df_align.empty:
        return []

    df = df_align.reset_index(drop=True)

    anchor_mask = (
        (df["opcode"] == "equal")
        & df["status"].isin(["MATCH", "EXACT_MATCH"])
        & df["ref_index"].notna()
        & df["sample_index"].notna()
    )

    diff_mask = ~anchor_mask

    anchor_pos = df.index[
        anchor_mask
    ].to_list()

    diff_pos = df.index[
        diff_mask
    ].to_list()

    if not diff_pos:
        return []

    def anchor_at(pos):
        row = df.loc[pos]

        return {
            "ref_rec": {
                "name": row["ref_name"],
                "contig": row["ref_contig"],
                "start": int(row["ref_start"]),
                "end": int(row["ref_end"]),
            },

            "sample_rec": {
                "name": row["sample_name"],
                "contig": row["sample_contig"],
                "start": int(row["sample_start"]),
                "end": int(row["sample_end"]),
            },
        }

    contexts = []

    start = prev = diff_pos[0]

    for pos in diff_pos[1:] + [None]:

        if pos is None or pos != prev + 1:
            block_start = start
            block_end = prev

            block = df.loc[
                block_start:block_end
            ]

            events = []

            for _, row in block.iterrows():
                events.append({
                    "opcode": (
                        str(row["opcode"])
                        if pd.notna(row["opcode"])
                        else ""
                    ),

                    "status": (
                        str(row["status"])
                        if pd.notna(row["status"])
                        else ""
                    ),

                    "ref_index": (
                        int(row["ref_index"])
                        if pd.notna(row["ref_index"])
                        else None
                    ),

                    "ref_name": (
                        row["ref_name"]
                        if pd.notna(row["ref_name"])
                        else ""
                    ),

                    "ref_coord": (
                        row["ref_coord"]
                        if pd.notna(row["ref_coord"])
                        else ""
                    ),

                    "sample_index": (
                        int(row["sample_index"])
                        if pd.notna(row["sample_index"])
                        else None
                    ),

                    "sample_name": (
                        row["sample_name"]
                        if pd.notna(row["sample_name"])
                        else ""
                    ),

                    "sample_coord": (
                        row["sample_coord"]
                        if pd.notna(row["sample_coord"])
                        else ""
                    ),
                })

            ref_indices = [
                event["ref_index"]
                for event in events
                if event["ref_index"] is not None
            ]

            sample_indices = [
                event["sample_index"]
                for event in events
                if event["sample_index"] is not None
            ]

            if anchor_pos:
                left_i = (
                    bisect.bisect_left(
                        anchor_pos,
                        block_start,
                    )
                    - 1
                )

                right_i = bisect.bisect_right(
                    anchor_pos,
                    block_end,
                )

                left = (
                    anchor_at(anchor_pos[left_i])
                    if left_i >= 0
                    else None
                )

                right = (
                    anchor_at(anchor_pos[right_i])
                    if right_i < len(anchor_pos)
                    else None
                )

            else:
                left = None
                right = None

            contexts.append({
                "ref_indices": ref_indices,
                "sample_indices": sample_indices,
                "events": events,
                "left": left,
                "right": right,
            })

            if pos is None:
                break

            start = pos

        prev = pos

    return contexts


def infer_contig(ctx, bed_records, side):
    """Infer the contig associated with a difference context."""
    left = ctx.get("left")

    if left is not None:
        return left[f"{side}_rec"]["contig"]

    right = ctx.get("right")

    if right is not None:
        return right[f"{side}_rec"]["contig"]

    for idx in ctx.get(
        f"{side}_indices",
        [],
    ):
        return bed_records[int(idx)]["contig"]

    return None


def make_boundary_rec(contig, fasta_dict, which):
    """Create an artificial contig start/end anchor."""
    seq = get_seq_for_contig(
        fasta_dict,
        contig,
    )

    if seq is None or not seq:
        return None

    if which == "start":
        return {
            "name": "contig_start",
            "contig": contig,
            "start": 0,
            "end": 1,
        }

    if which == "end":
        return {
            "name": "contig_end",
            "contig": contig,
            "start": len(seq) - 1,
            "end": len(seq),
        }

    raise ValueError(
        "which must be 'start' or 'end'"
    )


def fill_terminal_boundaries(
    ctx,
    ref_bed_records,
    sample_bed_records,
    ref_fasta_dict,
    sample_fasta_dict,
):
    """
    Add artificial contig boundaries when a difference block
    occurs at the beginning or end of a locus.
    """
    ctx = dict(ctx)

    if ctx.get("left") is None:
        ref_contig = infer_contig(
            ctx,
            ref_bed_records,
            "ref",
        )

        sample_contig = infer_contig(
            ctx,
            sample_bed_records,
            "sample",
        )

        ref_rec = make_boundary_rec(
            ref_contig,
            ref_fasta_dict,
            "start",
        )

        sample_rec = make_boundary_rec(
            sample_contig,
            sample_fasta_dict,
            "start",
        )

        if (
            ref_rec is not None
            and sample_rec is not None
        ):
            ctx["left"] = {
                "ref_rec": ref_rec,
                "sample_rec": sample_rec,
            }

    if ctx.get("right") is None:
        ref_contig = infer_contig(
            ctx,
            ref_bed_records,
            "ref",
        )

        sample_contig = infer_contig(
            ctx,
            sample_bed_records,
            "sample",
        )

        ref_rec = make_boundary_rec(
            ref_contig,
            ref_fasta_dict,
            "end",
        )

        sample_rec = make_boundary_rec(
            sample_contig,
            sample_fasta_dict,
            "end",
        )

        if (
            ref_rec is not None
            and sample_rec is not None
        ):
            ctx["right"] = {
                "ref_rec": ref_rec,
                "sample_rec": sample_rec,
            }

    return ctx


def region_from_context(ctx, bed_records, side):
    """
    Build a genomic region from:

      left anchor
      + difference records
      + right anchor
    """
    records = []

    left = ctx.get("left")
    right = ctx.get("right")

    if left is not None:
        records.append(
            left[f"{side}_rec"]
        )

    for idx in ctx.get(
        f"{side}_indices",
        [],
    ):
        records.append(
            bed_records[int(idx)]
        )

    if right is not None:
        records.append(
            right[f"{side}_rec"]
        )

    if not records:
        return None

    contigs = {
        record["contig"]
        for record in records
    }

    # A single extracted region cannot span multiple contigs.
    if len(contigs) != 1:
        return None

    contig = records[0]["contig"]

    start = min(
        int(record["start"])
        for record in records
    )

    end = max(
        int(record["end"])
        for record in records
    )

    if end <= start:
        return None

    return contig, start, end


def write_two_record_fasta(
    out_path,
    ref_fasta_dict,
    sample_fasta_dict,
    ref_region,
    sample_region,
    case_label,
):
    """Write reference and sample case regions to one FASTA."""
    ref_contig, ref_start, ref_end = ref_region
    sample_contig, sample_start, sample_end = sample_region

    ref_source = get_seq_for_contig(
        ref_fasta_dict,
        ref_contig,
    )

    sample_source = get_seq_for_contig(
        sample_fasta_dict,
        sample_contig,
    )

    if ref_source is None:
        raise KeyError(
            f"Reference contig not found: {ref_contig}"
        )

    if sample_source is None:
        raise KeyError(
            f"Sample contig not found: {sample_contig}"
        )

    ref_seq = ref_source[
        ref_start:ref_end
    ]

    sample_seq = sample_source[
        sample_start:sample_end
    ]

    with open(out_path, "w") as out:
        out.write(
            f">REF|{case_label}|"
            f"{ref_contig}:{ref_start}-{ref_end}\n"
        )

        for i in range(0, len(ref_seq), 60):
            out.write(
                ref_seq[i:i + 60] + "\n"
            )

        out.write(
            f">SAMPLE|{case_label}|"
            f"{sample_contig}:{sample_start}-{sample_end}\n"
        )

        for i in range(0, len(sample_seq), 60):
            out.write(
                sample_seq[i:i + 60] + "\n"
            )


def sanitize_opcode(opcode):
    """Convert an opcode into a FASTA-header-safe label."""
    return (
        str(opcode)
        .replace("->", "_")
        .replace(">", "_")
        .replace(" ", "")
    )


def write_records_to_fasta(
    records,
    fasta_dict,
    out_handle,
    prefix,
):
    """Write BED-record sequences to an open FASTA handle."""
    written = 0

    for record in records:
        seq_source = get_seq_for_contig(
            fasta_dict,
            record["contig"],
        )

        if seq_source is None:
            continue

        seq = seq_source[
            int(record["start"]):
            int(record["end"])
        ]

        if not seq:
            continue

        opcode = sanitize_opcode(
            record.get("opcode", "")
        )

        if opcode:
            header = (
                f">{prefix}{opcode}|"
                f"{record['name']}|"
                f"{fmt_coord(record)}"
            )
        else:
            header = (
                f">{prefix}"
                f"{record['name']}|"
                f"{fmt_coord(record)}"
            )

        out_handle.write(
            header + "\n"
        )

        for i in range(0, len(seq), 60):
            out_handle.write(
                seq[i:i + 60] + "\n"
            )

        written += 1

    return written


def write_diff_genes_fasta(
    ctx,
    ref_bed_records,
    sample_bed_records,
    ref_fasta_dict,
    sample_fasta_dict,
    out_path,
):
    """Write all annotations participating in a difference context."""
    ref_opcodes = {}
    sample_opcodes = {}

    for event in ctx.get("events", []):
        if event["ref_index"] is not None:
            ref_opcodes[
                int(event["ref_index"])
            ] = event["opcode"]

        if event["sample_index"] is not None:
            sample_opcodes[
                int(event["sample_index"])
            ] = event["opcode"]

    ref_records = []

    for idx in ctx.get(
        "ref_indices",
        [],
    ):
        record = dict(
            ref_bed_records[int(idx)]
        )

        record["opcode"] = ref_opcodes.get(
            int(idx),
            "",
        )

        ref_records.append(record)

    sample_records = []

    for idx in ctx.get(
        "sample_indices",
        [],
    ):
        record = dict(
            sample_bed_records[int(idx)]
        )

        record["opcode"] = sample_opcodes.get(
            int(idx),
            "",
        )

        sample_records.append(record)

    if not ref_records and not sample_records:
        return 0

    with open(out_path, "w") as out:
        total = write_records_to_fasta(
            ref_records,
            ref_fasta_dict,
            out,
            "REF_DIFF|",
        )

        total += write_records_to_fasta(
            sample_records,
            sample_fasta_dict,
            out,
            "SAMPLE_DIFF|",
        )

    if total == 0:
        Path(out_path).unlink(
            missing_ok=True
        )

    return total


def overlap(a_start, a_end, b_start, b_end):
    """Return True when two half-open genomic intervals overlap."""
    return (
        a_start < b_end
        and b_start < a_end
    )


def write_rebased_bed(
    bed_records,
    region_contig,
    region_start,
    region_end,
    out_handle,
    new_contig,
):
    """
    Write records overlapping an extracted region and rebase
    coordinates so region_start becomes coordinate zero.
    """
    written = 0

    for record in bed_records:
        if record["contig"] != region_contig:
            continue

        if not overlap(
            record["start"],
            record["end"],
            region_start,
            region_end,
        ):
            continue

        clipped_start = max(
            record["start"],
            region_start,
        )

        clipped_end = min(
            record["end"],
            region_end,
        )

        new_start = (
            clipped_start
            - region_start
        )

        new_end = (
            clipped_end
            - region_start
        )

        out_handle.write(
            f"{new_contig}\t"
            f"{new_start}\t"
            f"{new_end}\t"
            f"{record['name']}\n"
        )

        written += 1

    return written


def summary_opcode(opcode):
    """
    Convert internal replacement notation for summary output.

    replace->delete -> replace>delete
    replace->insert -> replace>insert
    """
    return str(opcode).replace(
        "->",
        ">",
    )


def flank_name(anchor, side):
    if anchor is None:
        return ""

    return anchor[
        f"{side}_rec"
    ]["name"]


def flank_coord(anchor, side):
    if anchor is None:
        return ""

    return fmt_coord(
        anchor[
            f"{side}_rec"
        ]
    )


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Compare ordered reference/sample BED records "
            "and extract difference cases."
        )
    )

    parser.add_argument(
        "--ref-fasta",
        required=True,
    )

    parser.add_argument(
        "--ref-bed",
        required=True,
    )

    parser.add_argument(
        "--sample-fasta",
        required=True,
    )

    parser.add_argument(
        "--sample-bed",
        required=True,
    )

    parser.add_argument(
        "--out-dir",
        required=True,
    )

    parser.add_argument(
        "--ref",
        required=True,
    )

    parser.add_argument(
        "--region",
        required=True,
    )

    parser.add_argument(
        "--extract",
        action="store_true",
    )

    args = parser.parse_args()

    for path in (
        args.ref_fasta,
        args.ref_bed,
        args.sample_fasta,
        args.sample_bed,
    ):
        if not Path(path).exists():
            raise FileNotFoundError(
                f"File not found: {path}"
            )

    out_dir = Path(args.out_dir)

    out_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    ref_bed_records = read_bed_records(
        args.ref_bed
    )

    sample_bed_records = read_bed_records(
        args.sample_bed
    )

    if not sample_bed_records:
        raise ValueError(
            "Sample BED file contains no usable records."
        )

    # Example:
    #
    # R16065hap2_hybridPN_denovo_hap2__AMPH__...
    #
    # becomes:
    #
    # R16065hap2_hybridPN_denovo_hap2
    sample_name = (
        sample_bed_records[0]["contig"]
        .split("__", 1)[0]
    )

    if not sample_name:
        raise ValueError(
            "Could not derive a sample name "
            "from the first sample BED contig."
        )

    # ---------------------------------------------------------
    # Build BED alignment
    # ---------------------------------------------------------

    df_align = build_alignment_dataframe(
        ref_bed_records,
        sample_bed_records,
    )

    alignment_path = (
        out_dir
        / "bed_alignment.tsv"
    )

    df_align.to_csv(
        alignment_path,
        sep="\t",
        index=False,
    )

    contexts = find_diff_contexts(
        df_align
    )

    print(
        f"Wrote alignment: {alignment_path}"
    )

    print(
        f"Detected {len(contexts)} diff contexts"
    )

    if not args.extract:
        return

    # ---------------------------------------------------------
    # Load sequence data
    # ---------------------------------------------------------

    ref_fasta_dict = load_fasta_dict(
        args.ref_fasta
    )

    sample_fasta_dict = load_fasta_dict(
        args.sample_fasta
    )

    cases_dir = (
        out_dir
        / "cases"
    )

    cases_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    summary_path = (
        out_dir
        / "cases_summary.tsv"
    )

    summary_columns = [
        "sample",
        "ref",
        "region",
        "case_id",
        "diff_tag",
        "gene_event",

        "ref_gene_coord",
        "ref_region",
        "left_ref_gene",
        "left_ref_gene_coord",
        "right_ref_gene",
        "right_ref_gene_coord",

        "sample_gene_coord",
        "sample_region",
        "left_sample_gene",
        "left_sample_gene_coord",
        "right_sample_gene",
        "right_sample_gene_coord",

        "ref_region_len",
        "target_region_len",
        "target_vs_ref_pct",

        "targeted_region_path",
        "target_genes_path",
        "ref_samp_original_bed_path",

        "fasta_path",
        "bed_path",
    ]

    written_cases = 0
    written_rows = 0
    skipped_cases = 0

    with open(summary_path, "w") as summ:
        summ.write(
            "\t".join(summary_columns)
            + "\n"
        )

        for case_id, ctx in enumerate(
            contexts,
            start=1,
        ):
            ctx = fill_terminal_boundaries(
                ctx,
                ref_bed_records,
                sample_bed_records,
                ref_fasta_dict,
                sample_fasta_dict,
            )

            left = ctx.get("left")
            right = ctx.get("right")

            ref_region = region_from_context(
                ctx,
                ref_bed_records,
                "ref",
            )

            sample_region = region_from_context(
                ctx,
                sample_bed_records,
                "sample",
            )

            if (
                ref_region is None
                or sample_region is None
            ):
                skipped_cases += 1
                continue

            (
                ref_contig,
                ref_start,
                ref_end,
            ) = ref_region

            (
                sample_contig,
                sample_start,
                sample_end,
            ) = sample_region

            ref_len = (
                ref_end
                - ref_start
            )

            sample_len = (
                sample_end
                - sample_start
            )

            target_vs_ref_pct = (
                sample_len
                / ref_len
                * 100.0
            )

            case_label = (
                f"{sample_name}_"
                f"case{case_id:04d}"
            )

            # -------------------------------------------------
            # Region FASTA
            # -------------------------------------------------

            region_fasta = (
                cases_dir
                / f"{case_label}_regions.fa"
            )

            write_two_record_fasta(
                region_fasta,
                ref_fasta_dict,
                sample_fasta_dict,
                ref_region,
                sample_region,
                case_label,
            )

            ref_fasta_id = (
                f"REF|{case_label}|"
                f"{ref_contig}:"
                f"{ref_start}-"
                f"{ref_end}"
            )

            sample_fasta_id = (
                f"SAMPLE|{case_label}|"
                f"{sample_contig}:"
                f"{sample_start}-"
                f"{sample_end}"
            )

            # -------------------------------------------------
            # Combined rebased BED
            # -------------------------------------------------

            combined_bed = (
                cases_dir
                / (
                    f"{case_label}_"
                    f"ref_samp_original.bed"
                )
            )

            with open(
                combined_bed,
                "w",
            ) as out_bed:

                n_ref = write_rebased_bed(
                    ref_bed_records,
                    ref_contig,
                    ref_start,
                    ref_end,
                    out_bed,
                    ref_fasta_id,
                )

                n_sample = write_rebased_bed(
                    sample_bed_records,
                    sample_contig,
                    sample_start,
                    sample_end,
                    out_bed,
                    sample_fasta_id,
                )

            if n_ref + n_sample == 0:
                combined_bed.unlink(
                    missing_ok=True
                )

                combined_bed_path = ""

            else:
                combined_bed_path = str(
                    combined_bed
                )

            # -------------------------------------------------
            # Difference gene FASTA
            # -------------------------------------------------

            diff_genes_fasta = (
                cases_dir
                / f"{case_label}_target_genes.fa"
            )

            n_diff = write_diff_genes_fasta(
                ctx,
                ref_bed_records,
                sample_bed_records,
                ref_fasta_dict,
                sample_fasta_dict,
                diff_genes_fasta,
            )

            target_genes_path = (
                str(diff_genes_fasta)
                if n_diff > 0
                else ""
            )

            # -------------------------------------------------
            # Summary rows
            # -------------------------------------------------

            rows_this_case = 0

            for event in ctx.get(
                "events",
                [],
            ):
                # Contexts should already contain only differences,
                # but retain this guard for safety.
                if (
                    event["opcode"] == "equal"
                    and event["status"]
                    in {"MATCH", "EXACT_MATCH"}
                ):
                    continue

                # Replacement records are deliberately unpaired.
                # Therefore exactly one side normally contains a
                # gene name.
                gene_event = (
                    event["ref_name"]
                    or event["sample_name"]
                )

                summ.write(
                    "\t".join([
                        sample_name,
                        args.ref,
                        args.region,
                        str(case_id),

                        summary_opcode(
                            event["opcode"]
                        ),

                        gene_event,

                        event["ref_coord"],

                        (
                            f"{ref_contig}:"
                            f"{ref_start}-"
                            f"{ref_end}"
                        ),

                        flank_name(
                            left,
                            "ref",
                        ),

                        flank_coord(
                            left,
                            "ref",
                        ),

                        flank_name(
                            right,
                            "ref",
                        ),

                        flank_coord(
                            right,
                            "ref",
                        ),

                        event["sample_coord"],

                        (
                            f"{sample_contig}:"
                            f"{sample_start}-"
                            f"{sample_end}"
                        ),

                        flank_name(
                            left,
                            "sample",
                        ),

                        flank_coord(
                            left,
                            "sample",
                        ),

                        flank_name(
                            right,
                            "sample",
                        ),

                        flank_coord(
                            right,
                            "sample",
                        ),

                        str(ref_len),
                        str(sample_len),

                        f"{target_vs_ref_pct:.2f}",

                        str(region_fasta),
                        target_genes_path,
                        combined_bed_path,

                        args.sample_fasta,
                        args.sample_bed,
                    ])
                    + "\n"
                )

                written_rows += 1
                rows_this_case += 1

            if rows_this_case:
                written_cases += 1

    print(
        f"Wrote {written_cases} cases into: "
        f"{cases_dir}"
    )

    print(
        f"Expanded events into "
        f"{written_rows} rows"
    )

    print(
        f"Skipped {skipped_cases} cases"
    )

    print(
        f"Wrote summary TSV: "
        f"{summary_path}"
    )


if __name__ == "__main__":
    main()