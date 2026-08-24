# Barcode similarity
# Ver 0.0.20
# Giang Le
# Susan Ott

#!/usr/bin/env python3

from Bio import SeqIO
import argparse
from pathlib import Path
import difflib
import bisect
import pandas as pd
import re


def read_bed_records(bed_path: str):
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

    # Sort coordinates - to retreive the correct order.
    records.sort(key=lambda r: (r["contig"], r["start"], r["end"]))

    return records


def load_fasta_dict(fasta_path: str):
    return {rec.id: str(rec.seq) for rec in SeqIO.parse(fasta_path, "fasta")}


def get_seq_for_contig(fasta_dict: dict, contig: str):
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
    return f"{rec['contig']}:{int(rec['start'])}-{int(rec['end'])}"


def build_alignment_dataframe(ref_records, sample_records):
    ref_names = [r["name"] for r in ref_records]
    sample_names = [r["name"] for r in sample_records]

    ref_families = [gene_family(n) for n in ref_names]
    sample_families = [gene_family(n) for n in sample_names]

    sm = difflib.SequenceMatcher(
        a=ref_families,
        b=sample_families,
        autojunk=False,
    )

    rows = []

    def make_row(status, opcode, ri=None, sj=None):
        rr = ref_records[ri] if ri is not None else None
        sr = sample_records[sj] if sj is not None else None

        return {
            "status": status,
            "opcode": opcode,

            "ref_index": ri,
            "ref_name": ref_names[ri] if ri is not None else None,
            "ref_family": ref_families[ri] if ri is not None else None,
            "ref_coord": fmt_coord(rr) if rr else None,
            "ref_contig": rr["contig"] if rr else None,
            "ref_start": rr["start"] if rr else None,
            "ref_end": rr["end"] if rr else None,

            "sample_index": sj,
            "sample_name": sample_names[sj] if sj is not None else None,
            "sample_family": sample_families[sj] if sj is not None else None,
            "sample_coord": fmt_coord(sr) if sr else None,
            "sample_contig": sr["contig"] if sr else None,
            "sample_start": sr["start"] if sr else None,
            "sample_end": sr["end"] if sr else None,
        }

    def pair_status(ri, sj, default):
        if ref_names[ri] == sample_names[sj]:
            return "EXACT_MATCH"

        if ref_families[ri] == sample_families[sj]:
            return "MATCH"

        return default

    for tag, i1, i2, j1, j2 in sm.get_opcodes():
        if tag == "equal":
            for k in range(i2 - i1):
                ri = i1 + k
                sj = j1 + k
                rows.append(make_row(pair_status(ri, sj, "MATCH"), "equal", ri, sj))

        elif tag == "delete":
            for ri in range(i1, i2):
                rows.append(make_row("MISSING_IN_SAMPLE", "delete", ri, None))

        elif tag == "insert":
            for sj in range(j1, j2):
                rows.append(make_row("MISSING_IN_REF", "insert", None, sj))

        elif tag == "replace":
            n = min(i2 - i1, j2 - j1)

            for k in range(n):
                ri = i1 + k
                sj = j1 + k
                # Only pair a ref/sample element as a genuine "replace" when they are related -> same name or gene family.
                # Two elements simply landing at the same position inside a replace block are not necessarily related.
                status = pair_status(ri, sj, None)
                if status is not None:
                    rows.append(make_row(status, "replace", ri, sj))
                else:
                    rows.append(make_row("MISSING_IN_SAMPLE", "replace->delete", ri, None))
                    rows.append(make_row("MISSING_IN_REF", "replace->insert", None, sj))

            for ri in range(i1 + n, i2):
                rows.append(make_row("MISSING_IN_SAMPLE", "replace->delete", ri, None))

            for sj in range(j1 + n, j2):
                rows.append(make_row("MISSING_IN_REF", "replace->insert", None, sj))

    df = pd.DataFrame(rows)

    if df.empty:
        return df

    df["order_key"] = df["ref_index"].where(
        df["ref_index"].notna(),
        df["sample_index"],
    )

    cols = [
        "status", "opcode",
        "ref_index", "ref_name", "ref_family", "ref_coord",
        "sample_index", "sample_name", "sample_family", "sample_coord",
        "order_key",
        "ref_contig", "ref_start", "ref_end",
        "sample_contig", "sample_start", "sample_end",
    ]

    return df[cols]


def find_diff_contexts(df_align: pd.DataFrame):
    """
    Find blocks of difference rows and the closest matching anchors.

    Terminal blocks are allowed:
      - left anchor only
      - right anchor only
      - no anchor, if the whole locus differs
    """
    if df_align.empty:
        return []

    df = df_align.reset_index(drop=True)

    anchor_mask = (
        (df["opcode"] == "equal") &
        (df["status"].isin(["MATCH", "EXACT_MATCH"])) &
        df["ref_index"].notna() &
        df["sample_index"].notna()
    )

    diff_mask = ~(
        (df["opcode"] == "equal") &
        (df["status"].isin(["MATCH", "EXACT_MATCH"]))
    )

    anchor_pos = df.index[anchor_mask].to_list()
    diff_pos = df.index[diff_mask].to_list()

    if not diff_pos:
        return []

    def anchor_at(pos):
        r = df.loc[pos]
        return {
            "ref_rec": {
                "name": r["ref_name"],
                "contig": r["ref_contig"],
                "start": int(r["ref_start"]),
                "end": int(r["ref_end"]),
            },
            "sample_rec": {
                "name": r["sample_name"],
                "contig": r["sample_contig"],
                "start": int(r["sample_start"]),
                "end": int(r["sample_end"]),
            },
        }

    contexts = []

    start = prev = diff_pos[0]

    for p in diff_pos[1:] + [None]:
        if p is None or p != prev + 1:
            block_start = start
            block_end = prev
            block = df.loc[block_start:block_end]

            events = []
            for _, r in block.iterrows():
                events.append({
                    "opcode": str(r["opcode"]) if pd.notna(r["opcode"]) else "",
                    "status": str(r["status"]) if pd.notna(r["status"]) else "",

                    "ref_index": int(r["ref_index"]) if pd.notna(r["ref_index"]) else None,
                    "ref_name": r["ref_name"] if pd.notna(r["ref_name"]) else "",
                    "ref_coord": r["ref_coord"] if pd.notna(r["ref_coord"]) else "",

                    "sample_index": int(r["sample_index"]) if pd.notna(r["sample_index"]) else None,
                    "sample_name": r["sample_name"] if pd.notna(r["sample_name"]) else "",
                    "sample_coord": r["sample_coord"] if pd.notna(r["sample_coord"]) else "",
                })

            ref_indices = [
                ev["ref_index"]
                for ev in events
                if ev["ref_index"] is not None
            ]

            sample_indices = [
                ev["sample_index"]
                for ev in events
                if ev["sample_index"] is not None
            ]

            if anchor_pos:
                li = bisect.bisect_left(anchor_pos, block_start) - 1
                ri = bisect.bisect_right(anchor_pos, block_end)

                left = anchor_at(anchor_pos[li]) if li >= 0 else None
                right = anchor_at(anchor_pos[ri]) if ri < len(anchor_pos) else None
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

            if p is None:
                break

            start = p

        prev = p

    return contexts


def infer_contig(ctx, bed_records, side):
    left = ctx.get("left")
    right = ctx.get("right")

    if left is not None:
        return left[f"{side}_rec"]["contig"]

    if right is not None:
        return right[f"{side}_rec"]["contig"]

    for idx in ctx.get(f"{side}_indices", []):
        return bed_records[int(idx)]["contig"]

    return None


def make_boundary_rec(contig, fasta_dict, which):
    seq = get_seq_for_contig(fasta_dict, contig)
    if seq is None or len(seq) == 0:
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

    raise ValueError("which must be 'start' or 'end'")


def fill_terminal_boundaries(
    ctx,
    ref_bed_records,
    sample_bed_records,
    ref_fasta_dict,
    sample_fasta_dict,
):
    """
    Add artificial contig boundary anchors to terminal cases.

    Missing left anchor:
      contig_start, contig:0-1

    Missing right anchor:
      contig_end, contig:length-1-length
    """
    ctx = dict(ctx)

    if ctx.get("left") is None:
        ref_contig = infer_contig(ctx, ref_bed_records, "ref")
        sample_contig = infer_contig(ctx, sample_bed_records, "sample")

        ref_rec = make_boundary_rec(ref_contig, ref_fasta_dict, "start")
        sample_rec = make_boundary_rec(sample_contig, sample_fasta_dict, "start")

        if ref_rec is not None and sample_rec is not None:
            ctx["left"] = {
                "ref_rec": ref_rec,
                "sample_rec": sample_rec,
            }

    if ctx.get("right") is None:
        ref_contig = infer_contig(ctx, ref_bed_records, "ref")
        sample_contig = infer_contig(ctx, sample_bed_records, "sample")

        ref_rec = make_boundary_rec(ref_contig, ref_fasta_dict, "end")
        sample_rec = make_boundary_rec(sample_contig, sample_fasta_dict, "end")

        if ref_rec is not None and sample_rec is not None:
            ctx["right"] = {
                "ref_rec": ref_rec,
                "sample_rec": sample_rec,
            }

    return ctx


def region_from_context(ctx, bed_records, side):
    """
    Build region from:
      left boundary/anchor + diff records + right boundary/anchor
    """
    recs = []

    left = ctx.get("left")
    right = ctx.get("right")

    if left is not None:
        recs.append(left[f"{side}_rec"])

    for idx in ctx.get(f"{side}_indices", []):
        recs.append(bed_records[int(idx)])

    if right is not None:
        recs.append(right[f"{side}_rec"])

    if not recs:
        return None

    contigs = {r["contig"] for r in recs}
    if len(contigs) != 1:
        return None

    contig = recs[0]["contig"]
    start = min(int(r["start"]) for r in recs)
    end = max(int(r["end"]) for r in recs)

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
    ref_contig, ref_start, ref_end = ref_region
    sam_contig, sam_start, sam_end = sample_region

    ref_seq_source = get_seq_for_contig(ref_fasta_dict, ref_contig)
    sam_seq_source = get_seq_for_contig(sample_fasta_dict, sam_contig)

    if ref_seq_source is None:
        raise KeyError(f"Reference contig not found: {ref_contig}")

    if sam_seq_source is None:
        raise KeyError(f"Sample contig not found: {sam_contig}")

    ref_seq = ref_seq_source[ref_start:ref_end]
    sam_seq = sam_seq_source[sam_start:sam_end]

    with open(out_path, "w") as out:
        out.write(f">REF|{case_label}|{ref_contig}:{ref_start}-{ref_end}\n")
        for i in range(0, len(ref_seq), 60):
            out.write(ref_seq[i:i + 60] + "\n")

        out.write(f">SAMPLE|{case_label}|{sam_contig}:{sam_start}-{sam_end}\n")
        for i in range(0, len(sam_seq), 60):
            out.write(sam_seq[i:i + 60] + "\n")


def sanitize_opcode(opcode):
    mapping = {
        "insert": "insert",
        "delete": "delete",
        "replace": "replace",
        "replace->insert": "replace_insert",
        "replace->delete": "replace_delete",
        "replace>insert": "replace_insert",
        "replace>delete": "replace_delete",
    }

    if opcode in mapping:
        return mapping[opcode]

    return str(opcode).replace("->", "_").replace(">", "_").replace(" ", "")


def write_records_to_fasta(records, fasta_dict, out_handle, prefix):
    n = 0

    for r in records:
        seq_source = get_seq_for_contig(fasta_dict, r["contig"])
        if seq_source is None:
            continue

        seq = seq_source[int(r["start"]):int(r["end"])]
        if not seq:
            continue

        op = sanitize_opcode(r.get("opcode", ""))

        if op:
            header = f">{prefix}{op}|{r['name']}|{fmt_coord(r)}"
        else:
            header = f">{prefix}{r['name']}|{fmt_coord(r)}"

        out_handle.write(header + "\n")

        for i in range(0, len(seq), 60):
            out_handle.write(seq[i:i + 60] + "\n")

        n += 1

    return n


def write_diff_genes_fasta(
    ctx,
    ref_bed_records,
    sample_bed_records,
    ref_fasta_dict,
    sample_fasta_dict,
    out_path,
):
    ref_op = {}
    sample_op = {}

    for ev in ctx.get("events", []):
        if ev["ref_index"] is not None:
            ref_op[int(ev["ref_index"])] = ev["opcode"]

        if ev["sample_index"] is not None:
            sample_op[int(ev["sample_index"])] = ev["opcode"]

    ref_records = []
    for idx in ctx.get("ref_indices", []):
        r = dict(ref_bed_records[int(idx)])
        r["opcode"] = ref_op.get(int(idx), "")
        ref_records.append(r)

    sample_records = []
    for idx in ctx.get("sample_indices", []):
        r = dict(sample_bed_records[int(idx)])
        r["opcode"] = sample_op.get(int(idx), "")
        sample_records.append(r)

    if not ref_records and not sample_records:
        return 0

    total = 0

    with open(out_path, "w") as out:
        total += write_records_to_fasta(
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
        Path(out_path).unlink(missing_ok=True)

    return total


def overlap(a_start, a_end, b_start, b_end):
    return a_start < b_end and b_start < a_end


def write_rebased_bed(
    bed_records,
    region_contig,
    region_start,
    region_end,
    out_handle,
    new_contig,
):
    n = 0

    for r in bed_records:
        if r["contig"] != region_contig:
            continue

        if not overlap(r["start"], r["end"], region_start, region_end):
            continue

        clipped_start = max(r["start"], region_start)
        clipped_end = min(r["end"], region_end)

        new_start = clipped_start - region_start
        new_end = clipped_end - region_start

        out_handle.write(
            f"{new_contig}\t{new_start}\t{new_end}\t{r['name']}\n"
        )

        n += 1

    return n


def opcode_to_summary_tag(opcode):
    return {
        "replace": "replace",
        "replace->delete": "replace>delete",
        "replace->insert": "replace>insert",
        "delete": "delete",
        "insert": "insert",
    }.get(opcode, opcode)


def make_gene_event(ref_name, sample_name):
    ref_name = ref_name or ""
    sample_name = sample_name or ""

    if ref_name and sample_name:
        return f"{ref_name}>{sample_name}"

    return ref_name or sample_name


def flank_name(anchor, side):
    if anchor is None:
        return ""
    return anchor[f"{side}_rec"]["name"]


def flank_coord(anchor, side):
    if anchor is None:
        return ""
    return fmt_coord(anchor[f"{side}_rec"])


def main():
    ap = argparse.ArgumentParser(
        description="Compare ordered reference/sample BED records and extract diff cases."
    )

    ap.add_argument("--ref-fasta", required=True)
    ap.add_argument("--ref-bed", required=True)
    ap.add_argument("--sample-fasta", required=True)
    ap.add_argument("--sample-bed", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--region", required=True)
    ap.add_argument("--extract", action="store_true")

    args = ap.parse_args()

    for path in [
        args.ref_fasta,
        args.ref_bed,
        args.sample_fasta,
        args.sample_bed,
    ]:
        if not Path(path).exists():
            raise FileNotFoundError(f"File not found: {path}")

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    ref_bed_records = read_bed_records(args.ref_bed)
    sample_bed_records = read_bed_records(args.sample_bed)

    # Derive the sample name from the first sample BED contig.
    # Example:
    #   R16065hap2_hybridPN_denovo_hap2__AMPH__...
    # becomes:
    #   R16065hap2_hybridPN_denovo_hap2
    if not sample_bed_records:
        raise ValueError("Sample BED file contains no usable records.")

    sample_name = sample_bed_records[0]["contig"].split("__", 1)[0]
    if not sample_name:
        raise ValueError(
            "Could not derive a sample name from the first sample BED contig."
        )

    df_align = build_alignment_dataframe(ref_bed_records, sample_bed_records)

    alignment_path = out_dir / "bed_alignment.tsv"
    df_align.to_csv(alignment_path, sep="\t", index=False)

    contexts = find_diff_contexts(df_align)

    print(f"Wrote alignment: {alignment_path}")
    print(f"Detected {len(contexts)} diff contexts")

    if not args.extract:
        return

    ref_fasta_dict = load_fasta_dict(args.ref_fasta)
    sample_fasta_dict = load_fasta_dict(args.sample_fasta)

    cases_dir = out_dir / "cases"
    cases_dir.mkdir(parents=True, exist_ok=True)

    summary_path = out_dir / "cases_summary.tsv"

    with open(summary_path, "w") as summ:
        summ.write("\t".join([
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
        ]) + "\n")

        written_cases = 0
        written_rows = 0
        skipped_cases = 0

        for case_id, ctx in enumerate(contexts, start=1):
            ctx = fill_terminal_boundaries(
                ctx,
                ref_bed_records,
                sample_bed_records,
                ref_fasta_dict,
                sample_fasta_dict,
            )

            left = ctx.get("left")
            right = ctx.get("right")

            ref_reg = region_from_context(ctx, ref_bed_records, "ref")
            sample_reg = region_from_context(ctx, sample_bed_records, "sample")

            if ref_reg is None or sample_reg is None:
                skipped_cases += 1
                continue

            ref_contig, ref_start, ref_end = ref_reg
            sample_contig, sample_start, sample_end = sample_reg

            ref_len = ref_end - ref_start
            sample_len = sample_end - sample_start

            target_vs_ref_pct = (
                float("inf")
                if ref_len <= 0
                else (sample_len / ref_len) * 100.0
            )

            case_label = f"{sample_name}_case{case_id:04d}"

            region_fasta = cases_dir / f"{case_label}_regions.fa"
            write_two_record_fasta(
                region_fasta,
                ref_fasta_dict,
                sample_fasta_dict,
                ref_reg,
                sample_reg,
                case_label,
            )

            ref_fasta_id = f"REF|{case_label}|{ref_contig}:{ref_start}-{ref_end}"
            sample_fasta_id = f"SAMPLE|{case_label}|{sample_contig}:{sample_start}-{sample_end}"

            combined_bed = cases_dir / f"{case_label}_ref_samp_original.bed"
            with open(combined_bed, "w") as out_bed:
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
                combined_bed.unlink(missing_ok=True)
                combined_bed_path = ""
            else:
                combined_bed_path = str(combined_bed)

            diff_genes_fasta = cases_dir / f"{case_label}_target_genes.fa"
            n_diff = write_diff_genes_fasta(
                ctx,
                ref_bed_records,
                sample_bed_records,
                ref_fasta_dict,
                sample_fasta_dict,
                diff_genes_fasta,
            )

            target_genes_path = str(diff_genes_fasta) if n_diff > 0 else ""

            rows_this_case = 0

            for ev in ctx.get("events", []):
                if ev["status"] in {"MATCH", "EXACT_MATCH"} and ev["opcode"] == "equal":
                    continue

                summ.write("\t".join([
                    sample_name,
                    args.ref,
                    args.region,
                    str(case_id),
                    opcode_to_summary_tag(ev["opcode"]),
                    make_gene_event(ev["ref_name"], ev["sample_name"]),

                    ev["ref_coord"],
                    f"{ref_contig}:{ref_start}-{ref_end}",
                    flank_name(left, "ref"),
                    flank_coord(left, "ref"),
                    flank_name(right, "ref"),
                    flank_coord(right, "ref"),

                    ev["sample_coord"],
                    f"{sample_contig}:{sample_start}-{sample_end}",
                    flank_name(left, "sample"),
                    flank_coord(left, "sample"),
                    flank_name(right, "sample"),
                    flank_coord(right, "sample"),

                    str(ref_len),
                    str(sample_len),
                    f"{target_vs_ref_pct:.2f}",
                    str(region_fasta),
                    target_genes_path,
                    combined_bed_path,
                ]) + "\n")

                written_rows += 1
                rows_this_case += 1

            if rows_this_case > 0:
                written_cases += 1

    print(f"Wrote {written_cases} cases into: {cases_dir}")
    print(f"Expanded events into {written_rows} rows")
    print(f"Skipped {skipped_cases} cases")
    print(f"Wrote summary TSV: {summary_path}")


if __name__ == "__main__":
    main()