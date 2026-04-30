#!/usr/bin/env python3
from Bio import SeqIO
import argparse
from pathlib import Path
import difflib
import bisect
import pandas as pd
import re


def read_bed_records(bed_path: str):
    """Parse BED with at least 4 columns: contig, start, end, name."""
    records = []
    with open(bed_path, "r") as f:
        for line in f:
            if not line.strip() or line.startswith(("track", "#")):
                continue
            parts = line.strip().split()
            if len(parts) < 4:
                continue
            contig, start, end, name = parts[:4]
            records.append({"contig": contig, "start": int(start), "end": int(end), "name": name})
    return records


def load_fasta_dict(fasta_path: str):
    """Load FASTA into dict {record_id: sequence_string}."""
    return {rec.id: str(rec.seq) for rec in SeqIO.parse(fasta_path, "fasta")}


def gene_family(name: str) -> str:
    """Everything before '*' (or whole string if no '*')."""
    return name.split("*", 1)[0] if name else ""


def fmt_coord(rec):
    return f"{rec['contig']}:{rec['start']}-{rec['end']}"


def get_seq_for_contig(fasta_dict: dict, contig: str):
    if contig in fasta_dict:
        return fasta_dict[contig]
    if len(fasta_dict) == 1:
        return next(iter(fasta_dict.values()))
    return None


def build_alignment_dataframe(ref_records, sample_records):
    """
    Build an alignment dataframe between reference and sample BED records.

    Alignment is performed on gene family so that annotation-style
    differences do not become false REPLACE calls.
    """
    ref_names = [r["name"] for r in ref_records]
    sample_names = [r["name"] for r in sample_records]

    ref_families = [gene_family(n) for n in ref_names]
    sample_families = [gene_family(n) for n in sample_names]
    sm = difflib.SequenceMatcher(a=ref_families, b=sample_families, autojunk=False)
    opcodes = sm.get_opcodes()

    rows = []
    append = rows.append

    def make_row(status: str, opcode: str, ri=None, sj=None):
        rr = ref_records[ri] if ri is not None else None
        sr = sample_records[sj] if sj is not None else None

        return {
            "status": status,
            "opcode": opcode,

            "ref_index": ri,
            "ref_name": (ref_names[ri] if ri is not None else None),
            "ref_family": (ref_families[ri] if ri is not None else None),
            "ref_contig": (rr["contig"] if rr else None),
            "ref_start": (rr["start"] if rr else None),
            "ref_end": (rr["end"] if rr else None),
            "ref_coord": (fmt_coord(rr) if rr else None),

            "sample_index": sj,
            "sample_name": (sample_names[sj] if sj is not None else None),
            "sample_family": (sample_families[sj] if sj is not None else None),
            "sample_contig": (sr["contig"] if sr else None),
            "sample_start": (sr["start"] if sr else None),
            "sample_end": (sr["end"] if sr else None),
            "sample_coord": (fmt_coord(sr) if sr else None),
        }

    def pair_status(ri: int, sj: int, default: str):
        ref_name = ref_names[ri]
        sample_name = sample_names[sj]
        ref_family = ref_families[ri]
        sample_family = sample_families[sj]

        if ref_name == sample_name:
            return "EXACT_MATCH"

        # Keep original downstream logic working:
        # family-equivalent rows should still count as MATCH
        if ref_family == sample_family:
            return "MATCH"

        return default

    for tag, i1, i2, j1, j2 in opcodes:
        if tag == "equal":
            for k in range(i2 - i1):
                ri, sj = i1 + k, j1 + k
                append(make_row(pair_status(ri, sj, default="MATCH"), "equal", ri=ri, sj=sj))

        elif tag == "delete":
            for ri in range(i1, i2):
                append(make_row("MISSING_IN_SAMPLE", "delete", ri=ri, sj=None))

        elif tag == "insert":
            for sj in range(j1, j2):
                append(make_row("MISSING_IN_REF", "insert", ri=None, sj=sj))

        elif tag == "replace":
            n = min(i2 - i1, j2 - j1)

            for k in range(n):
                ri, sj = i1 + k, j1 + k
                append(make_row(pair_status(ri, sj, default="REPLACE"), "replace", ri=ri, sj=sj))

            for ri in range(i1 + n, i2):
                append(make_row("MISSING_IN_SAMPLE", "replace->delete", ri=ri, sj=None))

            for sj in range(j1 + n, j2):
                append(make_row("MISSING_IN_REF", "replace->insert", ri=None, sj=sj))

    df = pd.DataFrame(rows)
    if df.empty:
        return df

    df["order_key"] = df["ref_index"].where(df["ref_index"].notna(), df["sample_index"])

    cols = [
        "status", "opcode",
        "ref_index", "ref_name", "ref_family", "ref_coord",
        "sample_index", "sample_name", "sample_family", "sample_coord",
        "order_key",
        "ref_contig", "ref_start", "ref_end",
        "sample_contig", "sample_start", "sample_end"
    ]
    cols = [c for c in cols if c in df.columns] + [c for c in df.columns if c not in cols]
    return df[cols]


def find_flanking_identical_genes_from_df(df_align: pd.DataFrame):
    
    if df_align.empty:
        return []

    df = df_align.reset_index(drop=True)

    anchor_mask = (
        (df["opcode"] == "equal") &
        (df["status"] == "MATCH") &
        df["ref_index"].notna() &
        df["sample_index"].notna()
    )

    # Position that satify anchor_mask
    anchor_pos = df.index[anchor_mask].to_list()
    if not anchor_pos:
        return []

    # Boolean of changes
    diff_mask = (df["opcode"] != "equal") & (df["status"] != "MATCH")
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

    # Start counting with the first diff event
    start = prev = diff_pos[0]

    for p in diff_pos[1:] + [None]:
        if p is None or p != prev + 1:
            block_start, block_end = start, prev
            g = df.loc[block_start:block_end]

            ref_indices = g["ref_index"].dropna().astype(int).tolist()
            sample_indices = g["sample_index"].dropna().astype(int).tolist()

            events = []
            for _, r in g.iterrows():
                events.append({
                    "opcode": str(r["opcode"]) if pd.notna(r["opcode"]) else "",
                    "status": str(r["status"]) if pd.notna(r["status"]) else "",
                    "ref_name": r["ref_name"] if pd.notna(r["ref_name"]) else "",
                    "sample_name": r["sample_name"] if pd.notna(r["sample_name"]) else "",
                    "ref_coord": r["ref_coord"] if pd.notna(r["ref_coord"]) else "",
                    "sample_coord": r["sample_coord"] if pd.notna(r["sample_coord"]) else "",
                    "ref_index": int(r["ref_index"]) if pd.notna(r["ref_index"]) else None,
                    "sample_index": int(r["sample_index"]) if pd.notna(r["sample_index"]) else None,
                })


            li = bisect.bisect_left(anchor_pos, block_start) - 1
            left = anchor_at(anchor_pos[li]) if li >= 0 else None

            ri = bisect.bisect_right(anchor_pos, block_end)
            right = anchor_at(anchor_pos[ri]) if ri < len(anchor_pos) else None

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


def merged_region(left_rec, right_rec):
    """Return (contig, start, end) spanning left->right anchors."""
    if left_rec["contig"] != right_rec["contig"]:
        return None
    contig = left_rec["contig"]
    start = min(left_rec["start"], right_rec["start"])
    end = max(left_rec["end"], right_rec["end"])
    return contig, start, end


def write_two_record_case_fasta(out_path, ref_fasta_dict, sample_fasta_dict,
                                ref_region, sample_region, case_label):
    """Write a FASTA with exactly 2 records: REF region and SAMPLE region."""
    ref_contig, ref_start, ref_end = ref_region
    sam_contig, sam_start, sam_end = sample_region

    ref_seq_source = get_seq_for_contig(ref_fasta_dict, ref_contig)
    sam_seq_source = get_seq_for_contig(sample_fasta_dict, sam_contig)
    if ref_seq_source is None:
        raise KeyError(f"Reference contig '{ref_contig}' not found in ref FASTA (and no single-contig fallback).")
    if sam_seq_source is None:
        raise KeyError(f"Sample contig '{sam_contig}' not found in sample FASTA (and no single-contig fallback).")

    ref_seq = ref_seq_source[ref_start:ref_end]
    sam_seq = sam_seq_source[sam_start:sam_end]

    with open(out_path, "w") as out:
        out.write(f">REF|{case_label}|{ref_contig}:{ref_start}-{ref_end}\n")
        for i in range(0, len(ref_seq), 60):
            out.write(ref_seq[i:i+60] + "\n")
        out.write(f">SAMPLE|{case_label}|{sam_contig}:{sam_start}-{sam_end}\n")
        for i in range(0, len(sam_seq), 60):
            out.write(sam_seq[i:i+60] + "\n")


def sanitize_opcode_for_fasta(opcode: str) -> str:
    """
    Make opcode FASTA-safe and match desired naming:
      insert, delete, replace,
      replace_insert, replace_delete
    """
    if not opcode:
        return ""
    opcode = opcode.strip()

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

    # Fallback: remove problematic characters
    opcode = opcode.replace("->", "_").replace(">", "_").replace(" ", "")
    return opcode


def write_bed_records_to_fasta_handle(records, fasta_dict, out_handle, prefix: str, case_label: str = ""):
    """Write BED records to an already-open FASTA handle.
    If record dict contains key 'opcode', emit: >PREFIX|opcode|Gene|coord|case_label
    Otherwise keep old behavior: >PREFIXGene|coord|case_label
    """
    n_written = 0
    for r in records:
        seq_source = get_seq_for_contig(fasta_dict, r["contig"])
        if seq_source is None:
            continue

        seq = seq_source[r["start"]:r["end"]]
        if not seq:
            continue

        op = sanitize_opcode_for_fasta(r.get("opcode", ""))

        if op:
            header = f">{prefix}{op}|{r['name']}|{fmt_coord(r)}"
        else:
            header = f">{prefix}{r['name']}|{fmt_coord(r)}"

        if case_label:
            header += f"|{case_label}"

        out_handle.write(header + "\n")
        for j in range(0, len(seq), 60):
            out_handle.write(seq[j:j+60] + "\n")
        n_written += 1
    return n_written


def write_case_diffblock_genes_fasta(ctx, ref_bed_records, sample_bed_records,
                                     ref_fasta_dict, sample_fasta_dict,
                                     out_path: str):
    """Extract genes in the diff block itself (ref_indices and/or sample_indices),
    and include opcode in FASTA headers.
    """
    # Build index->opcode maps from events
    ref_op_by_idx = {}
    sam_op_by_idx = {}
    for ev in ctx.get("events", []):
        op = ev.get("opcode", "")
        ri = ev.get("ref_index", None)
        sj = ev.get("sample_index", None)
        if ri is not None:
            ref_op_by_idx[int(ri)] = op
        if sj is not None:
            sam_op_by_idx[int(sj)] = op

    # Copy BED records and attach opcode per index
    ref_block = []
    for i in ctx["ref_indices"]:
        rr = dict(ref_bed_records[i])
        rr["opcode"] = ref_op_by_idx.get(i, "")
        ref_block.append(rr)

    sam_block = []
    for i in ctx["sample_indices"]:
        sr = dict(sample_bed_records[i])
        sr["opcode"] = sam_op_by_idx.get(i, "")
        sam_block.append(sr)

    if not ref_block and not sam_block:
        return 0

    total = 0
    with open(out_path, "w") as out:
        if ref_block:
            total += write_bed_records_to_fasta_handle(ref_block, ref_fasta_dict, out, "REF_DIFF|")
        if sam_block:
            total += write_bed_records_to_fasta_handle(sam_block, sample_fasta_dict, out, "SAMPLE_DIFF|")

    if total == 0:
        Path(out_path).unlink(missing_ok=True)
    return total


def overlap(a_start, a_end, b_start, b_end) -> bool:
    """Half-open overlap test: [a_start,a_end) intersects [b_start,b_end)."""
    return (a_start < b_end) and (b_start < a_end)


def write_rebased_bed_for_region_to_handle(
    bed_records,
    region_contig: str,
    region_start: int,
    region_end: int,
    out_handle,
    new_contig: str,
):
    """
    Write BED of genes overlapping region to an open handle, rebased so region_start becomes 0.
    Returns number of records written.
    """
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

        out_handle.write(f"{new_contig}\t{new_start}\t{new_end}\t{r['name']}\n")
        n += 1

    return n


def opcode_to_summary_tag(opcode: str) -> str:
    m = {
        "replace": "replace",
        "replace->delete": "replace>delete",
        "replace->insert": "replace>insert",
        "delete": "delete",
        "insert": "insert",
    }
    return m.get(opcode, opcode)


def make_gene_event_string(ref_name: str, sample_name: str) -> str:
    ref_name = ref_name or ""
    sample_name = sample_name or ""
    if ref_name and sample_name:
        return f"{ref_name}>{sample_name}"
    return ref_name or sample_name

def gene_family(name: str) -> str:
    """
    Reduce a TCR gene name to family level.

    Examples:
      TRAV1-1*01            -> TRAV1
      TRAV1-1-mamu*01       -> TRAV1
      TRAV3*01-like         -> TRAV3
      TRGV2-mamu*01-like_3  -> TRGV2
      TRGJ1-1-Jais          -> TRGJ1
      TRBJ2-3               -> TRBJ2
      TRDD1-mamu*01-like_2  -> TRDD1
    """
    s = (name or "").strip()
    if not s:
        return ""

    # Drop trailing copy suffixes like _2, _3, _9
    s = re.sub(r'_\d+$', '', s)

    # Extract family-level token:
    #   prefix like TRAV / TRGV / TRDD / TRGJ / TRBJ
    #   followed by the first numeric family id only
    m = re.match(r'^(TR[A-Z]{1,3}\d+)', s)
    if m:
        return m.group(1)

    return s

def main():
    ap = argparse.ArgumentParser(
        description="Compare ordered ref vs sample BED annotations (duplicates supported) and extract flanks/diff blocks."
    )
    ap.add_argument("--ref-fasta", required=True, help="Reference FASTA")
    ap.add_argument("--ref-bed", required=True, help="Reference BED")
    ap.add_argument("--sample-fasta", required=True, help="Sample FASTA")
    ap.add_argument("--sample-bed", required=True, help="Sample BED")
    ap.add_argument("--out-dir", required=True, help="Output directory")
    ap.add_argument("--sample", required=True, help="Sample name/id")
    ap.add_argument("--ref", required=True, help="Reference name/id")
    ap.add_argument("--region", required=True, help="Region name/id")
    ap.add_argument("--extract", action="store_true", help="Extract per-case region + diffblock genes FASTA")

    args = ap.parse_args()

    for p in [args.ref_fasta, args.ref_bed, args.sample_fasta, args.sample_bed]:
        if not Path(p).exists():
            raise FileNotFoundError(f"File not found: {p}")

    ref_bed_records = read_bed_records(args.ref_bed)

    sample_bed_records = read_bed_records(args.sample_bed)

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    df_align = build_alignment_dataframe(ref_bed_records, sample_bed_records)

    bed_alignment_path = out_dir / "bed_alignment.tsv"
    df_align.to_csv(bed_alignment_path, sep="\t", index=False)

    contexts = find_flanking_identical_genes_from_df(df_align)

    sample_name = args.sample

    if args.extract:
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
                "ref_samp_original_bed_path"
            ]) + "\n")

            written_cases = 0
            written_rows = 0

            for case_id, ctx in enumerate(contexts, start=1):
                left = ctx.get("left")
                right = ctx.get("right")
                if left is None or right is None:
                    continue

                ref_reg = merged_region(left["ref_rec"], right["ref_rec"])
                sam_reg = merged_region(left["sample_rec"], right["sample_rec"])
                if ref_reg is None or sam_reg is None:
                    continue

                ref_contig, ref_start, ref_end = ref_reg
                sam_contig, sam_start, sam_end = sam_reg

                ref_len = int(ref_end) - int(ref_start)
                target_len = int(sam_end) - int(sam_start)
                target_vs_ref_pct = float("inf") if ref_len <= 0 else (target_len / ref_len) * 100.0

                case_label = f"{sample_name}_case{case_id:04d}"

                # flank anchors (names + coords) for summary
                left_ref_gene = left["ref_rec"]["name"]
                left_ref_gene_coord = fmt_coord(left["ref_rec"])
                left_sample_gene = left["sample_rec"]["name"]
                left_sample_gene_coord = fmt_coord(left["sample_rec"])

                right_ref_gene = right["ref_rec"]["name"]
                right_ref_gene_coord = fmt_coord(right["ref_rec"])
                right_sample_gene = right["sample_rec"]["name"]
                right_sample_gene_coord = fmt_coord(right["sample_rec"])

                # --- region FASTA ---
                region_fa = cases_dir / f"{case_label}_regions.fa"
                write_two_record_case_fasta(
                    out_path=str(region_fa),
                    ref_fasta_dict=ref_fasta_dict,
                    sample_fasta_dict=sample_fasta_dict,
                    ref_region=ref_reg,
                    sample_region=sam_reg,
                    case_label=case_label
                )

                # FASTA record IDs that MUST match BED col1
                ref_fasta_id = f"REF|{case_label}|{ref_contig}:{ref_start}-{ref_end}"
                sam_fasta_id = f"SAMPLE|{case_label}|{sam_contig}:{sam_start}-{sam_end}"

                # --- combined region BED (rebased) ---
                combined_bed = cases_dir / f"{case_label}_ref_samp_original.bed"
                with open(combined_bed, "w") as out_bed:
                    n_ref = write_rebased_bed_for_region_to_handle(
                        bed_records=ref_bed_records,
                        region_contig=ref_contig,
                        region_start=ref_start,
                        region_end=ref_end,
                        out_handle=out_bed,
                        new_contig=ref_fasta_id,
                    )
                    n_sam = write_rebased_bed_for_region_to_handle(
                        bed_records=sample_bed_records,
                        region_contig=sam_contig,
                        region_start=sam_start,
                        region_end=sam_end,
                        out_handle=out_bed,
                        new_contig=sam_fasta_id,
                    )

                ref_samp_original_bed_path = str(combined_bed) if (n_ref + n_sam) > 0 else ""
                if (n_ref + n_sam) == 0:
                    combined_bed.unlink(missing_ok=True)

                # --- target genes FASTA (diffblock genes) ---
                diff_genes_fa_path = cases_dir / f"{case_label}_target_genes.fa"
                n_diff = write_case_diffblock_genes_fasta(
                    ctx=ctx,
                    ref_bed_records=ref_bed_records,
                    sample_bed_records=sample_bed_records,
                    ref_fasta_dict=ref_fasta_dict,
                    sample_fasta_dict=sample_fasta_dict,
                    out_path=str(diff_genes_fa_path),
                )

                target_genes_path = str(diff_genes_fa_path) if n_diff > 0 else ""
                if n_diff == 0:
                    diff_genes_fa_path.unlink(missing_ok=True)

                # --- write ONE summary line per event in this case ---
                any_row_written_for_case = False
                for ev in ctx.get("events", []):
                    opcode = ev.get("opcode", "")
                    status = ev.get("status", "")

                    # Skip anything that is not a “real diff”
                    if status == "MATCH":
                        continue

                    diff_tag = opcode_to_summary_tag(opcode)
                    gene_event = make_gene_event_string(ev.get("ref_name", ""), ev.get("sample_name", ""))

                    summ.write("\t".join([
                        args.sample,
                        args.ref,
                        args.region,
                        str(case_id),
                        diff_tag,
                        gene_event,

                        ev.get("ref_coord", ""),
                        f"{ref_contig}:{ref_start}-{ref_end}",
                        left_ref_gene,
                        left_ref_gene_coord,
                        right_ref_gene,
                        right_ref_gene_coord,

                        ev.get("sample_coord", ""),
                        f"{sam_contig}:{sam_start}-{sam_end}",
                        left_sample_gene,
                        left_sample_gene_coord,
                        right_sample_gene,
                        right_sample_gene_coord,

                        str(ref_len),
                        str(target_len),
                        f"{target_vs_ref_pct:.2f}",
                        str(region_fa),
                        target_genes_path,
                        ref_samp_original_bed_path,
                    ]) + "\n")

                    written_rows += 1
                    any_row_written_for_case = True

                if any_row_written_for_case:
                    written_cases += 1

        print(f"Wrote {written_cases} cases (events expanded into {written_rows} rows) into: {cases_dir}")
        print(f"Wrote summary TSV: {summary_path}")


if __name__ == "__main__":
    main()
