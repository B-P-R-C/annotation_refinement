# Apply decisions
# Ver 0.0.3
# By: Giang Le
# BPRC

#!/usr/bin/env python3

import argparse
import re
import pandas as pd
from pathlib import Path


TARGET_GENE_COORD_RE = re.compile(r":(\d+)-(\d+)$")
TARGET_COORDS_RE = re.compile(r"@(\d+):(\d+)$")


def load_bed(bed_path):
    return pd.read_csv(bed_path, sep="\t", header=None, comment="#")


def infer_sample_from_bed_path(bed_path):
    name = Path(bed_path).stem
    parts = name.split("_")
    if len(parts) < 3:
        raise ValueError(
            f"Could not infer sample from BED filename: {bed_path}. "
            f"Expected something like 5003_hap1_TRA.bed"
        )
    return "_".join(parts[:2])   # 5003_hap1


def parse_target_gene_coord(value):
    value = str(value).strip()
    if not value:
        return None

    match = TARGET_GENE_COORD_RE.search(value)
    if not match:
        return None

    start = int(match.group(1))
    end = int(match.group(2))
    return start, end


def parse_target_coords(value):
    value = str(value).strip()
    if not value:
        return None

    match = TARGET_COORDS_RE.search(value)
    if not match:
        return None

    start = int(match.group(1))
    end = int(match.group(2))
    return start, end


def main():
    parser = argparse.ArgumentParser(
        description="Load decision summary and sample BED, then display matching rows."
    )
    parser.add_argument(
        "--decision-summary",
        required=True,
        help="Path to decision_summary.tsv",
    )
    parser.add_argument(
        "--input-bed",
        required=False,
        help="Input sample BED",
    )
    parser.add_argument(
        "--output-bed",
        required=False,
        help="Output BED path",
    )
    args = parser.parse_args()

    print("\n[1] Loading decision summary...")
    df = pd.read_csv(args.decision_summary, sep="\t", dtype=str).fillna("")

    required_cols = {"target_gene_coord", "target_coords"}
    missing_cols = required_cols - set(df.columns)
    if missing_cols:
        raise ValueError(
            "decision_summary.tsv is missing required column(s): "
            + ", ".join(sorted(missing_cols))
        )

    ref_region = Path(args.decision_summary).parent.name
    ref, region = ref_region.rsplit("_", 1)

    sample = infer_sample_from_bed_path(args.input_bed)

    sub = df[
        (df["sample"] == sample) &
        (df["ref"] == ref) &
        (df["region"] == region) &
        (~df["further_action"].isin(["no_action", "same_as_flanking"]))
    ].copy()

    print(f"\nMatched {len(sub)} rows")
    print(sub.to_string())

    bed_df = load_bed(args.input_bed)

    bed_df[1] = bed_df[1].astype(int)
    bed_df[2] = bed_df[2].astype(int)

    # -------------------------
    # ADD rows to sample
    # -------------------------

    sub_add = sub[sub["further_action"] == "add_to_sample"].copy()
    print(sub_add.to_string())

    parsed_add_coords = sub_add["target_coords"].map(parse_target_coords)

    sub_add["target_start"] = parsed_add_coords.map(
        lambda x: x[0] if x is not None else None
    )
    sub_add["target_end"] = parsed_add_coords.map(
        lambda x: x[1] if x is not None else None
    )

    bad_add_coord_rows = sub_add[
        sub_add["target_start"].isna() | sub_add["target_end"].isna()
    ]

    for _, row in bad_add_coord_rows.iterrows():
        print(
            "Could not parse target_coords for add: "
            f"gene={row.get('gene', '')}, "
            f"target_coords={row.get('target_coords', '')}"
        )

    sub_add = sub_add.dropna(
        subset=["target_start", "target_end"]
    ).copy()

    sub_add["target_start"] = sub_add["target_start"].astype(int)
    sub_add["target_end"] = sub_add["target_end"].astype(int)

    sub_add = sub_add.drop_duplicates(
        subset=["target_start", "target_end"]
    ).copy()

    rows_to_add = []

    for _, row in sub_add.iterrows():
        start = row["target_start"]
        end = row["target_end"]

        exists = ((bed_df[1] == start) & (bed_df[2] == end)).any()

        if exists:
            print(f"Already in BED: {start}-{end}")
        else:
            print ("____ trigger ____" * 4)
            gene = row.get("gene", ".")
            strand = row.get("target_strand", ".")
            if gene == "":
                gene = "."
            if strand == "":
                strand = "."

            print(f"Missing in BED, add: gene={gene}, coord={start}-{end}, strand={strand}")
            new_row = [bed_df.iloc[0, 0], start, end]
            while len(new_row) < bed_df.shape[1]:
                new_row.append(".")
            # BED column 4 is usually the gene/name column
            if bed_df.shape[1] >= 4:
                new_row[3] = gene
            # BED column 6 is usually the strand column
            if bed_df.shape[1] >= 6:
                new_row[5] = strand
            rows_to_add.append(new_row)

    if rows_to_add:
        add_df = pd.DataFrame(rows_to_add, columns=bed_df.columns)
        bed_df = pd.concat([bed_df, add_df], ignore_index=True)

    # -------------------------
    # REMOVE rows from sample
    # -------------------------

    sub_remove = sub[sub["further_action"] == "remove_from_sample"].copy()

    parsed_coords = sub_remove["target_gene_coord"].map(parse_target_gene_coord)
    sub_remove["remove_start"] = parsed_coords.map(
        lambda x: x[0] if x is not None else None
    )
    sub_remove["remove_end"] = parsed_coords.map(
        lambda x: x[1] if x is not None else None
    )

    bad_coord_rows = sub_remove[
        sub_remove["remove_start"].isna() | sub_remove["remove_end"].isna()
    ]

    for _, row in bad_coord_rows.iterrows():
        print(
            "Could not parse target_gene_coord for removal: "
            f"gene={row.get('gene', '')}, "
            f"target_gene_coord={row.get('target_gene_coord', '')}"
        )

    sub_remove = sub_remove.dropna(
        subset=["remove_start", "remove_end"]
    ).copy()

    sub_remove["remove_start"] = sub_remove["remove_start"].astype(int)
    sub_remove["remove_end"] = sub_remove["remove_end"].astype(int)

    sub_remove = sub_remove.drop_duplicates(
        subset=["gene", "remove_start", "remove_end"]
    ).copy()

    for _, row in sub_remove.iterrows():
        gene = row["gene"]
        start = row["remove_start"]
        end = row["remove_end"]
        target_gene_coord = row["target_gene_coord"]

        coord_match = (bed_df[1] == start) & (bed_df[2] == end)

        gene_match = bed_df.astype(str).apply(
            lambda bed_row: gene in bed_row.values,
            axis=1
        )

        match = coord_match & gene_match

        if match.any():
            print(
                f"Remove from BED: gene={gene}, "
                f"coord={start}-{end}, "
                f"target_gene_coord={target_gene_coord}"
            )
            bed_df = bed_df.loc[~match].copy()
        else:
            print(
                f"Could not find in BED: gene={gene}, "
                f"coord={start}-{end}, "
                f"target_gene_coord={target_gene_coord}"
            )

    bed_df = bed_df.sort_values(by=[0, 1, 2]).reset_index(drop=True)

    if args.output_bed:
        Path(args.output_bed).parent.mkdir(parents=True, exist_ok=True)
        bed_df.to_csv(args.output_bed, sep="\t", header=False, index=False)
        print(f"Wrote updated BED to: {args.output_bed}")


if __name__ == "__main__":
    main()
