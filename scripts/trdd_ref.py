#!/usr/bin/env python3

import argparse
from pathlib import Path

import pandas as pd
import yaml

from Bio import SeqIO


# ============================================================
# Canonical RSS motifs
# ============================================================

CANONICAL_HEPTAMER = "CACAGTG"
CANONICAL_NONAMER = "ACAAAAACC"


# ============================================================
# Configuration
# ============================================================

def load_config(config_file):
    """Load RSS configuration from YAML."""

    with open(config_file, "r") as f:
        config = yaml.safe_load(f)

    rss_layout = config["RSS_LAYOUT"]
    rss_length = config["RSS_LENGTH"]
    rss_mers = config["RSS_MERS"]

    return rss_layout, rss_length, rss_mers


# ============================================================
# Load reference FASTA
# ============================================================

def load_fasta(fasta_file):
    """Load reference FASTA sequences into a dictionary."""

    print(f"Loading reference FASTA: {fasta_file}")

    sequences = SeqIO.to_dict(
        SeqIO.parse(fasta_file, "fasta")
    )

    print(f"Loaded {len(sequences)} FASTA sequences.")

    return sequences


# ============================================================
# Load BED
# ============================================================

def load_bed(bed_file):
    """Load reference BED annotations."""

    print(f"Loading reference BED: {bed_file}")

    df = pd.read_csv(
        bed_file,
        sep="\t",
        comment="#",
        header=None,
        dtype=str
    )

    if df.shape[1] < 6:
        raise ValueError(
            "BED file must contain at least 6 columns: "
            "chrom, start, end, gene, score, strand"
        )

    df = df.rename(
        columns={
            0: "chrom",
            1: "start",
            2: "end",
            3: "gene",
            4: "score",
            5: "strand"
        }
    )

    df["start"] = pd.to_numeric(df["start"])
    df["end"] = pd.to_numeric(df["end"])

    return df


# ============================================================
# Sequence extraction
# ============================================================

def extract_sequence(
    sequences,
    chrom,
    start,
    end,
    strand
):
    """
    Extract sequence using BED coordinates.

    BED coordinates are 0-based and end-exclusive.

    Reverse-complement negative-strand sequences.
    """

    if chrom not in sequences:
        raise ValueError(
            f"Chromosome '{chrom}' not found in reference FASTA."
        )

    record = sequences[chrom]

    if start < 0 or end > len(record.seq):
        return None

    if start >= end:
        return None

    sequence = record.seq[start:end]

    if strand == "-":
        sequence = sequence.reverse_complement()

    return str(sequence).upper()


# ============================================================
# RSS coordinates
# ============================================================

def get_rss_coordinates(
    gene_start,
    gene_end,
    rss_length,
    position
):
    """
    Determine RSS coordinates relative to gene position.
    """

    if position == "start_minus":

        rss_start = gene_start - rss_length
        rss_end = gene_start

    elif position == "end_plus":

        rss_start = gene_end
        rss_end = gene_end + rss_length

    else:
        raise ValueError(
            f"Unknown RSS position: {position}"
        )

    return rss_start, rss_end


# ============================================================
# RSS motif splitting
# ============================================================

def split_rss_sequence(
    rss_sequence,
    rss_type,
    rss_mers
):
    """
    Split RSS sequence into:

        heptamer
        spacer
        nonamer

    RSS_MERS determines the orientation of the motifs.

    Example:

    RSS_MERS:
      '12': [9, 7]
      '23': [7, 9]

    12-RSS:

        nonamer (9)
        spacer (12)
        heptamer (7)

    23-RSS:

        heptamer (7)
        spacer (23)
        nonamer (9)
    """

    if rss_sequence is None:
        return None, None, None

    first_mer, last_mer = map(
        int,
        rss_mers[rss_type]
    )

    first_sequence = rss_sequence[:first_mer]

    last_sequence = rss_sequence[-last_mer:]

    spacer_sequence = rss_sequence[
        first_mer:-last_mer
    ]

    if first_mer == 9 and last_mer == 7:

        nonamer = first_sequence
        heptamer = last_sequence

    elif first_mer == 7 and last_mer == 9:

        heptamer = first_sequence
        nonamer = last_sequence

    else:

        raise ValueError(
            f"Unexpected RSS_MERS configuration "
            f"for RSS {rss_type}: {rss_mers[rss_type]}"
        )

    return heptamer, spacer_sequence, nonamer


# ============================================================
# Motif comparison
# ============================================================

def compare_motif(
    observed,
    canonical
):
    """
    Compare observed motif against canonical motif.

    Returns:

        matches
        mismatches
        identity
        canonical_match
    """

    if observed is None:

        return {
            "matches": None,
            "mismatches": None,
            "identity": None,
            "canonical_match": None
        }

    if len(observed) != len(canonical):

        return {
            "matches": None,
            "mismatches": None,
            "identity": None,
            "canonical_match": False
        }

    matches = sum(
        a == b
        for a, b in zip(observed, canonical)
    )

    mismatches = len(canonical) - matches

    identity = (
        matches / len(canonical)
    ) * 100

    canonical_match = (
        observed == canonical
    )

    return {
        "matches": matches,
        "mismatches": mismatches,
        "identity": round(identity, 2),
        "canonical_match": canonical_match
    }


# ============================================================
# Process TRDD genes
# ============================================================

def process_trdd(
    df_ref_trdd,
    sequences,
    rss_layout,
    rss_length,
    rss_mers
):
    """
    Extract TRDD gene sequences, RSS sequences,
    and evaluate canonical RSS motifs.
    """

    results = []

    trdd_layout = rss_layout["TRDD"]

    for _, row in df_ref_trdd.iterrows():

        chrom = row["chrom"]
        gene_start = int(row["start"])
        gene_end = int(row["end"])
        gene = row["gene"]
        strand = row["strand"]

        print(
            f"Processing {gene}: "
            f"{chrom}:{gene_start}-{gene_end} ({strand})"
        )

        # ------------------------------------------------
        # Extract gene sequence
        # ------------------------------------------------

        gene_sequence = extract_sequence(
            sequences,
            chrom,
            gene_start,
            gene_end,
            strand
        )

        result = {
            "chrom": chrom,
            "gene": gene,
            "strand": strand,
            "gene_start": gene_start,
            "gene_end": gene_end,
            "gene_length": gene_end - gene_start,
            "gene_sequence": gene_sequence
        }

        # ------------------------------------------------
        # Extract RSS sequences
        # ------------------------------------------------

        for rss_type in ["12", "23"]:

            length = int(
                rss_length[rss_type]
            )

            position = trdd_layout[
                rss_type
            ][strand]

            rss_start, rss_end = get_rss_coordinates(
                gene_start,
                gene_end,
                length,
                position
            )

            rss_sequence = extract_sequence(
                sequences,
                chrom,
                rss_start,
                rss_end,
                strand
            )

            prefix = f"rss_{rss_type}"

            result[f"{prefix}_start"] = rss_start
            result[f"{prefix}_end"] = rss_end
            result[f"{prefix}_length"] = length
            result[f"{prefix}_sequence"] = rss_sequence

            result[f"{prefix}_mers"] = ",".join(
                map(str, rss_mers[rss_type])
            )

            # --------------------------------------------
            # Split RSS into motifs
            # --------------------------------------------

            heptamer, spacer, nonamer = split_rss_sequence(
                rss_sequence,
                rss_type,
                rss_mers
            )

            result[f"{prefix}_heptamer"] = heptamer
            result[f"{prefix}_spacer"] = spacer
            result[f"{prefix}_nonamer"] = nonamer

            # --------------------------------------------
            # Compare heptamer
            # --------------------------------------------

            heptamer_comparison = compare_motif(
                heptamer,
                CANONICAL_HEPTAMER
            )

            result[f"{prefix}_heptamer_matches"] = (
                heptamer_comparison["matches"]
            )

            result[f"{prefix}_heptamer_mismatches"] = (
                heptamer_comparison["mismatches"]
            )

            result[f"{prefix}_heptamer_identity"] = (
                heptamer_comparison["identity"]
            )

            result[f"{prefix}_heptamer_canonical"] = (
                heptamer_comparison["canonical_match"]
            )

            # --------------------------------------------
            # Compare nonamer
            # --------------------------------------------

            nonamer_comparison = compare_motif(
                nonamer,
                CANONICAL_NONAMER
            )

            result[f"{prefix}_nonamer_matches"] = (
                nonamer_comparison["matches"]
            )

            result[f"{prefix}_nonamer_mismatches"] = (
                nonamer_comparison["mismatches"]
            )

            result[f"{prefix}_nonamer_identity"] = (
                nonamer_comparison["identity"]
            )

            result[f"{prefix}_nonamer_canonical"] = (
                nonamer_comparison["canonical_match"]
            )

            # --------------------------------------------
            # RSS summary
            # --------------------------------------------

            if rss_sequence is None:

                result[f"{prefix}_canonical_status"] = (
                    "MISSING_SEQUENCE"
                )

            elif (
                heptamer_comparison["canonical_match"]
                and
                nonamer_comparison["canonical_match"]
            ):

                result[f"{prefix}_canonical_status"] = (
                    "CANONICAL"
                )

            else:

                result[f"{prefix}_canonical_status"] = (
                    "NONCANONICAL"
                )

        results.append(result)

    return pd.DataFrame(results)


# ============================================================
# Output columns
# ============================================================

def get_output_columns():

    columns = [
        "chrom",
        "gene",
        "strand",
        "gene_start",
        "gene_end",
        "gene_length",
        "gene_sequence"
    ]

    for rss_type in ["12", "23"]:

        prefix = f"rss_{rss_type}"

        columns.extend([
            f"{prefix}_start",
            f"{prefix}_end",
            f"{prefix}_length",
            f"{prefix}_sequence",
            f"{prefix}_mers",

            f"{prefix}_heptamer",
            f"{prefix}_spacer",
            f"{prefix}_nonamer",

            f"{prefix}_heptamer_matches",
            f"{prefix}_heptamer_mismatches",
            f"{prefix}_heptamer_identity",
            f"{prefix}_heptamer_canonical",

            f"{prefix}_nonamer_matches",
            f"{prefix}_nonamer_mismatches",
            f"{prefix}_nonamer_identity",
            f"{prefix}_nonamer_canonical",

            f"{prefix}_canonical_status"
        ])

    return columns


# ============================================================
# Main
# ============================================================

def main():

    parser = argparse.ArgumentParser(
        description=(
            "Extract TRDD genes and 12/23 RSS sequences "
            "and evaluate canonical RSS motifs."
        )
    )

    parser.add_argument(
        "--ref_fasta",
        required=True,
        help="Reference FASTA file"
    )

    parser.add_argument(
        "--ref_bed",
        required=True,
        help="Reference BED file"
    )

    parser.add_argument(
        "--config",
        required=True,
        help="YAML configuration file"
    )

    parser.add_argument(
        "-o", "--output",
        required=True,
        help="Output TSV file"
    )

    args = parser.parse_args()

    output_path = Path(
        args.output
    )

    output_path.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    # ------------------------------------------------
    # Load configuration
    # ------------------------------------------------

    rss_layout, rss_length, rss_mers = load_config(
        args.config
    )

    # ------------------------------------------------
    # Load BED
    # ------------------------------------------------

    df_ref_bed = load_bed(
        args.ref_bed
    )

    # ------------------------------------------------
    # Identify TRDD genes
    # ------------------------------------------------

    df_ref_trdd = df_ref_bed[
        df_ref_bed["gene"].str.contains(
            "TRDD",
            case=False,
            na=False
        )
    ].copy()

    print(
        f"Found {len(df_ref_trdd)} TRDD genes."
    )

    # ------------------------------------------------
    # Define output columns
    # ------------------------------------------------

    output_columns = get_output_columns()

    # ------------------------------------------------
    # Handle missing TRDD
    # ------------------------------------------------

    if df_ref_trdd.empty:

        print(
            "No TRDD genes found. "
            "Writing header-only TSV."
        )

        pd.DataFrame(
            columns=output_columns
        ).to_csv(
            output_path,
            sep="\t",
            index=False
        )

        return

    # ------------------------------------------------
    # Load FASTA
    # ------------------------------------------------

    sequences = load_fasta(
        args.ref_fasta
    )

    # ------------------------------------------------
    # Process TRDD genes
    # ------------------------------------------------

    df_results = process_trdd(
        df_ref_trdd,
        sequences,
        rss_layout,
        rss_length,
        rss_mers
    )

    # ------------------------------------------------
    # Write output
    # ------------------------------------------------

    df_results = df_results.reindex(
        columns=output_columns
    )

    df_results.to_csv(
        output_path,
        sep="\t",
        index=False
    )

    # ------------------------------------------------
    # Summary
    # ------------------------------------------------

    print(
        f"\nSaved {len(df_results)} TRDD entries "
        f"to {output_path}"
    )

    for rss_type in ["12", "23"]:

        prefix = f"rss_{rss_type}"

        counts = df_results[
            f"{prefix}_canonical_status"
        ].value_counts()

        print(
            f"\n{rss_type}-RSS canonical status:"
        )

        print(
            counts.to_string()
        )


if __name__ == "__main__":
    main()