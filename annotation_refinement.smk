# --------------------------------------------------------------------
# Annotation refinement
# By Giang Le
# Verified by Susan Ott
# ver 0.0.4
#
# Includes:
#   - Reference TRDD extraction
#   - Sample TRDD validation
#   - Combined TRDD summaries
#   - TRDD dependency before discrepancy analysis
# --------------------------------------------------------------------

import os
import re
import pandas as pd

from pathlib import Path
from snakemake.io import expand, temp, unpack


# --------------------------------------------------------------------
# Config
# --------------------------------------------------------------------

configfile: "config/config.yaml"

RUNS = config["references"]

if not RUNS:
    raise ValueError(
        "config.yaml must define at least one entry under 'references'"
    )

REQUIRED_RUN_FIELDS = {
    "reference_path",
    "sample_fasta_path",
    "sample_bed_path",
    "excel_input",
    "vdj_insights_path",
    "vdj_insights_source",
}

for ref_name, run_config in RUNS.items():

    missing = sorted(REQUIRED_RUN_FIELDS - set(run_config))

    if missing:
        raise ValueError(
            f"Reference {ref_name!r} is missing required config field(s): "
            + ", ".join(missing)
        )

    receptor_type = run_config.get("receptor_type", "TR")

    if receptor_type not in {"TR", "IG"}:
        raise ValueError(
            f"Reference {ref_name!r} has invalid receptor_type "
            f"{receptor_type!r}; expected 'TR' or 'IG'"
        )

REFS = sorted(RUNS)


# --------------------------------------------------------------------
# Helpers
# --------------------------------------------------------------------

def regex_union(values):
    """Create a safe regex union for Snakemake wildcard constraints."""

    return "|".join(
        re.escape(str(value))
        for value in sorted(set(values))
    )


def parse_sample_region_file(path):
    """
    Parse extracted sample FASTA/BED filenames.

    Expected format:

    <sample>__<left_gene>__<right_gene>__<contig>__extracted__<region>.<ext>
    """

    match = re.match(
        r"^(?P<sample>.+?)__"
        r".+?__"
        r".+?__"
        r".+?"
        r"__(?P<part>extracted|fragmented)__"
        r"(?P<region>TRA|TRB|TRG|IGH|IGK|IGL)"
        r"\.(?P<ext>fasta|fa|fna|bed)$",
        path.name,
    )

    if not match:
        raise ValueError(
            f"Unexpected sample filename: {path.name}\n"
            "Expected:\n"
            "<sample>__<left_gene>__<right_gene>__<contig>"
            "__<extracted|fragemented>__<TRA|TRB|TRG|IGH|IGK|IGL>.<fasta|fa|fna|bed>"
        )

    return {
        "sample": match.group("sample"),
        "region": match.group("region"),
        "path": str(path),
        "basename": path.name,
    }


def load_sample_file_table(ref, run_config):
    """
    Find sample FASTAs and BEDs and match by sample/region.

    Each sample/region must have exactly one FASTA and one BED.
    """

    sample_fasta_path = Path(run_config["sample_fasta_path"])
    sample_bed_path = Path(run_config["sample_bed_path"])

    fasta_paths = sorted(
        list(sample_fasta_path.glob("*.fasta"))
        + list(sample_fasta_path.glob("*.fa"))
        + list(sample_fasta_path.glob("*.fna"))
    )

    bed_paths = sorted(
        sample_bed_path.glob("*.bed")
    )

    if not fasta_paths:
        raise ValueError(
            f"No sample FASTA files found in {sample_fasta_path}"
        )

    if not bed_paths:
        raise ValueError(
            f"No sample BED files found in {sample_bed_path}"
        )

    fasta_df = pd.DataFrame(
        parse_sample_region_file(path)
        for path in fasta_paths
    ).rename(
        columns={
            "path": "fasta",
            "basename": "fasta_basename",
        }
    )

    bed_df = pd.DataFrame(
        parse_sample_region_file(path)
        for path in bed_paths
    ).rename(
        columns={
            "path": "bed",
            "basename": "bed_basename",
        }
    )

    key_columns = ["sample", "region"]

    duplicate_fastas = fasta_df[
        fasta_df.duplicated(
            key_columns,
            keep=False
        )
    ]

    if not duplicate_fastas.empty:
        raise ValueError(
            "Multiple FASTA files found for the same sample and region:\n"
            + duplicate_fastas[
                key_columns + ["fasta"]
            ].to_string(index=False)
        )

    duplicate_beds = bed_df[
        bed_df.duplicated(
            key_columns,
            keep=False
        )
    ]

    if not duplicate_beds.empty:
        raise ValueError(
            "Multiple BED files found for the same sample and region:\n"
            + duplicate_beds[
                key_columns + ["bed"]
            ].to_string(index=False)
        )

    merged = fasta_df.merge(
        bed_df,
        on=key_columns,
        how="left",
        validate="one_to_one",
    )

    missing_beds = merged[
        merged["bed"].isna()
    ]

    if not missing_beds.empty:
        raise ValueError(
            "Some sample FASTA files do not have matching BED files:\n"
            + missing_beds[
                ["sample", "region", "fasta"]
            ].to_string(index=False)
        )

    merged.insert(
        0,
        "ref",
        ref
    )

    return merged


def load_reference_table(ref_name, run_config):
    """Find reference FASTA/BED pairs."""

    reference_path = Path(
        run_config["reference_path"]
    )

    fasta_paths = sorted(
        list(reference_path.glob("*.fasta"))
        + list(reference_path.glob("*.fa"))
        + list(reference_path.glob("*.fna"))
    )

    records = []

    for fasta in fasta_paths:

        match = re.match(
            r"^(?P<ref>.+)_(?P<region>TRA|TRB|TRG|IGH|IGK|IGL)"
            r"\.(?:fasta|fa|fna)$",
            fasta.name,
        )

        if not match:
            continue

        ref = match.group("ref")
        region = match.group("region")

        if ref != ref_name:
            continue

        records.append({
            "ref": ref,
            "region": region,
            "fasta": str(fasta),
            "bed": str(
                reference_path / f"{ref}_{region}.bed"
            ),
        })

    if not records:
        raise ValueError(
            f"No reference FASTA files found for ref={ref_name} "
            f"in {reference_path}"
        )

    ref_df = pd.DataFrame(records)

    duplicates = ref_df[
        ref_df.duplicated(
            ["ref", "region"],
            keep=False
        )
    ]

    if not duplicates.empty:
        raise ValueError(
            "Multiple reference FASTAs found for the same ref and region:\n"
            + duplicates.to_string(index=False)
        )

    missing_beds = ref_df[
        ~ref_df["bed"].apply(
            lambda path: Path(path).exists()
        )
    ]

    if not missing_beds.empty:
        raise ValueError(
            "Some reference FASTAs do not have matching BED files:\n"
            + missing_beds[
                ["ref", "region", "fasta", "bed"]
            ].to_string(index=False)
        )

    return ref_df


def reference_excel(wildcards):
    """Return Excel input for a reference."""

    try:
        return RUNS[wildcards.ref]["excel_input"]

    except KeyError:
        raise ValueError(
            f"Missing 'excel_input' for reference {wildcards.ref}"
        )


# --------------------------------------------------------------------
# Load metadata
# --------------------------------------------------------------------

sample_tables = []
reference_tables = []

for ref_name, run_config in RUNS.items():

    sample_tables.append(
        load_sample_file_table(
            ref_name,
            run_config
        )
    )

    reference_tables.append(
        load_reference_table(
            ref_name,
            run_config
        )
    )

df = pd.concat(
    sample_tables,
    ignore_index=True
)

ref_df = pd.concat(
    reference_tables,
    ignore_index=True
)

SAMPLES = sorted(
    df["sample"].unique()
)

SAMPLE_REGIONS = sorted(
    df["region"].unique()
)

REF_REGIONS = sorted(
    ref_df["region"].unique()
)

REGIONS = sorted(
    set(SAMPLE_REGIONS) & set(REF_REGIONS)
)

REF_REGION_PAIRS = sorted(
    set(
        map(
            tuple,
            df[["ref", "region"]]
            .drop_duplicates()
            .to_numpy()
        )
    )
    &
    set(
        map(
            tuple,
            ref_df[["ref", "region"]]
            .drop_duplicates()
            .to_numpy()
        )
    )
)

if not REGIONS:
    raise ValueError(
        "No shared regions were found between samples and reference.\n"
        f"Sample regions: {SAMPLE_REGIONS}\n"
        f"Reference regions: {REF_REGIONS}"
    )


# --------------------------------------------------------------------
# Input functions
# --------------------------------------------------------------------

def sample_row(wildcards):
    """Return one sample/reference/region row."""

    subset = df[
        (df["ref"] == wildcards.ref)
        & (df["sample"] == wildcards.sample)
        & (df["region"] == wildcards.region)
    ]

    if len(subset) != 1:
        raise ValueError(
            f"Expected one row for sample={wildcards.sample}, "
            f"ref={wildcards.ref}, "
            f"region={wildcards.region}; "
            f"found {len(subset)}"
        )

    return subset.iloc[0]


def sample_fasta(wildcards):
    return sample_row(wildcards)["fasta"]


def sample_bed(wildcards):
    return sample_row(wildcards)["bed"]


def reference_row(wildcards):
    """Return one reference/region row."""

    subset = ref_df[
        (ref_df["ref"] == wildcards.ref)
        & (ref_df["region"] == wildcards.region)
    ]

    if len(subset) != 1:
        raise ValueError(
            f"Expected one reference row for "
            f"ref={wildcards.ref}, "
            f"region={wildcards.region}; "
            f"found {len(subset)}"
        )

    return subset.iloc[0]


def reference_fasta(wildcards):
    return reference_row(wildcards)["fasta"]


def reference_bed(wildcards):
    return reference_row(wildcards)["bed"]


def alignment_summaries(wildcards):
    """Return all BLAST summaries for one reference/region."""

    subset = df[
        (df["ref"] == wildcards.ref)
        & (df["region"] == wildcards.region)
    ]

    if subset.empty:
        raise ValueError(
            f"No samples found for "
            f"ref={wildcards.ref}, "
            f"region={wildcards.region}"
        )

    return [
        (
            f"results/analysis/{wildcards.ref}_{wildcards.region}/"
            f"{row.sample}_{wildcards.ref}_{wildcards.region}/"
            "blast/alignments_summary.tsv"
        )
        for row in subset.itertuples(index=False)
    ]

def trdd_summaries(wildcards):
    """Return all BLAST summaries for one reference/region."""

    subset = df[
        (df["ref"] == wildcards.ref)
        & (df["region"] == wildcards.region)
    ]

    if subset.empty:
        raise ValueError(
            f"No samples found for "
            f"ref={wildcards.ref}, "
            f"region={wildcards.region}"
        )

    return [
        (
            f"results/analysis/{wildcards.ref}_{wildcards.region}/"
            f"{row.sample}_{wildcards.ref}_{wildcards.region}/"
            "trdd/trdd_summary.tsv"
        )
        for row in subset.itertuples(index=False)
    ]

def reference_decision_summaries(wildcards):
    """Return decision and TRDD summaries separately."""

    regions = [
        region
        for ref, region in REF_REGION_PAIRS
        if ref == wildcards.ref
    ]

    return {
        "alignment_files": expand(
            "results/validate/{ref}_{region}/decision_summary.tsv",
            ref=wildcards.ref,
            region=regions,
        ),
        "trdd_files": expand(
            "results/validate/{ref}_{region}/trdd_summary.tsv",
            ref=wildcards.ref,
            region=regions,
        ),
    }


def sample_tracking_files(wildcards):
    """Return sample tracking files for one reference."""

    subset = df[
        df["ref"] == wildcards.ref
    ]

    if subset.empty:
        raise ValueError(
            f"No samples found for reference {wildcards.ref}"
        )

    return [
        (
            f"results/analysis/{row.ref}_{row.region}/"
            f"{row.sample}_{row.ref}_{row.region}/"
            "samples_files.txt"
        )
        for row in subset.itertuples(index=False)
    ]


# --------------------------------------------------------------------
# Wildcard constraints
# --------------------------------------------------------------------

wildcard_constraints:
    ref=regex_union(REFS),
    sample=regex_union(SAMPLES),
    region=regex_union(REGIONS),


# --------------------------------------------------------------------
# Rule all
# --------------------------------------------------------------------

rule all:
    input:
        # Decision summaries
        expand(
            "results/validate/{ref}_{region}/decision_summary.tsv",
            zip,
            ref=[
                ref for ref, region in REF_REGION_PAIRS
            ],
            region=[
                region for ref, region in REF_REGION_PAIRS
            ],
        ),
        expand(
            "results/validate/{ref}_final_decision_summary.tsv",
            ref=REFS
        ),
        # Final Excel reports
        expand(
            "results/validate/{ref}_annotation_report_all_refined.xlsx",
            ref=REFS,
        ),
        # Reference TRDD extraction
#        expand(
#            "results/validate/{ref}_{region}/trdd_summary.tsv",
#            zip,
#            ref=[
#                ref for ref, region in REF_REGION_PAIRS
#            ],
#            region=[
#                region for ref, region in REF_REGION_PAIRS
#            ],
#        ),



# --------------------------------------------------------------------
# Compare sample with reference
# --------------------------------------------------------------------

rule differences_vs_ref:
    input:
        samp_fa=sample_fasta,
        samp_bed=sample_bed,
        ref_fa=reference_fasta,
        ref_bed=reference_bed,
    output:
        cases_summary=(
            "results/analysis/{ref}_{region}/"
            "{sample}_{ref}_{region}/cases_summary.tsv"
        ),
        samples_files=(
            "results/analysis/{ref}_{region}/"
            "{sample}_{ref}_{region}/samples_files.txt"
        )
    params:
        outdir=(
            "results/analysis/{ref}_{region}/"
            "{sample}_{ref}_{region}"
        )
    conda:
        "envs/compare.yaml"
    shell:
        """
        mkdir -p {params.outdir}

        python scripts/barcode_similarity.py \
            --ref-fasta {input.ref_fa} \
            --ref-bed {input.ref_bed} \
            --sample-fasta {input.samp_fa} \
            --sample-bed {input.samp_bed} \
            --extract \
            --ref {wildcards.ref} \
            --region {wildcards.region} \
            --out-dir {params.outdir}

        printf "%s\\t%s\\t%s\\n" \
            "{wildcards.sample}" \
            "{wildcards.ref}" \
            "{wildcards.region}" \
            > {output.samples_files}
        """


# --------------------------------------------------------------------
# Copy sample files
# --------------------------------------------------------------------

rule copy_samples:
    input:
        samp_fa=sample_fasta,
        samp_bed=sample_bed,
    output:
        samp_fa="results/samples/region/{ref}/{sample}_{region}.fasta",
        samp_bed="results/samples/region/{ref}/{sample}_{region}.bed",
    shell:
        """
        mkdir -p results/samples/region/{wildcards.ref}

        cp {input.samp_fa} {output.samp_fa}
        cp {input.samp_bed} {output.samp_bed}
        """


# --------------------------------------------------------------------
# BLAST
# --------------------------------------------------------------------

rule blastn_subjects:
    input:
        rules.differences_vs_ref.output.cases_summary
    output:
        blast=(
            "results/analysis/{ref}_{region}/"
            "{sample}_{ref}_{region}/blast/blast_results.tsv"
        ),
        needle_candidates=(
            "results/analysis/{ref}_{region}/"
            "{sample}_{ref}_{region}/blast/needle_candidates.tsv"
        ),
    params:
        outdir=(
            "results/analysis/{ref}_{region}/"
            "{sample}_{ref}_{region}/blast"
        ),
        min_ident=85,
        min_cov=85,
        needle_min_cov=50,
        word_size=4,
        reward=1,
        penalty=-3,
        gapopen=5,
        gapextend=2,
        evalue=10000,
        dust="no",
        soft_masking="false",
    conda:
        "envs/blast.yaml"
    threads:
        1
    shell:
        """
        mkdir -p {params.outdir}

        python scripts/blastn_summary_split.py \
            {input} \
            --task blastn-short \
            --blast-output {output.blast} \
            --outdir {params.outdir} \
            --min-pident {params.min_ident} \
            --min-cov {params.min_cov} \
            --needle-min-cov {params.needle_min_cov} \
            --word-size {params.word_size} \
            --reward {params.reward} \
            --penalty {params.penalty} \
            --gapopen {params.gapopen} \
            --gapextend {params.gapextend} \
            --evalue {params.evalue} \
            --dust {params.dust} \
            --soft-masking {params.soft_masking} \
            --threads {threads} \
            --needle-candidates {output.needle_candidates}
        """


# --------------------------------------------------------------------
# Needle fallback
# --------------------------------------------------------------------

rule needle_fallback:
    input:
        candidates=rules.blastn_subjects.output.needle_candidates
    output:
        (
            "results/analysis/{ref}_{region}/"
            "{sample}_{ref}_{region}/blast/needle_results.tsv"
        )
    params:
        outdir=(
            "results/analysis/{ref}_{region}/"
            "{sample}_{ref}_{region}/blast"
        )
    conda:
        "envs/needle.yaml"
    shell:
        """
        python scripts/run_needle.py \
            {input.candidates} \
            --outdir {params.outdir} \
            --output {output}
        """


# --------------------------------------------------------------------
# Combine BLAST and Needle results
# --------------------------------------------------------------------

rule combine_alignment_results:
    input:
        blast=rules.blastn_subjects.output.blast,
        needle=rules.needle_fallback.output,
        candidates=rules.differences_vs_ref.output.cases_summary,
    output:
        (
            "results/analysis/{ref}_{region}/"
            "{sample}_{ref}_{region}/blast/alignments_summary.tsv"
        )
    shell:
        """
        python scripts/combine_alignment_results.py \
            --blast {input.blast} \
            --needle {input.needle} \
            --cases-summary {input.candidates} \
            --output {output}
        """

rule ref_trdd_check:
    input:
        ref_fa=reference_fasta,
        ref_bed=reference_bed,
        vdj_config=lambda wc: os.path.join(
            RUNS[wc.ref]["vdj_insights_source"],
            "tmp/config/config.yaml"
        ),
    output:
        "results/validate/{ref}_{region}/reference_trdd.tsv"
    conda:
        "envs/trdd.yaml"
    shell:
        """
        python scripts/trdd_ref.py \
            --ref_fasta {input.ref_fa} \
            --ref_bed {input.ref_bed} \
            --config {input.vdj_config} \
            -o {output}
        """

rule sample_trdd_ref:
    input:
        tsv=rules.ref_trdd_check.output,
        samp_fa=sample_fasta,
        samp_bed=sample_bed,
        alignments=rules.combine_alignment_results.output,
    output:
        (
            "results/analysis/{ref}_{region}/"
            "{sample}_{ref}_{region}/trdd/trdd_summary.tsv"
        )
    conda:
        "envs/trdd.yaml"
    shell:
        """
        python scripts/trdd_ref_validate.py \
            --alignment {input.alignments} \
            --reference_trdd {input.tsv} \
            --sample_fa {input.samp_fa} \
            --sample_bed {input.samp_bed} \
            -o {output}
        """





# --------------------------------------------------------------------
# Solve annotation discrepancies
# --------------------------------------------------------------------

rule solving_discripencies:
    input:
        alignments=alignment_summaries,
    output:
        "results/validate/{ref}_{region}/decision_summary.tsv"
    params:
        outdir="results/validate/{ref}_{region}"
    shell:
        """
        mkdir -p {params.outdir}

        python scripts/group_anlysis.py \
            --no-replace-tag \
            --fasta-output-dir {params.outdir} \
            -o {output} \
            {input.alignments}
        """

rule solving_trdd_discripencies:
    input:
        alignments=trdd_summaries,
    output:
        "results/validate/{ref}_{region}/trdd_summary.tsv"
    params:
        outdir="results/validate/{ref}_{region}"
    shell:
        """
        mkdir -p {params.outdir}
        awk 'NR == 1 || FNR > 1' {input} > {output}
        """

# --------------------------------------------------------------------
# Combine discrepancy summaries
# --------------------------------------------------------------------

rule combine_discripency_summaries:
    input:
        unpack(reference_decision_summaries)
    output:
        decision="results/validate/{ref}_final_decision_summary.tsv",
    conda:
        "envs/trdd.yaml"
    shell:
        """
        python scripts/combine_discrepancies.py \
            --trdd-files {input.trdd_files} \
            --alignment-files {input.alignment_files} \
            --output {output.decision}
        """


# --------------------------------------------------------------------
# Sample tracking
# --------------------------------------------------------------------

rule ran_samples:
    input:
        sample_tracking_files
    output:
        "results/validate/{ref}_sample_list.txt"
    shell:
        """
        printf "sample\\tref\\tregion\\n" > {output}
        cat {input} >> {output}
        """


# --------------------------------------------------------------------
# Apply decisions to Excel
# --------------------------------------------------------------------

rule writing_excel:
    input:
        decision=rules.combine_discripency_summaries.output,
        excel=reference_excel,
        samples=rules.ran_samples.output,
    output:
        temp(
            "results/validate/{ref}_annotation_report_all.xlsx"
        )
    shell:
        """
        python scripts/apply_decisions_excel.py \
            --decision-summary {input.decision} \
            --input-excel {input.excel} \
            --sample-list {input.samples} \
            --output-excel {output}
        """


# --------------------------------------------------------------------
# Apply naming logic
# --------------------------------------------------------------------

rule apply_naming_logic:
    input:
        report=rules.writing_excel.output
    output:
        "results/validate/{ref}_annotation_report_all_named.xlsx"
    params:
        library=lambda wc: str(
            Path(
                RUNS[wc.ref]["vdj_insights_source"]
            ) / "library" / "library.fasta"
        ),
        constant_library_arg=lambda wc: (
            "--constant-library "
            + str(
                Path(
                    RUNS[wc.ref]["constant_library"]
                )
            )
            if RUNS[wc.ref].get("constant_library")
            else ""
        ),
        original=reference_excel,
    conda:
        "envs/compare.yaml"
    shell:
        """
        python scripts/apply_naming_logic.py \
            --input {input.report} \
            --original {params.original} \
            --library {params.library} \
            {params.constant_library_arg} \
            --output {output}
        """


# --------------------------------------------------------------------
# Enrich VDJ-Insights results
# --------------------------------------------------------------------

rule enrich_vdj_insights:
    """Recalculate VDJ-Insights-derived fields on the refined report."""
    input:
        report="results/validate/{ref}_annotation_report_all_named.xlsx"
    output:
        "results/validate/{ref}_annotation_report_all_refined.xlsx"
    params:
        vdj_output=lambda wc: RUNS[wc.ref]["vdj_insights_source"],
        species=lambda wc: RUNS[wc.ref].get("species", "Homo sapiens"),
        receptor_type=lambda wc: RUNS[wc.ref].get("receptor_type", "TR"),
        vdj_config=lambda wc: os.path.join(
            RUNS[wc.ref]["vdj_insights_source"],
            "tmp/config/config.yaml"
        ),
        vdj_source=lambda wc: RUNS[wc.ref]["vdj_insights_path"],
    threads: 4
    conda:
        lambda wc: os.path.join(
            RUNS[wc.ref]["vdj_insights_path"],
            "vdj_insights/envs/vdj-insights_env.yaml"
        )
    log: "results/validate/{ref}_annotation_report_final.log"
    shell:
        """
        python scripts/enrich_vdj_insights.py \
            --input {input.report} \
            --vdj-output {params.vdj_output} \
            --vdj-source {params.vdj_source} \
            --output {output} \
            --species '{params.species}' \
            --receptor-type {params.receptor_type} \
            --config {params.vdj_config} \
            --threads {threads} 2> {log}
        """
