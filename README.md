# Annotation Refinement Pipeline

Accurate annotation of small gene fragments is often challenging. This refinement workflow leverages a reference genome to identify missing fragments and remove incorrectly annotated ones. The approach compares the ordered gene content of sample and reference BED files, records insertions and deletions, and generates a decision summary indicating whether each gene should be added to or removed from the VDJ-Insight output. The resulting decisions are then applied to the VDJ-Insight Excel annotation report.

The current workflow supports the `TRA`, `TRB`, and `TRG` regions. This pipeline has been tested on human and macaque samples.

## Requirements

- Snakemake with Conda integration
- Conda or Mamba
- Python packages available to the Snakemake runner: `pandas` and `openpyxl`

BLAST+, EMBOSS, Biopython, MAFFT, and the other rule-specific dependencies are defined in `envs/` and are installed automatically when `--use-conda` is used.

## Configure a run

The Snakefile reads `config/config.yaml`, which contains the paths to the reference and sample FASTA/BED files as well as the VDJ-Insight Excel output.

Define each reference under the `references` key and provide the required paths as follows:

```yaml
references:
  Name_of_Reference:
    reference_path: "/path/to/references"
    vdj_insights_path: "/path/to/VDJ-Insights"
    vdj_insights_source: "/path/to/VDJ-Insights_results"
    constant_library: "/path/to/VDJ-Insights/library_constant.fasta"
    species: "Species"
    receptor_type: "TR"
    sample_fasta_path: "/path/to/VDJ-Insights/region"
    sample_bed_path: "/path/to/VDJ-Insights/BED"
    excel_input: "/path/to/vdj_insight_excel_report.xlsx"

```

Multiple reference entries may be supplied. Each entry has its own reference, sample, and Excel inputs and produces an independent final report.

### Configuration fields

| Field               | Description                                                                                                                                  |
|---------------------|----------------------------------------------------------------------------------------------------------------------------------------------|
| `reference_path`    | Directory containing reference FASTA and BED files.                                                                                          |
| `vdj_insights_path` | VDJ-Insights directory for running scripts.                                                                                     |
| `vdj_insights_source` | Existing VDJ-Insights result directory used for enrichment.                                                                                     |
| `constant_library`  | Optional IMGT constant-region FASTA containing exon records. Including `EX1` within the C-region names to show which exons are reperesented. |
| `species`           | Species name used by the VDJ-Insights functionality and CDR modules.                                                                         |
| `receptor_type`     | VDJ-Insights receptor type: `TR` or `IG`.                                                                                                    |
| `sample_fasta_path` | Directory containing VDJ-Insight extracted-region FASTA files.                                                                               |
| `sample_bed_path`   | Directory containing the matching extracted-region BED files.                                                                                |
| `excel_input`       | VDJ-Insight Excel annotation report to refine. The first worksheet is used.                                                                  |



If `library/library_constant.fasta` exists below `vdj_insights_source`, constant
segments (`Segment == C`) are matched against exon-spliced IMGT constant
alleles. The report includes `Target constant merged sequence` and
`Library constant merged sequence`, containing the merged exon sequences used
for the comparison. All exon rows belonging to one constant part receive the
same resolved allele name. If an expected exon is absent, the target merged
sequence contains a marker such as `[EX2_missing]`; this marker does not enter
the nucleotide alignment calculations.

## Input naming and validation

### Sample FASTA and BED files

Sample files must follow the VDJ-insights extracted-region naming convention:

```text
<sample>__<left_gene>__<right_gene>__<contig>__extracted__<region>.<extension>
```

For example:

```text
Monkey1_trio_hap1__OR10G3__DAD1__CM111665.2_RagTag__extracted__TRA.fasta
Monkey1_trio_hap1__OR10G3__DAD1__CM111665.2_RagTag__extracted__TRA.bed
```

The sample identifier is defined as the portion preceding the first `__`; haplotype information should therefore be included there when needed. Supported FASTA extensions are `.fasta`, `.fa`, and `.fna`. BED files must end in `.bed`.

Files are paired by `(sample, region)`, not by their full basename. For each configured reference, every sample FASTA must have exactly one matching BED file, and duplicate FASTA or BED entries for the same `(sample, region)` are rejected.

### Reference FASTA and BED files

Reference files must use:

```text
<reference>_<region>.fasta
<reference>_<region>.bed
```

The FASTA extension may also be `.fa` or `.fna`; the BED extension is always `.bed`. Examples:

```text
T2T-MMU8v1.0_TRA.fasta
T2T-MMU8v1.0_TRA.bed
T2T-MMU8v1.0_TRB.fasta
T2T-MMU8v1.0_TRB.bed
```

Only regions present in both the sample and reference inputs are processed.

## Run the workflow

Run all configured references from the repository directory. The Snakefile
uses `config/config.yaml` by default; use `--configfile` to select another
configuration:

```bash
snakemake --snakefile annotation_refinement.smk \
  --cores 8 \
  --use-conda
```

Inspect the planned jobs without running them:

```bash
snakemake --snakefile annotation_refinement.smk \
  --cores 8 \
  --use-conda \
  --dry-run
```

To use a different run configuration without editing the Snakefile, override the config file on the command line:

```bash
snakemake --snakefile annotation_refinement.smk \
  --cores 8 \
  --use-conda \
  --configfile /path/to/config.yaml
```

## Output layout

Outputs are written below `results/`:

```text
results/
├── analysis/
│   └── <reference>_<region>/
│       └── <sample>_<reference>_<region>/
│           ├── bed_alignment.tsv
│           ├── cases_summary.tsv
│           ├── cases/
│           │   ├── <sample>_caseNNNN_ref_samp_original.bed
│           │   ├── <sample>_caseNNNN_regions.fa
│           │   └── <sample>_caseNNNN_target_genes.fa
│           └── blast/
│               ├── <sample>_caseNNNN.blast.tsv
│               ├── blast_results.tsv
│               ├── needle_candidates.tsv
│               ├── needle_results.tsv
│               └── alignments_summary.tsv
└── validate/
    ├── <reference>_<region>/
    │   ├── decision_summary.tsv
    │   ├── <grouped-case>.fa
    │   └── <grouped-case>.bed
    ├── <reference>_final_decision_summary.tsv
    └── <reference>_annotation_report_all_refined.xlsx
```

The final `_refined.xlsx` workbook contains the refined updated report,
followed by added and removed annotation sheets. It does not copy the original
report as a separate worksheet. The refined sheets contain the notebook's
library-based naming and alignment statistics as well as
functionality, leader/L-PART, RSS, and CDR1/CDR2 fields. The original
VDJ-Insights run and the non-enriched refined workbook are not modified.

Key outputs are:

- `bed_alignment.tsv`: full ordered annotation comparison.
- `cases_summary.tsv`: discrepancies and paths to the extracted case data.
- `blast_results.tsv`: BLAST-only results for all discrepancy rows.
- `needle_candidates.tsv`: rows selected for Needle refinement.
- `needle_results.tsv`: parsed Needle results joined by row identifier.
- `alignments_summary.tsv`: final per-sample alignment calls after combining BLAST and Needle.
- `decision_summary.tsv`: per-reference/per-region calls and proposed actions.
- `<reference>_final_decision_summary.tsv`: region-level decisions for a reference combined into a single table.
- `<reference>_annotation_report_all.xlsx`: the refined Excel report and the final output of the workflow.


## Alignment calls and decisions

BLAST is run with `blastn-short`. Rows with BLAST coverage between 85% (inclusive) and less than 100% are passed to Needle. Needle is used as a second-pass refinement for borderline BLAST hits: when a query is partially aligned but still within the plausible match range (typically 85–99% coverage), local Needle alignment resolves whether the annotation is a near-identical variant or a true discrepancy. In the combined alignment summary, calls are assigned as follows:

| Verdict | Final criteria |
|---|---|
| `IDENTICAL` | Reference and target lengths are equal, with 100% identity and 100% coverage. |
| `VARIANT` | Coverage is at least 90% and identity is at least 85%, but the exact-match criteria are not met. |
| `DIVERGENT` | Coverage is at least 90% and identity is below 85%. |
| `MISSING` | Required metrics are absent, lengths are invalid, or coverage is below 90%. |

The grouping stage translates supported discrepancy calls into actions:

| Discrepancy | Verdict | `further_action` |
|---|---|---|
| Reference gene absent from sample (`delete`) | `IDENTICAL` or `VARIANT` | `add_to_sample` |
| Sample gene absent from reference (`insert`) | `IDENTICAL` | `remove_from_sample` |
| Sample gene absent from reference (`insert`) | `VARIANT` | `no_action` |
| Gene belongs to a flanking-gene family | Any | `same_as_flanking` |
| Any other combination | Any | `no_action` |

When applying the Excel refinement, if the gene annotated from VDJ-Insights share the same coordinates with any genes marked as `replace>insert` or `replace>delete` from annotation refinement then the original gene is retained.
