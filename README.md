# Region Analysis Snakemake Pipeline

A Snakemake-based refinement pipeline for detecting and annotating gene fragments within complex immune regions, such as T-cell receptor (TCR) loci.

The workflow compares genomic regions from sample assemblies against a selected reference region using corresponding FASTA and BED annotation files. It performs sequence alignments, generates BLAST-based summaries, and identifies annotation discrepancies between the sample and reference.


This pipeline has been tested on both human and macaque datasets.

## Features

* Comparative analysis between sample and reference regions
* Detection and annotation of genes using BLASTN
* Automated discrepancy detection between annotations
* Reproducible workflow implemented in Snakemake

---

## Input Requirements

The pipeline requires:

* Reference FASTA files
* Reference BED files
* Sample FASTA files
* Sample BED files


### Input File Pahts

The workflow uses three input directories:

```
REFERENCE_PATH = "/path/to/references/"
SAMPLE_FASTA_PATH = "/path/to/sample/fasta/"
SAMPLE_BED_PATH = "/path/to/sample/bed/"
```

You can change these paths at the top of the Snakefile.

---

## Important Naming Rule

The pipeline uses the filename to identify:

```text
{sample}_{haplotype}_{region}
```

Example:

```text
Sample1_hap1_TRA.fasta
```

Snakemake reads:

```text
sample = Sample1
hap    = hap1
region = TRA
```

The corresponding BED file must use the same naming convention:

```text
Sample1_hap1_TRA.bed
```

## Reference Files

Reference files must be in:

```text
REFERENCE_PATH
```

The reference FASTA files must be named as follows:

```text
{ref}_{region}.fasta
```

Example:

```text
T2T-MMU8v1.0_TRA.fasta
T2T-MMU8v1.0_TRB.fasta
```

The reference BED files must be named as follows:

```text
{ref}_{region}.bed
```

Example:

```text
T2T-MMU8v1.0_TRA.bed
T2T-MMU8v1.0_TRB.bed
```

The Snakefile finds reference files automatically.

## Output Files

The workflow generates a detailed analysis directory for each sample-reference comparison:

```
Sample_hap_reference_region/
├── bed_alignment.tsv
├── cases_summary.tsv
├── analysis/
│   ├── Sample1_hap1_case0001_ref_samp_original.bed
│   ├── Sample1_hap1_case0001_regions.fa
│   ├── Sample1_hap1_case0001_target_genes.fa
│   ├── Sample1_hap1_case0002_ref_samp_original.bed
│   ├── Sample1_hap1_case0002_regions.fa
│   └── Sample1_hap1_case0002_target_genes.fa
├── blast/
│   ├── Sample1_hap1_case0001.blast.tsv
│   ├── Sample1_hap1_case0002.blast.tsv
│   └── blast_summary.tsv
└── validate/
    ├── Reference_gene_flanking_genes_status_decision_group.fasta
    ├── Reference_gene_flanking_genes_status_decision_group.bed
    └── decision_summary.tsv
```

## Workflow Description

The pipeline processes each sample independently against the selected reference region. The full alignment between sample and reference annotations is written to:

```

bed_alignment.tsv
```

Annotation discrepancies, including insertions, deletions, and missing genes, are summarized in:


```
cases_summary.tsv
```


For each discrepancy case, the workflow extracts the relevant genomic regions and associated gene annotations using the provided FASTA and BED files.

BLASTN is then used to align target genes against both the reference and sample regions. The resulting alignment files are written to the blast/ directory.

When multiple samples are analyzed, the workflow attempts to group genes that share the same flanking genes to support downstream validation and comparative analysis.

The grouped validation results are written to the validate/ directory and can be imported into tools such as Geneious for manual inspection.



## Annotation Decision Rules

The following rules are used to determine annotation status:

* A gene must have at least 70% length coverage to be considered a valid match.
* If gene coverage is below 70%, the gene is classified as not matched.
* A perfect match requires:
* 100% sequence identity
* 100% coverage
* If coverage is greater than 95% and sequence identity is greater than 95%, the gene is classified as a variant.

Additional classification details and documentation will be added in future updates.



the perfect cases then it needs to have coverage and identity of 100%. If the length coverage of the gene is below 70% it considered not a match. If its coverage is above 95% with identity above 95% then it’s considered a variant. All this information will later be in the Documentation of course.



### File Descriptions

    bed_alignment.tsv: Contains all alignments between the sample and reference regions, including position mappings and alignment quality metrics.
    cases_summary.tsv: Documents any discrepancies found during the alignment analysis. When the sample and reference annotations differ, these cases are recorded here.
    
    cases/: For each discrepancy identified in the analysis, corresponding sequence data is extracted:
        *_ref_samp_original.bed: The original BED annotations for the case
        *_regions.fa: Extracted FASTA sequences for the region
        *_target_genes.fa: Target gene sequences extracted for this case
    blast/: Contains BLAST analysis results:
        Individual .blast.tsv files: BLAST output for each case with full alignment details
        blast_summary.tsv: Aggregated summary containing the top BLAST hit from each case for quick reference

The final BED files are written to:

```text
results/finals/{ref}_{region}/{sample}_{hap}_{region}_final.bed
```

## File Descriptions
bed_alignment.tsv

Contains all alignments between the sample and reference regions, including positional mappings and alignment quality metrics.

cases_summary.tsv

Summarizes annotation discrepancies identified during the comparison between the sample and reference annotations.

analysis/

For each discrepancy case, the workflow extracts supporting sequence and annotation data:

*_ref_samp_original.bed
Original BED annotations associated with the discrepancy case
*_regions.fa
Extracted FASTA sequences for the affected genomic region
*_target_genes.fa
Target gene sequences extracted for downstream BLAST analysis
blast/

Contains BLAST alignment results for each discrepancy case.

Individual .blast.tsv files
Full BLAST alignment results for each case
blast_summary.tsv
Summary table containing the top BLAST hit for each analyzed case
Final Output Files

The final refined BED annotations are written to:

results/finals/{ref}_{region}/{sample}_{hap}_{region}_final.bed



## Running the Workflow

Run the full workflow with:

```bash
snakemake -s annotation_refinement.smk --cores 8 --use-conda
```


---

## Logs:



## Ideas:

* Single directory for sample (fasta and bed)
* Clean up columns in final table.
