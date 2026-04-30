# Region Analysis Snakemake Pipeline

This repository contains a Snakemake workflow for comparing macaque sample regions against a reference genome region.

The pipeline expects sample FASTA files, sample BED files, reference FASTA files, and reference BED files. It compares each sample to the selected reference, runs BLAST summaries, and resolves discrepancies.

---

## Input Files

The workflow uses three input directories:

```python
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

The matching BED file must be:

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
Sample1_hap1_T2T-MMU8v1.0_TRA/
├── bed_alignment.tsv
├── cases_summary.tsv
├── cases/
│   ├── Sample1_hap1_case0001_ref_samp_original.bed
│   ├── Sample1_hap1_case0001_regions.fa
│   ├── Sample1_hap1_case0001_target_genes.fa
│   ├── Sample1_hap1_case0002_ref_samp_original.bed
│   ├── Sample1_hap1_case0002_regions.fa
│   └── Sample1_hap1_case0002_target_genes.fa
└── blast/
    ├── Sample1_hap1_case0001.blast.tsv
    ├── Sample1_hap1_case0002.blast.tsv
    └── blast_summary.tsv
```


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

## Running the Workflow

Run the full workflow with:

```bash
snakemake -s annotation_refinement.smk --cores 8 --use-conda
```
