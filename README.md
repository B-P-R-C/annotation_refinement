# Region Analysis Snakemake Pipeline

A Snakemake-based refinement pipeline for detecting and annotating gene fragments within complex immune regions (e.g. T-cell receptor loci).

This README has been updated to reflect changes in the `ver3` Snakefile and configuration-driven inputs.

## Key changes in ver3

- The workflow is configured via `config/config_runs.yaml` and supports multiple named references (keys under `references`).
- Sample input filenames are no longer parsed from a simple underscore convention; instead the pipeline expects files produced by VDJ-insight extraction with the pattern:

```
<sample>__<left_gene>__<right_gene>__<contig>__extracted__<region>.<fasta|fa|fna|bed>
```

Example: `SampleA__TRAV1__TRAJ33__contig_1__extracted__TRA.fasta`.

- Reference FASTA/ BED discovery is done per-reference directory supplied in the config. References must be named like `{ref}_{region}.fasta` and `{ref}_{region}.bed` (e.g. `T2T-MMU8v1.0_TRA.fasta`).

- Outputs and intermediate directories were reorganised. Notable paths:
  - Copied sample files: `results/samples/region/{ref}/{sample}_{region}.fasta` and `.bed`
  - Analysis per comparison: `results/analysis/{ref}_{region}/{sample}_{ref}_{region}/...`
  - BLAST outputs: `.../blast/blast_results.tsv`, `.../blast/needle_candidates.tsv`, `.../blast/alignments_summary.tsv`
  - Validation/grouping outputs: `results/validate/{ref}_{region}/decision_summary.tsv`
  - Final Excel report per reference: `results/validate/{ref}_annotation_report_all.xlsx`

- The pipeline now requires an `excel_input` path per reference in the config (used for producing the final annotated Excel report).

## Input requirements

The pipeline requires, per named reference (see `config/config_runs.yaml`):

- reference_path: directory containing reference FASTA/BED files named `{ref}_{region}.fasta` / `{ref}_{region}.bed`
- sample_fasta_path: directory containing sample FASTA files (extracted files from VDJ-insight)
- sample_bed_path: directory containing sample BED files (matching extracted FASTA filenames)
- excel_input: path to an input Excel file used to produce the final annotation report for that reference

Allowed regions scanned by the workflow: TRA, TRB, TRG.

Example `config/config_runs.yaml` snippet:

```yaml
references:
  T2T-MMU8v1.0:
    reference_path: /path/to/references/T2T-MMU8v1.0/
    sample_fasta_path: /path/to/samples/extracted/fasta/
    sample_bed_path: /path/to/samples/extracted/bed/
    excel_input: /path/to/input/T2T-MMU8v1.0_input.xlsx
```

Note: the pipeline will validate that each sample/region pair has exactly one FASTA and one BED and that each reference FASTA has a matching BED.

## File / filename expectations

- Sample files (FASTA/BED) must match the regex used by the Snakefile:

```
^(?P<sample>.+?)__.+?__.+?__.+?__extracted__(?P<region>TRA|TRB|TRG)\.(?:fasta|fa|fna|bed)$
```

- Reference FASTA names must match:

```
(?P<ref>.+)_(?P<region>TRA|TRB|TRG)\.(?:fasta|fa|fna)
```

and the corresponding BED must be named `{ref}_{region}.bed`.

## Outputs

For each comparison between a sample and a reference region the pipeline creates an analysis directory:

results/analysis/{ref}_{region}/{sample}_{ref}_{region}/
- cases_summary.tsv            (discrepancy cases extracted by barcode_similarity)
- blast/
  - blast_results.tsv         (BLAST summary for the case set)
  - needle_candidates.tsv     (candidates for Needleman–Wunsch fallback)
  - alignments_summary.tsv    (combined BLAST + needle alignments)

The pipeline also writes grouped validation outputs to:

results/validate/{ref}_{region}/decision_summary.tsv

and produces a per-reference Excel report:

results/validate/{ref}_annotation_report_all.xlsx

Sample files are copied for convenience to:

results/samples/region/{ref}/{sample}_{region}.fasta
results/samples/region/{ref}/{sample}_{region}.bed

Final refined BED output (if/when produced by downstream decision-application scripts) is expected under a `results/finals/` hierarchy (previous README references); the current ver3 workflow focuses on producing decision summaries and the Excel report.

## Pipeline steps (high level)

- differences_vs_ref: runs barcode_similarity to compare reference and sample annotations and extract discrepancy cases (produces `cases_summary.tsv` and extracted sequence files).
- copy_samples: copies sample FASTA/BED into `results/samples/region/{ref}` for easier look-up.
- blastn_subjects: runs BLAST-based summary and splits results, producing BLAST and needle candidate tables.
- needle_fallback: runs Needleman–Wunsch alignments on candidates when needed.
- combine_alignment_results: merges BLAST and needle results into `alignments_summary.tsv`.
- solving_discripencies: groups cases with shared flanking genes and writes decision summaries and validation FASTAs.
- combine_discripency_summares and writing_excel: aggregate region-level decision summaries into a per-reference TSV and create the final Excel report using the provided `excel_input`.

## Annotation decision rules

The existing decision thresholds and classifications remain as a guide in the pipeline. Briefly:

- Exact Match: 100% coverage and 100% identity
- Variant: >95% coverage and >95% identity (no automatic change)
- Not Matched: <70% coverage (no automatic change)

These thresholds are applied during BLAST/needle evaluation and grouping; final decisions are emitted in the `decision_summary.tsv` files.

## Running the workflow

Ensure `config/config_runs.yaml` is populated and then run (example):

```bash
snakemake -s annotation_refinement.smk --cores 8 --use-conda
```

The pipeline will inspect the `references` mapping in the config and run the rules for all configured references and regions that have matching sample and reference files.

## Notes / ideas

- The Snakefile now uses pandas to validate input files strictly — ensure your sample extraction step produces exactly one FASTA and one BED per sample/region.
- Consider using a single directory for both FASTA and BED sample extracts (the pipeline currently expects separate `sample_fasta_path` and `sample_bed_path` per run config).

---

If you'd like, I can also:
- Update the README to include example outputs (snippets) from a real run, or
- Add an example `config/config_runs.yaml` file into the repo (on branch `ver3`) to make it easier for users to get started.
