import pandas as pd
from pathlib import Path

REFERENCE_PATH = "/data/Susan_project/macaque_analysis/references/"
SAMPLE_FASTA_PATH = "/data/Susan_project/macaque_analysis/region/"
SAMPLE_BED_PATH = "/data/Susan_project/macaque_analysis/BED/"

REF = "T2T-MMU8v1.0"

REFS, REF_REGIONS = glob_wildcards(REFERENCE_PATH + "{ref}_{region}.fasta")
SAMPLES, HAPS, REGIONS = glob_wildcards(SAMPLE_FASTA_PATH + "{sample}_{hap}_{region}.fasta")


print(REFS, REF_REGIONS)
print(SAMPLES, HAPS, REGIONS)

df = pd.DataFrame({"sample": SAMPLES, "hap": HAPS, "region": REGIONS}).drop_duplicates()

REGIONS = sorted(df["region"].unique().tolist())
SAMPLES = sorted(df["sample"].unique().tolist())
HAPS = sorted(df["hap"].unique().tolist())


def summaries_for_blast(wc):
    sub = df[df["region"].astype(str).str.strip() == wc.region]
    n = len(sub)

    return expand(
        "results/analysis/{{ref}}_{{region}}/{sample}_{hap}_{{ref}}_{{region}}/blast/blast_summary.tsv",
        zip,
        sample=sub["sample"].tolist(),
        hap=sub["hap"].tolist(),
    )

REGIONS = sorted(df["region"].unique().tolist())

wildcard_constraints:
	ref = "|".join(REFS),
	hap = "|".join(HAPS),


rule all:
    input:
        expand(
            "results/finals/{ref}_{region}/decision_summary.tsv",
            ref=REF,
            region=REGIONS,
        ),
        expand(
            "results/finals/{ref}_{region}/{sample}_{hap}_{region}_final.bed",
            zip,
            ref=[REF] * len(df),
            sample=df["sample"].tolist(),
            hap=df["hap"].tolist(),
            region=df["region"].tolist(),
        )



rule differences_vs_ref:
	input:
		samp_fa = SAMPLE_FASTA_PATH + "{sample}_{hap}_{region}.fasta",
		samp_bed = SAMPLE_BED_PATH + "{sample}_{hap}_{region}.bed",
		ref_fa = REFERENCE_PATH + "{ref}_{region}.fasta",
		ref_bed = REFERENCE_PATH + "{ref}_{region}.bed",
	output:
		"results/analysis/{ref}_{region}/{sample}_{hap}_{ref}_{region}/cases_summary.tsv"
	params:
		"results/analysis/{ref}_{region}/{sample}_{hap}_{ref}_{region}"
	conda:
		"envs/compare.yaml"
	shell:
		"""
		python scripts/barcode_similarity16.py --ref-fasta {input.ref_fa} --ref-bed {input.ref_bed} --sample-fasta {input.samp_fa} --sample-bed {input.samp_bed} --extract  --sample {wildcards.sample}_{wildcards.hap} --ref {wildcards.ref} --region {wildcards.region} --out-dir {params}
		"""


rule copy_samples:
	input:
		samp_fa = SAMPLE_FASTA_PATH + "{sample}_{hap}_{region}.fasta",
		samp_bed = SAMPLE_BED_PATH + "{sample}_{hap}_{region}.bed",
	output:
		samp_fa = "results/samples/region/{sample}_{hap}_{region}.fasta",
		samp_bed = "results/samples/region/{sample}_{hap}_{region}.bed",
	shell:
		"""
		cp {input.samp_fa} {output.samp_fa}
		cp {input.samp_bed} {output.samp_bed}
		"""


rule blastn_subjects:
	input:
		rules.differences_vs_ref.output,
	output:
		"results/analysis/{ref}_{region}/{sample}_{hap}_{ref}_{region}/blast/blast_summary.tsv"
	conda:
		"envs/blast.yaml"
	params:
		"results/analysis/{ref}_{region}/{sample}_{hap}_{ref}_{region}/blast/"
	threads: 4
	shell:
		"""
		python scripts/blastn_summary14.py {input} --task blastn-short --outdir {params}
		"""


rule solving_discripencies:
    input:
        summaries_for_blast
    output:
        "results/finals/{ref}_{region}/decision_summary.tsv"
    params:
    	"results/finals/{ref}_{region}/"
    shell:
        """
		python scripts/group_anlysis13.py --no-replace-tag --fasta-output-dir {params} -o {output} {input} 
        """


rule writing_bed:
	input:
		decision = rules.solving_discripencies.output,
		samp_bed = SAMPLE_BED_PATH + "{sample}_{hap}_{region}.bed",
	output:
		"results/finals/{ref}_{region}/{sample}_{hap}_{region}_final.bed"
	shell:
		"""
		python scripts/apply_decisions3.py --decision-summary {input.decision} --input-bed {input.samp_bed} --output-bed {output}
		"""
























