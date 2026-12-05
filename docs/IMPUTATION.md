# Imputation input (step 05) and the eQTLGenImpute pipeline

## Which pipeline and why

LL-NEXT uses the **eQTLGenImpute** Nextflow pipeline (phasing with Eagle, imputation with Minimac4, reference panel 1000 Genomes
30x on GRCh38), the same one that was used for the batch 1+2 re-imputation with HLA.

The reason: the low-depth whole-genome genotypes that are called from the metagenomes (GLIMPSE2) use the 1000G 30x panel on GRCh38.
An imputation route based on a GRCh37 reference panel (HRC) would not be in line with them. Output of eQTLGenImpute is on GRCh38.

## What step 05 does

`05_prepare_imputation_input.sh` does **not** submit anything. It:

1. copies the final PLINK set (`${FINAL_PREFIX}`) and the pedigree into `${IMPUTE_WORK}/input/` as `${IMPUTE_INPUT_PREFIX}.{bed,bim,fam}`, `pedigree_info.txt` and `pedigree_info.no_fid.txt` (the same pedigree with the family ID set to 0);
2. links the pipeline folder and the `hg38` reference from `${IMPUTE_PIPELINE_DIR}` (nothing there is copied or changed);
3. writes `${IMPUTE_WORK}/submit.sh`: one Slurm job that starts Nextflow with the Slurm and Singularity profiles.

It refuses to overwrite an existing `input` folder; move an old one aside first.

## Settings of the run

`--genome_build GRCh37` is the build of the array data. The pipeline lifts the positions to GRCh38 itself (a `crossmap` step), harmonizes them with the 30x reference
(`harmonize_hg38`, `vcf_fixref_hg38`), filters before imputation, phases (`eagle_prephasing`) and imputes (`minimac_imputation`).

Before submitting, compare the generated `submit.sh` with the one of the earlier run. Check that:

- the container images are in the pipeline's `singularity_img/` folder (the pipeline's `nextflow.config` takes the cache from there). Compute nodes may have no internet access, so images that are not cached would have to be downloaded beforehand on the login node;
- the input folder holds the new samples (check the number of lines in the `.fam`).

## The sample set matters

Imputation depends on the set of samples. Adding a sample after the run means imputing again; removing one afterwards does not.
Settle the sample list before submitting. A genotype that is doubtful but belongs to a real person can be kept and flagged, and removed later if needed.

## After imputation

1. Read the pipeline's own report (`output/Report_ImputationQc.html`). It compares the allele frequencies of the imputed data with the reference panel. In the LL-NEXT run it counted about 10.5 million compared variants (MAF > 0.01), a correlation of 0.993 with the European reference frequencies and 22 "very suspicious" variants (R2 > 0.4, frequency above 0.8 against below 0.2 in the reference or the reverse), which matched the report of the earlier batch 1+2 run (21).
2. Filter the variants with step 06 ([QC_STEPS.md](QC_STEPS.md)). The imputed VCFs hold dosage (`DS`), genotype (`GT`) and posterior (`GP`) fields and `R2` in the INFO column (`ER2` only for typed variants).
3. The alignment with the GLIMPSE genotypes (same build, allele and strand harmonization, INFO and MAF filters) is not part of this repository yet.

If the run stops at the very end in the report step (`compare_MAF`) because the container cannot read the report template, check whether the pipeline folder is a link into another user's folder. In the LL-NEXT run the imputation itself had finished; making a real copy of the pipeline folder in the run folder and re-submitting with `-resume` ran only the report step.
