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

Post-imputation QC and the alignment with the GLIMPSE genotypes (same build, allele and strand harmonization, INFO and MAF filters) are not part of this repository yet.
