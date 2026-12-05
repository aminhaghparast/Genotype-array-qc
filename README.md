# genotype-array-qc

Quality control of Illumina genotyping-array data for a cohort that is genotyped in several batches, from raw IDAT files
to one merged, QC'd PLINK set that is ready for imputation. Built for LL-NEXT (GSA array, three batches); the scripts are
written so that another batch or cohort only needs a new `config.sh`.

The QC logic follows the scripts that were used for batches 1 and 2 (`run_genotypeQC_iteration1.sh` and
`run_genotypeQC_iteration2.sh`, D. Zhernakova). The R helpers in `scripts/` carry the initials EL and RAG in their headers.
What was changed compared with those scripts is listed in [docs/QC_STEPS.md](docs/QC_STEPS.md).

**Status.** Steps 00–06 have been run on the cluster for LL-NEXT batch 3, merged with batches 1+2 and imputed together
([docs/EXAMPLE_RUN_batch3.md](docs/EXAMPLE_RUN_batch3.md)). It has not been run on any other cohort or cluster. Known gaps are in
[docs/KNOWN_LIMITATIONS.md](docs/KNOWN_LIMITATIONS.md).

## The idea in one picture

```
 new batch (IDAT)                      earlier batches (already QC'd, mix-ups fixed)
      |                                              |
 00a stage IDATs                                     |
 00  IDAT -> GTC -> VCF                              |
 01  pass 1: QC of the new batch alone               |
      |                                              |
      +----------------- 02 merge + KING ------------+
                              |
                  MANUAL: decide which samples are swapped / wrong
                              |
                 03 pass 2: QC again on ALL batches together  ->  final PLINK set
                              |
              04 PCA (ancestry flags, removes nothing)
                              |
              05 prepare input for imputation (eQTLGenImpute)
                              |
                   imputation (eQTLGenImpute, one Slurm job)
                              |
              06 post-imputation filtering (R2, MAF, HWE) -> PLINK set
```

## Steps

| Step | Script | What it does | Manual part after it |
|---|---|---|---|
| – | `stage_reference.sh` | once, on the login node: copies the files of the earlier batches next to the new work and links plink2 | |
| 0a | `00a_stage_idats.sh` | copies the IDATs to a readable folder under temporary names | |
| 0 | `00_convert_idat_to_vcf.sh` | IDAT → GTC (IAAP) → VCF (gtc2vcf), indel probes dropped, multiallelic records split | |
| 1 | `01_pass1_new_batch.sh` | QC of the new batch alone: call rate, duplicate positions, MAF/HWE, heterozygosity, relatedness input, chrX, sex check | look at `plots/` and `X_QC/sex.flagged` |
| 2 | `02_merge_relatedness.sh` | merges with the earlier batches, applies cohort IDs and pedigree, runs KING | **decide which samples to exclude** → `fix_mixups/samples_to_exclude.txt` |
| 3 | `03_pass2_merged.sh` | applies the decisions, puts the HLA region back, second QC round on all batches, Mendel errors, founder HWE | |
| 4 | `04_pca.sh` | PCA against 1000 Genomes; flags non-European samples and outliers, removes none | |
| 5 | `05_prepare_imputation_input.sh` | builds the input folder for the eQTLGenImpute pipeline; does not submit | review `submit.sh`, then submit |
| 6 | `06_post_imputation_qc.sh` | after imputation: keeps variants with R2 > 0.4, MAF > 0.05, HWE p > 1e-4, missingness < 5% (per chromosome), merges them into one PLINK set and adds parents and sex; removes no sample | check the counts; thresholds to be agreed in your group |

What each step does, with thresholds and the reason for each filter: [docs/QC_STEPS.md](docs/QC_STEPS.md).
How the imputation input is used: [docs/IMPUTATION.md](docs/IMPUTATION.md).

## How to use it

1. **Get the participant-level files** from the data manager and put them in `${InputDir}`: the pedigree of all batches
   (`pedigree_info_all.txt`) and the sample renaming (`sample_renaming.txt`). Formats are in [templates/](templates/);
   `pedigree/build_pedigree.py` can build them from the cohort metadata.
2. **Make your config.** For LL-NEXT on the UMCG cluster: `cp config.llnext_nibbler.sh config.sh`. For anything else: edit
   `config.sh` and replace every `CHANGE_ME`; the scripts stop if one is left. Everything that differs between batches,
   clusters or users is in this one file, including the QC thresholds.
3. **Run the steps in order.** On Slurm, submit steps 01–05 like this (step 06 is shown in its own header):
   ```
   sbatch --job-name=qc_pass2 --time=12:00:00 --mem=32G --cpus-per-task=8 --output=logs_%x_%j.out \
          --wrap="bash /full/path/to/03_pass2_merged.sh"
   ```
   Use the full path and `--wrap`. On most Slurm setups a script submitted directly runs from a copy in Slurm's spool folder,
   and then it cannot find `config.sh` or the R helpers. (This is how step 03 was submitted in the LL-NEXT run, with the resources
   shown above.) Step 00 only needs the config, so it can also be submitted directly with
   `--export=ALL,QC_CONFIG=/path/to/config.sh`. To use a config that is not next to the scripts, set `QC_CONFIG=/path/to/config.sh`.
   Step 05 only prepares a folder; the imputation job it writes (`submit.sh`) is submitted from inside that folder.
   Step 06 runs as a Slurm array of 22 chromosome jobs followed by one merge job; the exact `sbatch` lines are in the header of the script.
   Step 01 can also be run section by section with `submit_section.sh`.
4. **Do the manual part after step 02** (below). Nothing continues automatically past it.
5. **Check every step** before starting the next: the log, the sample and variant counts, the plots.

## The manual part after step 02

KING (`famCheck_genotypeQC.kin0`) reports every pair of samples that look related. Compare it with the pedigree:

- an identical pair (kinship about 0.5) that the pedigree does not predict is a duplicate or a swap;
- a parent–offspring or sibling pair that the pedigree does not predict, or a recorded pair that KING does not see, is a possible mix-up;
- identical twins and duplicates look the same to KING; the pedigree has to tell them apart.

Other data helps to decide who is right, for example the sex recorded versus the sex of the genotype, or genotypes
from another source for the same person. Write the result to `samples_to_exclude.txt` (and `relabel.txt` if an ID has to change).
Record the reason for every decision, for example in a table like [templates/DECISIONS.example.tsv](templates/DECISIONS.example.tsv).

If a decision is not certain, think about what it costs. Imputation depends on the set of samples: adding a sample later means
imputing again, while removing one afterwards does not. A doubtful but real genotype can therefore be kept and flagged.

## Requirements

PLINK 1.9 and PLINK 2, bcftools (1.16 used) with the gtc2vcf plugin, Illumina IAAP CLI (step 00), KING (2.3.2 used for batch 3),
R with tidyverse, optparse, data.table, gridExtra, ggrepel, viridis and readxl, Python 3 (standard library only, for the pedigree builder), Nextflow and Singularity for the imputation.
Module names and paths are in the config.

## What is not in this repository

No participant data: no genotypes, no sample IDs, no pedigree, no per-sample decisions. `.gitignore` blocks the usual file
names, but check before every commit. The PCA reference (1000 Genomes common SNPs as PLINK files `thg.*` and the 1000G panel file) is not
created by any script here; `04_pca.sh` expects it in `PCAREF`.

## Folder content

```
config.sh                    template config (edit, replace CHANGE_ME)
config.llnext_nibbler.sh     the values used for LL-NEXT batch 3 on the UMCG cluster
00a..06 *.sh                 the steps
stage_reference.sh           one-off staging of the earlier batches
submit_section.sh            run one section of step 01 as its own job
scripts/                     R helpers called by the steps
pedigree/build_pedigree.py   builds pedigree and renaming files from metadata
templates/                   formats of the participant-level files, fake IDs only
docs/                        QC_STEPS, IMPUTATION, EXAMPLE_RUN_batch3, CONVERSION_VALIDATION, KNOWN_LIMITATIONS
```

## Credit

Original QC scripts: D. Zhernakova (batches 1+2), based on R helpers by EL and RAG. Adaptation for batch 3, merging and imputation input: LL-NEXT genotype QC work, 2026 (add the maintainer's name here).
