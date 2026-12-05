#!/bin/bash
# ============================================================================
# config.sh  --  the ONLY file you need to edit for a new batch or a new cluster.
#
# Every step starts with:  source config.sh   (found next to the scripts, or set QC_CONFIG=/path/to/other_config.sh)
# Replace every CHANGE_ME below. The script stops with a message if one is left.
#
# LL-NEXT on the UMCG "nibbler" cluster: start from config.llnext_nibbler.sh instead (cp config.llnext_nibbler.sh config.sh).
# The variable SCRIPT_DIR (folder of the scripts) is set by every step before this file is read.
# ============================================================================

BATCH="CHANGE_ME"                  # short name of the NEW batch, e.g. batch3 (used in folder names)

# ---- locations ---------------------------------------------------------------
PROJECT_DIR="CHANGE_ME"            # writable working area that the compute nodes can read
TOOLS_DIR="${PROJECT_DIR}/tools"   # private bin folder (plink2 link) and downloaded tools
BASE="${PROJECT_DIR}/genotype_QC_${BATCH}"
InputDir="${BASE}/input"           # must contain merged.norm.vcf.gz (step 00 output) or merged.vcf.gz (not normalised)
QCDir="${BASE}/output"             # all results go here
codedir="${SCRIPT_DIR}/scripts"    # the sub_*.R helpers
SBATCH_DIR="${PROJECT_DIR}"        # some clusters only accept sbatch from a scratch/tmp folder; used by submit_section.sh

# ---- step 00: IDAT -> VCF ----------------------------------------------------
CONV_DIR="${PROJECT_DIR}/${BATCH}_conv"   # idat/ gtc/ logs/ and the VCF end up here (copy or link the VCF to ${InputDir})
IDAT_SRC="CHANGE_ME"               # folder with the batch IDATs, named <sample>_Grn.idat / <sample>_Red.idat
EXCLUDE_SAMPLES=""                 # comma-separated IDAT sample names to skip (failed array / no data); "" = none
IAAP_MODULE="CHANGE_ME"            # module with Illumina IAAP CLI (gencall)
GTC2VCF_MODULE="CHANGE_ME"         # module with bcftools + the gtc2vcf plugin (loaded after 'module purge')
BPM="CHANGE_ME"                    # array manifest (.bpm); use the same one as the earlier batches
EGT="CHANGE_ME"                    # cluster file (.egt); use the same one as the earlier batches
FASTA="CHANGE_ME"                  # reference FASTA of the array build (GRCh37 here)

# ---- batch-specific inputs (ask the data provider) -----------------------------
pedigree_ref="${InputDir}/pedigree_info_all.txt"   # no header: FID IID father mother sex -9; must list ALL batches (see templates/)
sample_renaming="${InputDir}/sample_renaming.txt"  # PLINK --update-ids format: old FID, old IID, new FID, new IID (see templates/)
intended_dup_samples_file=""                       # optional: intentional duplicate samples, no header; "" = none

# ---- earlier batches (copies made by stage_reference.sh) ----------------------------
STAGE_DIR="${PROJECT_DIR}/batch12_ref"
B12_SRC="CHANGE_ME"                # output folder of the earlier QC of batches 1+2 (source for stage_reference.sh)
B1_HLA_SRC="CHANGE_ME"             # folder with chr_6.{bed,bim,fam} of batch 1 BEFORE the HLA exclusion (4_Het of that run)
BATCH12_PASS1="${STAGE_DIR}/batch12_merged.no_mixups.no_PGx"             # earlier batches after QC and mix-up fixing (plink prefix, chr:pos ids)
BATCH12_CHRX="${STAGE_DIR}/chrX/chr_X_merged.no_PGx.no_mixups"           # chrX of the earlier batches after mix-up fixing
HLA_CHR6_BATCH1="${STAGE_DIR}/hla/chr_6.batch1"                          # chr6 files BEFORE the HLA exclusion, per batch
HLA_CHR6_BATCH2="${STAGE_DIR}/hla/chr_6.batch2"
HLA_CHR6_NEWBATCH="${QCDir}/4_Het/chr_6"
HLA_FROM=28477797; HLA_TO=35000000                                       # HLA window on chr6, GRCh37
sample_renaming_b12="${STAGE_DIR}/sample_renaming_b12.txt"               # renaming (to cohort ids) used for the earlier batches
NON_LLNEXT_REGEX="CHANGE_ME"       # extended regex of sample ids that are not cohort members and are dropped after merging; "" = skip

# ---- step 04: PCA reference ------------------------------------------------------
PCAREF="${STAGE_DIR}/pca"          # folder with thg.{bed,bim,fam} (1000G common SNPs) and integrated_call_samples_v3.20130502.ALL.panel

# ---- thresholds (the values used for batches 1+2) ------------------------------------
SAMPLE_MISS_LOW=0.20     # first sample call-rate filter  (call rate 80%)
SAMPLE_MISS_HIGH=0.01    # second filter                  (call rate 99%)
SNP_MISS_LOW=0.20
SNP_MISS_HIGH=0.01
HWE_P=1e-6               # all samples, per chromosome
MENDEL_FRAC=0.01         # marker removed if > 1% of the families with both parents genotyped show Mendel errors
FOUNDER_HWE_P_X=1e-4     # chrX founder HWE (autosomal founder HWE is only reported, as for batches 1+2)

# ---- final output name (step 03 writes it, step 05 reads it) ------------------------------
FINAL_PREFIX="CHANGE_ME"           # e.g. llnext_all_batches

# ---- step 05: imputation input (eQTLGenImpute) --------------------------------------------
IMPUTE_PIPELINE_DIR="CHANGE_ME"    # folder containing eQTLGenImpute/ (the pipeline) and hg38/ (reference); only linked, never changed
IMPUTE_WORK="${PROJECT_DIR}/imputation_input"
IMPUTE_INPUT_PREFIX="CHANGE_ME"    # file prefix of the PLINK input given to the pipeline
IMPUTE_COHORT_NAME="CHANGE_ME"     # --cohort_name of the pipeline
IMPUTE_JOB_NAME="Impute"
IMPUTE_GENOME_BUILD="GRCh37"       # build of the array data; the pipeline lifts it to GRCh38 itself

# ---- step 06: post-imputation filtering (variants only, no sample is removed) -----------------
# Recipe of the earlier imputed batches. These names start with PIQC_ on purpose: the QC thresholds above
# (for example HWE_P) must not leak into this step.
PIQC_IN="${IMPUTE_WORK}/output/postimpute"                  # imputation output: chr1..22.dose.vcf.gz
PIQC_OUT="${IMPUTE_WORK}/postimpute_filtered"
PIQC_PEDIGREE="${IMPUTE_WORK}/input/pedigree_info.no_fid.txt"   # written by step 05 (family ID 0)
PIQC_PREFIX="${IMPUTE_COHORT_NAME}.imputed.filtered"        # name of the final PLINK set
PIQC_R2_MIN=0.4          # imputation quality (Minimac R2)
PIQC_MAF_MIN=0.05
PIQC_HWE_P=1e-4          # founders; the pedigree is added after the filtering, so all samples count as founders
PIQC_GENO_MAX=0.05       # missing genotypes per variant
PIQC_MEMORY_MB=12000     # plink2 memory; keep it below the --mem of the job

# ---- KING (relatedness) -------------------------------------------------------------------
KING_BIN="${TOOLS_DIR}/king/king"  # path to the KING binary (used: 2.3.2 for batch 3; the version used for batches 1+2 is not known)

# ---- modules ------------------------------------------------------------------------------
PLINK_MODULE="CHANGE_ME"           # PLINK 1.9
PLINK2_MODULE="CHANGE_ME"          # PLINK 2 (stage_reference.sh links its plink2 into ${TOOLS_DIR}/bin)
R_MODULE="CHANGE_ME"               # R with tidyverse, optparse, data.table, gridExtra, ggrepel, viridis, readxl
BCFTOOLS_MODULE="CHANGE_ME"        # bcftools (1.16 used)
load_modules() {
  module load ${PLINK_MODULE}
  export PATH=${TOOLS_DIR}/bin:$PATH   # plink2
  module load ${R_MODULE}
  module load ${BCFTOOLS_MODULE}
}

# ---- stop early if something was left unset -------------------------------------------------
for _v in BATCH PROJECT_DIR IDAT_SRC IAAP_MODULE GTC2VCF_MODULE BPM EGT FASTA B12_SRC B1_HLA_SRC NON_LLNEXT_REGEX \
          FINAL_PREFIX IMPUTE_PIPELINE_DIR IMPUTE_INPUT_PREFIX IMPUTE_COHORT_NAME PLINK_MODULE PLINK2_MODULE R_MODULE BCFTOOLS_MODULE; do
  case "${!_v}" in *CHANGE_ME*) echo "config.sh: please set ${_v}" >&2; return 1 2>/dev/null || exit 1;; esac
done
unset _v
