#!/bin/bash
# ============================================================================
# config.llnext_nibbler.sh -- the values used for LL-NEXT batch 3 on the UMCG "nibbler" cluster.
# Same variables as config.sh, filled in.  Use it with:  cp config.llnext_nibbler.sh config.sh
# (or:  export QC_CONFIG=$PWD/config.llnext_nibbler.sh).  Paths use ${USER}, so no personal path is hardcoded here.
# ============================================================================

BATCH="batch3"

# ---- locations ---------------------------------------------------------------
PROJECT_DIR="/groups/umcg-llnext/tmp02/${USER}"
TOOLS_DIR="${PROJECT_DIR}/tools"
BASE="${PROJECT_DIR}/genotype_QC_${BATCH}"
InputDir="${BASE}/input"           # must contain merged.norm.vcf.gz (step 00 output) or merged.vcf.gz (not normalised)
QCDir="${BASE}/output"             # all results go here
codedir="${SCRIPT_DIR}/scripts"
SBATCH_DIR="${PROJECT_DIR}"        # on nibbler, sbatch must be started from a /groups/*/tmp* directory

# ---- step 00: IDAT -> VCF (compute nodes cannot read /groups/*/prm0*, so the IDATs are staged into tmp) ----
CONV_DIR="${PROJECT_DIR}/${BATCH}_conv"
IDAT_SRC="/groups/umcg-llnext/prm03/processed/GSA_2026/sample"     # batch 3 IDATs, named <sample>_Grn.idat / _Red.idat
EXCLUDE_SAMPLES=""                 # one array failed in batch 3 and was excluded here by its sample name (list it when re-running)
IAAP_MODULE="IAAP/cli-rhel.6-x64-1.1.0"
GTC2VCF_MODULE="gtc2vcf/20251010_553eb30-GCCcore-13.3.0"           # after 'module purge'; also provides bcftools
BPM="/apps/data/GSAarray/GSAMD-24v3-0-EA_20034606_A1.bpm"          # same as the batch 1+2 job scripts (verified)
EGT="/apps/data/GSAarray/referentie_GSAMD_V3_20210115.egt"         # same name as batch 1+2 (content identity not verifiable)
FASTA="/apps/data/1000G/phase1/human_g1k_v37_phiX.fasta"

# ---- batch-specific inputs (from the data manager) -----------------------------
pedigree_ref="${InputDir}/pedigree_info_all.txt"
sample_renaming="${InputDir}/sample_renaming.txt"
intended_dup_samples_file=""

# ---- earlier batches (copies made by stage_reference.sh) ----------------------------
STAGE_DIR="${PROJECT_DIR}/batch12_ref"
B12_SRC="/groups/umcg-llnext/prm02/processed/LLNEXT_Genotypes/genotype_QC_Batch1_and_2/output"
B1_HLA_SRC="/groups/umcg-llnext/prm02/raw/NEXT_genotyping/genotypes/rawdata/Batch_1/general_qc/4_Het"
BATCH12_PASS1="${STAGE_DIR}/batch12_merged.no_mixups.no_PGx"
BATCH12_CHRX="${STAGE_DIR}/chrX/chr_X_merged.no_PGx.no_mixups"
HLA_CHR6_BATCH1="${STAGE_DIR}/hla/chr_6.batch1"
HLA_CHR6_BATCH2="${STAGE_DIR}/hla/chr_6.batch2"
HLA_CHR6_NEWBATCH="${QCDir}/4_Het/chr_6"
HLA_FROM=28477797; HLA_TO=35000000
sample_renaming_b12="${STAGE_DIR}/sample_renaming_b12.txt"
NON_LLNEXT_REGEX="Tx-longen|VAL|PGx|TAFI"      # sample ids of other studies in the same files

# ---- step 04: PCA reference ------------------------------------------------------
PCAREF="${STAGE_DIR}/pca"

# ---- thresholds (the values used for batches 1+2) ------------------------------------
SAMPLE_MISS_LOW=0.20
SAMPLE_MISS_HIGH=0.01
SNP_MISS_LOW=0.20
SNP_MISS_HIGH=0.01
HWE_P=1e-6
MENDEL_FRAC=0.01
FOUNDER_HWE_P_X=1e-4

# ---- final output name -------------------------------------------------------------------
FINAL_PREFIX="llnext_all_batches"

# ---- step 05: imputation input (eQTLGenImpute) ------------------------------------------------
IMPUTE_PIPELINE_DIR="/groups/umcg-llnext/tmp02/umcg-dzhernakova/imputation_with_HLA"   # pipeline + hg38 reference of the batch 1+2 HLA run (read-only use)
IMPUTE_WORK="${PROJECT_DIR}/imputation_batch123"
IMPUTE_INPUT_PREFIX="llnext_batch123"
IMPUTE_COHORT_NAME="llnext.hg38"
IMPUTE_JOB_NAME="ImputeBatch123"
IMPUTE_GENOME_BUILD="GRCh37"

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

# ---- KING (no module on the cluster any more; KING 2.3.2 downloaded from kingrelatedness.com/Linux-king.tar.gz, binary md5 a858e354e15241eb83400a15c0986fed) ----
KING_BIN="${TOOLS_DIR}/king_dl/king"

# ---- modules --------------------------------------------------------------------------------
PLINK_MODULE="PLINK/1.9-beta6-20190617"
PLINK2_MODULE="PLINK/2.0-alpha6.20-20250707"
R_MODULE="RPlus"
BCFTOOLS_MODULE="BCFtools/1.16-GCCcore-11.3.0"
load_modules() {
  module load ${PLINK_MODULE}
  export PATH=${TOOLS_DIR}/bin:$PATH   # plink2 -> PLINK/2.0 module (link made by stage_reference.sh)
  module load ${R_MODULE}
  module load ${BCFTOOLS_MODULE}
}
