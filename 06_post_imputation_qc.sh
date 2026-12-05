#!/bin/bash
# ============================================================================
# Step 06 - post-imputation filtering of the eQTLGenImpute output (variants only; no sample is removed).
#
# Recipe of the earlier imputed batches (filter_genotypes.sh, D. Zhernakova), per chromosome:
#   R2 > PIQC_R2_MIN (imputation quality), MAF > PIQC_MAF_MIN, HWE p > PIQC_HWE_P (founders), missingness < PIQC_GENO_MAX.
# The genotypes are read as hard calls (GT field) and written as PLINK files. Dosages are NOT kept in the PLINK files;
# the imputed VCFs (with DS and R2) stay untouched in ${PIQC_IN}.
# After the merge, parents and sex are added from the pedigree (family ID 0, as in the imputation input).
#
# Usage:
#   bash 06_post_imputation_qc.sh chr <1-22>   filter one chromosome (run the 22 as a Slurm array)
#   bash 06_post_imputation_qc.sh merge        merge the 22 files and add parents and sex (run after all 22 have finished)
#
# Input : ${PIQC_IN}/chr<N>.dose.vcf.gz   (imputation output)   and   ${PIQC_PEDIGREE}
# Output: ${PIQC_OUT}/${PIQC_PREFIX}.{bed,bim,fam,log}
# All settings (paths and thresholds) are in config.sh, section "step 06".
#
# Slurm example (submit from a folder where your cluster accepts jobs; full path and --wrap, see README):
#   J=$(sbatch --parsable --array=1-22 --mem=16G --cpus-per-task=4 --time=04:00:00 --job-name=piqc \
#        --wrap='bash /full/path/06_post_imputation_qc.sh chr $SLURM_ARRAY_TASK_ID')
#   sbatch --dependency=afterok:$J --mem=32G --cpus-per-task=4 --time=04:00:00 --job-name=piqc_merge \
#        --wrap='bash /full/path/06_post_imputation_qc.sh merge'
# ============================================================================
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")" && pwd)"
source "${QC_CONFIG:-${SCRIPT_DIR}/config.sh}"
load_modules

IN="${PIQC_IN:?set PIQC_IN in config.sh}"
OUT="${PIQC_OUT:?set PIQC_OUT in config.sh}"
PED="${PIQC_PEDIGREE:?set PIQC_PEDIGREE in config.sh}"
PREFIX="${PIQC_PREFIX:?set PIQC_PREFIX in config.sh}"
THREADS="${SLURM_CPUS_PER_TASK:-4}"

mode="${1:?usage: $0 chr <1-22> | merge}"
mkdir -p "${OUT}"

case "${mode}" in
  chr)
    chr="${2:?give the chromosome number (1-22)}"
    [ -f "${IN}/chr${chr}.dose.vcf.gz" ] || { echo "missing ${IN}/chr${chr}.dose.vcf.gz" >&2; exit 1; }
    plink2 --vcf "${IN}/chr${chr}.dose.vcf.gz" \
      --extract-if-info "R2 > ${PIQC_R2_MIN}" --maf "${PIQC_MAF_MIN}" --hwe "${PIQC_HWE_P}" --geno "${PIQC_GENO_MAX}" \
      --threads "${THREADS}" --memory "${PIQC_MEMORY_MB}" --make-bed --out "${OUT}/chr${chr}.filtered"
    ;;
  merge)
    [ -f "${PED}" ] || { echo "missing pedigree ${PED}" >&2; exit 1; }
    cd "${OUT}"
    : > merge_list.txt
    for chr in $(seq 1 22); do
      [ -f "chr${chr}.filtered.bed" ] || { echo "chr${chr}.filtered.bed is missing - run the chromosome step first" >&2; exit 1; }
      echo "chr${chr}.filtered" >> merge_list.txt
    done
    plink --merge-list merge_list.txt --make-bed --out "${PREFIX}.tmp"
    # the pedigree has family ID 0 and the imported VCF samples have family ID 0, so the IDs match;
    # the sex column number (3) counts from the first column after the two ID columns (father, mother, sex)
    plink2 --bfile "${PREFIX}.tmp" --update-parents "${PED}" --update-sex "${PED}" 3 --make-bed --out "${PREFIX}"
    [ -s "${PREFIX}.bed" ] && rm -f chr*.filtered.* merge_list.txt "${PREFIX}".tmp.*
    echo "samples: $(wc -l < "${PREFIX}.fam")   variants: $(wc -l < "${PREFIX}.bim")"
    ;;
  *)
    echo "usage: $0 chr <1-22> | merge" >&2; exit 1 ;;
esac
