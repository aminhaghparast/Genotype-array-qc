#!/bin/bash
# ============================================================================
# Step 05 - build the input folder for the eQTLGenImpute pipeline (as used for batches 1+2 with HLA by D. Zhernakova).
# Does NOT submit anything. Review ${WORK}/submit.sh, then:  cd ${WORK} && sbatch submit.sh
#
# Input : ${QCDir}/8_second_iteration/final_filtered_genotypes/${FINAL_PREFIX}  (GRCh37, chr 1-22, 23, 25)
# Output: ${WORK}/input/{${COHORT}.bed/bim/fam, pedigree_info.txt, pedigree_info.no_fid.txt}, links to the pipeline and the hg38 reference
#
# Notes (what we learned in the LL-NEXT run):
#  - The pipeline itself lifts the GRCh37 array positions to GRCh38 (a 'crossmap' step); no separate lift-over is needed.
#  - The pipeline's Singularity images are expected under the pipeline folder (singularity_img/). Compute nodes may have
#    no internet, so the images must already be there.
#  - The script refuses to overwrite an existing ${WORK}/input: move an old folder aside before re-running.
# ============================================================================
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")" && pwd)"
source "${QC_CONFIG:-${SCRIPT_DIR}/config.sh}"

REFSRC="${IMPUTE_PIPELINE_DIR:?set IMPUTE_PIPELINE_DIR in config.sh}"     # folder containing eQTLGenImpute/ and hg38/ (read-only use)
WORK="${IMPUTE_WORK:?set IMPUTE_WORK in config.sh}"
FINAL=${QCDir}/8_second_iteration/final_filtered_genotypes/${FINAL_PREFIX}
COHORT="${IMPUTE_INPUT_PREFIX}"

[ -f ${FINAL}.bed ] || { echo "missing ${FINAL}.bed"; exit 1; }
[ -d ${REFSRC}/hg38 ] && [ -d ${REFSRC}/eQTLGenImpute ] || { echo "reference/pipeline not found in ${REFSRC}"; exit 1; }
if [ -e ${WORK}/input ]; then echo "${WORK}/input already exists - refusing to overwrite"; exit 1; fi

mkdir -p ${WORK}/input ${WORK}/output ${WORK}/singularitycache ${WORK}/nextflowcache
cp ${FINAL}.bed ${WORK}/input/${COHORT}.bed
cp ${FINAL}.bim ${WORK}/input/${COHORT}.bim
cp ${FINAL}.fam ${WORK}/input/${COHORT}.fam
cp ${pedigree_ref} ${WORK}/input/pedigree_info.txt
awk 'BEGIN{OFS="\t"}{$1=0; print}' ${pedigree_ref} > ${WORK}/input/pedigree_info.no_fid.txt
ln -s ${REFSRC}/hg38 ${WORK}/hg38
ln -s ${REFSRC}/eQTLGenImpute ${WORK}/eQTLGenImpute

cat > ${WORK}/submit.sh <<EOS
#!/bin/bash
#SBATCH --time=72:00:00
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=10G
#SBATCH --job-name="${IMPUTE_JOB_NAME}"
#SBATCH --output=imputation_%j.out

module load nextflow
cd ${WORK}
export SINGULARITY_CACHEDIR=${WORK}/singularitycache
export NXF_HOME=${WORK}/nextflowcache

NXF_VER=21.10.6 nextflow run eQTLGenImpute/eQTLGenImpute.nf \\
  --input_data ./input/ \\
  --target_ref ./hg38/genome_reference/Homo_sapiens.GRCh38.dna.primary_assembly.fa \\
  --ref_panel_hg38 ./hg38/harmonizing_reference/30x-GRCh38_NoSamplesSorted \\
  --eagle_genetic_map ./hg38/phasing_reference/genetic_map/genetic_map_hg38_withX.txt.gz \\
  --eagle_phasing_reference ./hg38/phasing_reference/phasing/ \\
  --minimac_imputation_reference ./hg38/imputation_reference/ \\
  --cohort_name ${IMPUTE_COHORT_NAME} \\
  --genome_build ${IMPUTE_GENOME_BUILD} \\
  --outdir ./output/ \\
  -profile slurm,singularity \\
  -resume
EOS
echo "samples: $(wc -l < ${WORK}/input/${COHORT}.fam)  variants: $(wc -l < ${WORK}/input/${COHORT}.bim)"
echo "Prepared ${WORK}. NOT submitted. Compare ${WORK}/submit.sh with ${REFSRC}/submit.sh before running."
