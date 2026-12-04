#!/bin/bash
# ============================================================================
# stage_reference.sh -- run ONCE on the LOGIN node before step 02/03.
# Compute nodes may not be able to read the archive filesystem, so the files of the earlier batches are copied into
# ${STAGE_DIR}, and plink2 is linked into a private bin directory (the PLINK/1.9 module has no plink2).
# Source locations are set in config.sh (B12_SRC, B1_HLA_SRC). Nothing in the source folders is changed.
#
# NOT staged by this script: the PCA reference (${PCAREF}: thg.{bed,bim,fam} and the 1000G panel file) -- see README.
# ============================================================================
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")" && pwd)"
source "${QC_CONFIG:-${SCRIPT_DIR}/config.sh}"

mkdir -p ${STAGE_DIR}/{hla,chrX} ${TOOLS_DIR}/bin

for e in bed bim fam; do cp ${B12_SRC}/6_merged_batches/fix_mixups/batch12_merged.no_mixups.no_PGx.$e ${STAGE_DIR}/; done
for e in bed bim fam; do cp ${B12_SRC}/6_merged_batches/chrX/chr_X_merged.no_PGx.no_mixups.$e ${STAGE_DIR}/chrX/; done
for e in bed bim fam; do cp ${B1_HLA_SRC}/chr_6.$e ${STAGE_DIR}/hla/chr_6.batch1.$e; done
for e in bed bim fam; do cp ${B12_SRC}/4_Het/chr_6.$e ${STAGE_DIR}/hla/chr_6.batch2.$e; done
cp ${B12_SRC}/6_merged_batches/sample_renaming.txt ${STAGE_DIR}/sample_renaming_b12.txt
cp ${B12_SRC}/pedigree_info.txt ${STAGE_DIR}/pedigree_info_b12.txt

# plink2: the PLINK/1.9 module (used everywhere else) has no plink2
module purge; module load ${PLINK2_MODULE}
ln -sf "$(which plink2)" ${TOOLS_DIR}/bin/plink2
echo "staged into ${STAGE_DIR} ; plink2 -> $(readlink ${TOOLS_DIR}/bin/plink2)"
