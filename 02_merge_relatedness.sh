#!/bin/bash
# ============================================================================
# 02_merge_relatedness.sh -- merge the new batch (pass-1 output of step 01) with the earlier
# batches (already QC'd and mix-up-fixed) and run KING. STOPS afterwards: mix-ups are resolved MANUALLY.
#
# Input : ${QCDir}/5_Relatedness/proc/full_data (step 01), ${BATCH12_PASS1} (earlier batches), ${pedigree_ref}, ${sample_renaming}
# Output: ${QCDir}/6_merged_batches/all_merged.2 (merged, LL-NEXT ids + pedigree) and famCheck_genotypeQC.kin0/.kin (KING)
#
# What to do next, by hand (see docs/QC_STEPS.md): compare KING with the pedigree; every duplicate, parent-offspring or sibling
# pair that the pedigree does not predict is a possible swap. Write the decisions to
#   ${QCDir}/6_merged_batches/fix_mixups/samples_to_exclude.txt   and (optional)   relabel.txt
# Templates with the file formats are in templates/.
# ============================================================================
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")" && pwd)"
source "${QC_CONFIG:-${SCRIPT_DIR}/config.sh}"
load_modules

M=${QCDir}/6_merged_batches
mkdir -p $M/fix_mixups $M/chrX

# batch 3 autosomes+XY, SNP id = chr:pos (as for batches 1/2)
cp ${QCDir}/5_Relatedness/proc/full_data.bed $M/${BATCH}.bed
cp ${QCDir}/5_Relatedness/proc/full_data.fam $M/${BATCH}.fam
awk 'BEGIN{OFS="\t"} {$2=$1":"$4; print}' ${QCDir}/5_Relatedness/proc/full_data.bim > $M/${BATCH}.bim

# bring in batches 1+2 (already mix-up-corrected) by plink prefix
for e in bed bim fam; do cp ${BATCH12_PASS1}.$e $M/batch12.$e; done

# multiallelic sites split by norm share one chr:pos id -> drop both rows (batch 1+2 has none); an ID-based merge cannot handle them
cut -f2 $M/${BATCH}.bim | sort | uniq -d > $M/${BATCH}.dup_ids.txt
plink --bfile $M/${BATCH} --exclude $M/${BATCH}.dup_ids.txt --make-bed --out $M/${BATCH}.nodup
plink --bfile $M/batch12 --bmerge $M/${BATCH}.nodup --make-bed --out $M/all_merged || {
  echo "bmerge failed: check $M/all_merged.missnp (strand/allele mismatches) before continuing"; exit 1; }

# LL-NEXT ids + pedigree/sex (pedigree_info.txt must also list the batch 3 samples!)
plink --bfile $M/all_merged --update-ids ${sample_renaming} --make-bed --out $M/all_merged.newids
plink --bfile $M/all_merged.newids --update-parents ${pedigree_ref} --update-sex ${pedigree_ref} 3 \
      --make-bed --out $M/all_merged.2
rm -f $M/all_merged.newids.*

${KING_BIN} -b $M/all_merged.2.bed --related --degree 2 --prefix $M/famCheck_genotypeQC

cat <<MSG
KING done: $M/famCheck_genotypeQC.kin0 (+ .kin).
NEXT (manual): inspect pedigree mismatches / duplicates and write
   $M/fix_mixups/samples_to_exclude.txt   (FID IID, samples to drop)
   $M/fix_mixups/relabel.txt              (PLINK --update-ids format: old FID IID new FID IID; may be empty)
then run 03_pass2_merged.sh
MSG
