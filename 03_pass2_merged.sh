#!/bin/bash
# ============================================================================
# 03_pass2_merged.sh -- after the manual mix-up decisions: apply them, then run the
# second QC iteration on ALL batches together (logic of run_genotypeQC_iteration2.sh).
#
# Needs : 6_merged_batches/fix_mixups/samples_to_exclude.txt (required), relabel.txt (optional)
# Output: ${QCDir}/8_second_iteration/final_filtered_genotypes/${FINAL_PREFIX}.{bed,bim,fam}
#
# Order: apply decisions -> KING sanity re-check -> chrX merge -> HLA region back in -> keep only markers present in every batch
#        -> call rate (2 rounds) -> MAF=0 + HWE -> heterozygosity -> chrX QC -> Mendel errors + founder HWE -> final exclusion
# Details and the reason for each step: docs/QC_STEPS.md
# Re-running this step: results go to 8_second_iteration; move an old folder aside first if you want to keep it.
# ============================================================================
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")" && pwd)"
source "${QC_CONFIG:-${SCRIPT_DIR}/config.sh}"
load_modules

M=${QCDir}/6_merged_batches
FX=$M/fix_mixups
P2=${QCDir}/8_second_iteration
[[ -f $FX/samples_to_exclude.txt ]] || { echo "missing $FX/samples_to_exclude.txt"; exit 1; }
[[ -f $FX/relabel.txt ]] || : > $FX/relabel.txt

#---------------- apply mix-up fixes (replaces the hardcoded sed chain) -------
# apply_fixes: (1) remove samples_to_exclude.txt, (2) remove samples whose id matches NON_LLNEXT_REGEX (not cohort members),
# (3) relabel with relabel.txt if it is not empty. Applied identically to the autosomal, chrX and HLA files.
apply_fixes () {   # $1 = in prefix, $2 = out prefix
  plink --bfile $1 --remove $FX/samples_to_exclude.txt --make-bed --out $2.a
  if [[ -n "${NON_LLNEXT_REGEX}" ]]; then
    grep -E "${NON_LLNEXT_REGEX}" $2.a.fam > $2.nonllnext.txt || : > $2.nonllnext.txt
    plink --bfile $2.a --remove $2.nonllnext.txt --make-bed --out $2.b
  else plink --bfile $2.a --make-bed --out $2.b; fi
  if [[ -s $FX/relabel.txt ]]; then
    plink --bfile $2.b --update-ids $FX/relabel.txt --make-bed --out $2
  else plink --bfile $2.b --make-bed --out $2; fi
  rm -f $2.a.* $2.b.*
}
apply_fixes $M/all_merged.2 $FX/all_merged.no_mixups
${KING_BIN} -b $FX/all_merged.no_mixups.bed --related --degree 2 --prefix $FX/famCheck_nomixups   # sanity re-check

# chrX: batches 1+2 (fixed) + new batch, same fixes
mkdir -p $M/chrX
plink --bfile ${BATCH12_CHRX} --bmerge ${QCDir}/X_QC/2_CR_high/chr_X --make-bed --out $M/chrX/chr_X_merged
plink --bfile $M/chrX/chr_X_merged --update-ids ${sample_renaming} --make-bed --out $M/chrX/chr_X_merged.ids
plink --bfile $M/chrX/chr_X_merged.ids --update-parents ${pedigree_ref} --update-sex ${pedigree_ref} 3 --make-bed --out $M/chrX/chr_X_merged.2
apply_fixes $M/chrX/chr_X_merged.2 $M/chrX/chr_X_merged.no_mixups

#---------------- second iteration on the merged data -------------------------
# Same thresholds as pass 1 (config.sh), now on all batches together. Note that this re-runs the filters for the earlier
# batches too, so their results can change slightly compared with their own earlier QC.
mkdir -p $P2/{0_pre,1_CR80,2_CR_high,3_MAF_HWE,4_Het/proc,X_QC/{0_pre,1_CR80,2_CR_high,3_MAF_HWE},7_MendelErrors,8_FounderStats,final_filtered_genotypes}
#---------------- put the HLA region back (excluded only for KING/PCA) ---------
# Only the SNPs are added back; the sample set is the one of the autosomal data after the manual decisions.
# Dasha: HLA must be out for IBD + PCA; Mendel errors can use it -> restore before pass 2.
# The HLA SNPs already passed the pass-1 SNP/sample QC of their own batch.
H=$FX/HLA; mkdir -p $H
i=0
for pre in "${HLA_CHR6_BATCH1}" "${HLA_CHR6_BATCH2}" "${HLA_CHR6_NEWBATCH}"; do
  i=$((i+1))
  plink --bfile $pre --chr 6 --from-bp ${HLA_FROM} --to-bp ${HLA_TO} --make-bed --out $H/hla_b$i
  awk 'BEGIN{OFS="\t"} {$2=$1":"$4; print}' $H/hla_b$i.bim > $H/hla_b$i.bim.tmp && mv $H/hla_b$i.bim.tmp $H/hla_b$i.bim
done
# multiallelic sites share one chr:pos id: drop duplicated ids inside each file, and any variant PLINK still reports as conflicting
for i in 1 2 3; do
  cut -f2 $H/hla_b$i.bim | sort | uniq -d > $H/hla_b$i.dupids
  plink --bfile $H/hla_b$i --exclude $H/hla_b$i.dupids --make-bed --out $H/hla_b$i.nd
done
merge2 () {   # $1 base, $2 added, $3 out
  plink --bfile $1 --bmerge $2 --make-bed --out $3 || {
    plink --bfile $1 --exclude $3-merge.missnp --make-bed --out $1.mm
    plink --bfile $2 --exclude $3-merge.missnp --make-bed --out $2.mm
    plink --bfile $1.mm --bmerge $2.mm --make-bed --out $3; }
}
merge2 $H/hla_b1.nd $H/hla_b2.nd $H/hla_b12
merge2 $H/hla_b12 $H/hla_b3.nd $H/hla_all
cat ${sample_renaming_b12} ${sample_renaming} > $H/renaming_all.txt
plink --bfile $H/hla_all --update-ids $H/renaming_all.txt --make-bed --out $H/hla_all.ids
plink --bfile $H/hla_all.ids --update-parents ${pedigree_ref} --update-sex ${pedigree_ref} 3 --make-bed --out $H/hla_all.2
apply_fixes $H/hla_all.2 $H/hla_all.fixed
# same samples as the autosomal set, then add the HLA SNPs
plink --bfile $H/hla_all.fixed --keep $FX/all_merged.no_mixups.fam --make-bed --out $H/hla_all.keep
plink --bfile $FX/all_merged.no_mixups --bmerge $H/hla_all.keep --make-bed --out $FX/all_merged.no_mixups.withHLA
# restrict to variants present in ALL batches: a variant absent from a batch is ~100% missing there and would fail
# every sample of that batch at the sample call-rate filter (batches 1+2: 580k variants, batch 3: 528k)
awk '{print $3, $4}' ${sample_renaming} > $FX/newbatch.keep      # new FID IID of the new batch
plink --bfile $FX/all_merged.no_mixups.withHLA --keep $FX/newbatch.keep   --missing --out $FX/miss_newbatch
plink --bfile $FX/all_merged.no_mixups.withHLA --remove $FX/newbatch.keep --missing --out $FX/miss_oldbatches
awk 'FNR>1 && $5>0.5 {print $2}' $FX/miss_newbatch.lmiss $FX/miss_oldbatches.lmiss | sort -u > $FX/not_in_all_batches.txt
plink --bfile $FX/all_merged.no_mixups.withHLA --exclude $FX/not_in_all_batches.txt --make-bed --out $FX/all_merged.no_mixups.shared
for e in bed bim fam; do ln -sf $FX/all_merged.no_mixups.shared.$e $P2/0_pre/all_chr.$e; done

plink --bfile $P2/0_pre/all_chr --missing --out $P2/0_pre/all_chr
awk -v t=$SAMPLE_MISS_LOW '$6>t {print $1,$2}' $P2/0_pre/all_chr.imiss | sort -u > $P2/1_CR80/extr80.samples
for chr in $(seq 1 22) XY; do
  plink --bfile $P2/0_pre/all_chr --chr $chr --make-bed --out $P2/0_pre/chr_${chr}
  plink --bfile $P2/0_pre/chr_${chr} --missing --out $P2/0_pre/chr_${chr}
done
Rscript ${codedir}/sub_position_duplicates.R -i $P2/0_pre
cat $P2/0_pre/chr_*.excl.duplicates > $P2/0_pre/extr.dups
rm -f $P2/0_pre/*.excl.duplicates $P2/0_pre/*nosex*

plink --bfile $P2/0_pre/all_chr --make-bed --remove $P2/1_CR80/extr80.samples --exclude $P2/0_pre/extr.dups --allow-no-sex --out $P2/1_CR80/all_chr
plink --bfile $P2/1_CR80/all_chr --missing --allow-no-sex --out $P2/1_CR80/all_chr
awk -v t=$SNP_MISS_LOW '$5>t {print $2}' $P2/1_CR80/all_chr.lmiss > $P2/1_CR80/extr80.vars
plink --bfile $P2/1_CR80/all_chr --make-bed --exclude $P2/1_CR80/extr80.vars --out $P2/1_CR80/all_chr.2
plink --bfile $P2/1_CR80/all_chr.2 --missing --out $P2/1_CR80/all_chr.2
awk -v t=$SAMPLE_MISS_HIGH '$6>t {print $1,$2}' $P2/1_CR80/all_chr.2.imiss | sort -u > $P2/2_CR_high/extrhigh.samples
awk -v t=$SAMPLE_MISS_HIGH '$6<t {print $1,$2,$6}' $P2/1_CR80/all_chr.imiss > $P2/2_CR_high/all_chr.incl_CR_sam
plink --bfile $P2/1_CR80/all_chr --make-bed --remove $P2/2_CR_high/extrhigh.samples --out $P2/2_CR_high/all_chr
plink --bfile $P2/2_CR_high/all_chr --missing --out $P2/2_CR_high/all_chr
awk -v t=$SNP_MISS_HIGH '$5>t {print $2}' $P2/1_CR80/all_chr.lmiss > $P2/2_CR_high/extrhigh.vars
plink --bfile $P2/2_CR_high/all_chr --make-bed --exclude $P2/2_CR_high/extrhigh.vars --out $P2/2_CR_high/all_chr.2

# MAF=0 + HWE (all samples)
plink --bfile $P2/2_CR_high/all_chr.2 --freq --hardy --out $P2/3_MAF_HWE/all_chr
{ awk -v t=$HWE_P 'NR>1 && $9<t {print $2}' $P2/3_MAF_HWE/all_chr.hwe
  awk 'NR>1 && $5==0 {print $2}' $P2/3_MAF_HWE/all_chr.frq; } | sort -u > $P2/3_MAF_HWE/excl_HW.snps
plink --bfile $P2/2_CR_high/all_chr.2 --make-bed --exclude $P2/3_MAF_HWE/excl_HW.snps --out $P2/3_MAF_HWE/all_chr

# heterozygosity (4 SD); Dasha's it2 script, run inside the QC dir
plink --bfile $P2/3_MAF_HWE/all_chr --indep 50 5 2.5 --out $P2/4_Het/proc/full_extract.temp
plink --bfile $P2/3_MAF_HWE/all_chr --extract $P2/4_Het/proc/full_extract.temp.prune.in --make-bed --out $P2/4_Het/proc/pruned.temp
plink --het --homozyg --bfile $P2/4_Het/proc/pruned.temp --out $P2/4_Het/autosomal
rm -f $P2/4_Het/proc/*temp*
cp $P2/2_CR_high/all_chr.incl_CR_sam $P2/4_Het/CR.samples
Rscript ${codedir}/sub_Het_autosomeQC.it2.R $P2
plink --bfile $P2/3_MAF_HWE/all_chr --make-bed --remove $P2/4_Het/Excluded.het --out $P2/4_Het/all_chr

#---------------- chr X (no sample removal on X call rate) --------------------
# Samples removed in the autosomal rounds are removed here too; X call rate itself does not remove samples.
XQ=$P2/X_QC
for e in bed bim fam; do cp $M/chrX/chr_X_merged.no_mixups.$e $XQ/chr_X.$e; done
plink --bfile $XQ/chr_X --update-sex ${pedigree_ref} 3 --make-bed --out $XQ/chr_X.s && for e in bed bim fam; do mv $XQ/chr_X.s.$e $XQ/chr_X.$e; done
cat $P2/4_Het/Excluded.het $P2/2_CR_high/extrhigh.samples $P2/1_CR80/extr80.samples > $XQ/0_pre/excludebeforeX.samples
plink --bfile $XQ/chr_X --make-bed --remove $XQ/0_pre/excludebeforeX.samples --missing --out $XQ/0_pre/chr_X
Rscript ${codedir}/sub_position_duplicates.R -i $XQ/0_pre
cp $XQ/0_pre/chr_X.excl.duplicates $XQ/0_pre/extr.dups
plink --bfile $XQ/0_pre/chr_X --make-bed --exclude $XQ/0_pre/extr.dups --out $XQ/1_CR80/chr_X
awk -v t=$SNP_MISS_LOW '$5>t {print $2}' $XQ/0_pre/chr_X.lmiss > $XQ/1_CR80/extr80.vars
plink --bfile $XQ/1_CR80/chr_X --make-bed --exclude $XQ/1_CR80/extr80.vars --out $XQ/1_CR80/chr_X.2
plink --bfile $XQ/1_CR80/chr_X.2 --missing --out $XQ/1_CR80/chr_X
awk -v t=$SNP_MISS_HIGH '$5>t {print $2}' $XQ/1_CR80/chr_X.lmiss > $XQ/2_CR_high/extrhigh.vars
plink --bfile $XQ/1_CR80/chr_X.2 --make-bed --exclude $XQ/2_CR_high/extrhigh.vars --out $XQ/2_CR_high/chr_X
plink --bfile $XQ/2_CR_high/chr_X --impute-sex --make-bed --out $XQ/0_pre/imputed

#---------------- Mendel errors + founder stats -> final exclusion ------------
# Markers are removed when they fail (a) Mendel errors in more than MENDEL_FRAC of the families with both parents genotyped,
# (b) founder HWE (p < FOUNDER_HWE_P_X) on chrX, computed on females only, or (c) MAF = 0 on chrX among those females.
# Autosomal founder HWE is only reported (autosomes.snps_REPORT_ONLY_HWE.txt), not applied, as for batches 1+2.
ME=$P2/7_MendelErrors; FS=$P2/8_FounderStats
plink --bfile $P2/4_Het/all_chr --bmerge $XQ/2_CR_high/chr_X --make-bed --out $ME/merged.Xchr
awk '$5==2 {print $1,$2}' $ME/merged.Xchr.fam > $ME/females.in.fam.txt
plink --bfile $ME/merged.Xchr --chr X --keep $ME/females.in.fam.txt --make-bed --out $ME/xchr.founders
plink --bfile $ME/merged.Xchr --no-pheno --mendel --out $ME/cohort.autosome.Xchr
# NOTE: n_trio counts distinct families with both parents listed (as in the b1+2 run), not individuals
n_trio=$(awk '$3!=0 && $4!=0 {print $1}' $ME/merged.Xchr.fam | sort -u | wc -l)
echo "families with full trio: $n_trio"
awk -v n=$n_trio -v f=$MENDEL_FRAC '$3/n>f {print $2}' $ME/cohort.autosome.Xchr.lmendel > $ME/SNPs_failing_mendel.txt

# autosomal founder HWE is only REPORTED (not applied), as for batches 1+2
plink --bfile $P2/4_Het/all_chr --freq --hardy --filter-founders --out $FS/FounderStats
awk -v t=$FOUNDER_HWE_P_X 'NR>1 && $9<t {print $2}' $FS/FounderStats.hwe > $FS/autosomes.snps_REPORT_ONLY_HWE.txt
plink --bfile $ME/xchr.founders --freq --hardy --filter-founders --out $FS/Xchr.FounderStats
awk -v t=$FOUNDER_HWE_P_X 'NR>1 && $9<t {print $2}' $FS/Xchr.FounderStats.hwe > $FS/Xchr.snps_to_exclude_HWE.txt
awk 'NR>1 && $5==0 {print $2}' $FS/Xchr.FounderStats.frq > $FS/Xchr.snps_to_exclude_zeroMAF.txt
cat $ME/SNPs_failing_mendel.txt $FS/Xchr.snps_to_exclude_HWE.txt $FS/Xchr.snps_to_exclude_zeroMAF.txt | sort -u > $FS/final_snps_to_exclude.txt

plink --bfile $ME/merged.Xchr --exclude $FS/final_snps_to_exclude.txt --update-sex ${pedigree_ref} 3 --make-bed \
      --out $P2/final_filtered_genotypes/${FINAL_PREFIX}
echo "Done: $P2/final_filtered_genotypes/${FINAL_PREFIX}  (HLA region restored before pass 2)"
