#!/bin/bash
# ============================================================================
# 01_pass1_new_batch.sh -- first QC pass on ONE new batch on its own.
# Same logic as run_genotypeQC_iteration1.sh (D. Zhernakova, batches 1+2), up to the
# relatedness input, plus the chrX QC and the sex check.
#
# Input : ${InputDir}/merged.norm.vcf.gz (output of step 00), ${pedigree_ref}, ${sample_renaming}
# Output: ${QCDir}/5_Relatedness/proc/full_data   autosomes + PAR, HLA region removed (used by step 02)
#         ${QCDir}/X_QC/2_CR_high/chr_X           chrX after QC (used by step 03)
#         ${QCDir}/X_QC/sex.flagged, ${QCDir}/plots/   look at these by hand before step 02
#
# Order of the QC. Each block below starts with a line of dashes and is one "section";
# submit_section.sh can run a single section as its own job.
#   1. VCF -> PLINK, split per chromosome
#   2. call rate: samples missing > SAMPLE_MISS_LOW removed, duplicate-position markers removed,
#      markers missing > SNP_MISS_LOW removed; then the same with SAMPLE_MISS_HIGH / SNP_MISS_HIGH
#   3. monomorphic markers (MAF = 0) and Hardy-Weinberg (p < HWE_P), all samples
#   4. heterozygosity outliers (4 SD)
#   5. relatedness input: autosomes merged, HLA region removed
#   6. chrX QC
#   7. sex check against the pedigree
# Details and the reason for each step: docs/QC_STEPS.md
# ============================================================================
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")" && pwd)"
source "${QC_CONFIG:-${SCRIPT_DIR}/config.sh}"
load_modules

mkdir -p ${QCDir}/{0_pre,1_CR80,2_CR_high,3_MAF_HWE,plots,4_Het/proc,5_Relatedness/proc,X_QC/{0_pre,1_CR80,2_CR_high,3_MAF_HWE}}
CHRS="$(seq 1 22) XY"

#---------------- VCF -> PLINK, one file per chromosome ----------------------
# Sex is taken from the pedigree because plink2 refuses to import chrX without it.
# The pseudo-autosomal regions (PAR1/PAR2) are kept as chromosome code 25 (chr_XY), as in batches 1+2.
# Y and MT are not used by the pipeline.
# step 00 already writes a normalised VCF; otherwise normalise merged.vcf.gz as in batches 1+2
[ -s ${InputDir}/merged.norm.vcf.gz ] || bcftools norm -Oz -m -any -o ${InputDir}/merged.norm.vcf.gz ${InputDir}/merged.vcf.gz
# sex from the pedigree for the import (VCF name -> new IID -> sex); plink2 refuses chrX without sex
awk 'NR==FNR{s[$2]=$5;next}{print 0,$2,s[$4]+0}' ${pedigree_ref} ${sample_renaming} > ${InputDir}/sex_update.txt
plink2 --vcf ${InputDir}/merged.norm.vcf.gz --update-sex ${InputDir}/sex_update.txt --const-fid --split-par b37 \
       --make-bed --out ${InputDir}/merged
for chr in $CHRS X; do
  # this plink2 names the pseudo-autosomal regions PAR1/PAR2; batch 1+2 used chr_XY with code 25
  if [ "$chr" = "XY" ]; then SEL="PAR1,PAR2"; else SEL=$chr; fi
  plink2 --bfile ${InputDir}/merged --chr $SEL --make-bed --out ${QCDir}/0_pre/chr_${chr}
done
awk 'BEGIN{OFS="\t"} {$1=25; print}' ${QCDir}/0_pre/chr_XY.bim > ${QCDir}/0_pre/chr_XY.bim.tmp && mv ${QCDir}/0_pre/chr_XY.bim.tmp ${QCDir}/0_pre/chr_XY.bim
mv ${QCDir}/0_pre/chr_X.* ${QCDir}/X_QC/       # X handled separately below
# (Y and MT are not used by the pipeline)

#---------------- call rate + duplicate positions ---------------------------
# Two rounds. Lenient first: samples missing > SAMPLE_MISS_LOW (default 20%) are removed, then markers missing > SNP_MISS_LOW.
# Strict second: samples missing > SAMPLE_MISS_HIGH (default 1%), then markers missing > SNP_MISS_HIGH.
# (General reasoning, not documented by the original authors: removing the clearly failed samples first
# keeps them from making good markers look bad in the marker call-rate step.)
# Duplicate positions: markers with the same chromosome, position and allele pair (sub_position_duplicates.R)
# are reduced to the one with the best call rate; if call rates tie, the first one in the file is kept.
for chr in $CHRS; do
  plink --bfile ${QCDir}/0_pre/chr_${chr} --missing --out ${QCDir}/0_pre/chr_${chr}
  awk -v t=$SAMPLE_MISS_LOW '$6>t {print $1,$2}' ${QCDir}/0_pre/chr_${chr}.imiss > ${QCDir}/1_CR80/chr_${chr}.extr80_sam.temp
done
Rscript ${codedir}/sub_position_duplicates.R -i ${QCDir}/0_pre
cat ${QCDir}/1_CR80/chr_*.extr80_sam.temp | sort -u > ${QCDir}/1_CR80/extr80.samples
cat ${QCDir}/0_pre/chr_*.excl.duplicates > ${QCDir}/0_pre/extr.dups
rm -f ${QCDir}/0_pre/*.excl.duplicates ${QCDir}/0_pre/*nosex*

for chr in $CHRS; do
  plink --bfile ${QCDir}/0_pre/chr_${chr} --make-bed --allow-no-sex \
        --remove ${QCDir}/1_CR80/extr80.samples --exclude ${QCDir}/0_pre/extr.dups \
        --out ${QCDir}/1_CR80/chr_${chr}
  plink --bfile ${QCDir}/1_CR80/chr_${chr} --missing --allow-no-sex --out ${QCDir}/1_CR80/chr_${chr}
  awk -v t=$SNP_MISS_LOW '$5>t {print $2}' ${QCDir}/1_CR80/chr_${chr}.lmiss > ${QCDir}/1_CR80/chr_${chr}.extr80_var.temp
done
cat ${QCDir}/1_CR80/chr_*.extr80_var.temp > ${QCDir}/1_CR80/extr80.vars
rm -f ${QCDir}/1_CR80/*.temp ${QCDir}/1_CR80/*nosex*

for chr in $CHRS; do
  plink --bfile ${QCDir}/1_CR80/chr_${chr} --make-bed --exclude ${QCDir}/1_CR80/extr80.vars --out ${QCDir}/1_CR80/chr_${chr}.2
  plink --bfile ${QCDir}/1_CR80/chr_${chr}.2 --missing --out ${QCDir}/1_CR80/chr_${chr}.2
  awk -v t=$SAMPLE_MISS_HIGH '$6>t {print $1,$2}' ${QCDir}/1_CR80/chr_${chr}.2.imiss > ${QCDir}/2_CR_high/chr_${chr}.extrhigh_sam.temp
  awk -v t=$SAMPLE_MISS_HIGH '$6<t {print $1,$2,$6}' ${QCDir}/1_CR80/chr_${chr}.imiss > ${QCDir}/2_CR_high/chr_${chr}.incl_CR_sam
done
cat ${QCDir}/2_CR_high/chr_*.extrhigh_sam.temp | sort -u > ${QCDir}/2_CR_high/extrhigh.samples

for chr in $CHRS; do
  plink --bfile ${QCDir}/1_CR80/chr_${chr} --make-bed --remove ${QCDir}/2_CR_high/extrhigh.samples --out ${QCDir}/2_CR_high/chr_${chr}
  plink --bfile ${QCDir}/2_CR_high/chr_${chr} --missing --out ${QCDir}/2_CR_high/chr_${chr}
  awk -v t=$SNP_MISS_HIGH '$5>t {print $2}' ${QCDir}/1_CR80/chr_${chr}.lmiss > ${QCDir}/2_CR_high/chr_${chr}.extrhigh_var.temp
done
cat ${QCDir}/2_CR_high/chr_*.extrhigh_var.temp > ${QCDir}/2_CR_high/extrhigh.vars
rm -f ${QCDir}/2_CR_high/*.temp
for chr in $CHRS; do
  plink --bfile ${QCDir}/2_CR_high/chr_${chr} --make-bed --exclude ${QCDir}/2_CR_high/extrhigh.vars --out ${QCDir}/2_CR_high/chr_${chr}.2
done

#---------------- MAF = 0 and HWE (all samples) -----------------------------
# Markers that are monomorphic (MAF = 0) or fail Hardy-Weinberg (p < HWE_P) in the whole batch are removed.
# HWE here is computed on all samples, per chromosome, not on founders only.
for chr in $CHRS; do
  plink --bfile ${QCDir}/2_CR_high/chr_${chr}.2 --freq --hardy --out ${QCDir}/3_MAF_HWE/chr_${chr}
  awk -v t=$HWE_P 'NR>1 && $9<t {print $2}' ${QCDir}/3_MAF_HWE/chr_${chr}.hwe
  awk 'NR>1 && $5==0 {print $2}' ${QCDir}/3_MAF_HWE/chr_${chr}.frq
done | sort -u > ${QCDir}/3_MAF_HWE/excl_HW.snps
for chr in $CHRS; do
  plink --bfile ${QCDir}/2_CR_high/chr_${chr}.2 --make-bed --exclude ${QCDir}/3_MAF_HWE/excl_HW.snps --out ${QCDir}/3_MAF_HWE/chr_${chr}
done

#---------------- heterozygosity (4 SD) -------------------------------------
# On an LD-pruned autosomal set (--indep 50 5 2.5), plink --het --homozyg. sub_Het_autosomeQC.R flags a sample when
#  (a) its observed heterozygous count lies more than 4 SD (SD of the absolute residuals) below the regression of
#      heterozygosity on total ROH length, or
#  (b) its heterozygosity is more than 4 SD above the mean.
# Flagged samples are listed in 4_Het/Excluded.het and removed from all chromosome files.
for c in $(seq 1 22); do echo ${QCDir}/3_MAF_HWE/chr_${c}; done > ${QCDir}/4_Het/proc/allchr.list   # autosomes only
# plink --merge-list wants the first file as the base: split first line off
tail -n +2 ${QCDir}/4_Het/proc/allchr.list > ${QCDir}/4_Het/proc/mergelist.txt   # a real file: plink 1.9 segfaults on <(...)
plink --bfile $(head -1 ${QCDir}/4_Het/proc/allchr.list) --merge-list ${QCDir}/4_Het/proc/mergelist.txt \
      --make-bed --out ${QCDir}/4_Het/proc/full_autosomal_het.temp
plink --bfile ${QCDir}/4_Het/proc/full_autosomal_het.temp --indep 50 5 2.5 --out ${QCDir}/4_Het/proc/full_extract.temp
plink --bfile ${QCDir}/4_Het/proc/full_autosomal_het.temp --extract ${QCDir}/4_Het/proc/full_extract.temp.prune.in \
      --make-bed --out ${QCDir}/4_Het/proc/pruned_autosomal_het.temp
plink --het --homozyg --bfile ${QCDir}/4_Het/proc/pruned_autosomal_het.temp --out ${QCDir}/4_Het/autosomal
rm -f ${QCDir}/4_Het/proc/*temp*
cat ${QCDir}/2_CR_high/chr_*.incl_CR_sam > ${QCDir}/4_Het/CR.samples
Rscript ${codedir}/sub_Het_autosomeQC.R -i ${QCDir}/4_Het -o ${QCDir}/plots
for chr in $CHRS; do
  plink --bfile ${QCDir}/3_MAF_HWE/chr_${chr} --make-bed --remove ${QCDir}/4_Het/Excluded.het --out ${QCDir}/4_Het/chr_${chr}
done

#---------------- relatedness input (HLA removed) ---------------------------
# The HLA region (HLA_FROM-HLA_TO on chr6, GRCh37) is removed for the relatedness (KING) input because its strong LD distorts
# kinship estimates (advice from D. Zhernakova). The removed marker list is kept (HLAexclude.txt) so the region can be put back in step 03.
# Optional: if intended_dup_samples_file is set, intentional technical duplicates are reduced to the copy with the best call rate.
ls ${QCDir}/4_Het/chr_*.bed | sed 's/.bed$//' > ${QCDir}/5_Relatedness/proc/allchr.list
tail -n +2 ${QCDir}/5_Relatedness/proc/allchr.list > ${QCDir}/5_Relatedness/proc/mergelist.txt
plink --bfile $(head -1 ${QCDir}/5_Relatedness/proc/allchr.list) --merge-list ${QCDir}/5_Relatedness/proc/mergelist.txt \
      --make-bed --out ${QCDir}/5_Relatedness/proc/full_data.withHLA
awk -v a=${HLA_FROM} -v b=${HLA_TO} '$1==6 && $4>=a && $4<=b {print $2}' ${QCDir}/5_Relatedness/proc/full_data.withHLA.bim \
      > ${QCDir}/5_Relatedness/proc/HLAexclude.txt     # kept, so the HLA can be restored later
plink --bfile ${QCDir}/5_Relatedness/proc/full_data.withHLA --exclude ${QCDir}/5_Relatedness/proc/HLAexclude.txt \
      --make-bed --out ${QCDir}/5_Relatedness/proc/full_data

# intentional duplicates (only if a list was given and the helper exists)
: > ${QCDir}/5_Relatedness/proc/intended.duplicates
if [[ -n "${intended_dup_samples_file}" && -f ${codedir}/sub_sample_duplicates.R ]]; then
  Rscript ${codedir}/sub_sample_duplicates.R -w ${QCDir}/5_Relatedness/proc/ -r ${intended_dup_samples_file}
fi
plink --bfile ${QCDir}/5_Relatedness/proc/full_data --remove ${QCDir}/5_Relatedness/proc/intended.duplicates \
      --make-bed --out ${QCDir}/5_Relatedness/proc/full_data.no.dup

#---------------- X chromosome QC (no sample removed for X call rate) -------
# Samples already removed in the autosomal rounds are removed here too, but no further sample is removed for X call rate.
# Marker filters use the same thresholds as the autosomes.
cat ${QCDir}/4_Het/Excluded.het ${QCDir}/2_CR_high/extrhigh.samples ${QCDir}/1_CR80/extr80.samples > ${QCDir}/X_QC/0_pre/excludebeforeX.samples
plink --bfile ${QCDir}/X_QC/chr_X --make-bed --remove ${QCDir}/X_QC/0_pre/excludebeforeX.samples --missing --out ${QCDir}/X_QC/0_pre/chr_X
Rscript ${codedir}/sub_position_duplicates.R -i ${QCDir}/X_QC/0_pre
cp ${QCDir}/X_QC/0_pre/chr_X.excl.duplicates ${QCDir}/X_QC/0_pre/extr.dups
plink --bfile ${QCDir}/X_QC/0_pre/chr_X --make-bed --exclude ${QCDir}/X_QC/0_pre/extr.dups --out ${QCDir}/X_QC/1_CR80/chr_X
awk -v t=$SNP_MISS_LOW '$5>t {print $2}' ${QCDir}/X_QC/0_pre/chr_X.lmiss > ${QCDir}/X_QC/1_CR80/extr80.vars
plink --bfile ${QCDir}/X_QC/1_CR80/chr_X --make-bed --exclude ${QCDir}/X_QC/1_CR80/extr80.vars --out ${QCDir}/X_QC/1_CR80/chr_X.2
plink --bfile ${QCDir}/X_QC/1_CR80/chr_X.2 --missing --out ${QCDir}/X_QC/1_CR80/chr_X
awk -v t=$SNP_MISS_HIGH '$5>t {print $2}' ${QCDir}/X_QC/1_CR80/chr_X.lmiss > ${QCDir}/X_QC/2_CR_high/extrhigh.vars
plink --bfile ${QCDir}/X_QC/1_CR80/chr_X.2 --make-bed --exclude ${QCDir}/X_QC/2_CR_high/extrhigh.vars --out ${QCDir}/X_QC/2_CR_high/chr_X

#---------------- sex check --------------------------------------------------
# plink --impute-sex on chrX, compared with the sex in the pedigree by sub_sexCheck.R.
# X_QC/sex.flagged lists samples that are non-concordant or failed; they are checked by hand (they are NOT removed automatically).
# the pedigree uses the new IDs, so rename first (VCF name -> new IID)
plink --bfile ${QCDir}/X_QC/2_CR_high/chr_X --update-ids ${sample_renaming} --make-bed --out ${QCDir}/X_QC/0_pre/chr_X.ids
plink --bfile ${QCDir}/X_QC/0_pre/chr_X.ids --impute-sex --make-bed --out ${QCDir}/X_QC/0_pre/imputed
Rscript ${codedir}/sub_sexCheck.R -i ${QCDir}/X_QC/0_pre/imputed.sexcheck -p ${pedigree_ref} -o ${QCDir}/X_QC/
grep -E 'Non concordant|Failed' ${QCDir}/X_QC/sex_check/all.samples.concordance.txt | awk -F'\t' '{print $2, $9}' > ${QCDir}/X_QC/sex.flagged || true

echo "Pass 1 done for ${BATCH}. Check plots/, X_QC/sex.flagged, then run 02_merge_relatedness.sh"
