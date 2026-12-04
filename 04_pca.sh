#!/bin/bash
# ============================================================================
# 04_pca.sh -- ancestry PCA of the final (pass 2) data against 1000 Genomes.
# The HLA region is removed for this analysis (advice from D. Zhernakova: HLA must be out for IBD and PCA).
# The reference (thg.*: 1000G common SNPs) and the panel file are NOT created by any script here; see README.
# Logic of the PCA part of Dasha's launch script: cohort + 1000G on the common SNPs,
# PCs computed on 1000G and the cohort PROJECTED onto them; 1st round flags non-Europeans,
# 2nd round (Europeans only) flags non-"Northern/Western" outliers. Flags only, nothing is removed here.
# Needs (stage_reference.sh / see README): ${PCAREF}/thg.{bed,bim,fam}  and  ${PCAREF}/integrated_call_samples_v3.20130502.ALL.panel
# ============================================================================
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")" && pwd)"
source "${QC_CONFIG:-${SCRIPT_DIR}/config.sh}"
load_modules

P2=${QCDir}/8_second_iteration
PC=${QCDir}/9_PCA
PCAREF="${PCAREF:?set PCAREF in config.sh}"   # folder with thg.{bed,bim,fam} and the 1000G panel file
PANEL=${PCAREF}/integrated_call_samples_v3.20130502.ALL.panel
mkdir -p $PC/proc ${QCDir}/plots

#---------------- cohort: QC'd samples, autosomes only, HLA out ---------------
awk -v a=${HLA_FROM} -v b=${HLA_TO} '$1==6 && $4>=a && $4<=b {print $2}' $P2/4_Het/all_chr.bim > $PC/proc/HLA.snps
plink --bfile $P2/4_Het/all_chr --autosome --exclude $PC/proc/HLA.snps --make-bed --out $PC/proc/cohort

#---------------- reference: 1000G common SNPs, ids recoded to chr:pos (cohort ids are chr:pos) ----------
awk 'BEGIN{OFS="\t"} {$2=$1":"$4; print}' ${PCAREF}/thg.bim > $PC/proc/thg.bim
cp ${PCAREF}/thg.bed $PC/proc/thg.bed; cp ${PCAREF}/thg.fam $PC/proc/thg.fam
cut -f2 $PC/proc/thg.bim | sort | uniq -d > $PC/proc/thg.dupids
plink --bfile $PC/proc/thg --exclude $PC/proc/thg.dupids --make-bed --out $PC/proc/thg.nd
cut -f2 $PC/proc/thg.nd.bim | sort > $PC/proc/ref.ids
cut -f2 $PC/proc/cohort.bim | sort | uniq -u > $PC/proc/cohort.ids
comm -12 $PC/proc/ref.ids $PC/proc/cohort.ids > $PC/proc/shared.ids
echo "reference SNPs: $(wc -l < $PC/proc/ref.ids)   shared with cohort (chr:pos): $(wc -l < $PC/proc/shared.ids)"
plink --bfile $PC/proc/cohort  --extract $PC/proc/shared.ids --make-bed --out $PC/proc/cohort.shared
plink --bfile $PC/proc/thg.nd  --extract $PC/proc/shared.ids --make-bed --out $PC/proc/thg.shared

#---------------- merge (drop variants with conflicting alleles / strand, as in the old script) ----------
plink --bfile $PC/proc/cohort.shared --bmerge $PC/proc/thg.shared --make-bed --out $PC/proc/full_data || {
  plink --bfile $PC/proc/cohort.shared --exclude $PC/proc/full_data-merge.missnp --make-bed --out $PC/proc/cohort.shared2
  plink --bfile $PC/proc/thg.shared    --exclude $PC/proc/full_data-merge.missnp --make-bed --out $PC/proc/thg.shared2
  plink --bfile $PC/proc/cohort.shared2 --bmerge $PC/proc/thg.shared2 --make-bed --out $PC/proc/full_data; }

plink --bfile $PC/proc/full_data --maf 0.1 --geno 0.01 --make-bed --out $PC/PCA_data1

# cluster file: cohort samples must NOT start with HG/NA (1000G names)
awk '{ if ($2 ~ /^HG/ || $2 ~ /^NA/) print $1,$2,"1000G"; else print $1,$2,"Cohort" }' $PC/proc/full_data.fam > $PC/proc/clusters

#---------------- 1st PCA: PCs from 1000G, cohort projected ------------------------------------------------
plink --bfile $PC/PCA_data1 --within $PC/proc/clusters --pca --pca-cluster-names 1000G --out $PC/PCA_1000G
Rscript ${codedir}/sub_PCA.R -i $PC -f "PCA_1000G.eigenvec" -o ${QCDir}/plots -r "1st." -p $PANEL

#---------------- 2nd PCA: European samples only ---------------------------------------------------------
plink --bfile $PC/PCA_data1 --keep $PC/1st.eur.samples --maf 0.1 --geno 0.01 --make-bed --out $PC/PCA_data2
awk 'NR==FNR{k[$1" "$2]=1;next} (($1" "$2) in k)' $PC/PCA_data2.fam $PC/proc/clusters > $PC/second_clusters
plink --bfile $PC/PCA_data2 --within $PC/second_clusters --pca --pca-cluster-names 1000G --out $PC/second_PCA
Rscript ${codedir}/sub_PCA.R -i $PC -f "second_PCA.eigenvec" -o ${QCDir}/plots -r "2nd." -p $PANEL

# (remove the header lines "FID IID" of the two lists)
cat $PC/1st.excl.samples $PC/2nd.excl.samples | awk '$1!="FID"' > $PC/excl_PCA.samples

#---------------- batch effect check: mean of the first PCs per group ----------------------------------
awk '{print $4}' ${sample_renaming} | sort -u > $PC/proc/newbatch.iids
awk 'NR==FNR{b[$1]=1;next} {g=($2 in b)?"batch3":(($2 ~ /^HG/ || $2 ~ /^NA/)?"1000G":"batch1+2"); n[g]++; for(i=3;i<=7;i++) s[g,i]+=$i}
     END{for(g in n){printf "%s n=%d", g, n[g]; for(i=3;i<=7;i++) printf " PC%d=%.4f", i-2, s[g,i]/n[g]; printf "\n"}}' \
    $PC/proc/newbatch.iids $PC/PCA_1000G.eigenvec | sort > $PC/pc_means_by_batch.txt
cat $PC/pc_means_by_batch.txt
echo "Done: $PC (1st.excl.samples = non-European, 2nd.excl.samples = European outliers, excl_PCA.samples = both); plots in ${QCDir}/plots"
