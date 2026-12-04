#!/bin/bash
# ============================================================================
# 00_convert_idat_to_vcf.sh -- raw IDAT -> normalised multi-sample VCF (input of step 01)
#
# IDAT --(IAAP gencall)--> GTC --(bcftools +gtc2vcf)--> VCF --(drop indel probes, norm -m -any)--> batch.norm.vcf.gz
#
# Batches 1+2 used Illumina GTCtoVCF 1.1.1 (python2) + bcftools merge/norm. That tool is no longer
# installed, so this uses freeseek gtc2vcf. It was checked against the batch-2 merged.vcf.gz on one sample
# (see VALIDATION.md): 99.99% of sites equal, 99.2% of genotypes identical, rest = haploid coding + ~0.03% call/missing flips.
#
# Usage:  1) ./00a_stage_idats.sh      (login node: copies IDATs to tmp under numeric barcode names + map.tsv)
#         2) cd ${CONV_DIR} && sbatch --export=ALL,QC_CONFIG=/path/to/config.sh /path/to/00_convert_idat_to_vcf.sh
#            (some clusters require sbatch to be started from a specific scratch/tmp directory; see README)
# Run 1 (batch 3): 318 samples, 40 min, 1.9 GB RAM.
# ============================================================================
#SBATCH --job-name=convert
#SBATCH --time=05:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=1
#SBATCH --output=logs_%x_%j.out
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")" && pwd)"
source "${QC_CONFIG:-${SCRIPT_DIR}/config.sh}"

cd "${CONV_DIR}"; mkdir -p gtc logs/sorttmp
echo "== IAAP gencall $(date)"
module purge; module load ${IAAP_MODULE}
${EBROOTIAAP}/iaap-cli/iaap-cli gencall ${BPM} ${EGT} gtc -f idat -g > logs/iaap.log 2>&1
while read -r b s; do mv "gtc/$b.gtc" "gtc/$s.gtc"; done < map.tsv     # restore real sample IDs
n=$(ls gtc/*.gtc | wc -l); echo "GTC files: $n (expected $(wc -l < names.txt))"
[ "$n" -eq "$(wc -l < names.txt)" ] || { echo "GTC count mismatch -> see logs/iaap.log"; exit 1; }

echo "== gtc2vcf $(date)"
module purge; module load ${GTC2VCF_MODULE}
# only GT is kept (intensity fields are not used by PLINK and make the file huge);
# indel probes (REF/ALT = I/D, no reference base) are dropped like in batches 1+2;
# norm -m -any splits multiallelic records (MNV probes) as in the original pipeline.
bcftools +gtc2vcf --no-version -Ou --bpm ${BPM} --fasta-ref ${FASTA} --gtcs gtc \
  | bcftools annotate -x '^FORMAT/GT' -Ou \
  | bcftools sort -T ${CONV_DIR}/logs/sorttmp -Ou \
  | bcftools view -e 'REF="I" || REF="D" || ALT="I" || ALT="D"' -Ou \
  | bcftools norm -m -any -Oz -o merged.norm.vcf.gz
bcftools index -t merged.norm.vcf.gz
echo "== checks"
echo "samples: $(bcftools query -l merged.norm.vcf.gz | wc -l)"
bcftools stats -s - merged.norm.vcf.gz | grep -E "^SN|^PSC" > qc_convert_stats.txt
echo "done $(date)"
