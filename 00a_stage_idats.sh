#!/bin/bash
# ============================================================================
# 00a_stage_idats.sh -- run on the LOGIN node (compute nodes cannot read /groups/*/prm0*)
# Copies the batch IDATs into ${CONV_DIR}/idat under synthetic Illumina-style names and writes map.tsv.
#
# Why synthetic names: IAAP only accepts BARCODE_POSITION_(Grn|Red).idat with a NUMERIC barcode
# (000001_M3 is accepted, LLNEXT000002 or LLNEXT000002_NOPOS are not). Real sample IDs are restored
# by 00_convert_idat_to_vcf.sh right after IAAP using map.tsv, so the VCF columns carry the real IDs.
# ============================================================================
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")" && pwd)"
source "${QC_CONFIG:-${SCRIPT_DIR}/config.sh}"
mkdir -p "${CONV_DIR}/idat"; cd "${CONV_DIR}"
ls "${IDAT_SRC}" | grep 'idat$' | sed 's/_\(Grn\|Red\)\.idat$//' | sort -u \
  | grep -vxF -f <(echo "${EXCLUDE_SAMPLES}" | tr ',' '\n') > names.txt || true
echo "samples to convert: $(wc -l < names.txt)  (excluded: ${EXCLUDE_SAMPLES:-none})"
: > map.tsv; i=0
while read -r s; do
  i=$((i+1)); b=$((9000000000+i))_R01C01
  for c in Grn Red; do cp -n "${IDAT_SRC}/${s}_${c}.idat" "idat/${b}_${c}.idat"; done
  printf "%s\t%s\n" "$b" "$s" >> map.tsv
done < names.txt
echo "IDAT files staged: $(ls idat | wc -l) (expected $((2*i)))"
