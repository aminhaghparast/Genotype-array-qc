#!/bin/bash
# Run ONE section of 01_pass1_new_batch.sh as its own sbatch job (sections start with a '#----------------' line).
# usage:  bash submit_section.sh "<text in the section title>" <tag>
#   e.g.  bash submit_section.sh "call rate" callrate     (others: "MAF = 0", "heterozygosity", "relatedness input", "X chromosome QC", "sex check")
# The section file is written next to the scripts as 01_sec_<tag>.sh. Run the sections in the order of the script.
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")" && pwd)"
source "${QC_CONFIG:-${SCRIPT_DIR}/config.sh}"
[ $# -eq 2 ] || { echo "usage: bash submit_section.sh \"<section title text>\" <tag>"; exit 1; }
awk -v p="$1" '/^#----------------/{seen=1; on=(index($0,"---- " p)>0)} !seen||on' ${SCRIPT_DIR}/01_pass1_new_batch.sh > ${SCRIPT_DIR}/01_sec_$2.sh
cd "${SBATCH_DIR}"   # some clusters require sbatch to be started from a specific scratch/tmp directory
sbatch --job-name=qc1_$2 --time=04:00:00 --mem=16G --cpus-per-task=4 --output=logs_%x_%j.out \
  --wrap="bash ${SCRIPT_DIR}/01_sec_$2.sh"
