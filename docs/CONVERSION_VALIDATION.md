# Validation of the IDAT → VCF conversion (new batch versus batches 1/2)

Date of the check: October 2026. Why: the tool used for batches 1/2 (Illumina GTCtoVCF 1.1.1, python2) is no longer installed.

## What was established
| Item | Result |
|---|---|
| Batch 1/2 chain | IAAP CLI 1.1.0 `gencall` → GTC; GTCtoVCF 1.1.1 → one VCF per sample; `bcftools merge` 1.16; `bcftools norm -m -any`; `plink2 --vcf` |
| Manifest / cluster file | the same file names as in the batch 1 job scripts (the content of the `.egt` could not be verified) |
| Batch 2 GTCs | the GTC files of the earlier run were broken links (target gone); the batch 2 IDATs exist (1920 files), so GTCs were regenerated with IAAP |
| Batch 1 GTCs | only 668 real files were present |
| Compute nodes | cannot read the archive filesystem → inputs are staged first |
| gtc2vcf | works with the `.bpm` only; the simplified `.bpm.csv` format used by GTCtoVCF is rejected by gtc2vcf |

## Test: one batch-2 sample (IDAT → IAAP → gtc2vcf) against the earlier merged VCF
- gtc2vcf emits 729,908 records; 14,472 are indel probes (REF/ALT = I/D) that the old VCF did not contain → removed by the pipeline.
- After removing I/D and `norm -m -any` on both sides: 715,340 of 715,436 sites matched (the other 96 are multi-nucleotide probes written as multiallelic by gtc2vcf).
- Genotypes at matched sites: 709,379 identical (99.2%). 5,961 differences:
  - 5,736 are coding only (the old VCF writes haploid genotypes on Y/MT: `.`, `0`, `1`; gtc2vcf writes diploid),
  - 221 are called in one file and missing in the other (118 old-only, 103 new-only, about 0.03%, symmetric),
  - 4 are real conflicts (`0/0` versus `0/1`).
- The old `GQ` field is the GenCall score, which equals the new `IGC` field. Only GT is kept in step 00 (GQ is not used downstream).

## Spot check on the new batch (2 samples)
After conversion and filters: 715,532 markers (= 715,436 + 96 multi-nucleotide splits, i.e. the same marker set as batch 2). Missing 0.16% and 0.72%, heterozygous about 15% of called genotypes.

## Not tested
- chrX / Y / MT in a male (haploid versus diploid coding; the X sex check input),
- a full chip (24 samples) in one run, GTCs of batch 1 against batch-1 data,
- whether the `.egt` / `.bpm` files in the shared application folder are identical in content to those used in 2022–2024.

## Full run on the new batch
- 318 samples (one failed array excluded beforehand); IAAP + gtc2vcf + filters took 40 min and 1.9 GB RAM.
- 715,532 markers. Most IDAT names had no position part and many started with a text prefix, which IAAP rejects (it needs a numeric barcode and a position); hence the temporary names in `00a_stage_idats.sh`.
- Highest per-sample missing rate before any QC: 3.5%, 3.1%, 2.9%, 1.5%, then six at 1.0–1.3%; none near the 20% mark.

## KING
- There was no KING module on the cluster in October 2026 (batches 1+2 used a module that is gone). KING 2.3.2 (© 2010–2023) was downloaded from https://www.kingrelatedness.com/Linux-king.tar.gz on 2026-10-10; md5 of the binary a858e354e15241eb83400a15c0986fed.
- The version used for batches 1+2 is unknown. The `.kin0`/`.kin` columns that matter when comparing with the pedigree are `InfType`, `Z0` and `Error`; the comparison is done by hand.
