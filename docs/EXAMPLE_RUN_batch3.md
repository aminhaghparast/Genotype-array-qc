# Example run: LL-NEXT batch 3 (October–December 2026)

What was run and what came out. Numbers are from the real run; no sample IDs are listed here on purpose.

## Step 00: IDAT → VCF
318 samples × 715,532 markers (IAAP gencall + gtc2vcf). One further array had failed and was excluded before conversion.
Samples genotyped again in batch 3 that were already in batches 1/2 appear with the suffix `_b3` so that the two copies can be told apart; they match their earlier sample in KING.

## Step 01: first QC pass (batch 3 alone), 318 samples
| stage | samples | variants |
|---|---|---|
| after import (PAR recoded to code 25) | 318 | 715,532 (autosomes 678,759 + PAR 741 + X 29,762 + Y 5,024 + MT 1,246) |
| call rate 80% / 99% | 0 / 14 removed → 304 | 659,805 autosomal + PAR (incl. 6,696 duplicate positions) |
| MAF = 0 + HWE 1e-6 | 304 | 535,681 (123,994 monomorphic, 130 HWE) |
| heterozygosity 4 SD | 3 removed → 301 | 535,681 |
| relatedness input (HLA out) | 301 | 527,809 |
| X chromosome | 301 | 28,105 |

Sex check: 298 concordant, 3 not concordant (checked by hand afterwards).

## Step 02: merge with batches 1+2 and KING
1,268 + 301 = 1,569 samples, 583,938 variants (524,504 shared, 3,305 only in batch 3). No sample IDs overlap between the batches.
Problems found and fixed in the scripts:
- 26 `chr:pos` IDs were duplicated in batch 3 (multiallelic sites split by `bcftools norm`): both rows are dropped before the merge.
- The pedigree filled from metadata has to respect parent sex (one "father" was recorded as female); the builder now drops such links and writes them to `*_parent_sex_conflicts.txt`.

## Manual decisions after KING
KING and the pedigree disagreed for several samples. The first proposal excluded 10 samples. Checking more data (sex of the genotype against the record, X/Y read ratios and genotypes from the low-depth sequencing of other samples of the same people) changed the outcome:

- **6 samples removed:** 3 carried the DNA of another person than recorded (wrong person or wrong DNA), and 3 were genetically identical to the mother of the family.
- **5 samples kept but flagged:** 4 labels that appear crossed between two families (cause not resolved) and 1 mother whose child's sample was identical to hers (the child's sample was removed).
- Identical twins and intentional repeat samples came out as expected (twin/duplicate).

## Step 03: second pass on all batches
First problem: markers present in only one batch are about 100% missing in the other, so all 292 batch-3 samples failed the 99% sample call rate and the final set had no batch-3 samples. Fix: keep only markers present in every batch (68,128 removed, 524,118 left).

First complete run (10 exclusions): 1,559 → 1,554 (call rate) → 1,531 samples after heterozygosity (23 removed, among them people who had been genotyped twice). No batch shift in heterozygosity (mean 0.1353 versus 0.1349). Final: 1,531 samples (280 from batch 3) and 533,058 variants; 1,577 markers failed Mendel (> 1% of trios); chrX: 60 founder-HWE and 3,562 zero-MAF; 5,199 markers excluded in total; 184 autosomal founder-HWE markers reported only.

After the decisions above were revised (6 removed instead of 10), step 03 was run again: **1,535 samples and 533,060 variants**. Compared with the first run: one sample left and five came back (the four formerly excluded crossed labels and the mother of the identical pair).

After the fixes, the pedigree "errors" that KING still reports for batch 3 are repeat copies of a parent (parent–offspring) and siblings whose parents are not genotyped; both are expected.

## PCA, imputation and post-imputation filtering (all three batches)
- PCA of the final 1,535 samples against 1000 Genomes: no batch shift in the first five PCs (batch 1+2 versus batch 3 means agree to the third decimal), 29 samples flagged as non-European, no European outliers. The flags are the same as in the earlier run on the 1,531-sample set. Nothing was removed.
- Imputation (eQTLGenImpute, GRCh37 array input, GRCh38 output, 1000G 30x panel): all 22 chromosomes, 1,535 samples; chr22 alone has 778,792 variants in the imputed VCF. Its QC report is close to the earlier batch 1+2 run (see [IMPUTATION.md](IMPUTATION.md)).
- Step 06 with R2 > 0.4, MAF > 0.05, HWE 1e-4 and missingness 5%: **1,535 samples and 7,265,341 variants** (7,271,984 when the HWE threshold was applied by mistake as 1e-6). Parents and sex were added from the pedigree for all 1,535 samples with no differences against it.

## Reproducibility
Heterozygosity of the 6 re-genotyped people is identical to 4 decimals between the old pipeline and IAAP + gtc2vcf; KING duplicate/MZ kinship is 0.50.
