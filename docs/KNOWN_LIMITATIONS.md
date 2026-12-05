# Known limitations and open questions

Things that are not known or not done, so nobody has to find out the hard way.

## Not tested
- The scripts have been run for LL-NEXT batch 3 on one cluster. They have not been run on another cohort, cluster or array type.
- The conversion step was checked on one batch-2 sample and a few batch-3 samples, not on a full chip. chrX, Y and MT in a male (haploid versus diploid coding) were not tested. See [CONVERSION_VALIDATION.md](CONVERSION_VALIDATION.md).

## Batches 1+2 enter as already QC'd
- The first QC round of batches 1 and 2 was **not** redone from raw data. They enter as the combined set after their own earlier QC and mix-up fixing. Raw files may exist: during the conversion check, batch-2 IDAT files were found (the GTC files of batch 2 were broken links), and for batch 1 only part of the GTC files were present. Redoing the first round from raw data was not attempted.
- Step 03 re-runs the QC filters on all batches together, so the results for batches 1+2 change slightly compared with their own earlier QC. The alternative is to merge with their final set and run only the Mendel step; this has not been decided.

## Unknown facts about the earlier batches
- The KING version used for batches 1+2 is unknown (2.3.2 was used for batch 3).
- Whether the array manifest and cluster files in the shared application folder are identical in content to those used in 2022–2024 cannot be verified (same file names).
- How the PCA reference (`thg.*`, 1000G common SNPs) was made is not documented here.

## Design points
- HLA is out for relatedness and PCA, in everywhere else. This follows the advice of the author of the earlier scripts; for Mendel errors that advice was given with some uncertainty.
- Autosomal founder HWE is only reported, not applied (same as batches 1+2).
- `sub_sample_duplicates.R` (intentional technical duplicates) was not used in the batch 3 run and is untested; it contains a reference to a column (`PSEUDOID`) that its input does not have.
- The multiallelic-site handling drops both rows of a duplicated `chr:pos` ID. This is a simplification, not a recovery of those sites.

## Post-imputation filtering (step 06)
- The thresholds (R2 > 0.4, MAF > 0.05, HWE 1e-4, missingness 5%) are the recipe of the earlier batches. They have not been reviewed for the larger sample set, and the group's choice may differ.
- The PLINK set contains hard calls only; analyses that need dosages must use the VCFs.
- HWE is tested before the pedigree is added, so related samples are included in the test.
- Repeat samples of the same person keep their suffix IDs (for example `_1`, `_2`, `_M3`, `_b3`) in the final set, and the pedigree refers to them in the same way. They were not renamed to the base ID: for some of them the pedigree uses the suffix ID, so renaming only the sample would break parent links. A mapping to the base ID has to be made for downstream analyses.
- The step has been run once, on LL-NEXT, and was only tested with stand-in tools outside that run.

## Sample decisions
Decisions on swapped or wrong samples are made by hand and depend on the data at hand. If a decision is changed later (a removed sample turns out to be correct), the final set and the imputation have to be redone. Keeping a doubtful sample flagged is cheaper than adding it back.
