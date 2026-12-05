# QC steps: what each one does and why

Everything below describes what the scripts do. For each filter the "why" is marked:

- **(code)** what the code does, read from the scripts;
- **(authors)** a reason stated in the original scripts or by the people who ran the earlier batches;
- **(general)** the usual reasoning for such a filter, added here. The original authors did not document it, so treat it as explanation, not as a record of their intent.

Thresholds are set in `config.sh`. The values are those used for batches 1+2 and were kept for batch 3.

## Step 00a / 00: from IDAT to a VCF

1. `00a_stage_idats.sh` copies the IDAT files to a folder the compute nodes can read, under temporary Illumina-style names, and writes `map.tsv` (temporary name → real sample name). (code) IAAP only accepts names of the form `BARCODE_POSITION_(Grn|Red).idat` with a numeric barcode, so real sample names cannot be used directly; the real names are restored right after IAAP. (authors: see header of the script)
2. `00_convert_idat_to_vcf.sh`:
   - IAAP `gencall` turns IDAT into GTC files (manifest `BPM`, cluster file `EGT`).
   - `bcftools +gtc2vcf` turns GTC into VCF. Only the genotype field is kept.
   - Indel probes (REF/ALT = I/D) are dropped, as in batches 1+2. Multiallelic records are split (`norm -m -any`).
   - Batches 1+2 used a different converter (Illumina GTCtoVCF 1.1.1) that is no longer installed. The replacement was checked against a batch-2 sample: [CONVERSION_VALIDATION.md](CONVERSION_VALIDATION.md).

## Step 01: first QC pass on the new batch alone

Per chromosome (1–22 and the pseudo-autosomal region as `XY`, chromosome code 25), unless stated otherwise.

| Block | What happens | Threshold | Why |
|---|---|---|---|
| Import | VCF → PLINK; sex taken from the pedigree; PAR kept as code 25 | – | (code) plink2 refuses chrX without sex. PAR coding follows batches 1+2. |
| Sample call rate, round 1 | samples missing more than the threshold are removed | `SAMPLE_MISS_LOW` = 0.20 | (general) removes clearly failed arrays first |
| Duplicate positions | markers with the same chr, position and allele pair: the one with the lowest missingness is kept; ties keep the first | – | (code) `sub_position_duplicates.R` |
| Marker call rate, round 1 | markers missing more than the threshold are removed | `SNP_MISS_LOW` = 0.20 | (general) |
| Sample call rate, round 2 | stricter | `SAMPLE_MISS_HIGH` = 0.01 | (authors) "call rate 99%" |
| Marker call rate, round 2 | stricter | `SNP_MISS_HIGH` = 0.01 | (authors) |
| MAF = 0 | monomorphic markers removed | – | (general) carry no information |
| HWE | markers failing Hardy–Weinberg in all samples removed | `HWE_P` = 1e-6 | (authors) agreed with the author of the earlier scripts |
| Heterozygosity | on an LD-pruned autosomal set (`--indep 50 5 2.5`) a sample is excluded if its heterozygous count is (a) more than 4 SD of the absolute residuals below the regression of heterozygosity on total ROH length, or (b) more than 4 SD above the mean | 4 SD | (code) `sub_Het_autosomeQC.R` |
| Relatedness input | autosomes merged, HLA window removed | `HLA_FROM`–`HLA_TO` on chr6 (GRCh37) | (authors) HLA must be out for relatedness and PCA |
| chrX QC | samples removed in the autosomal rounds are removed; marker filters as above; no sample removed for X call rate | same | (code) |
| Sex check | `plink --impute-sex` on chrX compared with the pedigree sex; discordant or failed samples listed in `X_QC/sex.flagged` | – | (code) the list is for a manual check; nothing is removed automatically |

## Step 02: merge with the earlier batches and KING

- The new batch is merged with the earlier batches (given as PLINK files after their own QC and mix-up fixing). Marker IDs are `chr:pos`.
- Multiallelic sites that `bcftools norm` split share one `chr:pos` ID. Both rows are dropped before the merge because an ID-based merge cannot handle them. (code)
- Cohort IDs and the pedigree (parents, sex) are applied; KING (`--related --degree 2`) is run on the merged data.
- KING reading: duplicate or identical twin ≈ 0.5; parent–offspring or full sibling ≈ 0.25 (parent–offspring pairs have IBS0 ≈ 0); second degree ≈ 0.125. Only pairs above the filter are listed.
  KING cannot tell identical twins from duplicates; the pedigree has to.
- The script stops here. Mix-ups are resolved by hand (see README).

## Step 03: second QC pass on all batches together

1. **Apply the decisions:** remove `samples_to_exclude.txt`; remove samples whose ID matches `NON_LLNEXT_REGEX` (not cohort members); relabel with `relabel.txt` if given. The same is applied to the autosomal, chrX and HLA files. KING is run again as a sanity check.
2. **HLA back in:** the HLA SNPs are added back from each batch's pass-1 chr6 file (before the HLA exclusion). (authors) HLA is only excluded for KING and PCA; Mendel-error detection can use it, and the earlier author advised putting it back after the relatedness and PCA analyses. These SNPs already passed the pass-1 QC of their own batch.
3. **Only markers present in every batch.** (code, found in the LL-NEXT run) A marker that exists in one batch only is about 100% missing in the other, so it would fail every sample of that batch at the sample call-rate filter. In the LL-NEXT run, without this restriction all samples of the new batch were removed.
4. **Same filters as pass 1, on all samples together:** sample and marker call rate (two rounds), duplicate positions, MAF = 0 and HWE, heterozygosity (4 SD).
   (general) Running the filters on the merged data also changes the results for the earlier batches slightly compared with their own QC; see [KNOWN_LIMITATIONS.md](KNOWN_LIMITATIONS.md).
5. **chrX** is QC'd separately; no sample is removed for X call rate.
6. **Markers removed in the final step**, from three lists:
   - Mendel errors in more than `MENDEL_FRAC` = 1% of the families with both parents genotyped (note: the denominator counts families with both parents listed, not individual trios, as in the earlier run; (code));
   - chrX founder HWE below `FOUNDER_HWE_P_X` = 1e-4, computed on females only (code);
   - chrX MAF = 0 among those females (code).
   Autosomal founder HWE is only reported (`autosomes.snps_REPORT_ONLY_HWE.txt`), not applied, as for batches 1+2. (authors) general HWE is enough.
7. **Output:** `8_second_iteration/final_filtered_genotypes/${FINAL_PREFIX}`.

## Step 04: PCA

- The HLA region is removed; the cohort is projected onto principal components computed on 1000 Genomes common SNPs. (code, authors)
- First round flags non-European samples; the second round (Europeans only) flags outliers within Europeans. **Nothing is removed**; the lists `1st.excl.samples`, `2nd.excl.samples` and `excl_PCA.samples` are for a decision.
- It also writes the mean of the first PCs per group (earlier batches, new batch, 1000G) as a quick check for a batch shift.
- The 1000G reference files are not created by the scripts here.

## Step 05: imputation input

See [IMPUTATION.md](IMPUTATION.md).

## Step 06: post-imputation filtering

Variants only; **no sample is removed**. The recipe is the one used for the earlier imputed batches (`filter_genotypes.sh`, D. Zhernakova), run per chromosome on the imputed VCFs:

- `R2 > 0.4` (`PIQC_R2_MIN`): Minimac's estimate of the imputation accuracy (about the variance of the imputed dosages relative to the variance expected from the allele frequency). Close to 0 means the genotype is a guess based on the allele frequency alone.
- `MAF > 0.05` (`PIQC_MAF_MIN`): rare variants are imputed less reliably and carry little power at a few thousand samples.
- `HWE p > 1e-4` (`PIQC_HWE_P`): strong departures from Hardy–Weinberg point to genotyping or imputation errors. plink2 tests founders only; the pedigree is added after the filtering, so every sample counts as a founder here, as in the earlier batches.
- missingness below 5% (`PIQC_GENO_MAX`): a safety net; imputed data are nearly complete.

The genotypes are read as hard calls (the `GT` field); dosages are not kept in the PLINK files and stay in the VCFs. After the merge, parents and sex are added with `--update-parents` and `--update-sex` from the pedigree with family ID 0 (the imputed VCF samples also get family ID 0).

The thresholds have their own names (`PIQC_*`) in `config.sh`. In the first LL-NEXT run the script read `HWE_P`, which `config.sh` already uses for the QC of the array data (1e-6), so the filter ran with 1e-6 instead of 1e-4 until it was noticed from the plink2 log. Check the options that plink2 prints in the log (`--hwe`, `--maf`, `--geno`, `--extract-if-info`) after every run.

## What changed compared with the original scripts

- All paths and thresholds moved to `config.sh`; no personal paths.
- The hardcoded chain of `sed` commands that relabelled mix-ups in batches 1/2 is replaced by `relabel.txt` and `--update-ids`.
- Inconsistencies fixed: `plink2 --vcf` called on a PLINK prefix (now `--bfile`); chromosome 23/25 file names after `--split-par`; an undefined `${chr}` in the pass-2 HWE block; a relative `cp` of the call-rate sample file; the pass-2 heterozygosity script now takes the QC folder as an argument.
- New: the restriction to markers present in every batch (step 03), and the HLA put-back (step 03).
- Personal library paths removed from the R scripts.
- Step 06 is the post-imputation filtering of the earlier `filter_genotypes.sh` turned into a parametrised script (one chromosome per job plus a merge). The hardcoded `sed` list that renamed duplicate sample IDs was left out: it was specific to batches 1+2.
- In this repository version: the config lookup uses the script's own folder (or `QC_CONFIG`); the HLA window in step 01 now comes from `HLA_FROM`/`HLA_TO` (same values as before); `egrep` became `grep -E`; step 05 and `stage_reference.sh` read their paths from the config. The QC logic itself was not changed.
