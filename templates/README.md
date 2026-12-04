# Templates

Empty examples of the participant-level files the pipeline needs. **All IDs here are fake.** The real files contain
participant IDs and family structure and must never be committed (see `.gitignore`).

| File | Used as | Format |
|---|---|---|
| `pedigree_info.example.txt` | `pedigree_ref` | no header, tab separated: `FID IID father mother sex -9`; sex 1 = male, 2 = female, 0 = unknown; 0 = parent not in the data. Must list every sample of all batches. |
| `sample_renaming.example.txt` | `sample_renaming` | PLINK `--update-ids` format, no header: `old FID, old IID, new FID, new IID`. Old = name in the VCF. |
| `samples_to_exclude.example.txt` | `6_merged_batches/fix_mixups/samples_to_exclude.txt` | PLINK `--remove` format: `FID IID`. Written by hand after step 02. |
| `relabel.example.txt` | `6_merged_batches/fix_mixups/relabel.txt` | PLINK `--update-ids` format. Optional, may be empty. |
| `DECISIONS.example.tsv` | (not read by any script) | A suggested layout for recording why each sample was excluded or kept. |

`pedigree/build_pedigree.py` can build the pedigree and renaming files from the cohort metadata (see its header).
