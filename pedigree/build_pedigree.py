#!/usr/bin/env python3
"""
build_pedigree.py -- build PLINK pedigree rows (FID IID father mother sex -9) for the new batch
from the LL-NEXT metadata, using the conventions of the batch 1+2 pedigree_info.txt.
Only the python standard library is used (no pandas on the cluster).

Conventions (learned from pedigree_info.txt of batches 1+2):
  * IID = LLNEXT id without the 'LLNEXT' prefix (000001, 000002 ...)
  * a repeat sample of the same mother keeps its own row (000001_1, 000001_2), parents 0 0, sex 2
  * children point to the BASE mother id (000001), never to the suffixed one
  * father = partner, only if the partner is itself a row in the data (batches 1+2+new batch)
  * partners: parents 0 0, sex 1 ; mothers: sex 2 ; infants: sex from infant_misc_sex

Inputs
  --meta      TSV with columns FAMILY next_id_mother next_id_infant next_id_partner twin_pair infant_misc_sex
  --sheet     CSV/TSV of the new batch (sample_id, remark, LLNEXT_ID ... as in batch3_LLNEXT.xlsx)
  --existing  pedigree_info.txt of batches 1+2 (optional but strongly recommended)
Outputs (prefix --out)
  <out>_samples.tsv       sample_id  vcf_name  new_IID  base_id  FID  role
  <out>_pedigree_new.txt  rows for the new samples
  <out>_pedigree_all.txt  existing rows + new rows (no duplicated IID)  -> use as pedigree_ref
  <out>_renaming.txt      PLINK --update-ids file: oldFID oldIID newFID newIID   (old FID = 0, old IID = name in the VCF)
  <out>_twins.txt         infants flagged twin_pair=yes (expect identical/sibling pairs in KING)
  <out>_filled_links.txt  old rows whose missing (0) father/mother could now be filled (parent is in the new batch)
  <out>_already_in_old.txt new samples whose IID already exists in batch 1/2: sample_id, old IID, new IID (<iid>_b3, kept distinct for --bmerge)
  <out>_validation_diffs.txt every old row that differs from the rebuilt one, with a category
  validation printed to stdout when --existing is given
"""
import argparse, csv, re, sys
from collections import defaultdict

def rd(path):
    f = open(path, newline='', encoding='utf-8-sig')
    s = f.read(20000); f.seek(0)
    try: d = csv.Sniffer().sniff(s, delimiters=',;\t')
    except csv.Error: d = csv.excel_tab
    return list(csv.DictReader(f, dialect=d))

def strip_prefix(x): return re.sub(r'^LLNEXT', '', (x or '').strip())
def base(x):
    x = strip_prefix(x)
    x = re.sub(r'_M\d+$', '', x)
    return re.sub(r'_\d+$', '', x)

ap = argparse.ArgumentParser()
ap.add_argument('--meta', required=True); ap.add_argument('--sheet', required=True)
ap.add_argument('--existing'); ap.add_argument('--out', default='batch3')
ap.add_argument('--exclude', help='comma-separated sheet sample_ids to drop (e.g. no data / failed): LLNEXT000003,LLNEXT000004_2')
ap.add_argument('--vcfname', help='file: sheet_sample_id <TAB> name used in the VCF/IDAT when it differs (e.g. LLNEXT000005 LLNEXT000005rep)')
a = ap.parse_args()

meta = rd(a.meta)
infants, mothers, partners = {}, {}, {}
twins = []
for r in meta:
    fam = r['FAMILY']; m = base(r['next_id_mother']); i = base(r['next_id_infant'])
    p = base(r['next_id_partner']) if (r['next_id_partner'] or 'NA') != 'NA' else ''
    if i: infants[i] = (fam, m, p, (r['infant_misc_sex'] or '').lower())
    if m: mothers.setdefault(m, fam)
    if p: partners.setdefault(p, fam)
    if (r.get('twin_pair') or '').lower() == 'yes' and i: twins.append((fam, m, i))

existing = []
if a.existing:
    for line in open(a.existing):
        t = line.split()
        if len(t) >= 6: existing.append(t[:6])

# ---- new samples from the sheet (failed runs are dropped) --------------------
excluded = {x.strip() for x in (a.exclude or '').split(',') if x.strip()}
vmap = {}
if a.vcfname:
    for line in open(a.vcfname):
        t = line.split()
        if len(t) >= 2: vmap[t[0]] = t[1]
sheet = [r for r in rd(a.sheet) if (r.get('remark') or '').strip().lower() != 'failed'
         and r['sample_id'].strip() not in excluded]
raw = []
for r in sheet:
    sid = r['sample_id'].strip()
    iid = strip_prefix(sid)               # 000006_M3, 000007_2, 000004_2, 000005 ...
    raw.append((sid, iid, base(sid)))
use = defaultdict(int)
for _, _, b in raw: use[b] += 1
samples = []                               # (sample_id, new_iid, base)
seen = set()
for sid, iid, b in raw:
    # old style ids like 000008_M12 become plain 000008 unless that would collide
    new = b if (use[b] == 1 and re.search(r'_M\d+$', iid)) else iid
    if new in seen:                        # second row of an id already used (e.g. repeat after failed) -> same sample
        continue
    seen.add(new); samples.append((sid, new, b))

old_iids = {t[1] for t in existing}
# a new sample whose IID already exists in batches 1+2 is a re-genotyped person: keep it distinct (<iid>_b3)
# samples: (sample_id, final_iid, base, iid_used_for_prediction)
samples = [(sid, (new + '_b3') if new in old_iids else new, b, new) for sid, new, b in samples]

universe = {t[1] for t in existing} | {s[1] for s in samples}
by_base = defaultdict(list)
for u in sorted(universe): by_base[base(u)].append(u)

def pointer(b):
    if b in universe: return b
    return by_base[b][0] if by_base.get(b) else '0'

def predict(iid):
    b = base(iid)
    if b in infants:
        fam, m, p, sx = infants[b]
        return fam, pointer(p) if p else '0', pointer(m) if m else '0', {'male': '1', 'female': '2'}.get(sx, '0'), 'infant'
    if b in mothers:   return mothers[b], '0', '0', '2', 'mother'
    if b in partners:  return partners[b], '0', '0', '1', 'partner'
    return None

# ---- new rows ------------------------------------------------------------------
new_rows, missing = [], []
tsv = open(a.out + '_samples.tsv', 'w'); ren = open(a.out + '_renaming.txt', 'w')
tsv.write('sample_id\tvcf_name\tnew_IID\tbase_id\tFID\trole\n')
for sid, iid, b, orig in samples:
    p = predict(orig)
    if p is None:
        missing.append(sid); continue
    fam, fa, mo, sx, role = p
    vn = vmap.get(sid, sid)
    tsv.write(f'{sid}\t{vn}\t{iid}\t{b}\t{fam}\t{role}\n')
    ren.write(f'0\t{vn}\t{fam}\t{iid}\n')
    if iid not in old_iids: new_rows.append([fam, iid, fa, mo, sx, '-9'])
filled, existing_out = [], []
for row in existing:
    fam, iid, fa, mo, sx, ph = row
    p = predict(iid)
    nfa, nmo = fa, mo
    if p:
        if fa == '0' and p[1] != '0': nfa = p[1]
        if mo == '0' and p[2] != '0': nmo = p[2]
    if (nfa, nmo) != (fa, mo): filled.append((iid, fa, mo, nfa, nmo))
    existing_out.append([fam, iid, nfa, nmo, sx, ph])
open(a.out + '_filled_links.txt', 'w').write('iid\told_father\told_mother\tnew_father\tnew_mother\n' + ''.join('\t'.join(x) + '\n' for x in filled))
# parent-sex consistency: father must be male (1), mother female (2); otherwise the link is dropped (KING/PLINK refuse such pedigrees)
_rows = existing_out + new_rows
_sex = {r[1]: r[4] for r in _rows}
_conf = []
for r in _rows:
    if r[2] != '0' and r[2] in _sex and _sex[r[2]] != '1': _conf.append((r[1], 'father', r[2], _sex[r[2]])); r[2] = '0'
    if r[3] != '0' and r[3] in _sex and _sex[r[3]] != '2': _conf.append((r[1], 'mother', r[3], _sex[r[3]])); r[3] = '0'
open(a.out + '_parent_sex_conflicts.txt', 'w').write('iid\trole\tparent\tparent_sex\n' + ''.join('\t'.join(c) + '\n' for c in _conf))
print(f'parent links dropped because of parent sex conflict: {len(_conf)} (see _parent_sex_conflicts.txt)')
open(a.out + '_already_in_old.txt', 'w').write(''.join(f'{sid}\t{orig}\t{iid}\n' for sid, iid, b, orig in samples if orig in old_iids))
open(a.out + '_pedigree_new.txt', 'w').write(''.join('\t'.join(r) + '\n' for r in new_rows))
open(a.out + '_pedigree_all.txt', 'w').write(''.join('\t'.join(r) + '\n' for r in existing_out + new_rows))
open(a.out + '_twins.txt', 'w').write(''.join('\t'.join(t) + '\n' for t in twins))
print(f'new samples: {len(samples)}  new pedigree rows: {len(new_rows)}  not in metadata: {len(missing)}')
if missing: print('  not in metadata:', ', '.join(missing[:20]))

# ---- validation against the old pedigree --------------------------------------
print(f'filled missing parent links on old rows: {len(filled)}   already in old pedigree: {sum(1 for x in samples if x[3] in old_iids)}')
if existing:
    n = ok = none = 0; cats = defaultdict(int); out = open(a.out + '_validation_diffs.txt', 'w')
    out.write('category\tiid\told(fid,father,mother,sex)\trebuilt\n')
    for fam, iid, fa, mo, sx, _ in existing:
        p = predict(iid)
        if p is None: none += 1; continue
        n += 1
        exp = (p[0], p[1], p[2], sx if p[4] == 'partner' else p[3])
        got = (fam, fa, mo, sx)
        if got == exp: ok += 1; continue
        if got[0] != exp[0] or got[3] != exp[3]: c = 'family_or_sex'
        elif (fa == '0' and exp[1] != '0') or (mo == '0' and exp[2] != '0'): c = 'old_parent_missing_now_known'
        elif (fa != '0' and exp[1] == '0') or (mo != '0' and exp[2] == '0'): c = 'old_parent_set_rebuilt_missing'
        else: c = 'parent_id_variant'
        cats[c] += 1; out.write(f'{c}\t{iid}\t{got}\t{exp}\n')
    print(f'validation vs existing: {ok}/{n} rows identical; {none} existing rows not found in metadata')
    for c, k in sorted(cats.items()): print(f'  {c}: {k}')
    print('  details in', a.out + '_validation_diffs.txt')
