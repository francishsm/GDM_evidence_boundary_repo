#!/usr/bin/env python3
"""R19: GCST90861010 multi-ancestry GDM meta - lead-level verification for SAS/AFR/HIS.
流式扫描 906MB tsv.gz, 精确 rsID 匹配 11 个 Gu2025 GDM lead; 自适应表头.
N2 修复: 跨祖先验证从 EAS/EUR 扩展至 SAS/AFR/HIS."""
import gzip, json, os, sys, csv, io

REPO = '/workspace/GDM_evidence_boundary_repo'
F = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'GCST90861010.tsv.gz')
OUT = os.path.join(REPO, 'results', 'R19_multi_ancestry_leads.json')

leads = json.load(open(os.path.join(REPO, 'results', 'R12_gendip_replication.json')))['leads']
rsids = {l['rsid']: l for l in leads}

# 表头探测
with gzip.open(F, 'rt') as f:
    header_line = f.readline()
hdr = header_line.lstrip('#').strip().split('\t')
print('columns:', hdr)

def col(name_alts):
    for a in name_alts:
        for i, h in enumerate(hdr):
            if h.lower() == a.lower(): return i
    for a in name_alts:
        for i, h in enumerate(hdr):
            if a.lower() in h.lower(): return i
    return None

i_rs  = col(['rsid', 'rs_id', 'rs', 'variant_id', 'ID'])
i_chrom = col(['chromosome', 'chr'])
i_pos = col(['base_position', 'position', 'bp'])
# 祖先列: 形如 <ANC>_beta / beta_SAS 等; 先收集所有列名
anc_col = {}
for h in hdr:
    hu = h.lower()
    for anc in ('sas', 'afr', 'his', 'eas', 'eur', 'amr'):
        if anc in hu and any(k in hu for k in ('beta', 'pval', 'p_value', 'pvalue', 'effect', 'se', 'stderr', 'zscore', 'z_score', 'freq', 'af')):
            anc_col.setdefault(anc, []).append((hdr.index(h), h))
print('ancestry cols:', {k: len(v) for k, v in anc_col.items()})

hits = {}
n = 0
with gzip.open(F, 'rt') as f:
    rd = csv.reader(f, delimiter='\t')
    next(rd)  # header already consumed; skip repeated header if present
    for row in rd:
        n += 1
        if n % 20000000 == 0: print('rows', n, flush=True)
        if i_rs >= len(row): continue
        rs = row[i_rs].strip()
        if rs in rsids and rs not in hits:
            hits[rs] = dict(row=row)

print('scanned rows:', n, 'hits:', list(hits))

out = dict(
    source='Brito Nunes et al. 2026 (PMID 42225636), multi-ancestry GDM GWAS meta GCST90861010 via GWAS Catalog FTP (concurrent ranged download, md5-verified)',
    method='streaming exact rsID match of 11 Gu2025 GDM leads; per-ancestry statistics read directly from meta columns; N2 fix',
    n_rows_scanned=n,
    columns=hdr,
    leads_found=sorted(hits),
    leads_missing=sorted(set(rsids) - set(hits)),
    hits={rs: dict(zip(hdr, hits[rs]['row'])) for rs in hits},
)
json.dump(out, open(OUT, 'w'), indent=1)
print('saved', OUT)
