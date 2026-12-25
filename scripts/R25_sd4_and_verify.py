# -*- coding: utf-8 -*-
"""R25: SD4 lead 表解析 + GCST90861010 流式提取 + 五祖先验证汇总.
依赖: /tmp/nc2026_supp.xlsx (Nat Commun 2026 MOESM3), scripts/GCST90861010.tsv.gz (md5-verified)."""
import pandas as pd, json, gzip, csv

# 1) SD4 解析: 37 个 lead 的已标注五祖先效应
df = pd.read_excel('/tmp/nc2026_supp.xlsx', sheet_name='SD4', header=None)
cur, records = None, {}
for r in range(6, len(df)):
    row = df.iloc[r]
    v = str(row[0])
    if v not in ('nan',) and str(row[1]) != 'nan':
        cur = v
        records[cur] = {'chr': row[1], 'pos38': row[2], 'EA': row[3], 'NEA': row[4],
                        'gene': row[5], 'assocP': row[7], 'ancP': row[8], 'resP': row[9], 'pops': {}}
    if cur and str(row[11]) != 'nan':
        records[cur]['pops'][str(row[11])] = {'EAF': row[12], 'beta': row[13], 'se': row[14], 'p': row[15]}
json.dump(records, open('results/R25_britonunes_sd4_leads.json', 'w'), indent=1, default=str)

# 2) 流式提取 11 个 Gu2025 lead 的 MR-MEGA 总体检验列
ours = ['rs10758593','rs2233580','rs35859536','rs4148646','rs10466351','rs10487796',
        'rs9348441','rs2882298','rs6113722','rs10795945','rs149336329']
cols_needed = ['rs_id','chromosome','base_pair_location','effect_allele','effect_allele_frequency',
               'n','P.value_association','P.value_ancestry_het','P.value_residual_het','lnBF',
               'beta','beta_0','beta_1','beta_2','beta_3']
hits = {}
with gzip.open('scripts/GCST90861010.tsv.gz', 'rt') as f:
    rd = csv.reader(f, delimiter='\t')
    hdr = next(rd)
    i = {h: k for k, h in enumerate(hdr)}
    for row in rd:
        rs = row[i['rs_id']].strip()
        if rs in ours and rs not in hits:
            hits[rs] = {c: row[i[c]] for c in cols_needed}
r12 = json.load(open('results/R12_gendip_replication.json'))
gu = {l['rsid']: l['discovery'] for l in r12['leads']}
out = {'source': 'GCST90861010 MR-MEGA trans-ancestry GDM meta, n=906,568 (PMID 42225636), md5 ffc3c68701965a90f6d1ed9910953a81',
       'note': 'overall beta column is #NA for all leads; per-ancestry beta_0..3 unlabeled and unstable for small ancestries; verification uses MR-MEGA omnibus P + published labeled SD4 ancestry table',
       'leads': {}}
for rs in ours:
    h = hits.get(rs, {})
    out['leads'][rs] = {'assoc_P': float(h['P.value_association']) if h.get('P.value_association') else None,
                        'het_P': float(h['P.value_ancestry_het']) if h.get('P.value_ancestry_het') else None,
                        'n': h.get('n'), 'EA_meta': h.get('effect_allele'), 'EA_gu': gu[rs]['ea'],
                        'in_sd4': rs in records,
                        'sd4_pops': records.get(rs, {}).get('pops')}
json.dump(out, open('results/R25_ancestry_verify_results.json', 'w'), indent=1)
print('saved R25_sd4_and_verify outputs')
