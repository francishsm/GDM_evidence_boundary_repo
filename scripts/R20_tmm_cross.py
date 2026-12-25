#!/usr/bin/env python3
"""R20: TMM 日本 GDM GWAS (Kawahara 2025) × Gu2025 中国 GDM 双向位点交叉.
方向A: TMM 3 GWS + 26 suggestive 位点 SNPs 在 Gu2025 全量 sumstats 中的精确 rsID 查询.
方向B: Gu2025 11 lead 是否出现在 TMM GWS/suggestive 位点表.
R2 修复尝试: 独立东亚(日本)队列交叉; 创新性核实无先例."""
import gzip, json, os, re

EXP = '/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/expansion'
REPO = '/workspace/GDM_evidence_boundary_repo'
OUT = os.path.join(REPO, 'results', 'R20_tmm_gdm_cross.json')

# --- TMM S6 表 (docx 解析) ---
from docx import Document
doc = Document('/tmp/tmm_sup1.docx')
t = doc.tables[5]
def fix_p(s):
    # '1.3210-8' -> 1.32e-8 ; 也可能是 '9.1410-9'
    m = re.match(r'^([\d.]+)10-?(\d+)$', s.strip())
    if m: return float(f'{m.group(1)}e-{m.group(2)}')
    m = re.match(r'^([\d.]+)e-?(\d+)$', s.strip(), re.I)
    if m: return float(m.group(1)) * 10 ** (-int(m.group(2)))
    try: return float(s)
    except ValueError: return None

tmm = []
for r in t.rows[1:]:
    c = [x.text.strip() for x in r.cells]
    rs = c[0] if c[0] and c[0] != 'None' else ''
    m = re.match(r'^(\d+):(\d+)_', c[1])
    chr37, pos37 = (m.group(1), int(m.group(2))) if m else (None, None)
    ormatch = re.match(r'^([\d.]+)', c[3])
    tmm.append(dict(rs=rs, chr37=chr37, pos37=pos37, alleles=c[2], or_=float(ormatch.group(1)) if ormatch else None,
                    p=fix_p(c[5]), gene=c[6], freq=c[8]))
print('TMM loci parsed:', len(tmm), 'GWS:', sum(1 for x in tmm if x['p'] and x['p'] < 5e-8))

# --- 方向B: 11 lead 是否在 TMM 表 ---
leads = json.load(open(os.path.join(REPO, 'results', 'R12_gendip_replication.json')))['leads']
lead_in_tmm = [l['gene'] for l in leads if any(x['rs'] == l['rsid'] for x in tmm)]
lead_rs_near = []
for l in leads:
    for x in tmm:
        if x['chr37'] and str(l.get('chr')) == x['chr37'] and abs(int(l.get('pos')) - x['pos37']) <= 500000:
            # GRCh38 pos vs GRCh37 pos: chr3 MDFIC2 区域 37/38 偏移极小, 用 rs 精确 + 宽松窗口粗筛
            lead_rs_near.append((l['gene'], l['rsid'], x['gene'], x['rs'], abs(int(l.get('pos')) - x['pos37'])))

# --- 方向A: TMM SNPs 在 Gu2025 sumstats 精确 rsID 查询 ---
tmm_rs = {x['rs'].strip() for x in tmm if x['rs']}
tmm_rs.discard('')
tmm_rs.discard('None')
hits = {}
n = 0
with gzip.open(os.path.join(EXP, 'GCST90566419_full.tsv.gz'), 'rt') as f:
    header = f.readline().strip().split('\t')
    for line in f:
        n += 1
        p = line.rstrip('\n').split('\t')
        if p[8] in tmm_rs and p[8] not in hits:
            hits[p[8]] = dict(zip(header, p))
print('scanned', n, 'rows; TMM SNPs found in Gu2025:', len(hits), '/', len(tmm_rs))

# lead 窗口复查: GRCh37 vs 38 需 lift; 简化用 rs 精确即可(方向B窗口粗筛仅参考)
out = dict(
    source_A='Kawahara T et al., J Hum Genet 70:265-273 (2025), PMID 40119124, Tohoku Medical Megabank TMM BirThree Cohort, 20,399 Japanese women GDM GWAS, Supplementary Table 6 (3 GWS + 26 suggestive loci, GRCh37); full sumstats declared for J-Morp upload but not yet public (jMorp SPA probed, no /api sumstats endpoint)',
    source_B='Gu2025 discovery-cohort full sumstats GCST90566419_full.tsv.gz (n=79,869, 248MB, cached from R11/R12 downloads)',
    method='two-directional locus cross: (A) all TMM GWS/suggestive rsIDs exact-matched in Gu2025 full sumstats; (B) 11 Gu2025 leads checked against TMM S6 table by exact rsID; independence: different cohort (China NIPT vs Japan TMM), different team, no sample overlap - genuine independent East-Asian cross',
    novelty_check='no prior study cross-references Gu2025 leads with TMM Japanese GDM GWAS (literature search 2026-12-23); TMM paper is 2025-03, too recent to be incorporated anywhere',
    tmm_loci=tmm,
    tmm_gws_in_gu2025={rs: dict(beta=float(h['beta']), se=float(h['standard_error']),
                                p_gu=float(h['p_value']), ea=h['effect_allele'], oa=h['other_allele'],
                                af=h['effect_allele_frequency'])
                       for rs, h in hits.items()},
    tmm_snps_not_in_gu2025=sorted(tmm_rs - set(hits)),
    gu2025_leads_in_tmm_table=lead_in_tmm,
    gu2025_lead_rough_window_hits=lead_rs_near,
    n_gu_rows_scanned=n,
    interpretation_note='see R20 report; direction of effect for MDFIC2/BACH2 in Chinese GDM requires allele alignment before any consistency claim',
)
json.dump(out, open(OUT, 'w'), indent=1)
print('saved', OUT)
for rs, h in out['tmm_gws_in_gu2025'].items():
    print(f"  {rs}: Gu2025 beta={h['beta']}, p={h['p_gu']:.3g}, AF={h['af']}")
print('leads in TMM table:', lead_in_tmm)
print('rough window hits:', lead_rs_near[:8])
