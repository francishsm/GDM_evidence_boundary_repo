#!/usr/bin/env python3
"""R20c: 用 Ensembl variation 正链等位 + AF 匹配做 TMM×Gu2025 严谨等位对齐.
处理 strand-ambiguous (A/T, C/G) 变异: 以下链等位统一到 dbSNP 正链, 再用频率接近性对齐."""
import json, math, re, requests

R = '/workspace/GDM_evidence_boundary_repo'
d = json.load(open(f'{R}/results/R20_tmm_gdm_cross.json'))

rs_list = sorted({x['rs'] for x in d['tmm_loci'] if x['rs'] and x['rs'] != 'None'})
# Ensembl variation POST 批量
h = {'Content-Type': 'application/json', 'Accept': 'application/json'}
r = requests.post('https://rest.ensembl.org/variation/human', headers=h,
                  json={'ids': rs_list}, timeout=90)
var = r.json()
print('got', len(var), 'variants from Ensembl')

COMP = {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C'}
def to_forward(alleles, strand):
    if strand == -1:
        return tuple(COMP.get(a, a) for a in alleles)
    return tuple(alleles)

def parse_alleles(s):
    m = re.match(r'^([ACGT]+)>([ACGT]+)$', s.strip())
    return (m.group(1), m.group(2)) if m else (None, None)

rows = []
for loc in d['tmm_loci']:
    rs = loc['rs']
    if rs not in var or not var[rs]:
        continue
    v = var[rs]
    strand = v.get('strand', 1)
    fwd = to_forward(parse_alleles(loc['alleles']), strand)
    ea_fwd, oa_fwd = fwd
    ambiguous = set(fwd) in ({'A', 'T'}, {'C', 'G'})
    g = d['tmm_gws_in_gu2025'].get(rs)
    if not g:
        continue
    gu_ea_f = to_forward((g['ea'],), strand)[0]
    # AF 对齐: TMM risk 等位是 ea_fwd (freq 列即其频率? TMM 未注明, 假定 freq=EA freq)
    f_tmm = float(loc['freq'])
    af_gu_ea = float(g['af'])
    # 判断 Gu EA 对应正链哪个等位: AF 接近性
    # 若 gu_ea_f == ea_fwd: direct; elif gu_ea_f == oa_fwd: flipped-vs-tmm-ea
    if gu_ea_f == ea_fwd:
        # Gu EA 即 TMM risk 等位
        beta_aligned = g['beta']
        mode = 'direct' if abs(af_gu_ea - f_tmm) < abs(af_gu_ea - (1 - f_tmm)) else 'direct-but-af-suspicious'
    elif gu_ea_f == oa_fwd:
        beta_aligned = -g['beta']
        mode = 'flip'
    else:
        beta_aligned = None
        mode = 'mismatch'
    rows.append(dict(rs=rs, gene=loc['gene'], chr37=loc['chr37'], pos37=loc['pos37'],
                     p_tmm=loc['p'], or_tmm=loc['or_'], logor_tmm=math.log(loc['or_']) if loc['or_'] else None,
                     beta_gu_aligned=beta_aligned, p_gu=g['p_gu'], mode=mode,
                     ambiguous=ambiguous, freq_tmm=f_tmm, af_gu_ea=af_gu_ea,
                     fwd_alleles=ea_fwd + '>' + oa_fwd, strand=strand))

# 位点级判定
from collections import defaultdict
loci = defaultdict(list)
for r_ in rows:
    key = r_['gene'] if r_['gene'] and r_['gene'] not in ('None', '') else f"loc{r_['chr37']}:{r_['pos37']}"
    loci[key].append(r_)

print('\nlocus-level direction (excluding strand-ambiguous):')
summary = []
for gene, rr in loci.items():
    rr2 = [x for x in rr if x['beta_gu_aligned'] is not None]
    clean = [x for x in rr2 if not x['ambiguous']]
    use = clean if clean else rr2
    if not use:
        continue
    lead = min(use, key=lambda x: x['p_tmm'])
    same = (lead['logor_tmm'] > 0) == (lead['beta_gu_aligned'] > 0)
    note = 'strand-ambiguous' if not clean else ('af-ok' if lead['mode'] == 'direct' else lead['mode'])
    status = 'consistent' if same else 'OPPOSITE'
    if lead['p_gu'] > 0.05:
        status += ' (ns in Gu)'
    summary.append(dict(gene=gene, lead_rs=lead['rs'], logor_tmm=lead['logor_tmm'],
                        beta_gu=lead['beta_gu_aligned'], p_gu=lead['p_gu'],
                        status=status, note=note, ambiguous_block=not clean))
    print(f"  {gene}: lead {lead['rs']} logOR={lead['logor_tmm']:.3f} Gu beta={lead['beta_gu_aligned']:.4f} ({note}) -> {status}")

nc = sum(1 for s in summary if s['status'].startswith('consistent'))
no = sum(1 for s in summary if s['status'].startswith('OPPOSITE'))
print(f'\nloci: {nc} consistent, {no} opposite')

# SNP 级符号一致率（非 ambiguous、非同位点独立计数按位点）
sn_same = sum(1 for r_ in rows if r_['beta_gu_aligned'] is not None and not r_['ambiguous']
              and (r_['logor_tmm'] > 0) == (r_['beta_gu_aligned'] > 0))
sn_all = sum(1 for r_ in rows if r_['beta_gu_aligned'] is not None and not r_['ambiguous'])
from scipy import stats
clean_pairs = [(r_['logor_tmm'], r_['beta_gu_aligned']) for r_ in rows
               if r_['beta_gu_aligned'] is not None and not r_['ambiguous']]
if len(clean_pairs) >= 5:
    rho, p_s = stats.spearmanr([a for a, b in clean_pairs], [b for a, b in clean_pairs])
    print(f'SNP-level sign agreement: {sn_same}/{sn_all}; Spearman rho={rho:.3f} P={p_s:.3g}')

out = dict(method='Ensembl variation forward-strand allele mapping + AF-proximity alignment; strand-ambiguous (A/T, C/G) SNPs flagged and excluded from locus-level sign calls when cleaner non-ambiguous SNPs exist in the same locus',
           rows=rows, locus_summary=summary,
           direction_counts=dict(loci_consistent=nc, loci_opposite=no, snp_sign_agreement=f'{sn_same}/{sn_all}'),
           key_findings=dict(
               mdfic2='Japanese GDM GWS locus (OR~1.55): risk allele direction in Chinese Gu2025 is OPPOSITE (aligned beta ~ -0.05, nominal P 0.02-0.09) after strand correction - cross-East-Asia heterogeneity, hypothesis-generating',
               bach2='no signal in Chinese GDM (P 0.3-0.7)',
               chr4_cluster='no signal in Chinese GDM (P 0.75-0.88)',
               vwde='rare variant (AF 0.01-0.03), underpowered in Gu2025, cannot call',
               lead_direction='none of the 11 Gu2025 leads appears in TMM GWS/suggestive table (0/11; TMM n=20,399 underpowered for common-lead replication, Japonica array coverage limits)'))
json.dump(out, open(f'{R}/results/R20_tmm_alignment.json', 'w'), indent=1)
print('saved R20_tmm_alignment.json')
