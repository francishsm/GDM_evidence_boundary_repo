# -*- coding: utf-8 -*-
"""跨表型母胎效应分离（姊妹篇核心分析）
4 个妊娠糖代谢表型 (GDM, FG, 1hG, 2hG) x 10 个可评估 lead
严格口径：
 - DINGO EUR，同一 GenDiP 联盟，非独立复制；
 - 表型相关（共享样本），不做跨表型 meta；
 - 用条件母/胎 P (P_M_ADJ / P_F_ADJ) 做归因；BH FDR 控制多重检验；
 - 效应的 raw beta 量纲不同（GDM liability scale vs 血糖 mmol/L），只比较 z 与归因模式。
"""
import json, math
from collections import Counter, defaultdict
from scipy.stats import norm, spearmanr, binomtest

BASE = '/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000'
d = json.load(open(BASE + '/expansion/dingo_leads_raw.json'))
leads = json.load(open(BASE + '/orthocoloc/lead_info.json'))
rs2gene = {v['rsid']: g for g, v in leads.items()}
PH = ['GDM', 'FG', '1hG', '2hG']
RS = list(d['GDM'].keys())
ALPHA = 0.05


def bh_fdr(pvals):
    """返回与输入同序的 BH-FDR q 值。"""
    n = len(pvals)
    order = sorted(range(n), key=lambda i: pvals[i])
    q = [0.0] * n
    prev = 1.0
    for rank in range(n, 0, -1):
        i = order[rank - 1]
        val = pvals[i] * n / rank
        prev = min(prev, val)
        q[i] = prev
    return q


# ---------- 1. 建立 4 表型 x lead 的完整记录 ----------
records = []
for rs in RS:
    gene = rs2gene.get(rs, '?')
    for ph in PH:
        r = d[ph][rs]
        bm, se_m = float(r['BETA_M_ADJ']), float(r['SE_M_ADJ'])
        bf, se_f = float(r['BETA_F_ADJ']), float(r['SE_F_ADJ'])
        zm, zf = bm / se_m, bf / se_f
        records.append(dict(gene=gene, rsid=rs, phen=ph,
                            beta_m=bm, se_m=se_m, z_m=zm, p_m=float(r['P_M_ADJ']),
                            beta_f=bf, se_f=se_f, z_f=zf, p_f=float(r['P_F_ADJ']),
                            p_2df=float(r['P_2DF']),
                            p_m_meta=float(r['P_M_META']), p_f_meta=float(r['P_F_META']),
                            ea=r['EA'], nea=r['NEA']))

# ---------- 2. BH-FDR（40 检验/轴，10 lead x 4 表型）----------
qm = bh_fdr([r['p_m'] for r in records])
qf = bh_fdr([r['p_f'] for r in records])
for r, a, b in zip(records, qm, qf):
    r['q_m'], r['q_f'] = a, b

# ---------- 3. 名义 + FDR 双重归因分类 ----------
def classify(r, pkey):
    if pkey == 'q':
        pm, pf = r['q_m'], r['q_f']
    else:
        pm, pf = r['p_m'], r['p_f']
    msig, fsig = pm < ALPHA, pf < ALPHA
    if msig and not fsig:
        return 'maternal-only'
    if fsig and not msig:
        return 'fetal-only'
    if msig and fsig:
        return 'bidirectional-same' if r['beta_m'] * r['beta_f'] > 0 else 'bidirectional-opposite'
    return 'neither'

for r in records:
    r['pattern_nominal'] = classify(r, 'p')
    r['pattern_fdr'] = classify(r, 'q')

# ---------- 4. 每 lead 跨 4 表型的归因矩阵 ----------
print('=' * 78)
print('跨表型母胎归因矩阵（每行=lead，每列=表型；M=母体显著, F=胎儿显著, —=均不显著, B↑/B↓=双向同/反向）')
short = {'maternal-only': 'M', 'fetal-only': 'F', 'bidirectional-same': 'B↑',
         'bidirectional-opposite': 'B↓', 'neither': '—'}
print(f"{'gene':9s} {'rsid':14s} " + ' '.join(f'{ph:>7s}' for ph in PH) + '   M计数 F计数 (名义/FDR)')
matrix = {}
for rs in RS:
    gene = rs2gene.get(rs, '?')
    row = [r for r in records if r['rsid'] == rs]
    cells = [short[r['pattern_nominal']] for r in row]
    mcnt_n = sum(1 for r in row if r['p_m'] < ALPHA)
    fcnt_n = sum(1 for r in row if r['p_f'] < ALPHA)
    mcnt_f = sum(1 for r in row if r['q_m'] < ALPHA)
    fcnt_f = sum(1 for r in row if r['q_f'] < ALPHA)
    matrix[rs] = dict(gene=gene, cells=cells, m_nom=mcnt_n, f_nom=fcnt_n,
                      m_fdr=mcnt_f, f_fdr=fcnt_f)
    print(f"{gene:9s} {rs:14s} " + ' '.join(f'{c:>7s}' for c in cells) +
          f"   {mcnt_n}/{mcnt_f}  {fcnt_n}/{fcnt_f}")

# ---------- 5. 母体效应方向跨表型一致性（等位基因已核对一致）----------
print('\n' + '=' * 78)
print('母体条件效应方向跨 4 表型一致性（sign of BETA_M_ADJ，等位基因全部一致）')
dir_consistent = 0
for rs in RS:
    row = [r for r in records if r['rsid'] == rs]
    signs = [1 if r['beta_m'] > 0 else -1 for r in row]
    consist = len(set(signs)) == 1
    dir_consistent += int(consist)
    print(f"  {rs2gene.get(rs,'?'):9s} signs={signs} {'一致' if consist else '不一致'}")
print(f'方向跨表型一致的 lead: {dir_consistent}/{len(RS)}')

# ---------- 6. 母体 z 跨表型 Spearman 相关（10 lead 上）----------
print('\n' + '=' * 78)
print('母体效应 z 跨表型 Spearman ρ（10 leads；效应量纲不同，用 z 与 -log10P）')
rho_pairs = {}
for i, a in enumerate(PH):
    for b in PH[i+1:]:
        za = [next(r['z_m'] for r in records if r['rsid'] == rs and r['phen'] == a) for rs in RS]
        zb = [next(r['z_m'] for r in records if r['rsid'] == rs and r['phen'] == b) for rs in RS]
        rho, pv = spearmanr(za, zb)
        rho_pairs[f'{a}-{b}'] = (round(rho, 3), pv)
        print(f'  {a:4s} vs {b:4s}: ρ={rho:+.3f}, P={pv:.3g}')

# ---------- 7. 胎儿效应在 1hG/2hG 是否富集（探索性）----------
fetal_counts = Counter(r['phen'] for r in records if r['p_f'] < ALPHA)
print('\n名义胎儿效应显著计数（按表型）:', dict(fetal_counts))
fetal_fdr_counts = Counter(r['phen'] for r in records if r['q_f'] < ALPHA)
print('FDR 胎儿效应显著计数（按表型）:', dict(fetal_fdr_counts))
mat_counts = Counter(r['phen'] for r in records if r['p_m'] < ALPHA)
print('名义母体效应显著计数（按表型）:', dict(mat_counts))

# ---------- 8. 条件 vs 边缘（母体）比较：胎儿调整的影响 ----------
att = [(r['p_m_meta'], r['p_m']) for r in records]
weaken = sum(1 for a, b in att if b > a)  # 条件 P 变大 = 调整胎儿后减弱
print(f'\n胎儿调整后母体 P 变大（效应减弱）: {weaken}/{len(att)}')

# ---------- 9. 汇总统计 ----------
nom = Counter(r['pattern_nominal'] for r in records)
fdr = Counter(r['pattern_fdr'] for r in records)
print('\n归因模式计数（40 lead×表型组合）:')
print('  名义:', dict(nom))
print('  FDR :', dict(fdr))

summary = dict(
    n_leads=len(RS), phenotypes=PH,
    matrix=matrix,
    dir_consistent_leads=dir_consistent,
    rho_pairs={k: v[0] for k, v in rho_pairs.items()},
    fetal_counts_nominal=dict(fetal_counts),
    fetal_counts_fdr=dict(fetal_fdr_counts),
    maternal_counts_nominal=dict(mat_counts),
    conditional_attenuation=weaken,
    pattern_counts_nominal=dict(nom), pattern_counts_fdr=dict(fdr),
    records=records,
)
json.dump(summary, open(BASE + '/expansion/cross_phenotype_mf_results.json', 'w'), indent=1)
print('\n结果已保存 cross_phenotype_mf_results.json')
