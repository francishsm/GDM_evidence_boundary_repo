# -*- coding: utf-8 -*-
"""母胎基因型效应分离：对 DINGO 条件效应判定 lead 的母体/胎儿驱动模式。"""
import json

base = '/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000'
leads = json.load(open(base + '/orthocoloc/lead_info.json'))
raw = json.load(open(base + '/expansion/dingo_leads_raw.json'))
rsid2gene = {v['rsid']: g for g, v in leads.items()}

ALPHA = 0.05
rows = []
for rs, gene in rsid2gene.items():
    rec = raw.get('GDM', {}).get(rs)
    if not rec:
        rows.append(dict(gene=gene, rsid=rs, status='undetected'))
        continue
    bm = float(rec['BETA_M_ADJ']); pm = float(rec['P_M_ADJ'])
    bf = float(rec['BETA_F_ADJ']); pf = float(rec['P_F_ADJ'])
    p2 = float(rec['P_2DF']); pm_meta = float(rec['P_M_META']); pf_meta = float(rec['P_F_META'])
    msig = pm < ALPHA
    fsig = pf < ALPHA
    if msig and not fsig:
        pattern = 'maternal-only'
    elif fsig and not msig:
        pattern = 'fetal-only'
    elif msig and fsig:
        # 同向 or 反向
        pattern = 'bidirectional-same' if (bm * bf > 0) else 'bidirectional-opposite'
    else:
        pattern = 'neither-sig'
    rows.append(dict(gene=gene, rsid=rs, beta_m=round(bm,4), p_m=pm, beta_f=round(bf,4),
                     p_f=pf, p_2df=p2, p_m_meta=pm_meta, p_f_meta=pf_meta, pattern=pattern))

# 统计
from collections import Counter
cnt = Counter(r.get('pattern') for r in rows)
print('=== GDM 条件母胎效应模式（11 leads）===')
for r in rows:
    if 'status' in r:
        print(f"  {r['gene']:8s} {r['rsid']:12s} : undetected")
    else:
        print(f"  {r['gene']:8s} {r['rsid']:12s} : M {r['beta_m']:+.4f}(P={r['p_m']:.1e})  "
              f"F {r['beta_f']:+.4f}(P={r['p_f']:.1e})  2DF P={r['p_2df']:.1e}  -> {r['pattern']}")
print('\n模式计数:', dict(cnt))
msig_n = sum(1 for r in rows if 'p_m' in r and r['p_m'] < ALPHA)
fsig_n = sum(1 for r in rows if 'p_f' in r and r['p_f'] < ALPHA)
print(f'条件母体效应显著: {msig_n}/11；条件胎儿效应显著: {fsig_n}/11')

# 与发现队列方向核对（母体条件效应 vs 发现 beta 符号）——需在同一 effect allele 坐标，DINGO EA 与发现 alt 对照
# 简化：仅统计符号一致性提示（不硬断言，因等位基因坐标可能不同）
json.dump(rows, open('/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/expansion/maternal_fetal_result.json','w'), indent=1)
print('saved maternal_fetal_result.json')
