# -*- coding: utf-8 -*-
"""思路F：母胎归因 × 成药性/安全性 × 证据分级 的交叉描述（姊妹篇整合性结果）。
严谨边界：11 lead 小样本、描述性、不下因果、不宣称"母体归因导致可成药"。
"""
import json
from scipy.stats import fisher_exact, mannwhitneyu

BASE='/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000'
cp=json.load(open(BASE+'/expansion/cross_phenotype_mf_results.json'))
tr=json.load(open(BASE+'/expansion/ot_tractability_results.json'))
# 证据分级 A/B/C：从稿件 3.22/3.31 的已知分级（本地记录），无则标 NA
tier={'MTNR1B':'A','CDKAL1':'A','SLC30A8':'A','KCNJ11':'A','GLIS3':'B',
      'PCSK1':'B','FOXA2':'B','DGKB':'B','MYO5C':'C','NUDT5':'C','PAX4':'C'}

# 母胎归因：GDM 表型的名义模式（与主稿 3.33 一致）
mf={}
for r in cp['records']:
    if r['phen']=='GDM': mf[r['gene']]=r['pattern_nominal']

rows=[]
for g in mf:
    t=tr.get(g,{})
    mods=t.get('tractable_modalities',[])
    nmods=len(mods)
    nsafe=t.get('n_safety',0)
    rows.append(dict(gene=g, attribution=mf[g], tier=tier.get(g,'NA'),
                     n_modalities=nmods, modalities=mods, n_safety=nsafe))

print('=== 母胎归因 × 成药性/安全性 × 证据分级 ===')
for r in sorted(rows,key=lambda x:(x['attribution'],x['gene'])):
    print(f"  {r['gene']:8s} attr={r['attribution']:20s} tier={r['tier']} "
          f"n_mods={r['n_modalities']} mods={','.join(r['modalities']) or '-':12s} n_safety={r['n_safety']}")

# 分组：母体主导(maternal-only) vs 其它
mat=[r for r in rows if r['attribution']=='maternal-only']
oth=[r for r in rows if r['attribution']!='maternal-only']
print(f'\n母体主导 lead {len(mat)} 个；其它 {len(oth)} 个')
# 可成药（≥1 modality）比例
a=sum(1 for r in mat if r['n_modalities']>0); b=len(mat)-a
c=sum(1 for r in oth if r['n_modalities']>0); d=len(oth)-c
print(f'可成药比例：母体主导 {a}/{len(mat)}，其它 {c}/{len(oth)}')
odds,p=fisher_exact([[a,b],[c,d]])
print(f'Fisher exact OR={odds:.2f}, P={p:.3g}')
# modality 数
u,pu=mannwhitneyu([r['n_modalities'] for r in mat],[r['n_modalities'] for r in oth],alternative='two-sided')
print(f'成药模态数 Mann-Whitney U={u}, P={pu:.3g}')
# 安全性事件数
us,pus=mannwhitneyu([r['n_safety'] for r in mat],[r['n_safety'] for r in oth],alternative='two-sided')
print(f'安全性事件数 Mann-Whitney U={us}, P={pus:.3g}')
# 证据分级分布
from collections import Counter
print('母体主导的证据分级:',dict(Counter(r['tier'] for r in mat)))
print('其它的证据分级:',dict(Counter(r['tier'] for r in oth)))

json.dump(dict(rows=rows, n_mat=len(mat), n_oth=len(oth),
               tractable_mat=a, tractable_oth=c, fisher_or=odds, fisher_p=p,
               mw_mod_p=pu, mw_safety_p=pus),
          open(BASE+'/expansion/tractability_attribution_results.json','w'),indent=1)
print('\nsaved tractability_attribution_results.json')
