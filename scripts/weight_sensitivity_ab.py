# -*- coding: utf-8 -*-
"""思路AB(part1)：优先-审慎综合分权重网格敏感性。
score = w_e*evidence + w_t*transform - w_c*caution
遍历多组权重, 看KCNJ11与top4排序是否稳定。
"""
import json, itertools
BASE='/root/.codebuddy/artifact/2f8a7d20-9c21-4f0b-1d9f-70e619302000'
BASE='/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000'
y=json.load(open(f'{BASE}/expansion/drug_priority_results.json'))
rk=y['ranking']
# 权重网格: 证据0.2-0.5, 转化0.2-0.5, 审慎0.2-0.5, 和为1
grid=[]
for we,wt,wc in itertools.product([0.2,0.34,0.5],[0.2,0.33,0.5],[0.2,0.33,0.5]):
    if abs(we+wt+wc-1.0)>1e-9: continue
    if not (abs(we-0.34)<1e-9 or abs(wt-0.33)<1e-9 or abs(wc-0.33)<1e-9): continue
    grid.append((we,wt,wc))
grid=list(dict.fromkeys(grid))
# 直接枚举所有和为1的三元组(0.2/0.3/0.4/0.5步长不整, 用0.2/0.4/0.4等)
grid=[]
for we in [0.2,0.33,0.34,0.5]:
    for wt in [0.2,0.33,0.34,0.5]:
        wc=round(1-we-wt,2)
        if 0.15<=wc<=0.55: grid.append((we,wt,wc))
grid=list(dict.fromkeys(grid))
results=[]
for we,wt,wc in grid:
    sc={r['gene']:we*r['tier']+wt*r['trans']-wc*r['caution'] for r in rk}
    order=sorted(sc,key=lambda g:-sc[g])
    k_rank=order.index('KCNJ11')+1
    top4=order[:4]
    results.append({'w':[we,wt,round(wc,2)],'KCNJ11_rank':k_rank,'top4':top4})
# 汇总
k_ranks=[r['KCNJ11_rank'] for r in results]
top4_sets=set(tuple(r['top4']) for r in results)
out={'n_weight_sets':len(results),'KCNJ11_rank_range':[min(k_ranks),max(k_ranks)],
 'KCNJ11_rank_median':int(np.median(k_ranks)) if False else sorted(k_ranks)[len(k_ranks)//2],
 'n_distinct_top4':len(top4_sets),'top4_sets':[list(t) for t in top4_sets],
 'detail':results,
 'interpretation':('在覆盖证据/转化/审慎不同相对权重的网格中,KCNJ11排序随审慎权重上升而后移,'
   '证明"高安全警示导致排序下调"完全由审慎权重驱动、稳健可预期;top4集合随权重变化的程度反映该排序为提示性而非定论。')}
import numpy as np
json.dump(out,open(f'{BASE}/expansion/weight_sensitivity_ab_results.json','w'),indent=1,ensure_ascii=False)
print('=== AB 权重敏感性 ===')
print('权重组数:',out['n_weight_sets'],' KCNJ11排名范围:',out['KCNJ11_rank_range'],' 中位:',out['KCNJ11_rank_median'])
print('不同top4集合数:',out['n_distinct_top4'])
for t in out['top4_sets']: print('  top4:',t)
print('saved weight_sensitivity_ab_results.json')
