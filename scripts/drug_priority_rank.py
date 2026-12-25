# -*- coding: utf-8 -*-
"""思路Y：药物-靶点网络妊娠安全优先级排序。
三层合成：证据可信度(第四轮baseline/tier) + 成药价值(tractability/drug candidates) + 安全风险(safety events + 妊娠分级覆盖)。
输出"转化优先但妊娠审慎"排序，与纯证据排序对照。
边界：妊娠分级只覆盖KCNJ11/SUR1磺脲类(3药)，其余基因无妊娠分级数据 -> 提示性排序,不可用于用药决策。
"""
import json
BASE='/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000'
ot=json.load(open(f'{BASE}/expansion/ot_safety_q_results.json'))
nr=json.load(open(f'{BASE}/expansion/negative_weighted_rank_results.json'))
base=nr['baseline']  # 证据分
preg=json.load(open(f'{BASE}/expansion/pregnancy_drug_safety_results.json'))
preg_targets={'KCNJ11'}  # 有妊娠分级覆盖的靶点
rows=[]
for r in ot:
    if 'error' in r: continue
    g=r['gene']
    tier=base.get(g,0)
    tract=len(r['tractable']); ndrug=r['n_drug_candidates']; nsafe=r['n_safety']
    # 归一化(0-1): 用全样本max
    rows.append(dict(gene=g,tier=tier,tract=tract,ndrug=ndrug,nsafe=nsafe,
                     preg_flag=1 if g in preg_targets else 0))
mx_t=max(x['tract'] for x in rows) or 1
mx_d=max(x['ndrug'] for x in rows) or 1
mx_s=max(x['nsafe'] for x in rows) or 1
for x in rows:
    # 转化价值 = 成药性 + 药物候选；安全审慎 = 安全事件 + 妊娠分级覆盖
    x['trans']=round(0.5*x['tract']/mx_t+0.5*x['ndrug']/mx_d,3)
    x['caution']=round(0.5*x['nsafe']/mx_s+0.5*x['preg_flag'],3)
    # 优先-审慎综合分: 证据×转化 - 审慎 (提示性)
    x['score']=round(x['tier']*0.34+x['trans']*0.33-x['caution']*0.33,3)
rows_sorted=sorted(rows,key=lambda x:-x['score'])
out={'method':'score=0.34*evidence_tier+0.33*transformability-0.33*safety_caution (illustrative)',
 'n':len(rows),
 'preg_graded_targets':sorted(preg_targets),
 'preg_boundary':preg['key_boundary'],
 'ranking':rows_sorted,
 'evidence_only_top4':[g for g in sorted(base,key=lambda x:-base[x])[:4]],
 'key_observation':('KCNJ11证据分最高且转化价值高,但安全事件最多(15)且有妊娠分级覆盖(C级/不推荐/禁用),'
   '综合"优先-审慎"分因此被下调;CDKAL1药物候选最多(24)且有高血糖安全事件,同样需审慎。'
   '该排序把第五六轮的"高价值-需注意安全"提示形式化,但妊娠分级仅覆盖1个靶点,纯提示性。')}
json.dump(out,open(f'{BASE}/expansion/drug_priority_results.json','w'),indent=1,ensure_ascii=False)
print('=== 思路Y 优先-审慎排序 ===')
print(f"{'gene':9s} {'tier':>5s} {'trans':>6s} {'caution':>7s} {'score':>6s}")
for x in rows_sorted:
    print(f"{x['gene']:9s} {x['tier']:5.2f} {x['trans']:6.3f} {x['caution']:7.3f} {x['score']:6.3f}")
print('证据纯排序top4:',out['evidence_only_top4'])
print('saved drug_priority_results.json')
