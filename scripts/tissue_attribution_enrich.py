# -*- coding: utf-8 -*-
"""思路X：母胎归因 × eQTL 多组织共定位富集。
整合 3 个非胎盘组织(FUSION脂肪/GTEx胰腺/GTEx皮下脂肪) + EUR胎盘 + 东亚胎儿胎盘 的 H4，
按 GDM 母胎归因模式(maternal-only vs neither)分组比较。
边界：组织间 qtl_n 不等(102~581)、基因数少，仅探索性描述，不做因果。
"""
import json, csv, numpy as np
from scipy.stats import mannwhitneyu, fisher_exact
BASE='/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000'
# 归因模式
cp=json.load(open(f'{BASE}/expansion/cross_phenotype_mf_results.json'))
pat={r['gene']:r['pattern_fdr'] for r in cp['records'] if r['phen']=='GDM'}
# 各组织 H4
org={}
for row in csv.DictReader(open(f'{BASE}/orthocoloc/tissue_coloc_results.csv')):
    org.setdefault(row['dataset'],{})[row['gene']]=float(row['H4'])
for row in csv.DictReader(open(f'{BASE}/orthocoloc/placenta_coloc_results.csv')):
    org.setdefault('EUR_placenta',{})[row['gene']]=float(row['H4'])
plac=json.load(open(f'{BASE}/expansion/plac_coloc_results.json'))
org['EAS_fetal_placenta']={g:plac['H4_p12e5'][g] for g in plac['H4_p12e5']}

genes=sorted(set(g for d in org.values() for g in d))
# 构建矩阵
mat={}
for g in genes:
    mat[g]={'pattern':pat.get(g,'NA'),
            **{o:org[o].get(g,None) for o in org}}
# 分组比较: 每组织 maternal-only vs neither 的 H4
comp={}
for o in org:
    m=[mat[g][o] for g in genes if mat[g]['pattern']=='maternal-only' and mat[g][o] is not None]
    n=[mat[g][o] for g in genes if mat[g]['pattern']=='neither' and mat[g][o] is not None]
    p=None
    if len(m)>=2 and len(n)>=2:
        p=float(mannwhitneyu(m,n,alternative='two-sided').pvalue)
    comp[o]={'n_maternal':len(m),'n_neither':len(n),
             'median_maternal':round(float(np.median(m)),3) if m else None,
             'median_neither':round(float(np.median(n)),3) if n else None,'p':p}
# 高共定位(H4>=0.3) × 归因模式 × 组织 的探索性 Fisher(东亚胎盘)
def tab(o,thr=0.3):
    a=b=c=d=0
    for g in genes:
        v=mat[g][o]; pt=mat[g]['pattern']
        if v is None or pt not in ('maternal-only','neither'): continue
        hi=v>=thr
        if pt=='maternal-only': 
            if hi:a+=1
            else:b+=1
        else:
            if hi:c+=1
            else:d+=1
    return (a,b,c,d)
fish={}
for o in org:
    t=tab(o)
    if min(t)>=0 and sum(t)>=3:
        odd,p=fisher_exact([t[:2],t[2:]])
        fish[o]={'table':t,'OR':round(float(odd),3) if odd!=float('inf') else 'inf','p':round(float(p),3)}
    else:
        fish[o]={'table':t,'OR':None,'p':None}
out={'genes':genes,'organizations':list(org.keys()),
 'matrix':mat,'group_compare':comp,'fisher_H4ge0.3':fish,
 'key_observation':('MYO5C 的 GDM 母胎归因=neither(母体p=0.022名义,FDR不显著;胎儿p=0.2),'
   '却是东亚胎儿胎盘共定位最强(H4=0.835)的基因;而在3个非胎盘组织H4均<0.34。'
   '提示"胎盘共定位信号"与"母体主导归因"是两个正交维度,不可互相替代。'),
 'boundary':'组织qtl_n不等(102~581)、可共定位基因仅5-7个,组间比较效能极低;全部为探索性描述,不作因果或富集定论。'}
json.dump(out,open(f'{BASE}/expansion/tissue_attribution_results.json','w'),indent=1,ensure_ascii=False)
print('=== 思路X 组织×归因 H4 中位数 ===')
for o,v in comp.items():
    print(f'  {o:20s} maternal={v["median_maternal"]} (n={v["n_maternal"]}), neither={v["median_neither"]} (n={v["n_neither"]}), P={v["p"]}')
print('\nMYO5C 各组织H4:',{o:mat['MYO5C'][o] for o in org},' 归因=',mat['MYO5C']['pattern'])
print('saved tissue_attribution_results.json')
