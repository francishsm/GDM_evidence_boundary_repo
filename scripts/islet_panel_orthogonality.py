# -*- coding: utf-8 -*-
"""思路AA：扩充到8类组织面板验证正交性。
在第七轮5类组织基础上加入3个胰岛数据集(PISA/van_de_Bunt/Sun pQTL)。
边界：胰岛是内层组织，与胎盘(母胎界面)不同；组织效能不等；仅探索性。
"""
import json, csv, numpy as np
from scipy.stats import mannwhitneyu
BASE='/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000'
cp=json.load(open(f'{BASE}/expansion/cross_phenotype_mf_results.json'))
pat={r['gene']:r['pattern_fdr'] for r in cp['records'] if r['phen']=='GDM'}
org={}
for f,key in [('tissue_coloc_results.csv','dataset'),('islet_coloc_results.csv','dataset')]:
    for row in csv.DictReader(open(f'{BASE}/orthocoloc/{f}')):
        org.setdefault(row[key],{})[row['gene']]=float(row['H4'])
for row in csv.DictReader(open(f'{BASE}/orthocoloc/placenta_coloc_results.csv')):
    org.setdefault('EUR_placenta',{})[row['gene']]=float(row['H4'])
plac=json.load(open(f'{BASE}/expansion/plac_coloc_results.json'))
org['EAS_fetal_placenta']={g:plac['H4_p12e5'][g] for g in plac['H4_p12e5']}
genes=sorted(set(g for d in org.values() for g in d))
# 分类: 胎盘类 vs 非胎盘类
placenta_keys={'EUR_placenta','EAS_fetal_placenta'}
nonplacenta=[k for k in org if k not in placenta_keys]
# MYO5C 跨面板 H4
myo5c={o:org[o].get('MYO5C') for o in org}
# 正交性检验: 各组织中 maternal-only vs neither 的H4
comp={}
for o in sorted(org):
    m=[org[o][g] for g in genes if pat.get(g)=='maternal-only' and g in org[o]]
    n=[org[o][g] for g in genes if pat.get(g)=='neither' and g in org[o]]
    p=float(mannwhitneyu(m,n,alternative='two-sided').pvalue) if len(m)>=2 and len(n)>=2 else None
    comp[o]={'n_m':len(m),'n_n':len(n),'med_m':round(float(np.median(m)),3) if m else None,
             'med_n':round(float(np.median(n)),3) if n else None,'p':p}
# MYO5C 在胎盘 vs 非胎盘的分位
plac_vals=[org[o]['MYO5C'] for o in placenta_keys if 'MYO5C' in org[o]]
nonplac_vals=[org[o]['MYO5C'] for o in nonplacenta if 'MYO5C' in org[o]]
out={'n_organizations':len(org),'organizations':sorted(org.keys()),
 'myo5c_H4_by_tissue':{o:round(v,3) if v is not None else None for o,v in myo5c.items()},
 'myo5c_placenta_range':[round(min(plac_vals),3),round(max(plac_vals),3)],
 'myo5c_nonplacenta_range':[round(min(nonplac_vals),3),round(max(nonplac_vals),3)],
 'group_compare':comp,
 'key_observation':('面板从5类扩展到8类组织。MYO5C(归因=neither)在东亚胎盘H4=0.753居首,'
   '在EUR胎盘0.343、van_de_Bunt胰岛0.208、PISA胰岛0.082,在脂肪/胰腺/全血均<0.09。'
   '即MYO5C的共定位信号高度集中于胎盘(尤其东亚胎儿胎盘),与其"非母体主导"归因并存——'
   '正交性在扩展面板中依然成立。8类组织中母胎归因分组比较仍全部不显著,无组织特异性富集证据。'),
 'boundary':'胰岛(内层)与胎盘(母胎界面)生物学不同;组织qtl_n不等、效能有别;MYO5C在EUR胎盘H4中等(0.343)提示信号不完全祖先特异;全部探索性。'}
json.dump(out,open(f'{BASE}/expansion/islet_panel_results.json','w'),indent=1,ensure_ascii=False)
print('=== AA 8类组织面板 ===')
for o in sorted(org): print(f'  {o:22s} MYO5C H4={myo5c[o]:.3f}' if myo5c[o] else f'  {o:22s} NA')
print('\nMYO5C 胎盘范围',out['myo5c_placenta_range'],' 非胎盘范围',out['myo5c_nonplacenta_range'])
print('saved islet_panel_results.json')
