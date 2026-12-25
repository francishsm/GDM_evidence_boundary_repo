# -*- coding: utf-8 -*-
"""思路W：MYO5C lead 共享因果后验的 bootstrap 区间。
复用第六轮 finemap 的 SNP 级 labf_g/labf_e（自洽），对 SNP 有放回重采样，
每次重算 lead 的 sharedP 与其成为 top1 的概率。
边界：bootstrap 把相关 SNP 当独立重采，仅反映采样变异，不解决 LD 结构与先验敏感。
"""
import json, csv, numpy as np
np.random.seed(221222)
BASE='/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000'
rows=list(csv.DictReader(open(f'{BASE}/expansion/myo5c_finemap_results.csv')))
snps=[r['snp'] for r in rows]
lg=np.array([float(r['labf_g']) for r in rows])
le=np.array([float(r['labf_e']) for r in rows])
lead='rs149336329'; li=snps.index(lead)
labf=lg+le
B=20000; n=len(rows)
lead_p=[]; lead_top1=[]; lead_rank=[]
for b in range(B):
    idx=np.random.randint(0,n,n)
    w=np.exp(labf[idx]-labf[idx].max())  # 数值稳定
    wp=w/w.sum()
    # lead 在本次重采样中的后验: 累加所有抽到 lead 的权重
    lmask=(idx==li)
    lp=wp[lmask].sum()
    lead_p.append(lp)
    # top1: 找本次后验最大的 SNP 是否 lead
    # 聚合每个SNP的后验
    agg=np.zeros(n)
    np.add.at(agg,idx,wp)
    lead_top1.append(1 if np.argmax(agg)==li else 0)
    lead_rank.append(int((agg>agg[li]).sum())+1)
lead_p=np.array(lead_p)
out={
 'method':'SNP-level bootstrap (20000 reps) on 6th-round ABF; lead=rs149336329',
 'n_snps':n,
 'lead_sharedP_point':round(float(np.exp(labf[li]-labf.max())/np.exp(labf-labf.max()).sum()),4),
 'lead_sharedP_boot_mean':round(float(lead_p.mean()),4),
 'lead_sharedP_CI95':[round(float(np.quantile(lead_p,0.025)),4),round(float(np.quantile(lead_p,0.975)),4)],
 'P_lead_top1':round(float(np.mean(lead_top1)),4),
 'lead_rank_median':int(np.median(lead_rank)),
 'lead_rank_CI95':[int(np.quantile(lead_rank,0.025)),int(np.quantile(lead_rank,0.975))],
 'boundary':'Bootstrap treats correlated SNPs as independent draws -> CI reflects sampling variation only; does NOT resolve LD structure or p12 prior sensitivity (H4 drops 0.835->0.336 at p12=1e-6).'
}
json.dump(out,open(f'{BASE}/expansion/bootstrap_shared_results.json','w'),indent=1)
print('=== 思路W bootstrap ===')
for k,v in out.items():
    if k not in ('method','boundary'): print(f'  {k}={v}')
print('saved bootstrap_shared_results.json')
