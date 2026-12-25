# -*- coding: utf-8 -*-
"""思路S：分层先验 + 后验预测检验(PPC)。
改进O的等权flag：按证据强度分层权重 w=(coloc=0.3, eqtl=1.0, tract=1.5)，
因为 coloc null 对所有基因一致(无区分度)、eqtl弱与无成药性有区分度。
PPC：从后验参数模拟 score 与排序，比较与观测排序的 Spearman/top4 命中。
边界：分层权重是方法学选择，必须报告与等权版(O)的排序一致性。
"""
import json, numpy as np
from scipy.stats import rankdata, spearmanr
np.random.seed(221222)
BASE='/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000'
nr=json.load(open(f'{BASE}/expansion/negative_weighted_rank_results.json'))
genes=nr['genes']; base=np.array([nr['baseline'][g] for g in genes],float)
F=['placenta_coloc_null','placenta_eqtl_weak','no_tractability']
flags=np.array([[nr['flags'][g][k] for k in F] for g in genes])
# 分层权重 vs 等权
w_hier=np.array([0.3,1.0,1.5]); w_eq=np.array([1.0,1.0,1.0])
nf_h=flags@w_hier; nf_e=flags@w_eq
obs=base; sigma_obs=0.5

def fit(w):
    nf=flags@w
    def lp(lam,sig):
        if lam<0 or sig<=0: return -np.inf
        p=-0.5*(lam/0.5)**2-0.5*(sig/0.5)**2
        p+=-0.5*np.sum((obs-(base-lam*nf))**2)/(sig**2+sigma_obs**2)
        return p
    lam,sig=0.5,0.5; chain=[]; acc=0
    for i in range(150000):
        l0=lp(lam,sig); l2=lam+np.random.normal(0,0.15); s2=sig+np.random.normal(0,0.15)
        if np.log(np.random.rand())<(lp(l2,s2)-l0): lam,sig=l2,s2; acc+=1
        if i>=15000 and (i-15000)%10==0: chain.append(lam)
    return np.array(chain),acc/150000

def ppc(lams,w):
    nf=flags@w
    top4=np.zeros(len(genes)); rho=[]; ranks=np.zeros(len(genes))
    obs_rank=rankdata(-obs,method='min')
    for lam in lams:
        s=base-lam*nf
        r=rankdata(-s,method='min')
        rho.append(spearmanr(obs_rank,r)[0]); ranks+=r
        for i in range(len(genes)):
            if r[i]<=4: top4[i]+=1
    return top4/len(lams),rho,ranks/len(lams)

lam_h,acc_h=fit(w_hier); lam_e,acc_e=fit(w_eq)
t4h,rh,rkh=ppc(lam_h,w_hier); t4e,re,rke=ppc(lam_e,w_eq)
# 分层 vs 等权 排序一致性
rho_he=spearmanr(rkh,rke)[0]
out={
 'weights':{'coloc_null':0.3,'placenta_eqtl_weak':1.0,'no_tractability':1.5},
 'hierarchical':{'lambda_median':round(float(np.median(lam_h)),4),'P_top4':{g:round(float(t4h[i]),3) for i,g in enumerate(genes)},
                 'PPC_spearman_median':round(float(np.median(rh)),3),'accept':round(acc_h,3)},
 'equal_weight_O':{'lambda_median':round(float(np.median(lam_e)),4),'P_top4':{g:round(float(t4e[i]),3) for i,g in enumerate(genes)},
                 'PPC_spearman_median':round(float(np.median(re)),3),'accept':round(acc_e,3)},
 'rho_hier_vs_equal':round(float(rho_he),3),
 'top4_hier':[g for i,g in sorted(enumerate(genes),key=lambda x:rkh[x[0]])[:4]],
 'top4_equal':[g for i,g in sorted(enumerate(genes),key=lambda x:rke[x[0]])[:4]]
}
json.dump(out,open(f'{BASE}/expansion/bayes_hier_ppc_results.json','w'),indent=1)
print('=== 思路S 分层先验+PPC ===')
print(f'分层λ中位数={out["hierarchical"]["lambda_median"]}, 等权λ中位数={out["equal_weight_O"]["lambda_median"]}')
print(f'PPC Spearman: 分层={out["hierarchical"]["PPC_spearman_median"]}, 等权={out["equal_weight_O"]["PPC_spearman_median"]}')
print(f'分层 vs 等权 排序相关 rho={out["rho_hier_vs_equal"]}')
print('top4 分层:',out['top4_hier'],' 等权:',out['top4_equal'])
print('saved bayes_hier_ppc_results.json')
