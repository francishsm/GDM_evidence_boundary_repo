# -*- coding: utf-8 -*-
"""思路O：阴性证据权重的贝叶斯版本。
把固定网格 lambda 改为后验分布，用 Metropolis 采样估计每个 lead 的
"进入前4名"后验概率 与 排名后验分布。
模型：score_g = tier_g - lambda * nflags_g + eps, eps~N(0,sigma^2)
先验：lambda ~ HalfNormal(0.5); sigma ~ HalfNormal(0.5)
似然：用一个隐含的"观测可信度排序"——这里以基线 tier score 作为软锚点，
     即观测到 score_obs_g = tier_g (+小噪声)，拟合 lambda。
严谨边界：这是证据排序的敏感性概率化，不是新的因果估计；先验敏感须报告。
"""
import json, numpy as np
from scipy.stats import rankdata, spearmanr
np.random.seed(20261222)
BASE='/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000'
nr=json.load(open(f'{BASE}/expansion/negative_weighted_rank_results.json'))
genes=nr['genes']; base=np.array([nr['baseline'][g] for g in genes],float)
flags=np.array([[nr['flags'][g][k] for k in ['placenta_coloc_null','placenta_eqtl_weak','no_tractability']] for g in genes])
nfl=flags.sum(axis=1)
# 观测：基线证据分（tier）作为软数据，sigma_obs 反映 tier 分本身的分辨率
obs=base.copy(); sigma_obs=0.5

def logpost(lam, sig):
    if lam<0 or sig<=0: return -np.inf
    # 先验 HalfNormal(scale=0.5)
    lp= -0.5*(lam/0.5)**2 - 0.5*(sig/0.5)**2
    pred=base - lam*nfl
    resid=obs-pred
    lp+= -0.5*np.sum(resid**2)/(sig**2+sigma_obs**2)
    return lp

# Metropolis 随机游走
n_iter=200000; burn=20000; thin=10
lam,sig=0.5,0.5
chain=[]
acc=0
for i in range(n_iter):
    lp=logpost(lam,sig)
    l2=lam+np.random.normal(0,0.15); s2=sig+np.random.normal(0,0.15)
    lpp=logpost(l2,s2)
    if np.log(np.random.rand())< (lpp-lp):
        lam,sig=l2,s2; acc+=1
    if i>=burn and (i-burn)%thin==0:
        chain.append((lam,sig))
chain=np.array(chain)
lams=chain[:,0]
# 对每个后验 lambda 样本，计算排名，统计 top4 概率 与 平均秩
rank_top4=np.zeros(len(genes)); rank_sum=np.zeros(len(genes)); rank_full=np.zeros((len(genes),len(genes)))
for lam in lams:
    s=base-lam*nfl
    order=rankdata(-s,method='min').astype(int)-1
    for gi,oi in enumerate(order):
        rank_sum[gi]+=oi+1
        if oi<4: rank_top4[gi]+=1
        rank_full[gi,oi]+=1
P=len(lams)
rank_top4/=P; rank_sum/=P; rank_full/=P
out={'genes':genes,'n_iter':n_iter,'n_keep':P,'accept_rate':round(acc/n_iter,3),
     'lambda_post':{'mean':round(float(lams.mean()),4),'median':round(float(np.median(lams)),4),
                    'q025':round(float(np.quantile(lams,0.025)),4),'q975':round(float(np.quantile(lams,0.975)),4)},
     'P_top4':{g:round(float(rank_top4[i]),3) for i,g in enumerate(genes)},
     'mean_rank':{g:round(float(rank_sum[i]),2) for i,g in enumerate(genes)},
     'KCNJ11_mean_rank':round(float(rank_sum[genes.index('KCNJ11')]),2),
     'KCNJ11_P_top4':round(float(rank_top4[genes.index('KCNJ11')]),3)}
json.dump(out,open(f'{BASE}/expansion/bayes_negative_weight_results.json','w'),indent=1)
print('=== 思路O 贝叶斯阴性权重 ===')
print(f'MCMC accept={out["accept_rate"]}, keep={P}')
print('lambda 后验:',out['lambda_post'])
print('\n基因  P(top4)  平均秩')
for g in sorted(genes,key=lambda x:-rank_top4[genes.index(x)]):
    i=genes.index(g); print(f'{g:9s} {rank_top4[i]:.3f}   {rank_sum[i]:.2f}')
print('\nKCNJ11: P(top4)=%.3f, 平均秩=%.2f'%(out['KCNJ11_P_top4'],out['KCNJ11_mean_rank']))
print('saved bayes_negative_weight_results.json')
