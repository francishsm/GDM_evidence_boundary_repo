# -*- coding: utf-8 -*-
"""第十一轮图：R1先验无关BF4/BF3 + R2/R3位点级GWAS-GWAS共定位 + R4/⑧表达定量 + R6外部验证"""
import json, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
plt.rcParams.update({'font.size':9,'font.family':'DejaVu Sans','axes.grid':True,'grid.alpha':0.3})
D='/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/expansion'
WS='/workspace'

abf=json.load(open(f'{D}/R11_prior_independent_abf.json'))
gc=json.load(open(f'{D}/R11_gwas_gwas_coloc.json'))
ex=json.load(open(f'{D}/R11_expression_summary.json'))
ct=json.load(open(f'{D}/R11_ctgov_epmc.json'))

# ---- 图1：R1 先验无关似然比 + p12敏感性曲线 ----
fig,axes=plt.subplots(1,2,figsize=(13,4.8))
ax=axes[0]
rows=abf['rows']; genes=[r['gene'] for r in rows]
bf=[r['BF4_BF3'] for r in rows]
cols=['#c0392b' if b<0.02 else '#e67e22' for b in bf]
ax.bar(genes,bf,color=cols)
ax.axhline(1,color='k',ls='--',lw=1,label='BF4/BF3=1 (no prior-independent shared-signal support)')
ax.set_yscale('log'); ax.set_ylabel('BF4/BF3 (prior-independent)')
ax.set_title('A. Placental coloc: prior-independent likelihood ratio\nAll 7 loci < 1 -> H4 driven by p12 prior')
ax.tick_params(axis='x',rotation=45); ax.legend(fontsize=7.5)
ax=axes[1]
p12s=[1e-4,1e-5,1e-6,1e-7]
for r in rows:
    ax.plot(range(4),[r['H4_1e4'],r['H4_1e5'],r['H4_1e6'],r['H4_1e7']],
            marker='o',label=r['gene'],lw=1.6)
ax.axhline(0.8,color='k',ls='--',lw=1,label='H4=0.8')
ax.set_xticks(range(4)); ax.set_xticklabels(['1e-4','1e-5','1e-6','1e-7'])
ax.set_xlabel('p12 prior'); ax.set_ylabel('PP.H4')
ax.set_title('B. H4 prior-sensitivity curve'); ax.legend(fontsize=7,ncol=2)
plt.tight_layout(); plt.savefig(f'{WS}/思路AH_先验无关共定位似然比.png',dpi=200,bbox_inches='tight')
print('saved 思路AH_先验无关共定位似然比.png')

# ---- 图2：R2/R3 位点级GWAS-GWAS共定位 + meta效应 ----
rows=gc['rows']; genes=[r['gene'] for r in rows]
h45=[r['coloc_R']['H4_p12e5'] for r in rows]
h46=[r['coloc_R']['H4_p12e6'] for r in rows]
fig,axes=plt.subplots(1,2,figsize=(13,4.8))
ax=axes[0]
x=np.arange(len(genes)); w=0.38
ax.bar(x-w/2,h45,w,label='p12=1e-5',color='#2980b9')
ax.bar(x+w/2,h46,w,label='p12=1e-6',color='#e67e22')
ax.axhline(0.8,color='k',ls='--',lw=1,label='H4=0.8')
ax.set_xticks(x); ax.set_xticklabels(genes,rotation=45,ha='right')
ax.set_ylabel('PP.H4 (GWAS-GWAS shared causal variant)')
ax.set_title(f'A. Independent Chinese GDM locus-level replication\n{gc["n_H4_ge08_p12e5"]}/11 (1e-5), {gc["n_H4_ge08_p12e6"]}/11 (1e-6) H4>=0.8')
ax.legend(fontsize=8)
ax=axes[1]
bm=[r['meta']['beta_meta'] for r in rows]
se=[r['meta']['se_meta'] for r in rows]
ax.errorbar(range(len(genes)),bm,yerr=[1.96*s for s in se],fmt='o',color='#c0392b',capsize=3)
ax.axhline(0,color='k',lw=0.8)
ax.set_xticks(range(len(genes))); ax.set_xticklabels(genes,rotation=45,ha='right')
ax.set_ylabel('Fixed-effect meta β (95% CI)')
ax.set_title('B. Discovery + independent China pooled effects\nAll 11 Cochran Q non-significant (I²=0%)')
plt.tight_layout(); plt.savefig(f'{WS}/思路AI_同队列一致性与meta_须按独立性审计重解读.png',dpi=200,bbox_inches='tight')
print('saved 思路AI_同队列一致性与meta_须按独立性审计重解读.png')

# ---- 图3：R4/⑧ HPA滋养层+胰岛 nCPM 与 GTEx组织TPM ----
rows=ex['rows']; genes=[r['gene'] for r in rows]
fig,axes=plt.subplots(1,2,figsize=(13.5,5))
ax=axes[0]
x=np.arange(len(genes)); w=0.38
ax.bar(x-w/2,[r['trophoblast_nCPM'] for r in rows],w,label='Trophoblast cells (nCPM)',color='#8e44ad')
ax.bar(x+w/2,[r['islet_nCPM'] for r in rows],w,label='Pancreatic islet cells (nCPM)',color='#27ae60')
ax.set_xticks(x); ax.set_xticklabels(genes,rotation=45,ha='right')
ax.set_ylabel('HPA single-cell RNA (nCPM)')
ax.set_title('A. Independent single-cell expression quantification (HPA)')
ax.legend(fontsize=8)
ax=axes[1]
mat=np.array([[r['pancreas_TPM'],r['adipose_sub_TPM'],r['uterus_TPM'],r['whole_blood_TPM']] for r in rows])
im=ax.imshow(np.log1p(mat),cmap='YlOrRd',aspect='auto')
ax.set_xticks(range(4)); ax.set_xticklabels(['Pancreas','Adipose','Uterus','Whole blood'],rotation=30,ha='right')
ax.set_yticks(range(len(genes))); ax.set_yticklabels(genes)
for i in range(len(genes)):
    for j in range(4):
        ax.text(j,i,f'{mat[i,j]:.1f}',ha='center',va='center',fontsize=6.5,
                color='black' if np.log1p(mat[i,j])<3 else 'white')
plt.colorbar(im,ax=ax,label='log1p(median TPM)')
ax.set_title('B. GTEx v8 tissue expression (median TPM)')
plt.tight_layout(); plt.savefig(f'{WS}/思路AJ_HPA_GTEx表达定量.png',dpi=200,bbox_inches='tight')
print('saved 思路AJ_HPA_GTEx表达定量.png')

# ---- 图4：R6 ClinicalTrials外部效度 + R5 PMID快照 ----
r6=ct['R6']; r5=ct['R5']
fig,axes=plt.subplots(1,2,figsize=(12.5,4.6))
ax=axes[0]
ax.bar(['PMID verified','non-PMID resource'],[r5['n_verified'],r5['n_refs']-r5['n_verified']],color=['#27ae60','#95a5a6'])
ax.set_ylabel('References'); ax.set_title(f'A. Live Europe PMC snapshot (R5, {r5["snapshot_date"]})\n{r5["n_verified"]}/{r5["n_with_pmid"]} PMIDs verified')
ax=axes[1]
rws=r6['rows']
ax.scatter([r['internal_score'] for r in rws],[r['ct_total'] for r in rws],color='#2980b9',s=60)
for r in rws: ax.annotate(r['gene'],(r['internal_score'],r['ct_total']),fontsize=7,xytext=(3,3),textcoords='offset points')
ax.set_xlabel('Internal translational score'); ax.set_ylabel('ClinicalTrials.gov registered studies')
ax.set_title(f'B. External validity check (R6)\nSpearman rho={r6["spearman_rho"]}, P={r6["spearman_p"]}')
plt.tight_layout(); plt.savefig(f'{WS}/思路AK_外部效度与快照核查.png',dpi=200,bbox_inches='tight')
print('saved 思路AK_外部效度与快照核查.png')
