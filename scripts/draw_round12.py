# -*- coding: utf-8 -*-
"""第十二轮图：真正独立东亚/欧洲GDM复制 + 独立性诊断 + 罕见胎盘分子层覆盖评估"""
import json, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
plt.rcParams.update({'font.size':9,'font.family':'DejaVu Sans','axes.grid':True,'grid.alpha':0.3})
D='/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/expansion'
WS='/workspace'

rep=json.load(open(f'{D}/R12_gendip_replication.json'))
eas=json.load(open(f'{D}/R12_gendip_eas_quick.json'))
plos=json.load(open(f'{D}/R12_plos_placenta_qtl.json'))
S=rep['summary']; rows=rep['leads']

# ---- 图1 (AL)：独立性诊断 z_diff 分布 ----
fig,axes=plt.subplots(1,2,figsize=(13,4.8))
ax=axes[0]
zl=[r['leads']['Liu2026']['z_diff_vs_Gu'] for r in rows if r['leads'].get('Liu2026',{}).get('z_diff_vs_Gu') is not None]
ze=[r['z_diff_vs_Gu'] for r in eas['rows'] if r.get('z_diff_vs_Gu') is not None]
ax.hist(zl,bins=np.arange(0,1.05,0.1),alpha=0.75,color='#c0392b',label=f'Liu2026 (same-cohort NIPT), mean={np.mean(zl):.3f}')
ax.hist(ze,bins=np.arange(0,2.25,0.1),alpha=0.75,color='#2980b9',label=f'GenDiP EAS (independent), mean={np.mean(ze):.3f}')
ax.axvline(0.798,color='k',ls='--',lw=1.5,label='independent expectation 0.798')
ax.set_xlabel('|beta_Gu - beta_target| / sqrt(SE_Gu^2 + SE_target^2)')
ax.set_ylabel('Number of leads'); ax.set_title('A. Sample-overlap diagnostic (z-diff)\nGenDiP EAS matches independence; Liu2026 does not')
ax.legend(fontsize=7.5)
ax=axes[1]
srcs=['Liu2026','GenDiP_EAS','GenDiP_EUR']
labels=['Liu2026\n(same cohort)','GenDiP EAS\n(independent)','GenDiP EUR\n(independent)']
dirs=[S[s]['n_same_direction'] for s in srcs]
nom=[S[s]['n_nominal_p05'] for s in srcs]
gws=[S[s]['n_GWS'] for s in srcs]
ok=[S[s]['n_OK'] for s in srcs]
x=np.arange(3); w=0.26
ax.bar(x-w,dirs,w,color='#27ae60',label='same direction')
ax.bar(x,nom,w,color='#2980b9',label='nominal P<0.05')
ax.bar(x+w,gws,w,color='#f39c12',label='GWS P<5e-8')
for i in range(3):
    ax.text(x[i]-w,dirs[i]+0.15,str(dirs[i]),ha='center',fontsize=8)
    ax.text(x[i],nom[i]+0.15,str(nom[i]),ha='center',fontsize=8)
    ax.text(x[i]+w,gws[i]+0.15,str(gws[i]),ha='center',fontsize=8)
ax.set_xticks(x); ax.set_xticklabels(labels)
ax.set_ylabel('Number of leads (of evaluable n)')
ax.set_title('B. Lead-level replication across sources\nEvaluable: 11 / 8 / 10')
ax.legend(fontsize=8); ax.set_ylim(0,13)
plt.tight_layout(); plt.savefig(f'{WS}/思路AL_真正独立复制与样本重叠诊断.png',dpi=200,bbox_inches='tight')
print('saved 思路AL')

# ---- 图2 (AM)：独立复制 lead 效应与区域 coloc ----
fig,axes=plt.subplots(1,2,figsize=(13.2,4.8))
ax=axes[0]
genes=[r['gene'] for r in rows]
bgu=[r['discovery']['beta'] for r in rows]
beas=[r['leads']['GenDiP_EAS']['beta_aligned'] if r['leads'].get('GenDiP_EAS',{}).get('status')=='OK' else np.nan for r in rows]
beur=[r['leads']['GenDiP_EUR']['beta_aligned'] if r['leads'].get('GenDiP_EUR',{}).get('status')=='OK' else np.nan for r in rows]
x=np.arange(len(genes)); w=0.26
ax.bar(x-w,bgu,w,color='#7f8c8d',label='Gu2025 discovery (EAS NIPT)')
ax.bar(x,beas,w,color='#2980b9',label='GenDiP EAS (independent)')
ax.bar(x+w,beur,w,color='#e67e22',label='GenDiP EUR (cross-ancestry)')
ax.axhline(0,color='k',lw=0.8)
ax.set_xticks(x); ax.set_xticklabels(genes,rotation=45,ha='right')
ax.set_ylabel('Aligned beta (GDM log-OR)')
ax.set_title('A. Effect directions at 11 leads across 3 independent sources')
ax.legend(fontsize=7.5)
ax=axes[1]
h4e=[(r['coloc']['GenDiP_EAS'] or {}).get('H4_p12e5',np.nan) for r in rows]
h4u=[(r['coloc']['GenDiP_EUR'] or {}).get('H4_p12e5',np.nan) for r in rows]
ax.bar(x-w,h4e,w,color='#2980b9',label='Gu x GenDiP EAS')
ax.bar(x+w,h4u,w,color='#e67e22',label='Gu x GenDiP EUR')
ax.axhline(0.8,color='k',ls='--',lw=1,label='H4=0.8')
ax.set_xticks(x); ax.set_xticklabels(genes,rotation=45,ha='right')
ax.set_ylabel('PP.H4 (p12=1e-5); regional +/-250 kb')
ax.set_title('B. Regional GWAS-GWAS colocalization\n6/11 loci H4>=0.8 in each independent source')
ax.legend(fontsize=7.5)
plt.tight_layout(); plt.savefig(f'{WS}/思路AM_独立东亚与欧洲复制及位点共定位.png',dpi=200,bbox_inches='tight')
print('saved 思路AM')

# ---- 图3 (AN)：罕见解剖/分子层数据源覆盖评估 ----
fig,axes=plt.subplots(1,2,figsize=(12.8,4.8))
ax=axes[0]
cats=['Placental eQTL\n(PLOS 2019, n=985)','Placental mQTL\n(PLOS 2019, n=4342)']
bg=[plos['eQTL']['background_coverage_pct'],plos['mQTL']['background_coverage_pct']]
hit=[100*len(plos['eQTL']['candidate_hits'])/11,100*len(plos['mQTL']['candidate_hits'])/11]
x=np.arange(2); w=0.35
ax.bar(x-w,bg,w,color='#95a5a6',label='background gene coverage (%)')
ax.bar(x+w,hit,w,color='#c0392b',label='11 candidate genes hit (%)')
for i in range(2):
    ax.text(x[i]-w,bg[i]+0.5,f'{bg[i]:.1f}%',ha='center',fontsize=9)
    ax.text(x[i]+w,hit[i]+0.5,f'0/11',ha='center',fontsize=9)
ax.set_xticks(x); ax.set_xticklabels(cats)
ax.set_ylabel('Percent of genes'); ax.set_ylim(0,16)
ax.set_title('A. Independent placental QTL coverage check\nP=0.71 / 0.24 -> underpowered, not refutation')
ax.legend(fontsize=8)
ax=axes[1]
ax.axis('off')
txt=[
 'Rare-source availability audit (2026-12-22):',
 '',
 '[ACQUIRED + ANALYSED]',
 '  GenDiP 2026 EAS GDM GCST90841456 (111 MB)',
 '  GenDiP 2026 EUR GDM GCST90841457 (230 MB)',
 '  PLOS Genet 2019 placental eQTL/mQTL (S5/S6)',
 '  GWAS Catalog REST API v2 (19 GenDiP studies)',
 '',
 '[ACQUIRED / COVERAGE-INSUFFICIENT]',
 '  Roadmap fetal placenta DNase-seq (443 MB, bed)',
 '  PACE placental mQTL (2,583 placentas; login wall)',
 '',
 '[DATA-CONTROLLED / NO PUBLIC SUMSTATS]',
 '  Tohoku Japanese GDM (PMID 40119124)',
 '  Born in Bradford pregnancy metabolome (146)',
]
ax.text(0.02,0.97,'\n'.join(txt),va='top',fontsize=8.2,family='DejaVu Sans Mono')
ax.set_title('B. Rare-angle keyword search outcome')
plt.tight_layout(); plt.savefig(f'{WS}/思路AN_罕见数据源检索与覆盖评估.png',dpi=200,bbox_inches='tight')
print('saved 思路AN')
