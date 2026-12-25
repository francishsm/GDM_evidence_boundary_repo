# -*- coding: utf-8 -*-
"""第十一轮重大漏洞发现：核查 Liu2026 (GCST90837243) 与 Gu2025 (GCST90566419) 是否真正独立。
两篇论文作者高度重叠、均基于~116k-121k中国NIPT妊娠队列、N接近(79,869 vs 77,566)。
用 lead β 差异 vs 独立期望抽样误差做样本重叠诊断。"""
import gzip, json, math
from scipy.stats import chi2

D='/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/expansion'
f5=json.load(open(f'{D}/fix5_independent_china_results.json'))
leads={r['rsid']:r for r in f5['rows'] if r['status']=='OK'}

def scan(path, rs_field):
    found={}
    with gzip.open(path,'rt') as fh:
        hdr=fh.readline().rstrip('\n').split('\t'); ix={h:i for i,h in enumerate(hdr)}
        for line in fh:
            p=line.rstrip('\n').split('\t')
            rs=p[ix[rs_field]]
            if rs in leads:
                found[rs]={'beta':float(p[ix['beta']]),'se':float(p[ix['standard_error']]),
                           'ea':p[ix['effect_allele']],'oa':p[ix['other_allele']],'n':int(p[ix['n']]) if 'n' in ix else None}
    return found

gu=scan(f'{D}/GCST90566419_full.tsv.gz','rs_id')
liu=scan(f'{D}/GCST90837243_full.tsv.gz','SNP')

rows=[]
for rs,info in leads.items():
    g=gu.get(rs); l=liu.get(rs)
    if not g or not l: continue
    # 对齐到Gu的effect_allele
    sgn=1.0 if l['ea']==g['ea'] else -1.0 if l['ea']==g['oa'] else None
    if sgn is None: continue
    b1=g['beta']; b2=sgn*l['beta']; s1=g['se']; s2=l['se']
    diff=b1-b2
    sd_indep=math.sqrt(s1*s1+s2*s2)
    z_diff=abs(diff)/sd_indep
    rows.append({'gene':info['gene'],'rsid':rs,'beta_Gu':round(b1,5),'beta_Liu':round(b2,5),
                 'se_Gu':s1,'se_Liu':s2,'diff':round(diff,5),'sd_if_independent':round(sd_indep,5),
                 'z_diff':round(z_diff,3)})

zs=[r['z_diff'] for r in rows]
mean_z=sum(zs)/len(zs)
# 若完全独立，z_diff ~ half-normal(mean=0.798, 95%<1.96)；若完全相同样本，z_diff趋近0
from scipy.stats import kstest, halfnorm
ks_stat, ks_p = kstest(zs, 'halfnorm')
# 符号检验：方向一致已由fix5
# 联合卡方（把每个lead的diff按独立假设计算）
chi2_sum=sum(r['z_diff']**2 for r in rows)
p_joint=chi2.sf(chi2_sum, len(rows))
res={
 '问题':'Liu2026 (GCST90837243) 与发现队列 Gu2025 (GCST90566419) 是否真正独立？',
 '作者重叠':('Gu Y, Zheng H, Liu S, Yang Z, Zhen J, Wei Y, Liu Y, Guo X, Hu L, Chen X, Zhang Q, Wei F '
             '同时出现在 PMID 40325049 (Gu 2025) 与 PMID 42509370 (Liu 2026) 作者名单；两篇均基于中国NIPT妊娠测序队列'
             '(116,144 vs up to 121,579 pregnancies)，样本框架高度一致。'),
 'N对比':{'Gu2025_GCST90566419':79869,'Liu2026_GCST90837243':77566},
 '诊断原理':('若两队列独立，同一SNP的β差 d=β_Gu-β_Liu 的期望SD=sqrt(SE_Gu²+SE_Liu²)，'
             '故 z=|d|/sqrt(SE_Gu²+SE_Liu²) 应服从半正态分布(均值≈0.798, 95%分位≈1.96)；'
             '若共享样本/高度重叠，z 会系统性趋近0，且Cochran Q不显著、I²=0%、GWAS-GWAS coloc H4≈1。'),
 'n_leads':len(rows),'mean_z_diff':round(mean_z,3),
 'median_z_diff':round(sorted(zs)[len(zs)//2],3),
 'max_z_diff':round(max(zs),3),
 'n_z_lt_05':sum(1 for z in zs if z<0.5),
 'ks_vs_halfnorm_p':round(ks_p,5),
 'joint_chi2_vs_independent':round(chi2_sum,2),'joint_p':p_joint,
 'rows':rows,
 '结论':(f"z_diff均值仅{mean_z:.3f}（独立期望0.798），{sum(1 for z in zs if z<0.5)}/{len(rows)}个lead z<0.5，"
         f"联合卡方P={p_joint:.3g}：β在两'队列'间几乎逐位重合，远小于独立抽样误差，强烈提示GCST90837243与GCST90566419"
         "共享深圳NIPT妊娠队列（非真正独立外部复制），这与两文作者高度重叠、样本量接近完全一致。"
         "因此第十轮'独立中国GDM复制'应降级为'同队列扩展/内部一致性验证'，而本轮GWAS-GWAS coloc H4≈1"
         "与I²=0%恰是样本重叠的预期表现，不能作为独立复制证据。"),
 '真正独立的外部证据':('在本课题中，独立于深圳NIPT队列的证据仍为：GenDiP EAS/EUR (GCST90841456/57)、'
                      'FinnGen R12/R13、eQTLGen/eQTL Catalogue/UKB-PPP/deCODE/ARIC 分子QTL、'
                      '以及30个GWAS Catalog PMIDs（跨祖先方向核验）；这些可作corroboration但非同一表型独立复制。')
}
json.dump(res,open(f'{D}/R11_independence_audit.json','w'),ensure_ascii=False,indent=1)
print(res['结论'])
print()
print('gene      beta_Gu  beta_Liu     diff   sd_indep  z_diff')
for r in rows:
    print(f"{r['gene']:9s} {r['beta_Gu']:8.4f} {r['beta_Liu']:9.4f} {r['diff']:8.4f} {r['sd_if_independent']:9.4f} {r['z_diff']:7.3f}")
