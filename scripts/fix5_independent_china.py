# -*- coding: utf-8 -*-
"""修复漏洞⑤：真正独立的中国GDM GWAS (Liu 2026, GCST90837243) lead方向复制检验。"""
import gzip,json,os
from scipy.stats import binomtest

D='/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000'
SUM=f'{D}/expansion/GCST90837243_full.tsv.gz'
# 发现队列(Gu 2025 GCST90566419) lead：ref=原始effect_allele, beta在其上
leads={
 'GLIS3':('rs10758593','A','G',0.1854),
 'PAX4':('rs2233580','T','C',0.3572),
 'SLC30A8':('rs35859536','T','C',-0.1844),
 'KCNJ11':('rs4148646','G','C',-0.0378),
 'MTNR1B':('rs10466351','T','C',0.4485),
 'DGKB':('rs10487796','A','T',-0.0683),
 'CDKAL1':('rs9348441','A','T',0.2529),
 'PCSK1':('rs2882298','G','A',-0.1052),
 'FOXA2':('rs6113722','A','G',-0.1555),
 'NUDT5':('rs10795945','C','T',-0.1003),
 'MYO5C':('rs149336329','T','G',-0.2461),
}
rs2gene={v[0]:k for k,v in leads.items()}
found={}
with gzip.open(SUM,'rt') as fh:
    hdr=fh.readline().strip().split('\t')
    ix={h:i for i,h in enumerate(hdr)}
    for line in fh:
        p=line.rstrip('\n').split('\t')
        rs=p[ix['SNP']]
        if rs in rs2gene:
            found[rs]={'beta':float(p[ix['beta']]),'se':float(p[ix['standard_error']]),
                       'ea':p[ix['effect_allele']],'oa':p[ix['other_allele']],
                       'eaf':float(p[ix['effect_allele_frequency']]),
                       'p':float(p[ix['p_value']]),'n':int(p[ix['N']]),
                       'gene':p[ix['GENE']],'pos':p[ix['base_pair_location']],'chr':p[ix['chromosome']]}

rows=[]; conc=0; eval_n=0; gws=0
for g,(rs,ref,alt,dbeta) in leads.items():
    f=found.get(rs)
    if not f:
        rows.append({'gene':g,'rsid':rs,'status':'NOT_FOUND'}); continue
    # 对齐到发现队列的effect_allele(ref)
    if f['ea']==ref:
        aligned=f['beta']; flip=False
    elif f['ea']==alt:
        aligned=-f['beta']; flip=True
    else:
        rows.append({'gene':g,'rsid':rs,'status':'ALLELE_MISMATCH',
                     'liu_ea':f['ea'],'liu_oa':f['oa'],'disc_ref':ref,'disc_alt':alt}); continue
    z=aligned/f['se']
    agree=(dbeta>0)==(aligned>0)
    eval_n+=1; conc+=int(agree); gws+=int(f['p']<5e-8)
    rows.append({'gene':g,'rsid':rs,'status':'OK','chr':f['chr'],'pos':f['pos'],
                 'discovery_ref':ref,'discovery_beta':dbeta,
                 'liu_ea':f['ea'],'liu_beta_raw':f['beta'],'allele_flip':flip,
                 'liu_beta_aligned':round(aligned,5),'liu_se':f['se'],
                 'liu_z':round(z,3),'liu_p':f['p'],'liu_eaf':f['eaf'],'liu_n':f['n'],
                 'direction_agree':agree,'liu_gws':f['p']<5e-8})

p_binom=binomtest(conc,eval_n,0.5).pvalue if eval_n else None
# 方向一致且名义显著(P<0.05)的数量
nominal=sum(1 for r in rows if r.get('status')=='OK' and r['direction_agree'] and r['liu_p']<0.05)
res={
 '数据源':'GWAS Catalog GCST90837243 (Liu S et al., Nat Genet 2026, PMID 42509370)',
 '独立性':'独立于深圳NIPT发现队列(Gu Y 2025, GCST90566419-24)与GenDiP流程；中国GDM 11,670病例/65,896对照+38,827复制队列，总计77,566',
 '样本N_range':f"{min(r['liu_n'] for r in rows if r.get('status')=='OK') if any(r.get('status')=='OK' for r in rows) else 'NA'}",
 'n_leads':len(leads),'n_evaluable':eval_n,'n_direction_concordant':conc,
 'direction_concordance':f'{conc}/{eval_n}','binom_p':p_binom,
 'n_liu_gws':gws,'n_agree_nominal_p05':nominal,
 'rows':rows,
 '摘要':(f"在真正独立的中国GDM GWAS(Liu 2026, GCST90837243, 77,566人)中，"
         f"{eval_n}/11个lead可评估且等位基因一致；{conc}/{eval_n}个效应方向与发现队列一致"
         f"(二项P={p_binom:.4g})，其中{nominal}个达名义显著P<0.05、{gws}个达全基因组显著。"),
 '边界':('这是独立中国GDM队列的lead效应方向复制，比GenDiP EAS(与EUR共用流程)更接近真正独立复制；'
         '但仅验证方向一致性，不构成因果或独立基因-位点映射验证，且lead为标签SNP。')
}
json.dump(res,open(f'{D}/expansion/fix5_independent_china_results.json','w'),ensure_ascii=False,indent=1)
print(res['摘要'])
print()
print(f"{'gene':8s} {'rsid':12s} {'disc_β':>8s} {'liu_β_aligned':>13s} {'z':>7s} {'P':>10s} {'dir':>5s}")
for r in rows:
    if r['status']=='OK':
        print(f"{r['gene']:8s} {r['rsid']:12s} {r['discovery_beta']:8.4f} {r['liu_beta_aligned']:13.5f} {r['liu_z']:7.2f} {r['liu_p']:10.2e} {'YES' if r['direction_agree'] else 'NO':>5s}")
    else:
        print(f"{r['gene']:8s} {r['rsid']:12s} {r['status']}")
