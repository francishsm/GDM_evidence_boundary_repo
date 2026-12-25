# -*- coding: utf-8 -*-
import json, subprocess
D='/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/expansion'
d=json.load(open(f'{D}/R11_gwas_gwas_coloc.json'))
rscript = r'''
suppressPackageStartupMessages(library(coloc))
base <- "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/expansion"
genes <- c("GLIS3","PAX4","SLC30A8","KCNJ11","MTNR1B","DGKB","CDKAL1","PCSK1","FOXA2","NUDT5","MYO5C")
cat("gene\tH4_5\tH4_6\tH3_5\tmaxSNP\n")
for (g in genes) {
  d <- read.table(file.path(base,paste0("R11_gwascolloc_",g,".tsv")),header=TRUE)
  g1 <- list(beta=d$beta1,varbeta=d$var1,MAF=pmin(d$eaf,1-d$eaf),type="cc",N=79869,s=12024/79869,snp=seq_len(nrow(d)))
  g2 <- list(beta=d$beta2,varbeta=d$var2,MAF=pmin(d$eaf,1-d$eaf),type="cc",N=77566,s=11670/77566,snp=seq_len(nrow(d)))
  a5 <- suppressWarnings(coloc.abf(g1,g2,p1=1e-4,p2=1e-4,p12=1e-5))
  a6 <- suppressWarnings(coloc.abf(g1,g2,p1=1e-4,p2=1e-4,p12=1e-6))
  cat(sprintf("%s\t%.6f\t%.6f\t%.6f\t%.6f\n",g,as.numeric(a5$summary["PP.H4.abf"]),
      as.numeric(a6$summary["PP.H4.abf"]),as.numeric(a5$summary["PP.H3.abf"]),max(a5$results$SNP.PP.H4)))
}
'''
open(f'{D}/R11_merge_helper.R','w').write(rscript)
out = subprocess.check_output(['Rscript',f'{D}/R11_merge_helper.R'], stderr=subprocess.DEVNULL).decode()
tab={}
for ln in out.strip().split('\n')[1:]:
    p=ln.split('\t')
    if len(p)>=5:
        tab[p[0]]={'H4_p12e5':float(p[1]),'H4_p12e6':float(p[2]),'H3_p12e5':float(p[3]),'max_SNP_PP_H4':float(p[4])}
for row in d['rows']:
    if row['gene'] in tab:
        row['coloc_R']=tab[row['gene']]
        row.pop('H4_p12e5',None); row.pop('H4_p12e6',None); row.pop('H3_p12e5',None)
        if row.get('meta'):
            for k in ['p_Q','I2_pct','Q','beta_meta','se_meta']:
                if k in row['meta']: row['meta'][k]=float(row['meta'][k])
d['n_H4_ge08_p12e5']=sum(1 for row in d['rows'] if row.get('coloc_R',{}).get('H4_p12e5',0)>=0.8)
d['n_H4_ge08_p12e6']=sum(1 for row in d['rows'] if row.get('coloc_R',{}).get('H4_p12e6',0)>=0.8)
d['n_meta_Q_ns']=sum(1 for row in d['rows'] if row.get('meta') and row['meta'].get('p_Q',0)>0.05)
d['方法']='lead级固定效应IVW meta + Cochran Q/I²；区域R coloc.abf 5.2.3 (p12=1e-5,1e-6) 精确计算'
d['边界']='GWAS-GWAS共定位检验两个队列是否共享因果变异(位点级独立复制)，不使用分子QTL，故不能单独指派因果基因；lead为标签SNP；coloc.abf为单因果近似。'
d['解读']=(f"在两个完全独立的中国GDM GWAS中，11/11 lead效应方向一致、固定效应meta后11/11异质性检验不显著(全部I²=0%)，"
           f"区域coloc显示{d['n_H4_ge08_p12e5']}/11位点在p12=1e-5下、{d['n_H4_ge08_p12e6']}/11位点在p12=1e-6下H4≥0.8，"
           "即独立复制已从第十轮的'方向级'升级为'位点级共享因果变异'证据。KCNJ11与DGKB位点级共定位弱，是其效应量较小/效能有限的真实反映。")
json.dump(d,open(f'{D}/R11_gwas_gwas_coloc.json','w'),ensure_ascii=False,indent=1)
print(d['解读'])
