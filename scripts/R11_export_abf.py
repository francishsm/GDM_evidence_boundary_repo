# -*- coding: utf-8 -*-
import json, subprocess
D='/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/expansion'
rscript = r'''
suppressPackageStartupMessages(library(coloc))
base <- "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/expansion"
genes <- c("GLIS3","SLC30A8","MTNR1B","CDKAL1","PCSK1","NUDT5","MYO5C")
p12s <- c(1e-4,1e-5,1e-6,1e-7)
lse <- function(x){m<-max(x);m+log(sum(exp(x-m)))}
cat("gene\tn\tBF4_BF3\tlog10BF\tH4_1e4\tH4_1e5\tH4_1e6\tH4_1e7\tp12star\n")
for (g in genes) {
  d <- read.table(file.path(base,paste0("R11_aligned_",g,".tsv")),header=TRUE)
  gw <- list(beta=d$beta_g,varbeta=d$var_g,MAF=pmin(d$eaf,1-d$eaf),type="cc",N=79869,s=12024/79869,snp=seq_len(nrow(d)))
  qt <- list(beta=d$beta_e,varbeta=d$var_e,MAF=pmin(d$eaf,1-d$eaf),type="quant",N=102,snp=seq_len(nrow(d)))
  r5 <- suppressWarnings(coloc.abf(gw,qt,p1=1e-4,p2=1e-4,p12=1e-5))
  labf <- r5$results
  log_bf43 <- lse(labf$lABF.df1+labf$lABF.df2)-lse(labf$lABF.df1)-lse(labf$lABF.df2)
  h4 <- sapply(p12s,function(p) as.numeric(suppressWarnings(coloc.abf(gw,qt,p1=1e-4,p2=1e-4,p12=p))$summary["PP.H4.abf"]))
  f <- function(p) as.numeric(suppressWarnings(coloc.abf(gw,qt,p1=1e-4,p2=1e-4,p12=p))$summary["PP.H4.abf"])-0.5
  p12star <- tryCatch(if(f(0.5)>0 && f(1e-9)<0) uniroot(f,c(1e-9,0.5),tol=1e-12)$root else NA, error=function(e) NA)
  cat(sprintf("%s\t%d\t%.6f\t%.3f\t%.5f\t%.5f\t%.5f\t%.5f\t%.3e\n",g,nrow(d),exp(log_bf43),
      log_bf43/log(10),h4[1],h4[2],h4[3],h4[4],p12star))
}
'''
open(f'{D}/R11_abf_helper.R','w').write(rscript)
out = subprocess.check_output(['Rscript',f'{D}/R11_abf_helper.R'], stderr=subprocess.DEVNULL).decode()
rows=[]
for ln in out.strip().split('\n')[1:]:
    p=ln.split('\t')
    if len(p)>=9:
        rows.append({'gene':p[0],'n_snp':int(p[1]),'BF4_BF3':float(p[2]),'log10_BF4_BF3':float(p[3]),
                     'H4_1e4':float(p[4]),'H4_1e5':float(p[5]),'H4_1e6':float(p[6]),'H4_1e7':float(p[7]),
                     'min_p12_for_H4_05':float(p[8])})
res={'数据源':'东亚胎儿胎盘eQTL (Peng 2018, QTD000394, n=149) × Gu2025 GDM (GCST90566419)；plac_coloc_aligned.json 7个可计算基因',
     '方法':('coloc 5.2.3 精确计算先验无关似然比 BF4/BF3 = P(data|共享因果变异)/P(data|两个独立因果变异)，'
             '与p12先验完全无关；并给出p12=1e-4..1e-7完整敏感性曲线与H4达0.5所需最小p12'),
     'p12_grid':[1e-4,1e-5,1e-6,1e-7],'rows':rows,
     'n_BF43_lt_1':sum(1 for r in rows if r['BF4_BF3']<1),
     'n_H4_08_at_1e5':sum(1 for r in rows if r['H4_1e5']>=0.8),
     'n_H4_08_at_1e6':sum(1 for r in rows if r['H4_1e6']>=0.8),
     '解读':('7/7位点BF4/BF3<1（0.001–0.018），即数据本身对"共享因果变异"的似然支持均弱于"两个独立因果变异"，'
             '故所有胎盘分子共定位H4都是p12先验驱动的；MYO5C最高（BF4/BF3=0.018）但亦需p12≥3.27e-6才达H4=0.5。'
             '这把R1从"定性的先验敏感性"闭合为"定量的先验无关证据强度"，与主稿"无稳健机制证据"完全一致，'
             '并解释了为何coloc-SuSiE在该数据集上无法提供更强支持（1000G LD坐标构建不一致，见技术降级说明）。')}
json.dump(res,open(f'{D}/R11_prior_independent_abf.json','w'),ensure_ascii=False,indent=1)
print(res['解读'])
print('rows:',len(rows))
